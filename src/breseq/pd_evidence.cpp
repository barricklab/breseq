/*****************************************************************************

 AUTHORS

   Jeffrey E. Barrick <jeffrey.e.barrick@gmail.com> and other contributors

 LICENSE AND COPYRIGHT

   Copyright (c) 2008-2010 Michigan State University
   Copyright (c) 2011-2025 The University of Texas at Austin
   Copyright (c) 2025-     Michigan State University

   breseq is free software; you can redistribute it and/or modify it under the
   terms of the GNU General Public License as published by the Free Software
   Foundation; either version 2, or (at your option) any later version.

   SPDX-License-Identifier: GPL-2.0-or-later

*****************************************************************************/

#include "pd_evidence.h"
#include "dp_evidence.h"

#include "genome_diff.h"
#include "pileup.h"
#include "pileup_base.h"
#include "alignment.h"
#include "stats.h"

#include <set>
#include <random>
#include <algorithm>

using namespace std;

namespace breseq {

  // One-sided confidence level for the PD local-frequency (Clopper-Pearson) bounds. Matches DP and MP.
  static const double kPDFrequencyAlpha = 0.05;

  // Likelihood-ratio deadband for sorting a covering pair into "supports the call" / "argues against
  // it" / "cannot tell". See pd_classify_pairs for why a hard threshold at the crossover is wrong.
  static const double kPDSupportOdds = 3.0;

  // Half-width of the chi-square(1) 95% profile-likelihood interval, in log-likelihood units.
  static const double kPDLogLDrop = 1.92;

  // Smallest fraction of the covering-pair population that must still be able to bracket an event
  // before that event size is worth proposing at all. See pd_null::build_shift_range.
  static const double kPDMinSupportingMass = 0.02;

  // ---------------------------------------------------------------------------------------------
  // The null distribution
  // ---------------------------------------------------------------------------------------------

  bool pd_load_weighted_histogram(const string& file_name, int32_t trunc, int32_t max_distance,
                                  vector<double>& weighted, double& total)
  {
    weighted.clear();
    total = 0.0;
    if (!file_exists(file_name.c_str())) return false;

    ifstream in(file_name.c_str());
    string line;
    while (getline(in, line)) {
      if (line.empty()) continue;
      vector<string> fields = split(line, "\t");
      if (fields.size() < 2) continue;
      int32_t d = from_string<int32_t>(fields[0]);
      double n = from_string<double>(fields[1]);
      if ((d < 0) || (n <= 0.0)) continue;
      // Drop everything past the longest distance a covering pair can be OBSERVED at.
      //
      // This histogram is the raw mapping-distance distribution, and its far tail is chimeric and
      // mis-mapped pairs -- a few hundred of them, at distances up to the length of the genome.
      // Keeping them here is not conservative, it is fatal, because of the length weighting below:
      // weight grows with distance, so on a real E. coli library ~0.1% of the pairs, sitting at
      // distances of 10^5-10^6, carried ~75% of the null's entire probability mass. The null then
      // expects a typical covering pair to have a gap of several hundred kb, every pair that can
      // actually be seen lands in its extreme left tail (mean quantile 0.13 instead of 0.5), and the
      // rank-sum seed test fires 'shifted shorter' at essentially every position with coverage --
      // 50,446 candidate regions over 72% of the genome, all one direction.
      //
      // A null has to be conditioned on the same support the observations are drawn from, and the
      // scanner discards any pair beyond max_distance (pd_pair_scanner::fetch_callback). Truncating
      // here is what makes the two agree. It also keeps the null's array small, which matters: the
      // array length is what total_supporting() iterates over, once per likelihood evaluation.
      if ((max_distance > 0) && (d > max_distance)) continue;
      double weight = static_cast<double>(d - trunc);
      if (weight <= 0.0) continue;   // overlapping mates: no gap, so never a covering pair
      if (static_cast<int32_t>(weighted.size()) <= d) weighted.resize(d + 1, 0.0);
      weighted[d] = n * weight;
      total += weighted[d];
    }
    if (total <= 0.0) { weighted.clear(); total = 0.0; return false; }
    return true;
  }

  namespace {

  //! The length-bias-corrected pair distance null, smoothed and normalized once up front.
  //
  //  g(d) is the probability that a pair whose gap covers an arbitrary reference point has distance
  //  d, on a genome with no event there. Everything PD decides -- the size shift, the frequency, the
  //  snap -- is a likelihood ratio against this.
  struct pd_null {
    vector<double> g;     // normalized, smoothed density indexed by distance
    double         floor; // small non-zero density outside the observed range
    int32_t        trunc; // 2 * read_length
    int32_t        median;
    //! total_supporting(delta) for every delta in [shift_lo, shift_hi], cached. Two reasons: it does
    //  not depend on the pairs yet pd_profile_logL needs it once per (region, delta), and the range
    //  itself is a power bound -- see build_shift_range.
    vector<double> h_total;
    int32_t        shift_lo;
    int32_t        shift_hi;

    //! Optional per-candidate censoring factor c(d), indexed by OBSERVED distance: the fraction of the
    //  pairs of distance d covering the candidate that could have been placed uniquely (pd_censoring).
    //  Empty for every ordinary candidate, which then reads exactly the genome-wide null; a candidate
    //  next to a repeat gets a copy of the null with it set (see censored()).
    vector<double> censor;
    double         censor_norm;   // sum over d of g[d] * c(d): the censored null's normalizer

    pd_null() : floor(0.0), trunc(0), median(0), shift_lo(0), shift_hi(0), censor_norm(1.0) {}
    bool ok() const { return !g.empty() && (trunc > 0) && (median > 0); }
    int32_t max_distance() const { return static_cast<int32_t>(g.size()) - 1; }

    double c_at(int32_t d) const {
      if (censor.empty() || (d < 0) || (d >= static_cast<int32_t>(censor.size()))) return 1.0;
      return censor[d];
    }

    double at(int32_t d) const {
      if ((d < 0) || (d >= static_cast<int32_t>(g.size()))) return floor;
      double v = censor.empty() ? g[d] : g[d] * c_at(d) / censor_norm;
      return v > floor ? v : floor;
    }

    //! A copy of this null conditioned on the censoring factor `c` (indexed by observed distance, and
    //  long enough to cover max_distance() + shift_hi), or false if nothing would be left. Both
    //  components are renormalized: the null by censor_norm, and the event's density -- supporting(),
    //  which now carries c -- by recomputing H(delta) = total_supporting(delta) for every size shift
    //  searched. That is one pass over the distances per shift, which is why it is only done for a
    //  candidate that is actually censored.
    bool censored(const vector<double>& c, pd_null& out) const
    {
      out = *this;
      out.censor = c;
      out.censor_norm = 0.0;
      for (int32_t d = 0; d <= max_distance(); d++) out.censor_norm += g[d] * out.c_at(d);
      if (!(out.censor_norm > 0.0)) return false;
      for (int32_t delta = out.shift_lo; (delta <= out.shift_hi) && !out.h_total.empty(); delta++)
        out.h_total[static_cast<size_t>(delta - out.shift_lo)] = out.total_supporting(delta);
      return true;
    }

    //! Mid-rank quantile of distance d under this null, optionally censored by `c` (empty = none):
    //  the per-pair statistic the seed's rank-sum z is built from (identify_mutations.cpp).
    static void quantiles(const vector<double>& g, const vector<double>& c, vector<double>& q)
    {
      q.assign(g.size(), 0.0);
      double total = 0.0;
      for (size_t d = 0; d < g.size(); d++) total += g[d] * ((d < c.size()) ? c[d] : 1.0);
      if (!(total > 0.0)) return;
      double below = 0.0;
      for (size_t d = 0; d < g.size(); d++) {
        double w = g[d] * ((d < c.size()) ? c[d] : 1.0);
        q[d] = (below + 0.5 * w) / total;
        below += w;
      }
    }

    //! Build from the shared weighted histogram. `smooth` is the half-width of the moving average,
    //  which keeps a sparsely-populated bin from dominating a likelihood ratio.
    bool build(const string& file_name, int32_t read_length, int32_t smooth, int32_t max_distance)
    {
      trunc = 2 * read_length;
      vector<double> w;
      double total = 0.0;
      if (!pd_load_weighted_histogram(file_name, trunc, max_distance, w, total)) return false;

      g.assign(w.size(), 0.0);
      double norm = 0.0;
      for (size_t d = 0; d < w.size(); d++) {
        double s = 0.0;
        for (int32_t x = static_cast<int32_t>(d) - smooth; x <= static_cast<int32_t>(d) + smooth; x++)
          if ((x >= 0) && (x < static_cast<int32_t>(w.size()))) s += w[x];
        g[d] = s / (2.0 * smooth + 1.0);
        norm += g[d];
      }
      if (norm <= 0.0) { g.clear(); return false; }
      for (size_t d = 0; d < g.size(); d++) g[d] /= norm;
      floor = 1.0 / (static_cast<double>(g.size()) * 1000.0);

      // Median of the CORRECTED distribution, which is what a supporting pair's distance is centred
      // on once the size shift is removed -- so it, not the raw library median, is the reference the
      // initial shift estimate is measured from.
      double run = 0.0;
      median = 0;
      for (size_t d = 0; d < g.size(); d++) {
        run += g[d];
        if (run >= 0.5) { median = static_cast<int32_t>(d); break; }
      }
      return ok();
    }

    //! Density of a SUPPORTING pair's distance given a size shift of delta.
    //
    //  A pair supports the call only if its gap accommodates the whole event, and that selection is
    //  not the same in the two directions -- which is exactly the correction that keeps the estimate
    //  from being dragged toward zero.
    //
    //  Write the pair's true fragment length as L = d - delta and the number of inserted bases as
    //  I = max(0, -delta). The fragment is seen as a supporting pair once for each position at which
    //  its sample-coordinate gap (L - 2r bases) can hold the event, which is (L - 2r - I). For a
    //  deletion I is zero and that is just the weight already folded into g, so h reduces to
    //  g(d - delta). For an insertion it is not: the longer the insertion, the fewer of the fragments
    //  of a given length can bracket it, and ignoring that systematically understates the insertion.
    //
    //  Returns an UNNORMALIZED density; the caller divides by total_supporting(delta).
    //
    //  Note this reads the raw density, NOT the floored at(). The floor exists so that one pair with
    //  an unobserved distance cannot veto an otherwise good fit, but it must not be visible here: a
    //  flat floor is something the shift can be slid onto, and since the normalizer shrinks as more
    //  of the range becomes inadmissible, a shift far outside the observed distribution would score
    //  arbitrarily well. Leaving it at zero makes such a shift produce no supporting density at all,
    //  which is the truth -- no fragment of that length exists in this library.
    double supporting(int32_t d, int32_t delta) const
    {
      int32_t L = d - delta;
      if ((L < 0) || (L >= static_cast<int32_t>(g.size()))) return 0.0;
      double gap = static_cast<double>(L - trunc);
      if (gap <= 0.0) return 0.0;
      double usable = gap - static_cast<double>(delta < 0 ? -delta : 0);
      if (usable <= 0.0) return 0.0;
      // Censoring acts on what is OBSERVED -- where the mates of a pair of reference distance d land --
      // so it multiplies by c at d, whatever the fragment's true length was.
      return g[L] * (usable / gap) * c_at(d);
    }

    double total_supporting(int32_t delta) const
    {
      double s = 0.0;
      int32_t lo = max(0, trunc + delta);
      int32_t hi = max_distance() + delta;
      for (int32_t d = lo; d <= hi; d++) s += supporting(d, delta);
      return s;
    }

    //! Cached total_supporting(). Zero outside the searched range, which makes any delta there
    //  unusable -- pd_profile_logL returns -inf on H <= 0.
    double H(int32_t delta) const
    {
      if (h_total.empty()) return 0.0;
      if ((delta < shift_lo) || (delta > shift_hi)) return 0.0;
      return h_total[static_cast<size_t>(delta - shift_lo)];
    }

    /*! Settle which size shifts are worth proposing at all, and cache their normalizers.

      The upper end is unchanged: a deletion is invisible once no fragment's gap reaches across it,
      which is (longest usable distance - 2 * read length).

      The lower end needs a real bound, and `max_span - trunc` is not one. As the insertion grows, the
      set of fragments that could bracket it shrinks -- that is the (usable/gap) factor in
      supporting() -- until total_supporting(delta) is a rounding error. The mixture likelihood stays
      correctly normalized throughout, and that is exactly the trouble: dividing by a vanishing
      normalizer concentrates all of h_delta onto the ragged far tail of g, where it can hand a
      handful of ordinary pairs a density thousands of times the null's. The likelihood is then
      unbounded in the same way a Gaussian mixture is when a component's variance goes to zero, and
      the maximum lands on whichever sliver of the tail happens to line up with the observed
      distances. On a 273 bp-median library this reported nine entirely ordinary pairs (distances
      329-547, gaps of 30-248 bases) as a CLONAL 793 bp insertion, at total_supporting = 1.3e-4.

      So the range is capped where the model still has power: at least `min_mass` of the covering-pair
      population must remain able to bracket the event. Below that the fit is not measuring evidence,
      it is measuring the shape of the null's tail. The bound is derived from the library rather than
      fixed, so it widens by itself on a long-insert or mate-pair run.

      Note the asymmetry is genuine and not a modelling shortcut: for a DELETION the reference gap a
      supporting pair shows is its whole sample gap, so no fragment is selected against and
      total_supporting is flat at 1. Only insertions lose fragments.
     */
    void build_shift_range(int32_t max_span, double min_mass)
    {
      h_total.clear();
      shift_lo = 0;
      shift_hi = 0;
      int32_t bound = max_span - trunc;
      if (bound < 1) return;

      // total_supporting(delta) for every delta, without summing the distribution once per delta
      // (which is quadratic in the span, and was ten hours of a run whose span was 3.9 Mb).
      // A fragment of length L, gap = L - trunc, supports an insertion of I bases with weight
      // g[L] * (gap - I) / gap when gap > I, so
      //   total_supporting(-I) = A(I) - I * B(I),
      //   A(I) = sum of g[L] over gap > I,   B(I) = sum of g[L] / gap over gap > I,
      // and both are tail sums: tail_a[k], tail_b[k] below are the sums over gap >= k. A deletion
      // (I = 0, any delta >= 0) selects against no fragment, so its total is A(0) whatever its size.
      const int32_t max_gap = max_distance() - trunc;
      if (max_gap < 1) return;
      vector<double> tail_a(static_cast<size_t>(max_gap) + 2, 0.0), tail_b(static_cast<size_t>(max_gap) + 2, 0.0);
      for (int32_t k = max_gap; k >= 1; k--) {
        tail_a[k] = tail_a[k + 1] + g[static_cast<size_t>(trunc + k)];
        tail_b[k] = tail_b[k + 1] + g[static_cast<size_t>(trunc + k)] / static_cast<double>(k);
      }
      vector<double> insertion_total(1, tail_a[1]);     // indexed by I
      for (int32_t I = 1; (I <= bound) && (I < max_gap); I++)
        insertion_total.push_back(max(0.0, tail_a[I + 1] - static_cast<double>(I) * tail_b[I + 1]));

      shift_hi = bound;
      shift_lo = -1;
      for (int32_t I = 1; I <= bound; I++) {
        if ((I >= static_cast<int32_t>(insertion_total.size())) || (insertion_total[I] < min_mass)) break;
        shift_lo = -I;
      }

      h_total.resize(static_cast<size_t>(shift_hi - shift_lo + 1), 0.0);
      for (int32_t delta = shift_lo; delta <= shift_hi; delta++) {
        const size_t I = (delta < 0) ? static_cast<size_t>(-delta) : 0;
        h_total[static_cast<size_t>(delta - shift_lo)] = (I < insertion_total.size()) ? insertion_total[I] : 0.0;
      }
    }
  };

  // ---------------------------------------------------------------------------------------------
  // Candidate regions
  // ---------------------------------------------------------------------------------------------

  //! One candidate region parsed from PD_candidate_regions.csv.
  struct pd_region_row {
    string   seq_id;
    uint32_t start;
    uint32_t end;
    char     direction;      // 'L' = pairs mapping farther apart, 'S' = closer
    uint32_t peak_position;
    int32_t  peak_covering;
    int32_t  peak_tail;
    double   peak_z;
  };

  // ---------------------------------------------------------------------------------------------
  // BAM rescan
  // ---------------------------------------------------------------------------------------------

  //! One read pair seen in the rescan, described entirely from its leftmost mate.
  struct pd_pair {
    int32_t read_start;   // leftmost mate's aligned start
    int32_t e1;           // leftmost mate's aligned end   -- low end of the gap, in b-coordinates
    int32_t s2;           // mate's aligned start          -- gap runs to s2 - 1
    int32_t d;            // reference distance (breseq's outer span)

    //! The molecule this pair came from, and the weight it carries in the likelihood.
    //
    //  For an ordinary library every pair is its own molecule and the weight is 1, so nothing here
    //  changes. With --long-read-pair-distance several sibling pairs cut from ONE long read cover the
    //  same point; they are one molecule, and treating them as independent both multiplied the
    //  reported counts by the number of siblings and made the size-shift interval too narrow by the
    //  square root of it. So the molecule is the source read (read_pair_molecule_id, alignment.h),
    //  counts are taken over molecules, and each pair's log-likelihood is weighted by 1/m, where m is
    //  how many of its molecule's pairs are in the sample -- a molecule then contributes one
    //  observation's worth of information however many pairs it was cut into.
    uint64_t molecule;
    double   weight;

    //! Does this pair's gap reach position b at all? This is the denominator condition: the molecule
    //  was sampled across b, so it has something to say about what is there.
    bool covers(int32_t b) const { return (e1 <= b) && (b <= s2 - 1); }

    //! Can this pair's gap hold an event that removes `deleted` reference bases starting after b?
    //  Stricter than covers(), and it is what a SUPPORTING pair must satisfy: if any part of the
    //  removed span fell under either mate, that mate would have been clipped at the breakpoint and
    //  the pair would not be here in this form.
    bool accommodates(int32_t b, int32_t deleted) const { return (e1 <= b) && (b + deleted <= s2 - 1); }
  };

  //! Collects every pair whose gap could bear on a candidate, over a window around it.
  //
  //  The qualification here is deliberately identical to the seeding step in identify_mutations.cpp,
  //  so a region's own pairs are exactly the ones re-derived here. In particular it does NOT require
  //  proper_pair: a large enough event pushes its spanning pairs past the discordant cutoff, and PD
  //  has to see those too, both to measure them and to be able to supersede the DP they produce.
  class pd_pair_scanner : public pileup_base {
  public:
    pd_pair_scanner(const string& bam, const string& fasta, int32_t max_span, const string& orientation, bool by_molecule)
      : pileup_base(bam, fasta), m_max_span(max_span), m_orientation(orientation), m_by_molecule(by_molecule), m_out(NULL),
        m_tally(false), m_tally_lo(0)
      { set_print_progress(false); }

    //! Also tally, over each collected window, how many reads START at each reference position in
    //  each mate role and how many of them could be placed uniquely -- the input to pd_censoring. The
    //  role is which way the read faces (pair_geometry): a right-facing read is the leftmost mate of a
    //  pair in the library orientation, a left-facing one its partner.
    void enable_placement_tally(const pair_geometry& geometry) { m_tally = true; m_geometry = geometry; }
    int32_t tally_lo() const { return m_tally_lo; }
    const vector<int32_t>& tally_all(int role) const { return m_all[role]; }
    const vector<int32_t>& tally_observable(int role) const { return m_obs[role]; }

    int32_t tid_for_seq_id(const string& seq_id) const {
      for (uint32_t t = 0; t < num_targets(); t++)
        if (seq_id == string(target_name(t))) return static_cast<int32_t>(t);
      return -1;
    }
    int32_t seq_length(int32_t tid) const { return static_cast<int32_t>(target_length(tid)); }

    void collect(const string& seq_id, int32_t lo, int32_t hi, vector<pd_pair>& out)
    {
      out.clear();
      int32_t tid = tid_for_seq_id(seq_id);
      if (tid < 0) return;
      lo = max(1, lo);
      hi = min(seq_length(tid), hi);
      if (lo > hi) return;
      if (m_tally) {
        m_tally_lo = lo;
        for (int role = 0; role < 2; role++) {
          m_all[role].assign(static_cast<size_t>(hi - lo + 1), 0);
          m_obs[role].assign(static_cast<size_t>(hi - lo + 1), 0);
        }
      }
      m_out = &out;
      do_fetch(seq_id + ":" + to_string(lo) + "-" + to_string(hi));
      m_out = NULL;
    }

    void fetch_callback(const alignment_wrapper& a)
    {
      if (m_out == NULL) return;

      // Before any of PD's own filters: every primary mapped read counts. A read in a repeat is
      // written at every copy it matches equally well, most often UNPAIRED (no pair could be
      // classified), so the tally must not require is_paired(). It is observable when it was placed
      // once: X1 = 1, and -- for a read whose pair was classified -- its own placement count (X3) not
      // above one. X4 cannot stand in for X3: it marks both mates when either was multi-placed.
      if (m_tally && !a.unmapped() && !(a.flag() & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY))) {
        int32_t i = static_cast<int32_t>(a.reference_start_1()) - m_tally_lo;
        if ((i >= 0) && (i < static_cast<int32_t>(m_all[0].size()))) {
          int role = m_geometry.faces_right(a.reversed(), (a.flag() & BAM_FREAD2) != 0) ? 0 : 1;
          uint32_t placements = 0;
          bool observable = (a.redundancy() <= 1)
                         && !(a.aux_get_i(kBreseqReadPlacementCountBAMTag, placements) && (placements > 1));
          m_all[role][i]++;
          if (observable) m_obs[role][i]++;
        }
      }

      if (!a.is_paired() || a.unmapped()) return;
      if (a.flag() & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FMUNMAP)) return;
      if (a.mate_reference_target_id() != a.reference_target_id()) return;
      if (a.insert_size() <= 0) return;                                   // leftmost mate only
      // Must be the orientation the null was built from -- see pd_orientation_matches. Admitting the
      // minority orientation was scoring one population against another population's distribution.
      if (!pd_orientation_matches(m_orientation, a)) return;
      if (a.redundancy() > 1) return;                                     // arbitrary placement
      // ...and the same for the mate, which redundancy() cannot see: see
      // kBreseqAmbiguousPairPlacementBAMTag. Must match the seed gate in identify_mutations.cpp and
      // the plot gate below exactly, or the region a call is found under and the null it is judged
      // under stop describing the same set of pairs.
      if (ambiguous_pair_placement(a)) return;

      pd_pair p;
      p.read_start = static_cast<int32_t>(a.reference_start_1());
      p.e1 = static_cast<int32_t>(a.reference_end_1());
      p.s2 = a.mate_start_1();
      p.d  = a.insert_size();
      if (p.s2 - 1 < p.e1) return;        // mates overlap: no gap, so no positional information
      if (p.d > m_max_span) return;
      // Every pair is its own molecule unless synthetic pairs are in use (see pd_pair::molecule)
      p.molecule = m_by_molecule ? from_string<uint64_t>(read_pair_molecule_id(a.read_name()))
                                 : static_cast<uint64_t>(m_out->size());
      p.weight = 1.0;
      m_out->push_back(p);
    }

  private:
    int32_t m_max_span;
    string m_orientation;
    bool m_by_molecule;
    vector<pd_pair>* m_out;
    bool m_tally;
    pair_geometry m_geometry;
    int32_t m_tally_lo;
    vector<int32_t> m_all[2], m_obs[2];
  };

  // ---------------------------------------------------------------------------------------------
  // Repeat censoring
  // ---------------------------------------------------------------------------------------------

  //! A candidate is corrected when a mate position its covering pairs can have shows fewer than this
  //  fraction of reads placed uniquely. Below it the deficit is a repeat, not a stray redundant read.
  static const double kPDCensoringTrigger = 0.8;
  //! ...and when at least this share of the null's covering-pair mass is censored, sum of g(d)(1 - c(d)).
  //  A repeat within reach only of fragments far longer than the library's leaves the null all but
  //  unchanged, and such a candidate keeps the exact uncensored path.
  static const double kPDCensoringMinMass = 0.01;
  //! Half-width of the window the per-position observable fraction is smoothed over, in bases.
  static const int32_t kPDCensoringSmooth = 10;
  //! Upper bound on (size shifts searched) x (distances) for recomputing the censored likelihood's
  //  normalizers. Beyond it -- a long-insert library -- only the score is corrected.
  static const double kPDCensoringMaxLikelihoodWork = 2e8;

  /*! The censoring factor c(d) at column b: of the pairs of reference distance d whose gap covers b,
   the fraction that could have been placed uniquely, judged from where their mates land.

   PD reads only pairs whose mates were each placed once (pd_pair_scanner: X1 = 1 and no X4). Next to a
   repeat, a pair whose mate falls inside it is not among them -- and for a pair covering b those are
   the LONG fragments, the ones whose mate reaches past the repeat's edge. What is left looks short,
   and against the genome-wide null g that reads as an insertion: Paraburkholderia IMGN_8 CP150901
   4027094, 227 bp past the end of a 774-bp IS481 segment shared with 3 other copies, had 41 such
   pairs averaging 442 bp against 559 at an ordinary site, and was accepted as a -226 bp PD (score
   3.4). The 14 covering pairs set aside averaged 624 bp.

   A pair of distance d covers b for leftmost-mate starts s in [b + 1 + r - d, b + 1 - r] (gap(d) =
   d - 2r + 1 of them: the weight g already carries), with its partner starting at s + d - r. With
   w_L(x), w_R(x) the fraction of reads in each role starting near x that were placed once,
       c(d) = mean over those s of  w_L(s) * w_R(s + d - r),
   computed as gap - sum(a_L) - sum(a_R) + sum(a_L * a_R) with a = 1 - w, two prefix sums and a cross
   term over the positions where a_L is non-zero (the repeat), so the cost is the repeat's length, not
   the gap's, per distance. Positions with no reads count as fully observable.

   Returns false, leaving `c` empty, when no relevant position falls below kPDCensoringTrigger.
   */
  static bool pd_censoring(const pd_pair_scanner& scanner, int32_t b, int32_t r, int32_t max_d, vector<double>& c)
  {
    c.clear();
    const int32_t lo = scanner.tally_lo();
    const int32_t n = static_cast<int32_t>(scanner.tally_all(0).size());
    if ((n <= 0) || (r <= 0) || (max_d <= 2 * r)) return false;

    // Smoothed observable fraction per role, and its deficit a = 1 - w, over the window.
    vector<double> a[2];
    for (int role = 0; role < 2; role++) {
      const vector<int32_t>& all = scanner.tally_all(role);
      const vector<int32_t>& obs = scanner.tally_observable(role);
      vector<int64_t> p_all(n + 1, 0), p_obs(n + 1, 0);
      for (int32_t i = 0; i < n; i++) { p_all[i + 1] = p_all[i] + all[i]; p_obs[i + 1] = p_obs[i] + obs[i]; }
      a[role].assign(n, 0.0);
      for (int32_t i = 0; i < n; i++) {
        int32_t i0 = max(0, i - kPDCensoringSmooth), i1 = min(n - 1, i + kPDCensoringSmooth);
        int64_t na = p_all[i1 + 1] - p_all[i0];
        if (na > 0) a[role][i] = 1.0 - static_cast<double>(p_obs[i1 + 1] - p_obs[i0]) / static_cast<double>(na);
      }
    }

    // Is there anything to correct? Left mates of covering pairs start in [b + 1 + r - max_d, b + 1 - r],
    // their partners in [b + 1, b + 1 + max_d - 2r].
    double worst = 0.0;
    for (int32_t x = b + 1 + r - max_d; x <= b + 1 - r; x++)
      if ((x - lo >= 0) && (x - lo < n)) worst = max(worst, a[0][x - lo]);
    for (int32_t x = b + 1; x <= b + 1 + max_d - 2 * r; x++)
      if ((x - lo >= 0) && (x - lo < n)) worst = max(worst, a[1][x - lo]);
    if (1.0 - worst >= kPDCensoringTrigger) return false;

    vector<double> pa_l(n + 1, 0.0), pa_r(n + 1, 0.0);
    vector<int32_t> support_l;   // window indices where a_L > 0, ascending
    for (int32_t i = 0; i < n; i++) {
      pa_l[i + 1] = pa_l[i] + a[0][i];
      pa_r[i + 1] = pa_r[i] + a[1][i];
      if (a[0][i] > 0.0) support_l.push_back(i);
    }
    // Sum of a prefix array over reference positions [x0, x1], clipped to the window (outside: a = 0).
    struct range_sum {
      static double of(const vector<double>& p, int32_t lo, int32_t n, int32_t x0, int32_t x1) {
        int32_t i0 = max(0, x0 - lo), i1 = min(n - 1, x1 - lo);
        return (i0 > i1) ? 0.0 : p[i1 + 1] - p[i0];
      }
    };

    c.assign(static_cast<size_t>(max_d) + 1, 1.0);
    for (int32_t d = 2 * r; d <= max_d; d++) {
      const int32_t count = d - 2 * r + 1;
      const int32_t s_lo = b + 1 + r - d, s_hi = b + 1 - r;
      double sum_l = range_sum::of(pa_l, lo, n, s_lo, s_hi);
      double sum_r = range_sum::of(pa_r, lo, n, b + 1, b + 1 + d - 2 * r);
      double cross = 0.0;
      vector<int32_t>::const_iterator it = lower_bound(support_l.begin(), support_l.end(), s_lo - lo);
      for (; (it != support_l.end()) && (*it + lo <= s_hi); it++) {
        int32_t t = *it + d - r;               // partner's window index
        if ((t >= 0) && (t < n)) cross += a[0][*it] * a[1][t];
      }
      double v = (static_cast<double>(count) - sum_l - sum_r + cross) / static_cast<double>(count);
      c[d] = (v < 0.0) ? 0.0 : ((v > 1.0) ? 1.0 : v);
    }
    return true;
  }

  // ---------------------------------------------------------------------------------------------
  // Estimating the size shift and the local frequency
  // ---------------------------------------------------------------------------------------------

  //! Log-likelihood of the covering pairs under "a fraction f of the molecules here carry an event
  //  of size shift delta", plus the f that maximizes it.
  //
  //  The mixture is  f * h_delta(d) + (1 - f) * g(d):  a molecule either carries the event, in which
  //  case its pair distance follows the shifted-and-reselected null, or it does not, in which case it
  //  follows the null itself. Both components are normalized, so f is a genuine frequency.
  static double pd_profile_logL(const vector<pd_pair>& pairs, const pd_null& null,
                                int32_t delta, double& f_hat)
  {
    double H = null.H(delta);
    if (H <= 0.0) { f_hat = 0.0; return -numeric_limits<double>::infinity(); }

    // A few EM rounds are plenty: the likelihood in f alone is concave, and delta -- the parameter
    // actually being profiled -- is held fixed here.
    double f = 0.5;
    for (int iter = 0; iter < 12; iter++) {
      double sum_post = 0.0, sum_weight = 0.0;
      for (size_t i = 0; i < pairs.size(); i++) {
        double hs = null.supporting(pairs[i].d, delta) / H;
        double hn = null.at(pairs[i].d);
        double num = f * hs;
        double den = num + (1.0 - f) * hn;
        if (den > 0.0) sum_post += pairs[i].weight * (num / den);
        sum_weight += pairs[i].weight;
      }
      double f_new = sum_post / sum_weight;
      if (f_new < 1e-9) f_new = 1e-9;
      if (f_new > 1.0 - 1e-9) f_new = 1.0 - 1e-9;
      if (fabs(f_new - f) < 1e-9) { f = f_new; break; }
      f = f_new;
    }

    double logL = 0.0;
    for (size_t i = 0; i < pairs.size(); i++) {
      double hs = null.supporting(pairs[i].d, delta) / H;
      double hn = null.at(pairs[i].d);
      double mix = f * hs + (1.0 - f) * hn;
      logL += pairs[i].weight * log(mix > 0.0 ? mix : 1e-300);
    }
    f_hat = f;
    return logL;
  }

  //! Maximum-likelihood size shift over a bounded grid, with a profile-likelihood interval.
  //
  //  `direction` restricts the search to the sign the seed found, so an insertion candidate cannot
  //  be explained away as a deletion (and the grid is half the size).
  static bool pd_estimate_shift(const vector<pd_pair>& pairs, const pd_null& null, char direction,
                                int32_t& delta_hat, double& f_hat, double& logL_hat,
                                int32_t& delta_lower, int32_t& delta_upper)
  {
    if (pairs.empty()) return false;

    // An event can only be seen while enough of the covering population still brackets it; the null
    // works that bound out from the library itself. See pd_null::build_shift_range.
    if ((null.shift_lo > -1) || (null.shift_hi < 1)) return false;
    int32_t lo = (direction == 'L') ? 1 : null.shift_lo;
    int32_t hi = (direction == 'L') ? null.shift_hi : -1;

    delta_hat = 0;
    f_hat = 0.0;
    logL_hat = -numeric_limits<double>::infinity();
    for (int32_t delta = lo; delta <= hi; delta++) {
      double f = 0.0;
      double logL = pd_profile_logL(pairs, null, delta, f);
      if (logL > logL_hat) { logL_hat = logL; delta_hat = delta; f_hat = f; }
    }
    if (delta_hat == 0) return false;

    // Profile-likelihood interval: walk out either side until the log-likelihood falls by 1.92.
    delta_lower = delta_hat;
    for (int32_t delta = delta_hat - 1; delta >= lo; delta--) {
      double f = 0.0;
      if (pd_profile_logL(pairs, null, delta, f) < logL_hat - kPDLogLDrop) break;
      delta_lower = delta;
    }
    delta_upper = delta_hat;
    for (int32_t delta = delta_hat + 1; delta <= hi; delta++) {
      double f = 0.0;
      if (pd_profile_logL(pairs, null, delta, f) < logL_hat - kPDLogLDrop) break;
      delta_upper = delta;
    }
    return true;
  }

  //! Sort the pairs covering the placed breakpoint into supporting / against / ambiguous.
  //
  //  The obvious rule -- call a pair supporting when its distance is past the crossover between the
  //  two densities -- is badly biased whenever the shift is comparable to the width of the
  //  distribution. At a shift of half a standard deviation, only about 60% of the pairs from a
  //  variant that every molecule carries land on the supporting side, so a clonal event is reported
  //  at frequency 0.6.
  //
  //  A likelihood-ratio deadband fixes that and is self-regulating. A pair only counts when the two
  //  hypotheses differ by odds of kPDSupportOdds or more; otherwise it is reported as ambiguous and
  //  counted for neither. When the shift is large every pair is decisive and the frequency comes out
  //  right; when it is small almost everything is ambiguous, the counts collapse, and the
  //  Clopper-Pearson bound rejects the call on its own without a separate size threshold.
  static void pd_classify_pairs(const vector<pd_pair>& pairs, const pd_null& null,
                                int32_t b, int32_t delta,
                                int& supporting, int& against, int& ambiguous,
                                size_t& distinct, vector<int>& category, int& supporting_pairs)
  {
    supporting = 0; against = 0; ambiguous = 0; supporting_pairs = 0;
    category.assign(pairs.size(), 0);
    set<pair<int32_t, int32_t> > ends;
    // The three counts are over MOLECULES (see pd_pair::molecule); `category` stays per pair, since
    // it is what the plot and the localization step read. A molecule is supporting if any of its
    // pairs is and none is against, against the other way round, and ambiguous otherwise -- which
    // includes the molecule whose pairs disagree. bit 1 = has a supporting pair, bit 2 = an against.
    map<uint64_t, int> molecule_votes;
    map<uint64_t, pair<int32_t, int32_t> > molecule_ends;

    double H = null.H(delta);
    if (H <= 0.0) { distinct = 0; return; }

    int32_t deleted = max(delta, 0);
    for (size_t i = 0; i < pairs.size(); i++) {
      if (!pairs[i].covers(b)) continue;
      double hs = null.supporting(pairs[i].d, delta) / H;
      double hn = null.at(pairs[i].d);
      double lr = (hn > 0.0) ? (hs / hn) : 0.0;
      // A pair whose gap cannot hold the whole removed span is not evidence for the call however
      // well its distance fits, so it is never counted as supporting. Without this a deletion draws
      // support from pairs that demonstrably straddle only part of it.
      int& votes = molecule_votes[pairs[i].molecule];
      if (!pairs[i].accommodates(b, deleted) && (lr >= kPDSupportOdds)) {
        category[i] = 3;
        continue;
      }
      if (lr >= kPDSupportOdds) {
        category[i] = 1;
        supporting_pairs++;
        votes |= 1;
        // One representative pair per molecule (the first seen) for the distinct-ends count below
        molecule_ends.insert(make_pair(pairs[i].molecule, make_pair(pairs[i].read_start, pairs[i].s2)));
      } else if (lr <= 1.0 / kPDSupportOdds) {
        category[i] = 2;
        votes |= 2;
      } else {
        category[i] = 3;
      }
    }
    for (map<uint64_t, int>::const_iterator m = molecule_votes.begin(); m != molecule_votes.end(); m++) {
      if (m->second == 1) {
        supporting++;
        // Distinct FRAGMENT ends, so PCR duplicates of one molecule cannot carry a prediction --
        // the same guard JC's pos_hash score and MP's distinct read count provide.
        ends.insert(molecule_ends[m->first]);
      }
      else if (m->second == 2) against++;
      else ambiguous++;
    }
    distinct = ends.size();
  }

  // ---------------------------------------------------------------------------------------------
  // Localization
  // ---------------------------------------------------------------------------------------------

  //! Localize the breakpoint to the positions the supporting pairs agree on.
  //
  //  Each supporting pair licenses an interval of breakpoints. With b in between-base coordinates
  //  (b = "between reference base b and b+1") and `deleted` = max(size shift, 0):
  //
  //      b >= e1   and   b + deleted <= s2 - 1     ->   b in [e1, s2 - 1 - deleted]
  //
  //  Nothing inside that narrows it further: for a fixed set of pairs with fixed distances, the
  //  likelihood does not depend on b at all -- b enters only through whether each pair can
  //  accommodate the event -- so the surface over the interval is flat and there is no maximum to
  //  find. The intervals themselves are the whole of the information.
  //
  //  What the intervals are combined WITH matters, though. Intersecting them all is the obvious move
  //  and it is wrong, because the supporting set is not pure: near an insertion, a naturally short
  //  fragment that happens to cross the region has exactly the distance the insertion hypothesis
  //  predicts, so it is classified as supporting even though its gap stops short of the breakpoint.
  //  One such pair drags the intersection off the true position -- and, worse, drags it off while
  //  reporting a narrow range, so the answer looks confident and is wrong.
  //
  //  So take the point of MAXIMUM OVERLAP instead. Every genuinely supporting pair's interval
  //  contains the true breakpoint, while a misclassified one covers a position only by chance, so
  //  the depth of coverage peaks where the truth is and the plateau at that depth is the interval
  //  worth reporting. This degrades gracefully: with a clean supporting set it returns exactly the
  //  intersection.
  //  Which pairs are fed in matters as much as the sweep. They are selected by DISTANCE alone --
  //  every pair in the window whose distance fits the event hypothesis, whether or not it covers any
  //  particular candidate position. Selecting them by coverage of a starting guess instead would be
  //  circular in the one direction that hurts: it discards exactly the pairs whose gaps begin past
  //  the guess, which are the ones that would have pulled the answer toward the truth, and leaves an
  //  estimate anchored to wherever the seed happened to peak.
  static bool pd_feasible_interval(const vector<pd_pair>& pairs, const pd_null& null,
                                   int32_t delta, int32_t near, int32_t reach,
                                   int32_t& lo, int32_t& hi, int& depth_out)
  {
    int32_t deleted = max(delta, 0);
    double H = null.H(delta);
    if (H <= 0.0) return false;

    // Sweep endpoints: +1 where a pair's licensed interval opens, -1 just past where it closes.
    vector<pair<int32_t, int> > events;
    for (size_t i = 0; i < pairs.size(); i++) {
      double hs = null.supporting(pairs[i].d, delta) / H;
      double hn = null.at(pairs[i].d);
      if ((hn <= 0.0) || (hs / hn < kPDSupportOdds)) continue;
      int32_t a = pairs[i].e1;
      int32_t z = pairs[i].s2 - 1 - deleted;
      if (z < a) continue;   // cannot hold an event this size anywhere
      // Ignore pairs licensing only positions far from the seeded column: at a few percent of all
      // pairs, naturally short fragments are spread across the whole rescan window, and there is no
      // reason to let ones from the far end of it vote.
      if ((z < near - reach) || (a > near + reach)) continue;
      events.push_back(make_pair(a, +1));
      events.push_back(make_pair(z + 1, -1));
    }
    if (events.empty()) return false;
    sort(events.begin(), events.end());

    // Two passes: find the maximum depth, then take the FULL extent of every run reaching it.
    //
    // Reporting only one such run would be a mistake even when it is the widest. A few contaminating
    // pairs are enough to raise a short plateau to the same depth as the true one a few bases away,
    // and picking between them on width is arbitrary -- the run that wins is then reported with a
    // narrow range, which states confidence the data does not support. Spanning them instead makes
    // the range say what is true: these are the positions consistent with the most pairs. It also
    // centres the estimate between the competing plateaus rather than committing to either.
    int32_t best_lo = 0, best_hi = -1;
    int best_depth = 0;
    for (int pass = 0; pass < 2; pass++) {
      int depth = 0;
      for (size_t i = 0; i < events.size(); ) {
        int32_t at = events[i].first;
        while ((i < events.size()) && (events[i].first == at)) { depth += events[i].second; i++; }
        if (i >= events.size()) break;
        int32_t until = events[i].first - 1;   // depth holds over [at, until]
        if (until < at) continue;
        if (pass == 0) {
          if (depth > best_depth) best_depth = depth;
        } else if (depth == best_depth) {
          if (best_hi < best_lo) { best_lo = at; best_hi = until; }
          else { best_lo = min(best_lo, at); best_hi = max(best_hi, until); }
        }
      }
      if (best_depth <= 0) return false;
    }
    if (best_hi < best_lo) return false;

    lo = best_lo;
    hi = best_hi;
    depth_out = best_depth;
    return true;
  }

  //! One passing JC breakpoint, reduced to the deletion-shaped form PD reports.
  struct pd_jc_breakpoint {
    string  seq_id;
    int32_t position;   // side_1_position: last retained base of the left flank
    int32_t delta;      // side_2_position - side_1_position - 1: bases missing between the flanks
  };

  //! Load the passing (non-rejected) junction evidence, keeping only the junctions shaped like
  //  something PD could have found: both sides on one sequence, left flank kept below and right flank
  //  above. A PD whose feasible interval contains one of these can adopt its split-read coordinates,
  //  which are exact to the base where PD's are only exact to the interval.
  static void pd_load_passing_jcs(const string& file_name, vector<pd_jc_breakpoint>& out)
  {
    out.clear();
    if (!file_exists(file_name.c_str())) return;
    cGenomeDiff jc_gd(file_name);
    diff_entry_list_t jl = jc_gd.get_list(make_vector<gd_entry_type>(JC));
    for (diff_entry_list_t::iterator it = jl.begin(); it != jl.end(); it++) {
      cDiffEntry& j = **it;
      if (j.entry_exists("reject")) continue;
      if (j[SIDE_1_SEQ_ID] != j[SIDE_2_SEQ_ID]) continue;
      if (from_string<int32_t>(j[SIDE_1_STRAND]) != -1) continue;
      if (from_string<int32_t>(j[SIDE_2_STRAND]) != +1) continue;
      pd_jc_breakpoint b;
      b.seq_id = j[SIDE_1_SEQ_ID];
      b.position = from_string<int32_t>(j[SIDE_1_POSITION]);
      b.delta = from_string<int32_t>(j[SIDE_2_POSITION]) - b.position - 1;
      if (b.delta < 0) continue;
      out.push_back(b);
    }
  }

  // ---------------------------------------------------------------------------------------------

  //! A candidate carried from placement through the gates to emission.
  struct pd_call {
    string   seq_id;
    int32_t  position;         // side_1: last retained base of the left flank
    int32_t  delta;            // side_2 - side_1 - 1
    int32_t  delta_lower;
    int32_t  delta_upper;
    int32_t  position_range;   // width of the feasible interval
    int      supporting;
    int      against;
    int      ambiguous;
    size_t   distinct;
    int32_t  candidate_covering;
    double   seed_z;
    bool     censored;         // scored against the repeat-censored null (pd_censoring)
    double   corrected_z;      // seed_z with the censoring's share removed; read only when censored
    double   score;            // -log10 of the genome-wide e-value, filled in after the null is fitted
    bool     snapped;
    bool     contig_end;
    bool     circular_origin;
    bool     inconsistent;
    bool     suppressed;
  };

  } // anonymous namespace

  // ---------------------------------------------------------------------------------------------

  void predict_pair_distances(const Settings& settings, Summary& summary, cReferenceSequences& ref_seq_info)
  {
    cGenomeDiff pd_gd;

    //
    // Step 0: library geometry and the null distribution.
    //
    // PD never reads which way a read faces -- every pair is reduced to its leftmost mate's end, its
    // mate's start and their distance -- so all it needs from the library is that it HAS a majority
    // orientation to match pairs against (pd_orientation_matches) and the median pair distance.
    pair_geometry geometry;
    double D = 0.0;
    double pair_median = 0.0;
    if (!paired_library_geometry(summary, geometry, D, pair_median)) {
      WARN("Pair distance (PD) evidence prediction needs paired read groups with a majority orientation "
           "of FR, RF or FF. No PD evidence will be predicted.");
      pd_gd.write(settings.pd_genome_diff_file_name);
      return;
    }

    // The absolute floor on a PD's size shift. For synthetic pairs made from long reads
    // (--long-read-pair-distance) it is derived when not given, because there the distance between
    // two mates is not a fragment length but the long read's own length between them, and that
    // carries the read's net indel error: a smear of tens of bases that grows with the pair
    // distance, differs from region to region with sequence content, and so is NOT captured by the
    // single genome-wide distance distribution the score is computed against. Measured on two
    // nanopore datasets at a pair distance of 5000 it produced 96 and 167 spurious accepted PD
    // items, every one with a shift <= 138 bases (2.8% of the distance) at a frequency <= 0.33,
    // while every real event -- IS insertions, deletions -- had a shift >= 383 bases at a frequency
    // near 1. A shift below this floor also fits inside a single read piece, where RA and JC
    // evidence already see it, so the floor does not take away calls that only PD could make.
    // The fraction is --pair-distance-long-read-minimum-shift-fraction (default 0.03; 0 = OFF).
    int32_t minimum_shift = pd_minimum_shift(settings, pair_median);
    if ((settings.pair_distance_minimum_shift == 0) && (minimum_shift > 0))
      cerr << "  PD minimum size shift derived for synthetic long-read pairs: " << minimum_shift << endl;

    // Use the read group with the most mapped pairs, matching how dp_evidence picks its model.
    const PairedMappingDistanceDistributionSummaries& pmdd = summary.preliminary_paired_mapping_distance_distribution;
    string base;
    double best_mapped = -1.0;
    double distance_cutoff = 0.0;
    for (PairedMappingDistanceDistributionSummaries::const_iterator it = pmdd.begin(); it != pmdd.end(); it++) {
      if (it->second.mapped_pairs > best_mapped) {
        best_mapped = it->second.mapped_pairs;
        base = it->first;
        distance_cutoff = it->second.distance_cutoff;
      }
    }

    // The span has to be settled BEFORE the null is built, because it bounds the null: see
    // pd_load_weighted_histogram for why an unbounded one is unusable. This is the same derivation
    // the seeding step in identify_mutations.cpp does, and the two must agree.
    int32_t read_length = static_cast<int32_t>(summary.sequence_conversion.read_length_avg + 0.5);
    int32_t max_span = settings.pair_distance_maximum_span;
    if (max_span <= 0) max_span = pd_derived_maximum_span(distance_cutoff);
    // Degenerate library geometry (a span no larger than the reads themselves) leaves nothing to
    // bound: fall back to the whole histogram, as before, rather than to an empty null.
    int32_t null_max_distance = (max_span > 2 * read_length) ? max_span : 0;

    pd_null null;
    if (base.empty()
        || !null.build(Settings::file_name(settings.paired_mapping_distance_histogram_file_name, "#", base),
                       read_length, 5, null_max_distance)) {
      WARN("Pair distance (PD) evidence prediction needs the paired mapping distance histogram, which "
           "is not available. No PD evidence will be predicted.");
      pd_gd.write(settings.pd_genome_diff_file_name);
      return;
    }

    if (max_span <= null.trunc) max_span = null.max_distance();
    null.build_shift_range(max_span, kPDMinSupportingMass);

    // The orientation the null was built from; pairs of any other are not PD's to read. Empty when
    // the paired-mapping fit made no majority call, in which case nothing is filtered.
    string required_orientation;
    {
      PairedMappingDistanceDistributionSummaries::const_iterator it = pmdd.find(base);
      if (it != pmdd.end()) {
        required_orientation = it->second.majority_orientation;
        summary.pair_distance.pair_distance_median = it->second.median;
      }
    }
    summary.pair_distance.read_length_avg = summary.sequence_conversion.read_length_avg;
    summary.pair_distance.pair_orientation = required_orientation;

    //
    // Step 1: re-read the candidate regions CSV.
    //  columns: seq_id,start,end,direction,length,peak_position,peak_covering_count,peak_tail_count,peak_z
    //
    if (!file_exists(settings.pd_candidate_regions_file_name.c_str())) {
      pd_gd.write(settings.pd_genome_diff_file_name);
      return;
    }

    vector<pd_region_row> regions;
    {
      ifstream in(settings.pd_candidate_regions_file_name.c_str());
      string line;
      bool past_header = false;
      while (getline(in, line)) {
        if (line.empty()) continue;
        // Calibration measured during the pileup, written as `#key=value` ahead of the CSV header.
        // See identify_mutations_pileup::write_pd_candidate_regions.
        if (line[0] == '#') {
          size_t eq = line.find('=');
          if (eq == string::npos) continue;
          string key = line.substr(1, eq - 1);
          string value = line.substr(eq + 1);
          if (key == "mean_covering_gap")          summary.pair_distance.mean_covering_gap = from_string<double>(value);
          else if (key == "n_effective_tests")     summary.pair_distance.n_effective_tests = from_string<double>(value);
          else if (key == "seed_z")                summary.pair_distance.seed_z_used = from_string<double>(value);
          else if (key == "pairs_considered")      summary.pair_distance.pairs_considered = from_string<uint64_t>(value);
          else if (key == "pairs_ambiguous_placement") summary.pair_distance.pairs_ambiguous_placement = from_string<uint64_t>(value);
          else if (key == "z_iqr_inflation")       summary.pair_distance.z_iqr_inflation = from_string<double>(value);
          else if (key == "region_tail_fit_ok")    summary.pair_distance.region_tail_fit_ok = (from_string<int32_t>(value) != 0);
          else if (key == "region_tail_log_intercept") summary.pair_distance.region_tail_log_intercept = from_string<double>(value);
          else if (key == "region_tail_sigma")     summary.pair_distance.region_tail_sigma = from_string<double>(value);
          else if (key == "region_tail_fit_lo")    summary.pair_distance.region_tail_fit_lo = from_string<double>(value);
          else if (key == "region_tail_fit_hi")    summary.pair_distance.region_tail_fit_hi = from_string<double>(value);
          continue;
        }
        if (!past_header) { past_header = true; continue; }   // the CSV column header
        vector<string> f = split(line, ",");
        if (f.size() < 9) continue;
        pd_region_row r;
        r.seq_id = f[0];
        r.start = from_string<uint32_t>(f[1]);
        r.end = from_string<uint32_t>(f[2]);
        r.direction = f[3].empty() ? 'L' : f[3][0];
        r.peak_position = from_string<uint32_t>(f[5]);
        r.peak_covering = from_string<int32_t>(f[6]);
        r.peak_tail = from_string<int32_t>(f[7]);
        r.peak_z = from_string<double>(f[8]);
        regions.push_back(r);
      }
    }

    summary.pair_distance.regions_seeded = regions.size();

    if (regions.empty()
        || !file_exists(settings.reference_bam_file_name.c_str())
        || !file_exists(settings.reference_fasta_file_name.c_str())) {
      pd_gd.write(settings.pd_genome_diff_file_name);
      return;
    }

    //
    // Step 1b: merge same-direction regions that describe one event. The seed test lapses and
    // recovers around a breakpoint as the covering population turns over, which leaves a strong
    // region flanked by short satellites. Merging by proximity and then keeping only the strongest
    // column is simpler and more robust than trying to stop the seed from flickering.
    //
    sort(regions.begin(), regions.end(), [](const pd_region_row& a, const pd_region_row& b) {
      if (a.seq_id != b.seq_id) return a.seq_id < b.seq_id;
      if (a.direction != b.direction) return a.direction < b.direction;
      return a.start < b.start;
    });
    {
      int32_t merge_window = max(1, static_cast<int32_t>(pair_median));
      vector<pd_region_row> merged;
      for (size_t i = 0; i < regions.size(); i++) {
        if (!merged.empty()) {
          pd_region_row& m = merged.back();
          if ((m.seq_id == regions[i].seq_id) && (m.direction == regions[i].direction)
              && (static_cast<int32_t>(regions[i].start) - static_cast<int32_t>(m.end) <= merge_window)) {
            m.end = max(m.end, regions[i].end);
            if (fabs(regions[i].peak_z) > fabs(m.peak_z)) {
              m.peak_position = regions[i].peak_position;
              m.peak_covering = regions[i].peak_covering;
              m.peak_tail = regions[i].peak_tail;
              m.peak_z = regions[i].peak_z;
            }
            continue;
          }
        }
        merged.push_back(regions[i]);
      }
      regions.swap(merged);
    }

    vector<pd_jc_breakpoint> jcs;
    pd_load_passing_jcs(settings.jc_genome_diff_file_name, jcs);

    pd_pair_scanner* scanner =
      new pd_pair_scanner(settings.reference_bam_file_name, settings.reference_fasta_file_name,
                          max_span, required_orientation, settings.have_long_read_pairs());
    // Repeat censoring (pd_censoring). Not for synthetic long-read pairs, whose seed statistic is a
    // per-molecule one this correction does not reproduce.
    const bool censoring_correction = settings.pair_distance_censoring_correction && !settings.have_long_read_pairs();
    if (censoring_correction) scanner->enable_placement_tally(geometry);
    // The longest observed distance a censored likelihood has to know c(d) at: a deletion's
    // supporting pairs map up to its size beyond the library's longest fragment.
    const int32_t censor_max_d = null.max_distance() + max(0, null.shift_hi);

    //
    // Step 2: rescan, estimate, localize.
    //
    vector<pd_call> calls;
    for (size_t ri = 0; ri < regions.size(); ri++) {
      const pd_region_row& r = regions[ri];

      int32_t tid = scanner->tid_for_seq_id(r.seq_id);
      if (tid < 0) continue;
      int32_t seqlen = scanner->seq_length(tid);

      // Every pair whose gap can reach the peak has its leftmost mate within one maximum span of it,
      // so this window is guaranteed to re-derive the full set the seed saw.
      vector<pd_pair> pairs;
      scanner->collect(r.seq_id,
                       static_cast<int32_t>(r.peak_position) - 2 * max_span,
                       static_cast<int32_t>(r.peak_position) + 2 * max_span, pairs);

      // The size shift is estimated from the pairs covering the seeded column, which is where the
      // collective shift is strongest. Coverage of one column is the right condition HERE -- this is
      // a statement about a distance distribution at a point, and it needs an unbiased sample of it.
      vector<pd_pair> covering;
      for (size_t i = 0; i < pairs.size(); i++)
        if (pairs[i].covers(static_cast<int32_t>(r.peak_position))) covering.push_back(pairs[i]);
      if (covering.empty()) continue;
      {
        // 1/m per pair, m = its molecule's pairs in THIS sample (see pd_pair::weight)
        map<uint64_t, int32_t> pairs_per_molecule;
        for (size_t i = 0; i < covering.size(); i++) pairs_per_molecule[covering[i].molecule]++;
        for (size_t i = 0; i < covering.size(); i++)
          covering[i].weight = 1.0 / static_cast<double>(pairs_per_molecule[covering[i].molecule]);
      }

      // Next to a repeat, the covering pairs PD can read are censored: see pd_censoring. The seed's
      // z was computed in the pileup against the genome-wide null; recompute it here at the same
      // column, from the same pairs, against both nulls, and remove the difference. Taking the
      // difference rather than the recomputed value keeps the correction independent of any small
      // disagreement between this rescan and the pileup's ring. The size and frequency below use the
      // censored null too, unless recomputing its normalizers would be too costly (long inserts).
      bool censored = false, censored_likelihood = false;
      double corrected_z = r.peak_z;
      pd_null censored_null;
      if (censoring_correction) {
        vector<double> c_d;
        double censored_mass = 0.0;
        if (pd_censoring(*scanner, static_cast<int32_t>(r.peak_position), null.trunc / 2, censor_max_d, c_d))
          for (int32_t d = 0; (d <= null.max_distance()) && (d < static_cast<int32_t>(c_d.size())); d++)
            censored_mass += null.g[d] * (1.0 - c_d[d]);
        if (censored_mass >= kPDCensoringMinMass) {
          vector<double> q_g, q_c, none;
          pd_null::quantiles(null.g, none, q_g);
          pd_null::quantiles(null.g, c_d, q_c);
          double u_g = 0.0, u_c = 0.0, n_u = 0.0;
          for (size_t i = 0; i < covering.size(); i++) {
            int32_t d = covering[i].d;
            if (d < 0) continue;
            bool in = (d < static_cast<int32_t>(q_g.size()));
            u_g += in ? q_g[d] : 1.0;
            u_c += in ? q_c[d] : 1.0;
            n_u += 1.0;
          }
          if (n_u > 0.0) {
            double z_g = (u_g - 0.5 * n_u) * sqrt(12.0 / n_u);
            double z_c = (u_c - 0.5 * n_u) * sqrt(12.0 / n_u);
            corrected_z = r.peak_z - (z_g - z_c);
            censored = true;
            double work = static_cast<double>(null.shift_hi - null.shift_lo + 1) * static_cast<double>(c_d.size());
            if ((work <= kPDCensoringMaxLikelihoodWork) && null.censored(c_d, censored_null))
              censored_likelihood = true;
          }
        }
      }
      const pd_null& lnull = censored_likelihood ? censored_null : null;

      int32_t delta = 0, delta_lower = 0, delta_upper = 0;
      double f_hat = 0.0, logL_hat = 0.0;
      if (!pd_estimate_shift(covering, lnull, r.direction,
                             delta, f_hat, logL_hat, delta_lower, delta_upper)) continue;

      // Localize over the WHOLE window, not the covering subset: see pd_feasible_interval for why
      // restricting to pairs that cover a starting guess pins the answer to that guess.
      int32_t lo = 0, hi = 0;
      int overlap_depth = 0;
      if (!pd_feasible_interval(pairs, lnull, delta, static_cast<int32_t>(r.peak_position),
                                max(1, static_cast<int32_t>(pair_median)), lo, hi, overlap_depth)) continue;

      int32_t b = (lo + hi) / 2;
      int32_t position_range = hi - lo;

      // Count at the placed position, again over the whole window -- pd_classify_pairs applies the
      // coverage test itself, so the denominator is every molecule sampled across the breakpoint.
      int supporting = 0, against = 0, ambiguous = 0, supporting_pairs = 0;
      size_t distinct = 0;
      vector<int> category;
      pd_classify_pairs(pairs, lnull, b, delta, supporting, against, ambiguous, distinct, category, supporting_pairs);
      if (supporting == 0) continue;

      // The estimated size and the pairs' geometry disagree when most of the pairs whose distance
      // fits the event cannot all be describing one position. Recorded and rejected rather than
      // silently repaired.
      // (overlap_depth is a count of PAIRS, so it is compared with the supporting pairs)
      bool inconsistent = (2 * overlap_depth < supporting_pairs);

      // Snap onto a validated split-read breakpoint inside the interval whose implied size also
      // agrees. Where split reads exist they locate the event to the base, which PD cannot.
      bool snapped = false;
      if (!inconsistent) {
        for (size_t k = 0; k < jcs.size(); k++) {
          if (jcs[k].seq_id != r.seq_id) continue;
          if ((jcs[k].position < lo) || (jcs[k].position > hi)) continue;
          // The junction's own count of missing reference bases has to be one the shift estimate
          // admits. For a deletion that is the shift itself, and the junction's value -- exact to the
          // base -- replaces the estimate. For an insertion the reference loses nothing, so only a
          // flush junction is compatible, and the inserted length stays as estimated because the
          // junction says nothing about it.
          if (r.direction == 'L') {
            if ((jcs[k].delta < max(delta_lower, 1)) || (jcs[k].delta > delta_upper)) continue;
            delta = jcs[k].delta;
          } else {
            if (jcs[k].delta != 0) continue;
          }
          b = jcs[k].position;
          snapped = true;
          break;
        }
      }

      // Final counts at the placed breakpoint, over the WHOLE window -- as above, pd_classify_pairs
      // applies the coverage test itself, so passing everything makes the denominator every molecule
      // sampled across b.
      //
      // Not `covering`. That set is the pairs spanning the SEED's peak column, built for the shift
      // estimate where coverage of one particular column is the point. Passing it here would filter
      // twice, on peak_position and then on b, and count only the pairs that happen to span both.
      // The loss is not even-handed: a supporting pair spans the event, so its gap is long and
      // reaches both points easily, while an ordinary pair's gap is the library's own -- 30 bases on
      // some of these libraries -- and almost never covers two separated columns at once. So the
      // against count collapses toward zero and, since the reported frequency is
      // supporting / (supporting + against), every call comes out looking clonal. It also disagreed
      // with the evidence plot, which filters on b alone and therefore drew pairs the table did not
      // count.
      pd_classify_pairs(pairs, lnull, b, delta, supporting, against, ambiguous, distinct, category, supporting_pairs);

      pd_call c;
      c.seq_id = r.seq_id;
      c.position = b;
      c.delta = delta;
      c.delta_lower = delta_lower;
      c.delta_upper = delta_upper;
      c.position_range = position_range;
      c.supporting = supporting;
      c.against = against;
      c.ambiguous = ambiguous;
      c.distinct = distinct;
      c.candidate_covering = r.peak_covering;
      c.seed_z = r.peak_z;
      c.censored = censored;
      c.corrected_z = corrected_z;
      c.score = 0.0;
      c.snapped = snapped;
      c.inconsistent = inconsistent;
      // Within about one fragment length of the end of a LINEAR sequence the covering population is
      // truncated by the end itself, which biases the distance distribution with no event present.
      // Marked IGNORE rather than rejected: an artifact of the reference's shape.
      c.contig_end = !ref_seq_info.is_circular(r.seq_id) &&
                     ((b <= static_cast<int32_t>(pair_median)) || (b >= seqlen - static_cast<int32_t>(pair_median)));
      // The same artifact at the origin of a CIRCULAR sequence, from a different cause: pair handling
      // is linear, so a pair whose fragment runs across the origin is never measured -- a mate that
      // crosses it is aligned to the origin junction and the pair is not classified, and a pair whose
      // mates sit either side of it is measured as an RF pair about a sequence length apart. Those are
      // the LONG fragments covering a position near the origin, so within one maximum fragment length
      // (distance_cutoff, not pair_median) the surviving pairs look short: on a 6,114-bp plasmid at
      // 620x a PD 510 bp from the end reported a -170-bp shift with no insertion. See CLAUDE.md (PD)
      // for what a real fix would take.
      const int32_t origin_window = max(static_cast<int32_t>(pair_median), static_cast<int32_t>(ceil(distance_cutoff)));
      c.circular_origin = ref_seq_info.is_circular(r.seq_id) &&
                          ((b <= origin_window) || (b >= seqlen - origin_window));
      c.suppressed = false;
      calls.push_back(c);
    }

    delete scanner;

    //
    // Step 2b: score every candidate as a genome-wide e-value.
    //
    // This is what replaces a hard cutoff:
    //
    //     e-value = expected number of regions anywhere in this reference whose seed statistic
    //               reaches |z| by chance,   read off R(t) as measured during the pileup
    //     score   = -log10(e-value)
    //
    // so 0 means "expected once per genome" and the familiar +3 means "once per thousand genomes".
    // It needs no tuned constant and adapts to genome size, depth and library geometry, because the
    // ladder R(t) it comes from is a direct count on this run (see pd_fit_region_tail).
    //
    // The reference is EXACTLY the right one, which is the point. A region exists above threshold t
    // precisely when its peak |z| reaches t, so R(t) is the null distribution of the very quantity
    // being scored, and it is measured over every column of the reference -- no selection.
    //
    // The tempting alternative is to score the profile likelihood ratio of the fitted event against
    // no event, and calibrate THAT on the candidate regions. It was tried and it does not work, for
    // two reasons worth recording so it is not tried again. The candidates are a SELECTED sample --
    // they are the regions that already cleared the seed -- so a background estimated from them is
    // biased upwards and over-penalizes real events, which is the one thing a calibration must not
    // do. And the ratio is a sum over covering pairs, so it is not comparable between regions of
    // different depth: used raw, a deeply covered stretch wins on depth alone (on a mate-pair library
    // it ranged over thousands and the fitted tail went flat, rejecting everything), while dividing
    // it by the pair count over-corrects and ranks the shallowest regions highest.
    {
      const PairDistanceSummary& cal = summary.pair_distance;
      bool have_fit = cal.region_tail_fit_ok && (cal.region_tail_sigma > 0.0);

      double n_tests = static_cast<double>(calls.size());
      if (n_tests < 1.0) n_tests = 1.0;
      size_t n_censored = 0;
      for (size_t i = 0; i < calls.size(); i++) {
        double z = fabs(calls[i].seed_z);
        // A censored candidate is scored on its corrected z, and only for a shift in the direction it
        // was seeded in: a correction that overshoots past zero is no evidence for the opposite event.
        if (calls[i].censored) {
          n_censored++;
          z = max(0.0, (calls[i].seed_z >= 0.0) ? calls[i].corrected_z : -calls[i].corrected_z);
        }
        double e_value = have_fit
          ? cal.expected_regions(z)
          // No usable ladder fit (a reference too small to produce one). Fall back to the analytic
          // form the same quantity would take under a unit-normal null with the measured effective
          // test count: two-sided tail x tests.
          : (cal.n_effective_tests > 0.0
               ? 2.0 * cal.n_effective_tests * 0.5 * erfc(z / sqrt(2.0))
               : n_tests * 0.5 * erfc(z / sqrt(2.0)));
        if (!(e_value > 0.0) || !isfinite(e_value)) e_value = 1e-300;
        calls[i].score = -log10(e_value);
      }

      cerr << "  PD scored " << calls.size() << " candidate regions against "
           << (have_fit ? "the measured seed null" : "an analytic seed null");
      if (have_fit)
        cerr << " (sigma " << std::fixed << std::setprecision(2) << cal.region_tail_sigma << ")";
      cerr << "." << endl;
      cerr.unsetf(std::ios::fixed);
      if (n_censored > 0)
        cerr << "  PD corrected " << n_censored << " of them for read pairs a nearby repeat made impossible to place." << endl;
    }

    //
    // Step 3: local non-maximum suppression, in the same order-independent form MP uses.
    //
    {
      int32_t win = max(1, static_cast<int32_t>(pair_median));
      for (size_t i = 0; i < calls.size(); i++) {
        for (size_t j = 0; j < calls.size(); j++) {
          if (i == j) continue;
          if (calls[i].seq_id != calls[j].seq_id) continue;
          if ((calls[i].delta > 0) != (calls[j].delta > 0)) continue;
          if (abs(calls[i].position - calls[j].position) > win) continue;
          bool j_better = (calls[j].supporting > calls[i].supporting) ||
                          ((calls[j].supporting == calls[i].supporting) && (j < i));
          if (j_better) { calls[i].suppressed = true; break; }
        }
      }
    }

    //
    // Step 3b: collapse calls that would emit the SAME PD entry.
    //
    // A PD's identity in a genome diff is its two sides and nothing else -- (seq_id, position) and
    // (seq_id, position + max(delta, 0) + 1). size_shift and every count are key=value fields, which
    // cDiffEntry::compare does not look at when testing for duplicates. So two seed regions that
    // place their breakpoint on the same base emit byte-identical entries whenever both shifts are
    // negative (a negative shift is carried by size_shift alone, and both sides then report nothing
    // removed) or both are the same size, and cGenomeDiff::write treats that as a fatal duplicate.
    //
    // Non-maximum suppression above does not prevent this. It only marks the weaker call, it does
    // not drop it, and both marked and unmarked calls are emitted.
    //
    // Keep exactly one call per emitted identity: the one suppression already chose, falling back to
    // more supporting pairs and then to the earlier call when suppression cannot decide (both were
    // suppressed by some third call). Every tie-break is order-independent, so which call survives
    // does not depend on the order the seed regions happened to be scanned in.
    //
    vector<bool> emit(calls.size(), true);
    {
      map<string,size_t> best_by_identity;
      for (size_t i = 0; i < calls.size(); i++) {
        string identity = calls[i].seq_id + ":" + to_string(calls[i].position)
                        + ":" + to_string(max(calls[i].delta, 0));
        map<string,size_t>::iterator it = best_by_identity.find(identity);
        if (it == best_by_identity.end()) {
          best_by_identity[identity] = i;
          continue;
        }
        size_t j = it->second;
        bool i_better = (calls[j].suppressed && !calls[i].suppressed) ||
                        ((calls[i].suppressed == calls[j].suppressed) &&
                         (calls[i].supporting > calls[j].supporting));
        if (i_better) {
          emit[j] = false;
          it->second = i;
        } else {
          emit[i] = false;
        }
      }
    }

    //
    // Step 4: emit.
    //
    summary.pair_distance.score_cutoff = settings.pair_distance_log10_e_value_cutoff;

    for (size_t i = 0; i < calls.size(); i++) {
      if (!emit[i]) continue;
      const pd_call& c = calls[i];
      summary.pair_distance.items_tested++;
      if (c.censored) summary.pair_distance.items_censoring_corrected++;

      // A negative score means this region is expected to arise by chance somewhere in this genome.
      // Keeping it would not be conservative, it would be noise: on the library that exposed this
      // defect, dozens of such regions were being reported, and they would swamp the marginal
      // evidence table exactly as they swamped the accepted one. Mirrors the early-out SC does.
      if ((settings.pair_distance_log10_e_value_cutoff > 0.0) && (c.score < 0.0)) {
        summary.pair_distance.items_dropped_score++;
        continue;
      }

      // The two sides bracket the reference bases the event removed, so they are separated by
      // max(size_shift, 0) -- and are adjacent when nothing was removed.
      //
      // A negative shift is reported by size_shift alone, not by the sides, because PD genuinely
      // cannot place it there. A pair maps closer together by I bases whether I bases of novel
      // sequence were inserted, or k reference bases were replaced by k + I inserted ones; the
      // distances are identical. The sides therefore state the minimal reading -- nothing removed --
      // which is the same shape a junction reports for an insertion, and size_shift carries the
      // length that the sides cannot.
      int32_t deleted = max(c.delta, 0);

      cDiffEntry pd(PD);
      pd[SIDE_1_SEQ_ID] = c.seq_id;
      pd[SIDE_1_POSITION] = to_string(c.position);
      pd[SIDE_1_STRAND] = to_string(-1);
      pd[SIDE_2_SEQ_ID] = c.seq_id;
      pd[SIDE_2_POSITION] = to_string(c.position + deleted + 1);
      pd[SIDE_2_STRAND] = to_string(+1);

      if (c.contig_end) pd[IGNORE] = "CONTIG_END";
      if (c.circular_origin) pd[IGNORE] = "CIRCULAR_CHROMOSOME";

      pd[PD_SIZE_SHIFT] = to_string(c.delta);
      pd[PD_SIZE_SHIFT_LOWER] = to_string(c.delta_lower);
      pd[PD_SIZE_SHIFT_UPPER] = to_string(c.delta_upper);
      pd[PD_POSITION_RANGE] = to_string(c.position_range);
      pd[PD_SUPPORTING_COUNT] = to_string(c.supporting);
      pd[PD_AGAINST_COUNT] = to_string(c.against);
      pd[PD_AMBIGUOUS_COUNT] = to_string(c.ambiguous);
      pd[PD_DISTINCT_COUNT] = to_string(c.distinct);
      pd[PD_TOTAL_COUNT] = to_string(c.supporting + c.against + c.ambiguous);
      pd[PD_CANDIDATE_COUNT] = to_string(c.candidate_covering);
      pd[PD_SEED_Z] = to_string(formatted_double(c.seed_z, 2));
      if (c.censored) pd["censoring_corrected_z_score"] = to_string(formatted_double(c.corrected_z, 2));
      pd[PD_SCORE] = to_string(formatted_double(c.score, 1));
      if (c.snapped) pd["snapped_to_junction"] = "1";

      pd["side_1_annotate_key"] = "gene";
      pd["side_2_annotate_key"] = "gene";

      // The local variant frequency: of the molecules whose gap covers this point and whose distance
      // is decisive either way, what fraction carry the shift.
      double k = static_cast<double>(c.supporting);
      double n = k + static_cast<double>(c.against);
      double freq_lower = 0.0;
      if (n > 0.0) {
        freq_lower = binomial_frequency_lower_bound(k, n, kPDFrequencyAlpha);
        pd[FREQUENCY] = to_string(formatted_double(k / n, 4));
        pd[FREQUENCY_LOWER] = to_string(formatted_double(freq_lower, 4));
        pd[FREQUENCY_UPPER] = to_string(formatted_double(binomial_frequency_upper_bound(k, n, kPDFrequencyAlpha), 4));
      } else {
        pd[FREQUENCY] = "NA";
      }

      // Gates.
      if (c.suppressed)
        pd.add_reject_reason("NEARBY_BETTER_PAIR_DISTANCE");
      if (c.inconsistent)
        pd.add_reject_reason("PAIR_DISTANCE_INCONSISTENT");
      if (c.supporting < settings.pair_distance_minimum_pairs)
        pd.add_reject_reason("PAIR_DISTANCE_COUNT");
      if (static_cast<int32_t>(c.distinct) < settings.pair_distance_minimum_distinct)
        pd.add_reject_reason("PAIR_DISTANCE_DUPLICATES");
      // The size gate is a confidence statement, not a threshold on the point estimate: reject when
      // the interval for the shift still contains zero, so a call is never dropped merely for being
      // small, only for not being established. An explicit --pair-distance-minimum-shift adds an
      // absolute floor on top of that.
      if ((c.delta_lower <= 0) && (c.delta_upper >= 0))
        pd.add_reject_reason("PAIR_DISTANCE_SIZE");
      if ((minimum_shift > 0) && (abs(c.delta) < minimum_shift))
        pd.add_reject_reason("PAIR_DISTANCE_SIZE");
      if ((settings.pair_distance_frequency_cutoff > 0.0) && (freq_lower < settings.pair_distance_frequency_cutoff))
        pd.add_reject_reason("PAIR_DISTANCE_FREQUENCY");
      // The genome-wide gate. Everything above is a local sanity check on one region; this is the
      // only test that asks how often a region this good turns up by chance across the whole
      // reference, so it is the one that decides.
      bool rejected_by_score = (settings.pair_distance_log10_e_value_cutoff > 0.0)
                            && (c.score < settings.pair_distance_log10_e_value_cutoff);
      if (rejected_by_score)
        pd.add_reject_reason("PAIR_DISTANCE_SCORE");

      if (!pd.entry_exists("reject")) summary.pair_distance.items_accepted++;
      else if (rejected_by_score)     summary.pair_distance.items_rejected_score++;
      else                            summary.pair_distance.items_rejected_other++;

      pd_gd.add(pd);
    }

    pd_gd.write(settings.pd_genome_diff_file_name);
  }

  // ---------------------------------------------------------------------------------------------
  // Evidence plot
  // ---------------------------------------------------------------------------------------------

  namespace {

  //! One read pair drawn on a PD evidence plot.
  struct pd_draw_pair {
    int     category;    // 1 = supporting, 2 = against, 3 = ambiguous
    int32_t read_start, read_end;
    int32_t mate_start, mate_end;
    int32_t d;
    bool    read_reversed;
    bool    mate_reversed;   // the mate's OWN strand: it is not the opposite of the read's in a same-strand library
  };

  //! Gathers the pairs to draw at a PD position, classified by the SAME likelihood ratio the counts
  //  used, so the plot shows exactly the two populations the frequency was computed from.
  //
  //  Both mates are drawn, which means both ends are needed -- and the mate's aligned end is the one
  //  thing an alignment does not carry. Rather than index the whole BAM the way DP does, the second
  //  alignment of each pair is picked up from this same window: for a pair that is being drawn at all,
  //  the mate is by construction inside it.
  class pd_plot_gatherer : public pileup_base {
  public:
    pd_plot_gatherer(const string& bam, const string& fasta, const string& orientation)
      : pileup_base(bam, fasta), m_max_span(0), m_orientation(orientation) { set_print_progress(false); }

    int32_t tid_for_seq_id(const string& seq_id) const {
      for (uint32_t t = 0; t < num_targets(); t++)
        if (seq_id == string(target_name(t))) return static_cast<int32_t>(t);
      return -1;
    }
    int32_t seq_length(int32_t tid) const { return static_cast<int32_t>(target_length(tid)); }

    void gather(const string& seq_id, int32_t lo, int32_t hi, int32_t max_span)
    {
      m_max_span = max_span;
      m_lefts.clear();
      m_ends.clear();
      int32_t tid = tid_for_seq_id(seq_id);
      if (tid < 0) return;
      lo = max(1, lo);
      hi = min(seq_length(tid), hi);
      if (lo > hi) return;
      do_fetch(seq_id + ":" + to_string(lo) + "-" + to_string(hi));
    }

    void fetch_callback(const alignment_wrapper& a)
    {
      if (a.flag() & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) return;
      if (a.unmapped()) return;

      // Every primary alignment in the window is recorded by (start -> end) so a left mate can look
      // up where its partner actually stopped.
      m_ends[static_cast<int32_t>(a.reference_start_1())] = static_cast<int32_t>(a.reference_end_1());

      if (!a.is_paired()) return;
      if (a.flag() & BAM_FMUNMAP) return;
      if (a.mate_reference_target_id() != a.reference_target_id()) return;
      if (a.insert_size() <= 0) return;
      // Same orientation gate as the rescan, so the plot draws the population the counts came from.
      if (!pd_orientation_matches(m_orientation, a)) return;
      if (a.redundancy() > 1) return;
      if (ambiguous_pair_placement(a)) return;   // same set of pairs the counts were taken over

      pd_draw_pair p;
      p.category = 0;
      p.read_start = static_cast<int32_t>(a.reference_start_1());
      p.read_end = static_cast<int32_t>(a.reference_end_1());
      p.mate_start = a.mate_start_1();
      p.mate_end = 0;
      p.d = a.insert_size();
      p.read_reversed = a.reversed();
      p.mate_reversed = (a.flag() & BAM_FMREVERSE) != 0;
      if (p.mate_start - 1 < p.read_end) return;
      if (p.d > m_max_span) return;
      m_lefts.push_back(p);
    }

    //! Fill in each pair's mate end from the window index, dropping any pair whose mate was not seen
    //  (rather than guessing a full-length mate, which at a breakpoint is precisely the mate that
    //  soft-clipped and so would be drawn reaching past it).
    void finish(vector<pd_draw_pair>& out) const
    {
      out.clear();
      for (size_t i = 0; i < m_lefts.size(); i++) {
        map<int32_t, int32_t>::const_iterator e = m_ends.find(m_lefts[i].mate_start);
        if (e == m_ends.end()) continue;
        pd_draw_pair p = m_lefts[i];
        p.mate_end = e->second;
        out.push_back(p);
      }
    }

  private:
    int32_t m_max_span;
    string m_orientation;
    vector<pd_draw_pair> m_lefts;
    map<int32_t, int32_t> m_ends;
  };

  static const string PD_SHIFTED_COLOR   = "'#d62728'";  // distance supports the call  = red
  static const string PD_NORMAL_COLOR    = "'#1f77b4'";  // distance argues against it  = blue
  static const string PD_AMBIGUOUS_COLOR = "'#b0b0b0'";  // cannot separate the two     = gray
  static const string PD_EVENT_COLOR     = "'#ffe0e0'";  // the reference span the event removed

  //! Render the PD evidence plot (SVG) via gnuplot: one read PAIR per lane, both mates drawn as
  //  arrows with a dashed connector across the unsequenced gap between them.
  //
  //  One continuous window holds everything, which is what makes this plot readable where DP's two
  //  separate panels would not be: PD's two sides are adjacent or nearly so, and every pair drawn
  //  spans the same point, so the left mates, the event and the right mates all fit side by side and
  //  the eye can compare connector lengths directly. That comparison IS the evidence -- the red
  //  connectors are systematically longer (a deletion) or shorter (an insertion) than the blue ones,
  //  and the frequency is just how many of each there are.
  static void render_pd_plot(const string& output_svg, vector<pd_draw_pair> pairs,
                             int32_t side_1, int32_t side_2)
  {
    // Lanes are ordered by position alone, NOT grouped by category. The staircase this produces is
    // the structure of the plot: it is what makes the left mates' ends and the right mates' starts
    // converge visibly on the breakpoint. Blocking the categories instead would buy nothing -- colour
    // already separates them -- while pulling every uncounted pair out of the staircase and stacking
    // it at one edge, where it reads as a separate population sitting somewhere else on the genome
    // rather than as one interleaved among its neighbours.
    //
    // The remaining keys only make the order total, so a run stays reproducible when two pairs share
    // a start.
    sort(pairs.begin(), pairs.end(), [](const pd_draw_pair& a, const pd_draw_pair& b) {
      if (a.read_start != b.read_start) return a.read_start < b.read_start;
      if (a.mate_end != b.mate_end)     return a.mate_end < b.mate_end;
      if (a.read_end != b.read_end)     return a.read_end < b.read_end;
      return a.category < b.category;
    });

    int n = static_cast<int>(pairs.size());
    if (n == 0) return;

    int64_t lo = side_1, hi = side_2;
    for (int i = 0; i < n; i++) {
      lo = min(lo, (int64_t)pairs[i].read_start);
      hi = max(hi, (int64_t)pairs[i].mate_end);
    }
    int64_t pad = max((int64_t)10, (int64_t)((hi - lo) / 20));
    int64_t xmin = lo - pad;
    int64_t xmax = hi + pad;

    string f_sr = output_svg + ".sr.tab";  // supporting read arrows (x y dx dy)
    string f_nr = output_svg + ".nr.tab";  // against read arrows
    string f_ar = output_svg + ".ar.tab";  // ambiguous read arrows
    string f_sc = output_svg + ".sc.tab";  // supporting connectors
    string f_nc = output_svg + ".nc.tab";  // against connectors
    string f_ac = output_svg + ".ac.tab";  // ambiguous connectors
    ofstream sr(f_sr.c_str()), nr(f_nr.c_str()), ar(f_ar.c_str());
    ofstream sc(f_sc.c_str()), nc(f_nc.c_str()), ac(f_ac.c_str());
    bool has_s = false, has_n = false, has_a = false;

    for (int i = 0; i < n; i++) {
      const pd_draw_pair& p = pairs[i];
      int y = i + 1;
      ofstream& reads = (p.category == 1) ? sr : ((p.category == 2) ? nr : ar);
      ofstream& conns = (p.category == 1) ? sc : ((p.category == 2) ? nc : ac);
      if      (p.category == 1) has_s = true;
      else if (p.category == 2) has_n = true;
      else                      has_a = true;

      // Each arrow is drawn from its own mate's 5' end, which is what makes the orientation visible:
      // facing for FR, back to back for RF, and both the same way for a same-strand library.
      int32_t l_tail = p.read_reversed ? p.read_end : p.read_start;
      int32_t l_head = p.read_reversed ? p.read_start : p.read_end;
      reads << l_tail << "\t" << y << "\t" << (l_head - l_tail) << "\t0\n";
      int32_t r_tail = p.mate_reversed ? p.mate_end : p.mate_start;
      int32_t r_head = p.mate_reversed ? p.mate_start : p.mate_end;
      reads << r_tail << "\t" << y << "\t" << (r_head - r_tail) << "\t0\n";
      conns << p.read_end << "\t" << y << "\n" << p.mate_start << "\t" << y << "\n\n";
    }
    sr.close(); nr.close(); ar.close(); sc.close(); nc.close(); ac.close();

    ostringstream s;
    const int kBelowPlotPx = 145;
    const int kKeyBaselinePx = 30;
    int height = max(300, n * 8 + kBelowPlotPx + 30);
    s << "set terminal svg size 1400," << height << " font ',11' noenhanced" << endl;
    s << "set output " << double_quote(output_svg) << endl;
    s << "unset title" << endl;
    s << "set bmargin at screen " << (static_cast<double>(kBelowPlotPx) / height) << endl;
    s << "set xlabel 'Reference position (bp)' font ',22'" << endl;
    s << "set xrange [" << xmin << ":" << xmax << "]" << endl;
    s << "set x2range [" << xmin << ":" << xmax << "]" << endl;
    s << "set yrange [0:" << (n + 1) << "]" << endl;
    s << "set border 15 lw 1" << endl;
    s << "set tics out" << endl;

    int64_t step = plot_nice_tick(xmax - xmin);
    string tics = plot_xtics_list(xmin, xmax, step);
    s << "set xtics (" << tics << ") nomirror font ',16'" << endl;
    s << "set x2tics (" << tics << ") font ',16'" << endl;
    s << "set lmargin " << plot_lmargin_for_labels(max(plot_commafy(xmin).size(), plot_commafy(xmax).size()), 16.0, 11.0) << endl;
    s << "unset ytics" << endl;

    // The reference span the event removed, shaded. For an insertion the two sides are adjacent and
    // there is nothing to shade, so only the breakpoint lines are drawn.
    if (side_2 > side_1 + 1) {
      s << "set object 1 rectangle from " << (side_1 + 1) << ",0 to " << (side_2 - 1) << "," << (n + 1)
        << " fc rgb " << PD_EVENT_COLOR << " fs solid noborder behind" << endl;
    }
    s << "set arrow from " << side_1 << ",0 to " << side_1 << "," << (n + 1)
      << " nohead lc rgb 'gray50' lw 1 dt 3 back" << endl;
    if (side_2 != side_1 + 1) {
      s << "set arrow from " << side_2 << ",0 to " << side_2 << "," << (n + 1)
        << " nohead lc rgb 'gray50' lw 1 dt 3 back" << endl;
    }

    // Hand-laid-out legend, centred on the canvas rather than on the plot area -- same reasoning as
    // the MP plot, where an explicit lmargin leaves gnuplot's own key visibly off-centre.
    {
      const double kCanvasW = 1400.0;
      const double kCharW   = 8.6;
      const double kSample  = 44.0;
      const double kGap     = 10.0;
      const double kBetween = 70.0;

      vector<pair<string, string> > entries;
      if (has_s) entries.push_back(make_pair(PD_SHIFTED_COLOR,   string("distance shifted (supports PD)")));
      if (has_n) entries.push_back(make_pair(PD_NORMAL_COLOR,    string("distance normal (against)")));
      if (has_a) entries.push_back(make_pair(PD_AMBIGUOUS_COLOR, string("undecidable (not counted)")));

      double total = 0.0;
      for (size_t i = 0; i < entries.size(); i++) {
        if (i) total += kBetween;
        total += kSample + kGap + entries[i].second.size() * kCharW;
      }
      double x = kCanvasW / 2.0 - total / 2.0;
      double ky = static_cast<double>(kKeyBaselinePx) / height;
      for (size_t i = 0; i < entries.size(); i++) {
        s << "set arrow from screen " << (x / kCanvasW) << ", screen " << ky
          << " to screen " << ((x + kSample) / kCanvasW) << ", screen " << ky
          << " head filled size screen 0.008,20,60 lc rgb " << entries[i].first << " lw 2 front" << endl;
        s << "set label " << double_quote(entries[i].second)
          << " at screen " << ((x + kSample + kGap) / kCanvasW) << ", screen " << ky
          << " left font ',18' front" << endl;
        x += kSample + kGap + entries[i].second.size() * kCharW + kBetween;
      }
      s << "unset key" << endl;
    }

    // Ambiguous pairs first, so the counted ones read on top of them -- but at the SAME arrow weight.
    // Every pair drawn here was sampled across the breakpoint; an undecidable one is not a lesser
    // observation, it is one the distance cannot separate, and drawing it thinner would read as less
    // real rather than as uncounted. Colour alone carries that distinction.
    vector<string> clauses;
    if (has_a) clauses.push_back(double_quote(f_ac) + " using 1:2 with lines dt 2 lc rgb " + PD_AMBIGUOUS_COLOR + " lw 1 notitle");
    if (has_n) clauses.push_back(double_quote(f_nc) + " using 1:2 with lines dt 2 lc rgb " + PD_NORMAL_COLOR + " lw 1 notitle");
    if (has_s) clauses.push_back(double_quote(f_sc) + " using 1:2 with lines dt 2 lc rgb " + PD_SHIFTED_COLOR + " lw 1 notitle");
    if (has_a) clauses.push_back(double_quote(f_ar) + " using 1:2:3:4 with vectors head filled size screen 0.008,20,60 lc rgb " + PD_AMBIGUOUS_COLOR + " lw 2 notitle");
    if (has_n) clauses.push_back(double_quote(f_nr) + " using 1:2:3:4 with vectors head filled size screen 0.008,20,60 lc rgb " + PD_NORMAL_COLOR + " lw 2 notitle");
    if (has_s) clauses.push_back(double_quote(f_sr) + " using 1:2:3:4 with vectors head filled size screen 0.008,20,60 lc rgb " + PD_SHIFTED_COLOR + " lw 2 notitle");
    if (clauses.empty()) clauses.push_back("-1 notitle");
    s << "plot " << join(clauses, string(", \\\n     ")) << endl;

    string script_name = output_svg + ".gp";
    string log_name    = output_svg + ".gp.log";
    run_gnuplot_script(s.str(), script_name, log_name);
    remove(log_name.c_str());
    remove(f_sr.c_str()); remove(f_nr.c_str()); remove(f_ar.c_str());
    remove(f_sc.c_str()); remove(f_nc.c_str()); remove(f_ac.c_str());
  }

  //! If v holds more than max_display entries, randomly down-sample it (seeded, so runs reproduce)
  //  and return the ORIGINAL size; otherwise leave v alone and return 0. Mirrors dp/mp_cap_for_display.
  static size_t pd_cap_for_display(vector<pd_draw_pair>& v, uint32_t max_display, uint32_t seed)
  {
    size_t total = v.size();
    if (max_display == 0 || total <= max_display) return 0;
    std::mt19937 rng(seed);
    std::shuffle(v.begin(), v.end(), rng);
    v.resize(max_display);
    return total;
  }

  } // anonymous namespace

  void draw_pair_distance_evidence_plots(const Settings& settings, Summary& summary,
                                         cReferenceSequences& ref_seq_info, cGenomeDiff& gd)
  {
    (void)ref_seq_info;

    pair_geometry geometry;
    double D = 0.0, pair_median = 0.0;
    if (!paired_library_geometry(summary, geometry, D, pair_median)) return;  // predict already warned
    if (!file_exists(settings.reference_bam_file_name.c_str()) ||
        !file_exists(settings.reference_fasta_file_name.c_str())) return;

    diff_entry_list_t pd_list = gd.get_list(make_vector<gd_entry_type>(PD));
    if (pd_list.empty()) return;

    const PairedMappingDistanceDistributionSummaries& pmdd = summary.preliminary_paired_mapping_distance_distribution;
    string base;
    double best_mapped = -1.0, distance_cutoff = 0.0;
    for (PairedMappingDistanceDistributionSummaries::const_iterator it = pmdd.begin(); it != pmdd.end(); it++) {
      if (it->second.mapped_pairs > best_mapped) {
        best_mapped = it->second.mapped_pairs; base = it->first;
        distance_cutoff = it->second.distance_cutoff;
      }
    }
    // Same order as the prediction path above: the span bounds the null, so it comes first. The plot
    // must be drawn against the null the call was made under, not a different one.
    int32_t read_length = static_cast<int32_t>(summary.sequence_conversion.read_length_avg + 0.5);
    int32_t max_span = settings.pair_distance_maximum_span;
    if (max_span <= 0) max_span = pd_derived_maximum_span(distance_cutoff);
    int32_t null_max_distance = (max_span > 2 * read_length) ? max_span : 0;

    pd_null null;
    if (base.empty()
        || !null.build(Settings::file_name(settings.paired_mapping_distance_histogram_file_name, "#", base),
                       read_length, 5, null_max_distance)) return;

    if (max_span <= null.trunc) max_span = null.max_distance();
    null.build_shift_range(max_span, kPDMinSupportingMass);

    string required_orientation;
    {
      PairedMappingDistanceDistributionSummaries::const_iterator it = pmdd.find(base);
      if (it != pmdd.end()) required_orientation = it->second.majority_orientation;
    }

    create_path(settings.evidence_path);
    pd_plot_gatherer g(settings.reference_bam_file_name, settings.reference_fasta_file_name,
                       required_orientation);

    for (diff_entry_list_t::iterator it = pd_list.begin(); it != pd_list.end(); it++) {
      cDiffEntry& pd = **it;

      string  seq_id = pd[SIDE_1_SEQ_ID];
      int32_t side_1 = from_string<int32_t>(pd[SIDE_1_POSITION]);
      int32_t side_2 = from_string<int32_t>(pd[SIDE_2_POSITION]);
      int32_t delta  = pd.entry_exists(PD_SIZE_SHIFT) ? from_string<int32_t>(pd[PD_SIZE_SHIFT]) : 0;
      int32_t deleted = max(delta, 0);

      g.gather(seq_id, side_1 - 2 * max_span, side_2 + 2 * max_span, max_span);
      vector<pd_draw_pair> drawn;
      g.finish(drawn);

      // Classify with the same likelihood ratio and the same geometric requirement the counts used,
      // and keep only the pairs that reach the breakpoint at all -- exactly the set behind the
      // frequency in the table.
      double H = null.H(delta);
      vector<pd_draw_pair> keep;
      for (size_t i = 0; i < drawn.size(); i++) {
        if ((drawn[i].read_end > side_1) || (side_1 > drawn[i].mate_start - 1)) continue;
        double hs = (H > 0.0) ? (null.supporting(drawn[i].d, delta) / H) : 0.0;
        double hn = null.at(drawn[i].d);
        double lr = (hn > 0.0) ? (hs / hn) : 0.0;
        bool fits = (drawn[i].read_end <= side_1) && (side_1 + deleted <= drawn[i].mate_start - 1);
        if ((lr >= kPDSupportOdds) && fits)        drawn[i].category = 1;
        else if (lr <= 1.0 / kPDSupportOdds)       drawn[i].category = 2;
        else                                       drawn[i].category = 3;
        keep.push_back(drawn[i]);
      }
      if (keep.empty()) continue;

      size_t total = pd_cap_for_display(keep, settings.max_displayed_reads, static_cast<uint32_t>(side_1));
      if (total)
        pd["_pd_plot_message"] = "Only " + to_string(settings.max_displayed_reads) + " of " +
                                 to_string(total) + " read pairs displayed.";

      string svg = settings.evidence_path + "/PD_" + pd._id + ".svg";
      render_pd_plot(svg, keep, side_1, side_2);
      make_svg_responsive(svg);
      pd["_pd_plot_file_name"] = Settings::relative_path(svg, settings.evidence_path);
    }
  }

} // namespace breseq
