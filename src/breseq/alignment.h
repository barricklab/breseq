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

#ifndef _BRESEQ_ALIGNMENT_H_
#define _BRESEQ_ALIGNMENT_H_

#include <memory>
#include <deque>
#include <condition_variable>
#include <mutex>
#include <thread>
#include "common.h"

#include "calculate_trims.h"
#include "fastq.h"


using namespace std;

namespace breseq {

// pre-defs
class cReferenceSequences;
class pileup;
class bam_alignment;

//! The relative orientation of the two mates of a read pair, GIVEN IN MATE ORDER.
//!
//!   "FR"  opposite strands, the mate whose 5' end is lower is forward  (an ordinary paired-end library)
//!   "RF"  opposite strands, the mate whose 5' end is lower is reverse  (a mate-pair library)
//!   "FF"  same strand, mate 1 upstream of mate 2 along that strand
//!   "EV"  same strand, mate 2 upstream of mate 1 ("everted")
//!
//! The two opposite-strand tokens do not depend on which mate is which, and are ordered by each
//! mate's 5' end rather than its leftmost coordinate -- that ties for short, overlapping fragments
//! and would mislabel ordinary FR fragments as RF.
//!
//! The two same-strand tokens DO depend on it, and that is why the mates must be given in order.
//! Two strand letters cannot tell them apart: a pair with both mates forward reads "FF" whichever
//! mate is on the left. For a library whose concordant pairs are same-strand -- the synthetic pairs
//! --long-read-pair-distance cuts from long reads -- that
//! difference is the whole signature of a tandem duplication, which puts mate 2 upstream of mate 1.
//! Under one token such a pair passed the concordance test and was never seen by DP. (There used to
//! be three copies of this recipe, each folding "RR" into "FF"; the strand itself still carries no
//! information, only the mate order along it does.)
inline string read_pair_orientation(bool mate_1_reversed, int64_t mate_1_start_1, int64_t mate_1_end_1,
                                    bool mate_2_reversed, int64_t mate_2_start_1, int64_t mate_2_end_1)
{
  const int64_t mate_1_5p = mate_1_reversed ? mate_1_end_1 : mate_1_start_1;
  const int64_t mate_2_5p = mate_2_reversed ? mate_2_end_1 : mate_2_start_1;

  if (mate_1_reversed != mate_2_reversed) {
    const bool lower_is_reversed = (mate_1_5p <= mate_2_5p) ? mate_1_reversed : mate_2_reversed;
    return lower_is_reversed ? "RF" : "FR";
  }
  // Along a reverse strand "upstream" is the HIGHER coordinate
  const bool mate_1_upstream = mate_1_reversed ? (mate_1_5p >= mate_2_5p) : (mate_1_5p <= mate_2_5p);
  return mate_1_upstream ? "FF" : "EV";
}

//! True for the two same-strand orientations.
inline bool read_pair_orientation_is_same_strand(const string& orientation)
{
  return (orientation == "FF") || (orientation == "EV");
}

//! What a pair's orientation is RECORDED as, given the orientation most pairs of its library have.
//!
//! In an FR or RF library the mate order of a same-strand pair means nothing -- either mate can be
//! the upstream one at an inversion breakpoint -- so "EV" is recorded as "FF", exactly what was
//! always written. Splitting those pairs by an arbitrary label would halve the support each
//! inversion breakpoint shows. Only a library that is itself same-strand keeps the distinction.
//!
//! The mirror image holds for a same-strand library. There an OPPOSITE-strand pair is the inversion
//! signature, and which of its mates has the lower 5' end means nothing, so "RF" is recorded as "FR"
//! -- the counterpart of the "RR" to "FF" fold that was always made for FR libraries. Without it the
//! pairs of one inversion breakpoint split across two orientation slots: on a nanopore run 152 DP
//! candidate regions became 185, which moved the background fit and its minimum-pairs floor.
inline string read_pair_orientation_as_recorded(const string& orientation, const string& majority_orientation)
{
  const bool same_strand_library = read_pair_orientation_is_same_strand(majority_orientation);
  if ((orientation == "EV") && !same_strand_library) return "FF";
  if ((orientation == "RF") && same_strand_library) return "FR";
  return orientation;
}

//! Which way a read of a paired library FACES: toward the side its mate lies on, which is also the
//! side of any breakpoint the pair reaches across.
//!
//!   FR  a forward read faces right                    (ordinary paired-end)
//!   RF  a reverse read faces right                    (mate-pair)
//!   FF  mate 1 faces right when forward, mate 2 when reverse   (same strand, mate 1 upstream)
//!   EV  the mirror of FF                              (same strand, mate 2 upstream)
//!
//! For FR and RF the strand alone decides it, which is why the pair-evidence code used to get by on
//! a single library-wide bit and a read's strand. For a same-strand library it cannot: a
//! forward mate 1 has its mate to the right and a forward mate 2 has it to the left, so the mate
//! number is needed too. It is always available -- BAM_FREAD1 / BAM_FREAD2 are stamped on every
//! record of a paired read group, and a mate's number is the complement of the read's own.
//!
//! The library is named by its majority orientation token (read_pair_orientation, above).
struct pair_geometry {
  enum library_t { FR, RF, FF, EV };
  library_t library;

  pair_geometry() : library(FR) {}

  //! False if the orientation names no supported geometry (empty, "NA", ...); library is then unchanged.
  bool set_from_orientation(const string& majority_orientation) {
    if      (majority_orientation == "FR") library = FR;
    else if (majority_orientation == "RF") library = RF;
    else if (majority_orientation == "FF") library = FF;
    else if (majority_orientation == "EV") library = EV;
    else return false;
    return true;
  }

  bool faces_right(bool reversed, bool is_read2) const {
    switch (library) {
      case FR: return !reversed;
      case RF: return reversed;
      case FF: return reversed == is_read2;
      case EV: return reversed != is_read2;
    }
    return !reversed;
  }
};

//! The MOLECULE a paired read came from, as a string shared by every read pair sequenced from it.
//!
//! Read names are "<file>:<read>" and the two mates of a pair share <read>, so ordinarily a pair IS a
//! molecule and this returns exactly what follows the colon -- the same string dp_read_num() returns.
//! The exception is --long-read-pair-distance: there one long read is cut into several synthetic
//! pairs named "<file>:<read>S<piece>", which are NOT independent observations. A single chimeric
//! long read yields up to a stride's worth of mutually consistent discordant pairs, enough to pass
//! a minimum-pairs gate by itself. For those names this returns <read> alone, so that anything
//! counting evidence can count source reads instead of pairs.
//!
//! An 'S' suffix on a PAIRED read can only mean a synthetic pair, because read files given as a pair
//! are never split (normalize_fastq_paired ignores the long-read options). So for every ordinary
//! library molecule id == pair number, and counting by molecule changes nothing.
inline string read_pair_molecule_id(const string& read_name)
{
  size_t colon = read_name.find(':');
  size_t start = (colon == string::npos) ? 0 : colon + 1;
  size_t i = start;
  while ((i < read_name.size()) && (read_name[i] >= '0') && (read_name[i] <= '9')) i++;
  if ((i > start) && (i < read_name.size()) && (read_name[i] == 'S')) return read_name.substr(start, i - start);
  return read_name.substr(start);
}
  
// A junction read with a LOW-QUALITY SIDE: good on one side of the breakpoint, miscalled on the
// other. That is what a read looks like when the polymerase skipped a hairpin or other secondary
// structure during sequencing. It picks up again on the far side, so the bases still match the
// reference there and the read splits into a clean junction, but the base caller has lost phase
// and reports them at low quality.
//
// The poor side's mean base quality must be below `cutoff` (--junction-side-quality-cutoff) AND
// at least kJunctionLowQualitySideMinimumDrop below the other side's: a read that is poor on both
// sides (nanopore, an old Illumina run, one constant quality) says nothing about the junction, so
// it is the drop across the breakpoint that counts. The poor side must also be a minimum length,
// because every Illumina read decays toward its 3' end and a read reaching only a few bases past
// a breakpoint has a poor "side" for that reason alone. That minimum is a quarter of the read, up
// to kJunctionLowQualitySideMinimumBases: 20 bases for reads of 80 and up, 9 for a 36-base read,
// where 20 would leave the test able to fire only when the breakpoint is in the first 16 bases.
//
// Used twice: such a read does not seed a candidate junction (candidate_junctions.cpp), and a
// junction most of whose reads look like this is rejected (resolve_alignments.cpp).
const uint32_t kJunctionLowQualitySideMinimumBases = 20;
const double   kJunctionLowQualitySideMinimumDrop = 10.0;

inline bool junction_read_has_low_quality_side(double mean_1, uint32_t bases_1, double mean_2, uint32_t bases_2,
                                               uint32_t read_length, uint32_t cutoff)
{
  if (!bases_1 || !bases_2) return false;
  const bool side_1_is_lower = (mean_1 < mean_2);
  const double lower = side_1_is_lower ? mean_1 : mean_2, higher = side_1_is_lower ? mean_2 : mean_1;
  const uint32_t lower_bases = side_1_is_lower ? bases_1 : bases_2;
  const uint32_t minimum_bases = std::max<uint32_t>(1, std::min<uint32_t>(kJunctionLowQualitySideMinimumBases, read_length / 4));
  return (lower_bases >= minimum_bases)
    && (lower < static_cast<double>(cutoff))
    && (lower <= higher - kJunctionLowQualitySideMinimumDrop);
}

/*! class alignment
    Represents a single alignment within a pileup.
    This is purely a WRAPPER class. It does not allocate memory.
*/
class alignment_wrapper {
  public:
    friend class bam_alignment;
    //! Constructor.
    alignment_wrapper() : _a(NULL) {};
    alignment_wrapper(const bam1_t* a) : _a(a) {};
    ~alignment_wrapper() {};
  
    // Copying is not allowed. Because it would only copy
    // a pointer, which could go stale.

  friend int first_level_fetch_callback(const bam1_t *b, void *data);
  
  protected:
    alignment_wrapper(const alignment_wrapper& _in) { _a = _in._a; }
    alignment_wrapper&  operator =(const alignment_wrapper& _in) { _a = _in._a; return *this; }
  
  public:
    
    //! Does this alignment have any redundancies?
    bool is_redundant() const;

    //! Number of redundancies at this alignment.
    uint32_t redundancy() const;

    //! Index of reference sequence matched
    inline uint32_t reference_target_id() const { return _a->core.tid; }

    //! Index of reference sequence matched by this read's mate
    inline uint32_t mate_reference_target_id() const { return _a->core.mtid; }

    //!Retrieve name of read.
    inline string read_name() const { return bam_get_qname(_a);}

    //! The underlying BAM record. In a pileup this pointer is stable for as long as the read overlaps
    //! any column, and htslib recycles it only once the read has left, so it can key per-read state
    //! that is (re)assigned at the read's leftmost column (see identify_mutations_pileup).
    inline const bam1_t* bam_record() const { return _a; }

    //! Is the read aligned to the reverse strand?
    //  Returns 1 if read aligned to bottom strand, 0 if aligned to top strand
    inline bool reversed() const { return bam_is_rev(_a); }
  
		
    //! Which strand is the read aligned to?
    //  Returns -1 if read aligned to bottom strand, +1 if aligned to top strand
    inline int32_t strand() const { return (bam_is_rev(_a) ? -1 : +1); }
    
    //! Retrieve the query sequence (always on top genome strand).
    inline uint8_t* read_bam_sequence() const { return bam_get_seq(_a); }

    //! Retrieve the query sequence (always on top genome strand).
    string read_char_sequence() const { 
      string s;
      for (uint32_t p=0; p<read_length(); p++) {
        s += basebam2char(read_base_bam_0(p));
      }
      return s;
    }

    //! Retrieve the query sequence on the query strand of the specified region
    string read_char_stranded_sequence_1(uint32_t start_1, uint32_t end_1) const;
  
    //! Calculate the total length of the read.
    inline uint32_t read_length() const { return _a->core.l_qseq; }
  
    inline bool is_primary() const {return !(_a->core.flag & 0x100); }
  
    //! Retrieve the base at a specified position in the read (was 0-indexed)
    //  Methods available for 0-indexed and 1-indexed coordinates.
    inline uint8_t read_base_bam_0(const uint32_t pos) const { assert(pos<read_length()); return bam_seqi(read_bam_sequence(), pos); }
    inline uint8_t read_base_bam_1(const uint32_t pos) const { assert(pos<=read_length()); return bam_seqi(read_bam_sequence(), pos-1); }

    inline char read_base_char_0(const uint32_t pos) const { return basebam2char(read_base_bam_0(pos)); }
    inline char read_base_char_1(const uint32_t pos) const { return basebam2char(read_base_bam_1(pos)); }
	
    //! Retrieve the quality score array. Raw quality scores.
    inline uint8_t* read_base_quality_bam_sequence() const { return bam_get_qual(_a); }
  
    inline string  read_base_quality_bam_string() const
    {
      string s;
      uint8_t* qscore = read_base_quality_bam_sequence();      
      for (uint32_t j = 0; j < read_length(); j++)
      {
        s += static_cast<char>(*qscore);
        qscore++;
      }
      return s;
    };
  
    //! Retrieve quality scores as a string of SANGER (+33) offset characters.
    inline string read_base_quality_char_string() const
    {
      string s;
      uint8_t* qscore = read_base_quality_bam_sequence();      
      for (uint32_t j = 0; j < read_length(); j++)
      {
        s += static_cast<char>(qscore[j] + 33);
      }
      return s;
    };
  
    //! Retrieve the quality score of a single base. (was 0-indexed)
    //  Methods available for 0-indexed and 1-indexed coordinates.
    inline uint8_t read_base_quality_0(const uint32_t pos) const { assert(pos<read_length()); return bam_get_qual(_a)[pos]; }
    inline uint8_t read_base_quality_1(const uint32_t pos) const { assert(pos<=read_length()); return bam_get_qual(_a)[pos-1]; }

    //! The SAM read group ID (RG:Z:) of this alignment, or NULL if it has none.
    //
    // Returns the raw tag rather than an index because resolving an ID to a number needs the
    // header's @RG list, which an alignment_wrapper deliberately does not have. Use
    // read_group_index_map::index() (reachable as pileup::read_group_index() inside a pileup
    // callback) to get a dense index. Returns const char* so hot pileup loops allocate nothing.
    const char* read_group_id() const;
    
    //! Return number of locations on left of sequence to be trimmed
    uint32_t trim_left() const;
    //! Return number of locations on right of sequence to be trimmed
    uint32_t trim_right() const;

    //! Start and end coordinates of the aligned part of the read.
    //! Start may be > End. reversed() tells you which strand the match was on.
    //  Methods available for 0-indexed and 1-indexed coordinates.
    std::pair<uint32_t,uint32_t> query_bounds_0(uint32_t min_qual = 0) const;
    void query_bounds_0(uint32_t& start, uint32_t& end, uint32_t min_qual = 0) const;
    std::pair<uint32_t,uint32_t> query_bounds_1(uint32_t min_qual = 0) const;
    void query_bounds_1(uint32_t& start, uint32_t& end, uint32_t min_qual = 0) const;
  
    //! Starting coordinates of the aligned part of the read.
    //  Methods available for 0-indexed and 1-indexed coordinates.
    uint32_t query_start_0() const { return query_start_1()-1; };
    uint32_t query_start_1() const;

    //! Ending coordinates of the aligned part of the read.
    //  Methods available for 0-indexed and 1-indexed coordinates.    
    uint32_t query_end_0() const { return query_end_1()-1; };
    uint32_t query_end_1() const;
  
    uint32_t query_match_length() const { return query_end_1() - query_start_1() + 1; };

    //! "stranded" means to reverse start and end coords if alignment is on the
    //! opposite reference strand. This makes Start < End.
    pair<uint32_t,uint32_t> query_stranded_bounds_1() const;
    void query_stranded_bounds_1(uint32_t& start, uint32_t& end) const;
    
    uint32_t query_stranded_start_1() const
    { return query_stranded_bounds_1().first; }
    uint32_t query_stranded_end_1() const
    { return query_stranded_bounds_1().second; }  
  
    //! Retrieve the matched part of the query sequence (always on the top genome strand)
    string query_char_sequence() const {
      string s;
      for (uint32_t p=query_start_0(); p<=query_end_0(); p++) {
        s += basebam2char(read_base_bam_0(p));
      }
      return s;
    }
  
    //! Starting and ending coordinates of the alignment part of the read
    //  on the reference sequence. Start is always < End unless using 'stranded' version
    uint32_t reference_start_0(uint32_t min_qual = 0) const;
    //! First and last reference positions (0-indexed) whose aligned read base exceeds min_qual.
    //  False if no aligned base does. Tracks read and reference positions together, which the
    //  bounds accessors below rely on -- see the note on the implementation.
    bool confident_reference_bounds_0(uint32_t min_qual, uint32_t& first, uint32_t& last) const;

    //! Mean base quality over positions start_1..end_1 of the read AS SEQUENCED (so position 1 is
    //! the first base off the sequencer whichever strand it aligned to). 0 if the range is empty.
    double stranded_mean_base_quality_1(uint32_t start_1, uint32_t end_1) const;

    //! The first and last positions of the read AS SEQUENCED whose base quality is above min_qual.
    //! Returns false when no base is.
    bool stranded_confident_bounds_1(uint32_t min_qual, uint32_t& first_1, uint32_t& last_1) const;

    //! Mean base quality of the read bases aligned at or before reference position left_end_1,
    //! and of those aligned at or after right_start_1 (anything between belongs to neither).
    //! A side with no aligned bases comes back with a count of 0.
    //! five_prime_bases is how many bases of the read AS SEQUENCED come before the gap between
    //! the two sides (the cut a junction makes in this read); 0 if either side is empty.
    void side_mean_base_qualities_1(uint32_t left_end_1, uint32_t right_start_1,
                                    double& left_mean, uint32_t& left_bases,
                                    double& right_mean, uint32_t& right_bases,
                                    uint32_t& five_prime_bases) const;

    uint32_t reference_start_1(uint32_t min_qual = 0) const;

    uint32_t reference_end_0(uint32_t min_qual = 0) const;
    uint32_t reference_end_1(uint32_t min_qual = 0) const;

    std::pair<uint32_t,uint32_t> reference_bounds_0() const 
      { return std::make_pair(reference_start_0(),reference_end_0()); };
    void reference_bounds_0(uint32_t& start, uint32_t& end) const
      { start = reference_start_0(); end = reference_end_0(); }
    std::pair<uint32_t,uint32_t> reference_bounds_1() const
      { return std::make_pair(reference_start_1(),reference_end_1()); };
    void reference_bounds_1(uint32_t& start, uint32_t& end) const
      { start = reference_start_1(); end = reference_end_1(); }

    void reference_stranded_bounds_1(uint32_t& start, uint32_t& end) const
      { start = reference_start_1(); end = reference_end_1(); if (reversed()) swap(start, end); } 
  
    uint32_t reference_match_length() const { return reference_end_1() - reference_start_1() + 1; };

  
    int32_t mate_start_0() const {return _a->core.mpos; } ;
    int32_t mate_start_1() const {return mate_start_0() + 1; };

    inline  bool beginning_to_end_match() const
    { return ((!unmapped()) && (query_start_1() == 1) && (query_end_1() == read_length())); }


    //! Number of bases before this position (on read strand)
    //  that are the same base.
    uint32_t base_repeat_0(uint32_t q_pos_0) const;
  
    void num_matches_from_end(const cReferenceSequences& ref_seq_info, bool dir, int32_t overlap, int32_t& qry_mismatch_pos, int32_t& ref_mismatch_pos);
  
    //! Operations on CIGAR match string
    inline uint32_t* cigar_array() const { return bam_get_cigar(_a); }
    inline uint32_t cigar_array_length() const { return _a->core.n_cigar; }
    inline uint32_t cigar_query_length() const { return bam_cigar2qlen(_a->core.n_cigar, cigar_array()); };

    string cigar_string() const {
      uint32_t* cigar_list = cigar_array();
      stringstream cigar_string_ss;
      
      for (uint32_t j = 0; j < cigar_array_length(); j++) //foreach my $c (@$cigar_list)
      {
        uint32_t op = cigar_list[j] & BAM_CIGAR_MASK;
        uint32_t len = cigar_list[j] >> BAM_CIGAR_SHIFT;
        cigar_string_ss << len << op_to_char[op]; //$cigar_string += $c->[1] + $c->[0];
      }
      return cigar_string_ss.str();
    }
  
    //! Returns a vector of pairs where internal bam format has been changed to chars and ints
    //  first item in pair is operation, second is length
    inline vector<pair<char,uint16_t> > cigar_pair_char_op_array() const
    {
      vector<pair<char,uint16_t> > cigar_pair_list;
      cigar_pair_list.reserve(cigar_array_length()); // pre-allocate memory to save a little time
      uint32_t* cigar_list = cigar_array();
      for (uint32_t i=0; i<cigar_array_length(); i++)
      {
        uint32_t op = cigar_list[i] & BAM_CIGAR_MASK;
        uint32_t len = cigar_list[i] >> BAM_CIGAR_SHIFT;
        cigar_pair_list.push_back(make_pair( op_to_char[op], len));
      }
      return cigar_pair_list;
    }
  
    static inline string cigar_op_array_to_cigar_string( const vector<pair<char,uint16_t> >& _cigar_op_array )
    {
      string cigar_string;
      for(vector<pair<char,uint16_t> >::const_iterator it=_cigar_op_array.begin(); it != _cigar_op_array.end(); it++) {
        cigar_string += to_string(it->second);
        cigar_string += it->first;
      }
      return cigar_string;
    }
  
    
    inline int32_t insert_size() const { return _a->core.isize; }
    inline uint32_t mapping_quality() const { return _a->core.qual; }
    inline uint16_t flag() const { return _a->core.flag; }
  
    //! Is this read unmapped?
    inline bool unmapped() const { return flag() & BAM_FUNMAP; }
    
    // Don't call this directly - it has to be passed through a formatting function
    //inline uint8_t* aux_get(const char tag[2]) const { return bam_aux_get(_a, tag); }
  
    // Returns whether tag was found
    inline bool aux_get_i(const char tag[2], uint32_t &value) const
    {
      uint8_t *auxl = bam_aux_get(_a, tag);
      if (auxl == NULL) return false;
      value = bam_aux2i(auxl);
      return true;
    }

    // Returns whether a 'Z' (string) tag was found
    inline bool aux_get_Z(const char tag[2], string &value) const
    {
      uint8_t *auxl = bam_aux_get(_a, tag);
      if (auxl == NULL) return false;
      value = bam_aux2Z(auxl);
      return true;
    }

	inline bool proper_pair() const
	{
		return ((_a->core.flag & BAM_FPROPER_PAIR) != 0);
	}

	inline bool is_paired() const
	{
		return ((_a->core.flag & BAM_FPAIRED) != 0);
	}

	static const char op_to_char[10];

  protected:
    const bam1_t* _a;             //!< Alignment.
};

//! Did this read's mate produce NO alignment at all -- placed by the aligner on neither the
//  reference nor any candidate junction?
//
//  Strictly narrower than BAM_FMUNMAP, which is also set for a mate the aligner DID place but that
//  breseq subsequently rejected in test_read_alignment_requirements (short effective match against
//  --require-match-fraction, low mapping quality, too many mismatches). Only this predicate means
//  the mate's sequence is absent from the reference, which is what Missing Pair (MP) evidence
//  claims; the wider flag makes MP's numerator track alignment stringency instead.
//  Stamped by mark_mate_unmapped (resolve_alignments.cpp), re-emitted by write_alignments.
bool mate_never_aligned(const alignment_wrapper& a);

//! Did this pair's placement require a CHOICE -- did either mate have more than one reference
//  alignment when the pair was classified, so that the distance between them was selected rather
//  than measured?
//
//  Not answerable from redundancy()/X1, which is recomputed at write time from the alignments that
//  survived downselection: a read with several placements, one of which happened to make its pair
//  look concordant, is written X1 = 1. Pair distance (PD) evidence keys on this because a chosen
//  distance is not merely noisy -- the choice is made per locus by a cluster vote, so the error is
//  coherent across every pair there and looks exactly like a real collective shift.
//  Stamped by mark_pair_info (resolve_alignments.cpp), re-emitted by write_alignments.
bool ambiguous_pair_placement(const alignment_wrapper& a);
// X4 == 2: placed discordant, but a concordant near-best placement exists; DP and PD do not count it.
bool concordant_alternative_placement(const alignment_wrapper& a);

/*! class pileup_alignment
 @abstract Represents a single alignment within a pileup.
 Inherits all methods of alignment, and adds additional ones that get information about pileup position.
 This is purely a WRAPPER class. It does not allocate memory.
 */  
    
class pileup_wrapper : public alignment_wrapper
{
public:
  friend class pileup;
  
  pileup_wrapper() : alignment_wrapper(NULL), _p(NULL) {};
  pileup_wrapper(const bam_pileup1_t* p) : alignment_wrapper(p->b), _p(p) {};

  // Copying is not allowed, except for special friend cases. 
  // Because it only copies a pointer, which could go stale.
  
protected:
  pileup_wrapper(const pileup_wrapper& _in) : alignment_wrapper()
    { _a = _in._a; _p = _in._p; }
  pileup_wrapper&  operator =(const pileup_wrapper& _in) 
    { _a = _in._a; _p = _in._p; return *this; }
  
public:
  
  //! Is this alignment a deletion?
  inline bool is_del() const { return _p->is_del; }
  
  //! Indel length; 0 for no indel, positive for ins and negative for del
  inline int indel() const { return _p->indel; }
  
  //! Indel length; 0 for no indel, -1 for this base deleted and +n for number of inserted bases
  inline int on_base_indel() const {
    int on_indel=indel();
    if(on_indel < 0) on_indel = 0;
    if(is_del()) on_indel = -1; 
    return on_indel;
  }
  
  //! Retrieve the base at a specified insert count relative to the current position
  inline uint8_t on_base_bam(int32_t insert_count=0) const { 
    uint32_t pos0 = query_position_0() + insert_count;
    if (on_base_indel() < insert_count) return '.'; // gap character
    return read_base_bam_0(pos0); 
  };
  
  //! Retrieve the position of the alignment in the query (was 0-indexed).
  //  Methods available for 0-indexed and 1-indexed coordinates.
  inline uint32_t query_position_0() const { return _p->qpos; }
  inline uint32_t query_position_1() const { return _p->qpos+1; }

  //! Is this alignment under the current position?
  bool is_alignment_spanning_position()  const {
    if((_p->qpos+1) > 0)  {
      return true;
    } else {
      return false;
    }
  }
  
  //! Has this alignment been trimmed?
  inline bool is_trimmed(bool on_insert_position_past_base) const {
    // is our query position in the left-side trimmed region?
    uint8_t *auxl = bam_aux_get(_a,"XL");
    if(auxl) {
      if(query_position_1() <= static_cast<uint32_t>(bam_aux2i(auxl))) {
        return true;
      }
    }	
    // is our query position in the right-side trimmed region?
    uint8_t *auxr = bam_aux_get(_a,"XR");
    if(auxr) {
      if(read_length()-query_position_1()+1 <= static_cast<uint32_t>(bam_aux2i(auxr))) {
        return true;
      }
      // if we are at an inserted base past the advertised positon
      if((on_insert_position_past_base) && (read_length()-query_position_1() == static_cast<uint32_t>(bam_aux2i(auxr)))) {
          return true;
      }
    }
    
    return false;
  }

  
protected:
  const bam_pileup1_t* _p;     //!< Pileup.

};

// This class is provided when we do want to copy the pointer
// Basically, this is only in pileup
// Do not use this class unless you know what you are doing.
class copiable_pileup_wrapper : public pileup_wrapper {

public:
  copiable_pileup_wrapper() : pileup_wrapper() {};
  copiable_pileup_wrapper(const bam_pileup1_t* p) : pileup_wrapper(p) {};
  
  copiable_pileup_wrapper(const copiable_pileup_wrapper& _in) : pileup_wrapper(_in) { }
  copiable_pileup_wrapper&  operator =(const copiable_pileup_wrapper& _in) 
  { pileup_wrapper::operator=(_in); return *this; }
};
  
/*! class bam_alignment
    This class stores the memory of the bam1_t.
    Thus, it is a copiable version of alignment_wrapper
 */  
class bam_alignment : public bam1_t, public alignment_wrapper
{
public:
  bam_alignment() : bam1_t(), alignment_wrapper(this)
  {
    l_data = 0;
    m_data = 0;
    data = NULL;
  }

    bam_alignment(const bam1_t& _in) : alignment_wrapper(this)
  {
    l_data = 0;
    m_data = 0;
    data = NULL;
    (void) bam_copy1(this, &_in);
  }

  bam_alignment(const alignment_wrapper& _in)  : alignment_wrapper(this)
  {
      l_data = 0;
      m_data = 0;
      data = NULL;
      (void) bam_copy1(this, _in._a);
  }

  bam_alignment(const bam_alignment& _in) : alignment_wrapper(_in._a)
  {
    l_data = 0;
    m_data = 0;
    data = NULL;
    (void) bam_copy1(this, &_in);
  }
  
  ~bam_alignment()
  {
    free(data);
  }
  
  void aux_set(const char tag[2], char type, int len, void* data) 
  { 
    uint8_t* get = bam_aux_get(this, tag);
    if (get) {
      bam_aux_del(this, get);
    }
    bam_aux_append(this, tag, type, len, (uint8_t*)data); 
  }
  
  
  
};

typedef counted_ptr<bam_alignment> bam_alignment_ptr;
  
class alignment_list : public list<bam_alignment_ptr>
{
public:
  
  string read_base_quality_char_string;
  bool read_base_quality_char_string_reversed;
  
  alignment_list() {}
  
  void push_back(const bam_alignment_ptr& item)
  {
    if (item->is_primary()) {
      read_base_quality_char_string = item->read_base_quality_char_string();
      read_base_quality_char_string_reversed = item->reversed();
    }
      
    list<bam_alignment_ptr>::push_back(item);
  }
};

  
// for debugging
inline void print_alignment_list(const alignment_list& alignments)  
{
  cout << ">>> Begin list" << endl;
  for(alignment_list::const_iterator it=alignments.begin(); it != alignments.end(); it++)
  {
//    printf(" %p\n", (*it)->read_name());
  }
  cout << "<<< End list" << endl;
}

  
/*! Resolves an alignment's RG:Z: tag to a dense index over a header's @RG lines.
 *
 *  Built once from a header -- the sam_hdr_* lookups can trigger a lazy re-parse of the whole
 *  header, so they must never run inside a pileup loop. index() is then pure string comparison
 *  against the handful of IDs.
 *
 *  Everything degrades to group 0: a header with no @RG, a record with no RG tag, and an ID that
 *  is not in the header all return 0. That is what lets BAM2ALN/BAM2COV run against a BAM from
 *  another tool (tests/data/bull/bull_1.bam has no @RG at all).
 */
class read_group_index_map {
public:
  read_group_index_map() {}

  //! Read the @RG lines out of a header. Safe to call on a NULL header.
  void build(bam_hdr_t* hdr);

  size_t size() const { return m_ids.size(); }
  const string& id(uint32_t i) const { return m_ids[i]; }
  const string& library(uint32_t i) const { return m_libraries[i]; }

  //! Index of this alignment's read group, or 0 when it cannot be resolved.
  inline uint32_t index(const alignment_wrapper& a) const
  {
    // One group (or none) means there is nothing to distinguish, so skip the tag lookup entirely.
    // This is the common case -- a single read file, or any BAM without read groups -- and makes
    // the whole mechanism cheaper than the X2:i: integer tag it replaces.
    if (m_ids.size() <= 1) return 0;

    const char* rg = a.read_group_id();
    if (rg == NULL) return 0;

    // Linear scan: read groups number in the handful, so this beats hashing the ID string.
    for (size_t i = 0; i < m_ids.size(); i++)
      if (m_ids[i] == rg) return static_cast<uint32_t>(i);

    return 0;
  }

private:
  vector<string> m_ids;
  vector<string> m_libraries;
};

/*! Maps (read group, mate) back to the flat index of a single read FILE.
 *
 *  A read group is one cReadFileSet, so a paired group covers two read files. Error rates are fit
 *  per file -- R2 is measurably noisier than R1, so pooling them would degrade base quality
 *  recalibration -- and this is what recovers the file from the group plus the mate flag.
 *
 *  The flat index it produces is the same one cReadFileSets::base_names()/flat_files() enumerate
 *  (sets in order, R1 before R2), which is what error-rate output files are named by.
 */
struct read_file_partition {
  vector<uint32_t> base;   //!< flat index of each group's first read file
  vector<uint32_t> count;  //!< number of read files in each group (1 or 2)

  bool empty() const { return base.empty(); }

  uint32_t index(uint32_t group, bool is_read2) const
  {
    if (group >= base.size()) return 0;
    // A single-file group has no second mate, so a stray 0x80 -- which only an --aligned-sam input
    // can supply, since breseq stamps the bit only for genuinely paired groups -- must not index
    // into the NEXT group's read file.
    uint32_t offset = (is_read2 && (count[group] > 1)) ? 1 : 0;
    return base[group] + offset;
  }
};

/*! Build a read_file_partition for a BAM's read groups.
 *
 *  Groups are matched to read file sets by @RG LB (the set's base name) rather than by position or
 *  by parsing the ID as a number, so re-opening a BAM whose header lists groups in some other order
 *  still resolves correctly. Unmatched groups fall back to header order, and a run with no read
 *  file sets at all (the standalone breseq ERROR_COUNT path) yields an empty partition, which
 *  resolves everything to 0 -- what an untagged BAM did before read groups existed.
 */
// Declared, not included: settings.h reaches alignment.h through its own include chain, so
// cReadFileSets is not yet defined at this point. The definition in alignment.cpp sees the
// full type.
class cReadFileSets;

read_file_partition make_read_file_partition(const read_group_index_map& rg_map,
                                             const cReadFileSets& read_file_sets);

/*! Which read group (and which mate within it) a record being written belongs to.
 *
 *  Carried into the writers so the RG:Z: tag and the BAM_FREAD1/BAM_FREAD2 flag are set from one
 *  value and can never disagree.
 */
struct read_group_ref {
  uint32_t index;    //!< index into the destination BAM's @RG list; UNDEFINED_UINT32 = write no tag
  bool     is_read2; //!< this record is the second mate of its group
  bool     paired;   //!< the group has two member read files, so the writer owns the mate flag

  read_group_ref() : index(UNDEFINED_UINT32), is_read2(false), paired(false) {}
  // explicit: an implicit conversion here would let a bare read-file index silently become a read
  // group, which is exactly the confusion this type exists to prevent.
  explicit read_group_ref(uint32_t _index, bool _is_read2 = false, bool _paired = false)
    : index(_index), is_read2(_is_read2), paired(_paired) {}

  bool valid() const { return index != UNDEFINED_UINT32; }
};

/*! Build a bam_hdr_t from a FASTA file (or its .fai index).
 *  Replaces the deprecated sam_header_read2() removed in modern htslib.
 *  Declared here so any translation unit that includes alignment.h can use it.
 *  Any read groups given are emitted as @RG lines after the @SQ block.
 *  pg_line, if given, is appended verbatim after the @RG block -- a complete "@PG\t...\n" line
 *  (see Settings::bam_pg_header_line()), which is where a written BAM records the breseq run that
 *  produced it. It must already be sanitized; sam_hdr_parse() rejecting it is a fatal ASSERT here.
 */
bam_hdr_t* make_bam_header_from_faidx(const string& fasta_file_name,
                                      const cReadGroupList& read_groups = cReadGroupList(),
                                      const string& pg_line = "");

/*! Soft-clip mis-mapped bases at the ends of an alignment.
 *
 *  Now that --end-to-end is the default mapping mode, bowtie2 forces the whole read to align,
 *  so a few genuinely non-reference bases at a read's end appear as terminal mismatches/indels
 *  rather than being soft-clipped. This walks inward from each end and chews back a densely
 *  mis-matched terminal run into soft-clipping ('S').
 *
 *  Operates on the top-genome-strand SAM representation: cigar_list (char-op form) and
 *  reference_start_1 (1-based POS) are modified in place; read_seq_top_strand must match the
 *  cigar orientation. An end is left untouched if it already begins/ends with 'S' or if the
 *  corresponding protect flag is set (used to protect the junction/middle side of -M1/-M2
 *  split reads). left_trim_reads/right_trim_reads are the read's trims *before* clipping (in
 *  read bases from each top-strand tip); those tip bases are treated as "unknown" -- excluded
 *  from the mismatch-fraction denominator -- since a low-complexity/indel-adjacent base cannot
 *  be trusted to be correctly aligned just because it matches. Returns true if the alignment
 *  was modified.
 */
bool soft_clip_alignment_ends(
                              vector<pair<char,uint16_t> >& cigar_list,
                              uint32_t& reference_start_1,
                              const string& read_seq_top_strand,
                              const cReferenceSequences& ref_seq_info,
                              const string& seq_id,
                              bool protect_left,
                              bool protect_right,
                              uint32_t left_trim_reads = 0,
                              uint32_t right_trim_reads = 0
                              );

// Class to read in bam format output by breseq
//! Whether every base of a SAM/BAM file has one quality score, which is returned in quality (see
//  kDefaultConstantBaseQualityReplacement in fastq.h). Stops reading at the first base whose score
//  differs, so a file with informative scores is barely read; only a constant one is read to the end.
bool sam_file_constant_base_quality(const string& file_name, uint8_t& quality);

//! Detects the read type of a SAM/BAM file from its first reads (see cReadTypeDetector in fastq.h).
//  Only the read names are available as headers: a FASTQ comment survives into a SAM file only
//  as tags, and only if the aligner was told to copy it.
void sam_file_detect_read_type(const string& file_name, string& read_type, string& read_type_source);

// BAM input/output threads
//
// breseq used to compress every BAM it wrote, and decompress every one it read, on the thread
// doing the work, at the default compression level. Everything it writes itself is an intermediate
// that is read back once and then sorted or deleted, so those files are now written at the fastest
// level ("wb1"), and (de)compression of the large sequentially processed files is handed to a small
// pool of htslib threads shared by all open files. Neither changes a byte of what is read back.
//
// set_bam_io_threads() is called once, from Settings, with the -j value; one thread means no pool
// and exactly the old single-threaded behaviour. use_bam_io_threads() attaches the pool to a file
// (a no-op without one).
extern const char* const kIntermediateBAMWriteMode;
void set_bam_io_threads(int32_t num_processors);
void use_bam_io_threads(htsFile* file);

class bam_file {
  
public:
  bam_file() : bam_header(NULL), m_bam_file(NULL) {}
  bam_file(const string& bam_file_name, const string& fasta_file_name, ios_base::openmode mode,
           const cReadGroupList& read_groups = cReadGroupList(), const string& pg_line = "");
  ~bam_file();

  void open_read(const string& bam_file_name, const string& fasta_file_name);
  void open_write(const string& bam_file_name, const string& fasta_file_name,
                  const cReadGroupList& read_groups = cReadGroupList(), const string& pg_line = "");

  bool read_alignments(alignment_list& alignments, bool paired = false);

  //! Read groups declared in this file's header (empty for a header with no @RG).
  const read_group_index_map& read_groups() const { return m_read_groups; }

  //! Read group used by writers that are not handed one per call.
  //
  // write_split_alignment() is reached through several layers of candidate-junction code that
  // otherwise has no reason to know about read groups, so its BAM carries the value instead.
  void set_default_read_group(const read_group_ref& rg) { m_default_read_group = rg; }
  const read_group_ref& default_read_group() const { return m_default_read_group; }

  // extra_placements adds to X1 (the count of equally good placements) for placements that are not
  // in `alignments`: an accepted junction a read tied with (see HeldTiedRead, resolve_alignments.h).
  void write_alignments(
                        const read_group_ref& rg,
                        const alignment_list& alignments,
                        const SequenceTrimsList* trims_list = NULL,
                        const cReferenceSequences* ref_seq_info = NULL,
                        bool shift_gaps = false,
                        bool soft_clip_ends = false,
                        uint32_t extra_placements = 0
                        );

  void write_moved_alignment(
                             const alignment_wrapper& a,
                             const string& rname,
                             const read_group_ref& rg,
                             const string& seq_id,
                             int32_t reference_pos,
                             int32_t reference_strand,
                             int32_t reference_overlap,
                             const uint32_t junction_side,
                             int32_t junction_flanking,
                             int32_t junction_overlap,
                             const alignment_list& alignments,
                             const SequenceTrimsList* trims_list = NULL,
                             const cReferenceSequences* ref_seq_info_ptr = NULL,
                             bool shift_gaps = false
                             );

  void write_split_alignment(
                             uint32_t min_indel_split_len,
                             const alignment_wrapper& a,
                             const alignment_list& alignments,
                             const cReferenceSequences& ref_seq_info
                             );

  inline const char* target_name(const alignment_wrapper& a)
  {
    int32_t tid = a.reference_target_id();
    assert (tid < bam_header->n_targets);
    return bam_header->target_name[tid];
  }

  bam_hdr_t* bam_header;

protected:
  //! "\tRG:Z:<id>" for this read group, or "" when there is nothing to tag with.
  //
  // The ID is taken from this file's own parsed header, so a record can never name a group the
  // header does not declare.
  string read_group_aux_tag(const read_group_ref& rg) const
  {
    if (!rg.valid() || (rg.index >= m_read_groups.size())) return "";
    return "\tRG:Z:" + m_read_groups.id(rg.index);
  }

  //! Stamp the mate bit when this record's read group has two member read files.
  //
  // Only touched for a genuinely paired group: for a single-file group breseq has no opinion about
  // mate identity, so whatever the record already carried (an --aligned-sam input can supply real
  // mate flags) passes through untouched.
  //
  // Kept separate from fix_flags() because the writers do not agree about it -- write_alignments()
  // and write_moved_alignment() normalize the flag, write_split_alignment() deliberately does not.
  static uint32_t apply_mate_flag(uint32_t flags, const read_group_ref& rg)
  {
    if (!rg.paired) return flags;
    flags &= ~(BAM_FREAD1 | BAM_FREAD2);
    flags |= rg.is_read2 ? BAM_FREAD2 : BAM_FREAD1;
    return flags;
  }

  samFile* m_bam_file;                // used for input and output
  bam_alignment_ptr m_last_alignment; // contains alignment* last_alignment
  read_group_index_map m_read_groups; // @RG lines of bam_header, for reading and for writing IDs
  read_group_ref m_default_read_group;
};

// WRITING ALIGNMENTS ON A THREAD OF THEIR OWN
//
// bam_file::write_alignments() rebuilds each record (gap shifting, end clipping, trims, the SAM
// line, its BAM encoding), and in the stages that write every read it costs more than the work
// that decides what to write. It needs nothing from those loops but the alignments themselves, so
// with -j above 1 a loop can hand each read's list to one writer thread and carry on. One consumer
// taking lists in the order they were queued writes exactly the file the loop would have.
//
// The records are counted_ptr's, whose counts are not atomic, so a list must be the ONLY holder
// of its records when it changes threads. push() therefore TAKES the caller's list, leaving it
// empty, and a caller must not have copies of its records elsewhere.
class AsyncAlignmentWriter {
public:
  AsyncAlignmentWriter(bam_file& tam, const SequenceTrimsList* trims_list, const cReferenceSequences* ref_seq_info,
                       bool shift_gaps, bool soft_clip_ends)
  : m_tam(tam), m_trims_list(trims_list), m_ref_seq_info(ref_seq_info), m_shift_gaps(shift_gaps), m_soft_clip_ends(soft_clip_ends)
  , m_done(false), m_busy(false), m_thread(&AsyncAlignmentWriter::run, this) {}

  ~AsyncAlignmentWriter() { finish(); }

  bool writes_to(const bam_file& tam) const { return &tam == &m_tam; }

  void push(const read_group_ref& rg, alignment_list& alignments)
  {
    std::unique_ptr<item> it(new item(rg));
    it->alignments.swap(alignments);
    it->alignments.read_base_quality_char_string.swap(alignments.read_base_quality_char_string);
    it->alignments.read_base_quality_char_string_reversed = alignments.read_base_quality_char_string_reversed;

    std::unique_lock<std::mutex> lock(m_mutex);
    while (m_queue.size() >= kMaximumQueued) m_not_full.wait(lock);
    m_queue.push_back(std::move(it));
    m_not_empty.notify_one();
  }

  //! Write everything queued and stop the thread. Safe to call more than once.
  void finish()
  {
    {
      std::unique_lock<std::mutex> lock(m_mutex);
      if (m_done) return;
      while (!m_queue.empty() || m_busy) m_not_full.wait(lock);
      m_done = true;
      m_not_empty.notify_all();
    }
    m_thread.join();
  }

private:
  struct item {
    item(const read_group_ref& _rg) : rg(_rg) {}
    read_group_ref rg;
    alignment_list alignments;
  };
  static const size_t kMaximumQueued = 20000;

  void run()
  {
    while (true) {
      std::unique_ptr<item> it;
      {
        std::unique_lock<std::mutex> lock(m_mutex);
        while (m_queue.empty() && !m_done) m_not_empty.wait(lock);
        if (m_queue.empty()) return;
        it = std::move(m_queue.front());
        m_queue.pop_front();
        m_busy = true;
      }
      m_tam.write_alignments(it->rg, it->alignments, m_trims_list, m_ref_seq_info, m_shift_gaps, m_soft_clip_ends);
      it.reset();   // the records are released here, on this thread, before anyone is told
      {
        std::unique_lock<std::mutex> lock(m_mutex);
        m_busy = false;
        m_not_full.notify_all();
      }
    }
  }

  bam_file& m_tam;
  const SequenceTrimsList* m_trims_list;
  const cReferenceSequences* m_ref_seq_info;
  bool m_shift_gaps, m_soft_clip_ends;
  std::mutex m_mutex;
  std::condition_variable m_not_empty, m_not_full;
  std::deque<std::unique_ptr<item> > m_queue;
  bool m_done, m_busy;
  std::thread m_thread;
};

// Sets a writer up for the length of a loop, under the pointer the loop's write site tests, and
// takes it down on every way out. With one thread there is no writer and the pointer stays NULL.
struct AsyncAlignmentWriterScope {
  std::unique_ptr<AsyncAlignmentWriter> writer;
  AsyncAlignmentWriter*& slot;
  AsyncAlignmentWriterScope(AsyncAlignmentWriter*& _slot, bam_file& tam, const SequenceTrimsList* trims_list,
                            const cReferenceSequences* ref_seq_info, bool shift_gaps, bool soft_clip_ends, bool enabled = true);
  void finish() {
    if (writer) writer->finish();
    slot = NULL;
  }
  ~AsyncAlignmentWriterScope() { finish(); }
};

	
}

#endif
