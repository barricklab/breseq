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

#include "mutation_predictor.h"

#include "output.h"
#include "dp_evidence.h"
#include "homologous_deletion.h"
#include "kmer_index.h"
#include "identify_mutations.h"
#include "resolve_alignments.h"

using namespace std;

namespace breseq {

  cReferenceSequences MutationPredictor::ref_seq_info;
  
	MutationPredictor::MutationPredictor(cReferenceSequences& _ref_seq_info)
	{
		 ref_seq_info = _ref_seq_info;
	}

	// Largest distance an MC boundary may sit OUTSIDE a repeat and still be treated as belonging to
	// it. An excised-element transposition intermediate carries the element's target-site
	// duplication, so its reads match the chromosome for TSD-many bases past the annotated element
	// end (3 bp for IS150, 9 for IS1) and leave real, uniquely-placed coverage in the gap; a
	// pair-resolved multicopy read does the same. This bound is generous relative to those because it
	// only decides WHETHER to believe the junction -- the breakpoint itself comes from the junction at
	// base-pair resolution, so a looser bound never moves the answer, it only lets more true deletions
	// through. Same value as the ResolveJunctionInfo repeat-proximity bound in resolve_alignments.cpp.
	const int32_t kMaxMCBoundaryDistanceToRepeat = 20;

	// Private methods
	cFeatureLocation* MutationPredictor::within_repeat(string seq_id, int32_t position)
	{
		cFeatureLocationList& repeat_list = ref_seq_info[seq_id].m_repeat_locations;
    cFeatureLocation* repeat= NULL;
    
    // by returning the last one we encounter that we are inside, 
    // we get the inner repeat in nested cases
    for(cFeatureLocationList::iterator it = repeat_list.begin(); it != repeat_list.end(); it++) {
      cFeatureLocation& test_repeat = *it;
			if ((test_repeat.get_start_1() <= position) && (position <= test_repeat.get_end_1()))
				repeat = &test_repeat;
    }
		return repeat;
	}

	// Like within_repeat(), but also accepts a boundary sitting just OUTSIDE the repeat, on the side
	// the deletion runs away from. direction == -1 measures position - repeat.end_1 (use for the LEFT
	// MC boundary); direction == +1 measures repeat.start_1 - position (use for the RIGHT one, probed
	// at MC.end + 1). An interior position still counts as distance 0, so every case within_repeat()
	// accepted is still accepted here.
	cFeatureLocation* MutationPredictor::near_repeat_boundary(string seq_id, int32_t position, int32_t direction)
	{
		int32_t max_distance = kMaxMCBoundaryDistanceToRepeat;
		return ref_seq_info.find_closest_repeat_region_boundary(
			position, ref_seq_info[seq_id].m_repeats, max_distance, direction,
			/* include_interior_matches = */ true);
	}

	bool MutationPredictor::sort_by_hybrid(const counted_ptr<cDiffEntry>& a, const counted_ptr<cDiffEntry>& b)
	{
    int32_t a_pos = n(a->entry_exists("_side_1_is") ? (*a)["side_2_position"] : (*a)["side_1_position"]);
		int32_t b_pos = n(b->entry_exists("_side_1_is") ? (*b)["side_2_position"] : (*b)["side_1_position"]);

		int32_t a_seq_order = (a->entry_exists("_side_1_is") ? ref_seq_info.seq_order[(*a)["side_2_seq_id"]] : ref_seq_info.seq_order[(*a)["side_1_seq_id"]]);
		int32_t b_seq_order = (b->entry_exists("_side_1_is") ? ref_seq_info.seq_order[(*b)["side_2_seq_id"]] : ref_seq_info.seq_order[(*b)["side_1_seq_id"]]);

		uint32_t a_reject_order = a->number_reject_reasons();
		uint32_t b_reject_order = b->number_reject_reasons();

		// sort by seq_id, position, fewer reject reasons, then score (highest to lowest)
    
    if (a_seq_order != b_seq_order) 
      return (a_seq_order < b_seq_order);
    if (a_pos != b_pos) 
      return (a_pos < b_pos);
    if (a_reject_order != b_reject_order) 
      return (a_reject_order < b_reject_order);

    if (a->entry_exists("pos_hash_score") && b->entry_exists("pos_hash_score")) {
      return (n((*a)["pos_hash_score"]) > n((*b)["pos_hash_score"]));
    }
    
    return false;
  }

	bool MutationPredictor::sort_by_reject_score(const counted_ptr<cDiffEntry>& a, const counted_ptr<cDiffEntry>& b)
	{
		uint32_t a_reject_order = a->number_reject_reasons();
		uint32_t b_reject_order = b->number_reject_reasons();

		// sort by seq_id, position, fewer reject reasons, then score (highest to lowest)
    if (a_reject_order != b_reject_order) 
      return (a_reject_order < b_reject_order);
    
    if (a->entry_exists("pos_hash_score") && b->entry_exists("pos_hash_score")) {
      return (n((*a)["pos_hash_score"]) > n((*b)["pos_hash_score"]));
    }
    
    return false;
	}

	// Look at SNPs and small indels predicted by read alignments.
	// Make sure they are sorted by position.
	bool MutationPredictor::sort_by_pos(const counted_ptr<cDiffEntry>& a, const counted_ptr<cDiffEntry>& b)
	{
		return (
			((*a)["seq_id"] != (*b)["seq_id"]) ? ((*a)["seq_id"] < (*b)["seq_id"]) :
			((*a)["position"] != (*b)["position"]) ? (n((*a)["position"]) < n((*b)["position"])) :
			(n((*a)["insert_position"]) < n((*b)["insert_position"]))
		);
	}

  // The `length` bases of reference on the far side of a breakpoint from a junction or pair side at
  // `position` facing `strand`, read in the direction leading AWAY from the breakpoint: from the
  // position upward for +1, from the position downward and complemented for -1. Two placements
  // whose strings are equal are equally good for whatever reads sit on that side, whether the two
  // copies are in the same orientation or inverted relative to each other. Empty if the stretch
  // runs off the sequence.
  static string away_from_breakpoint_sequence(cAnnotatedSequence& seq, int32_t position, int32_t strand, int32_t length)
  {
    const int32_t seq_length = static_cast<int32_t>(seq.get_sequence_length());
    const int32_t start = (strand == +1) ? position : position - length + 1;
    const int32_t end = (strand == +1) ? position + length - 1 : position;
    if ((start < 1) || (end > seq_length) || (length < 1)) return "";
    const string stretch = seq.get_sequence_1(start, end);
    return (strand == +1) ? stretch : reverse_complement(stretch);
  }

  // A junction's unique read sequence as it reads along the reference strand, for a mutation's
  // new_seq. The sequence is written reading from the junction's side 1 into its side 2; when side 1
  // is a +1 side that direction runs against the reference, so it is reverse-complemented (the rule
  // predictJCtoINSorSUBorDEL applies to the JC's own sides).
  static string junction_unique_sequence_on_reference_strand(const JunctionInfo& ji)
  {
    return (ji.sides[0].strand == 1) ? reverse_complement(ji.unique_read_sequence) : ji.unique_read_sequence;
  }

  // Does this junction join the two ends of one circular sequence -- the low coordinate entering
  // rightward within `window` of position 1, the high coordinate leaving leftward within `window`
  // of the last base? That is the origin itself when flush, or a small mutation sitting on it.
  bool MutationPredictor::junction_joins_origin(cDiffEntry& j, int32_t window)
  {
    if (j["side_1_seq_id"] != j["side_2_seq_id"]) return false;
    if (!ref_seq_info.seq_id_exists(j["side_1_seq_id"])) return false;
    cAnnotatedSequence& seq = ref_seq_info[j["side_1_seq_id"]];
    if (!seq.is_circular()) return false;
    const int32_t seq_length = static_cast<int32_t>(seq.get_sequence_length());
    const int32_t p1 = n(j["side_1_position"]), p2 = n(j["side_2_position"]);
    const int32_t s1 = n(j["side_1_strand"]), s2 = n(j["side_2_strand"]);
    const bool side_1_is_low = (p1 <= p2);
    const int32_t low_position = side_1_is_low ? p1 : p2, high_position = side_1_is_low ? p2 : p1;
    const int32_t low_strand = side_1_is_low ? s1 : s2, high_strand = side_1_is_low ? s2 : s1;
    return (low_strand == +1) && (high_strand == -1)
      && (low_position <= window) && (high_position > seq_length - window);
  }

  /*
	 Title   : prepare_junctions
	 Function: Adds fields to junction items in preparation for mutation prediction
             And mark junctions that are near the ends of contigs
   */
  void MutationPredictor::prepare_junctions(Settings& settings, Summary& summary, cGenomeDiff& gd)
  {
    (void) settings;
    (void) summary;
    
    // For all that follows, we need information about repeat_regions overlapping the sides of junctions
    vector<gd_entry_type> jc_types = make_vector<gd_entry_type>(JC);
		diff_entry_list_t jc = gd.get_list(jc_types);
    
    const int32_t max_distance_to_repeat = 50;

    // A junction across the origin of a circular sequence whose origin lies INSIDE a repeat.
    //
    // The side that enters the repeat matches every copy equally well, so it is flagged redundant
    // and reported at whichever copy the aligner happened to return -- e.g. 3991634 (-1), the last
    // base of a circular chromosome, joined to 2769575 (+1), the second base of an rRNA operon copy
    // identical to the one that starts at position 1. Left there it is neither recognised as the
    // origin (CIRCULAR_CHROMOSOME) nor as a small mutation sitting on it, and is reported as an
    // unexplained junction to the far copy. When one of a redundant side's equally good placements
    // is the other end of the same circular sequence as the unique side, that placement is the
    // one that needs no rearrangement at all, so it is the one to take.
    //
    // The unique side must sit at an end of a circular sequence (within the size up to which a
    // junction on the origin is read as a small mutation there), and the reference must be
    // identical over the junction's flanking length at the two placements. The first match
    // scanning inward from the end is taken, which prefers the flush placement.
    //
    // The two placements are compared as the sequence read AWAY from the breakpoint (see
    // away_from_breakpoint_sequence), so the copy the side was reported at may be inverted
    // relative to the one at the origin. canonicalize_redundant_side_to_consensus_copy() moves a
    // redundant side to the lowest copy of its family and flips its strand when that copy is on the
    // other genomic strand, so an inverted copy is what this usually sees: e.g. the last base of a
    // circular chromosome (-1) joined to 4663051 (-1), the end of an inverted copy of the
    // chromosome's first kilobase.
    for (diff_entry_list_t::iterator jc_it=jc.begin(); jc_it!=jc.end(); jc_it++)
    {
      cDiffEntry& j = **jc_it;
      if (!j.entry_exists("side_1_redundant") || !j.entry_exists("side_2_redundant")) continue;
      const bool redundant_1 = (n(j["side_1_redundant"]) == 1);
      const bool redundant_2 = (n(j["side_2_redundant"]) == 1);
      if (redundant_1 == redundant_2) continue;

      const string r_key = redundant_1 ? "side_1" : "side_2";
      const string u_key = redundant_1 ? "side_2" : "side_1";
      const string u_seq_id = j[u_key + "_seq_id"];
      const string r_seq_id = j[r_key + "_seq_id"];
      if (!ref_seq_info.seq_id_exists(u_seq_id) || !ref_seq_info.seq_id_exists(r_seq_id)) continue;
      cAnnotatedSequence& u_seq = ref_seq_info[u_seq_id];
      cAnnotatedSequence& r_seq = ref_seq_info[r_seq_id];
      if (!u_seq.is_circular()) continue;

      const int32_t u_length = static_cast<int32_t>(u_seq.get_sequence_length());
      const int32_t r_length = static_cast<int32_t>(r_seq.get_sequence_length());
      const int32_t u_position = n(j[u_key + "_position"]);
      const int32_t u_strand = n(j[u_key + "_strand"]);
      const int32_t r_position = n(j[r_key + "_position"]);
      const int32_t r_strand = n(j[r_key + "_strand"]);
      // The strand the redundant side must have at the origin, facing away from the unique side.
      const int32_t origin_strand = -u_strand;

      const int32_t window = kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation;
      const bool u_at_end = (u_strand == -1) && (u_position > u_length - window);
      const bool u_at_start = (u_strand == +1) && (u_position <= window);
      if (!u_at_end && !u_at_start) continue;

      // How much sequence must agree: what the junction's reads were matched against.
      int32_t match_length = 100;
      if (j.entry_exists("flanking_left") && j.entry_exists("flanking_right"))
        match_length = min(n(j["flanking_left"]), n(j["flanking_right"]));
      match_length = max(20, min(match_length, 2000));
      if (match_length > u_length - window) continue;

      // The stretch of reference the redundant side's reads cover, at its current placement.
      const string r_stretch = away_from_breakpoint_sequence(r_seq, r_position, r_strand, match_length);
      if (r_stretch.empty()) continue;

      int32_t origin_position = 0;
      for (int32_t offset = 0; (offset < window) && (origin_position == 0); offset++) {
        // The redundant side enters at the OTHER end from the one the unique side leaves by.
        const int32_t candidate = u_at_end ? (1 + offset) : (u_length - offset);
        const string c_stretch = away_from_breakpoint_sequence(u_seq, candidate, origin_strand, match_length);
        if (c_stretch.empty()) break;
        if (c_stretch == r_stretch) origin_position = candidate;
      }
      if (origin_position == 0) continue;
      if ((r_seq_id == u_seq_id) && (origin_position == r_position) && (origin_strand == r_strand)) continue;   // already there

      // side_1 is the lower coordinate on one sequence; only re-place where that order survives.
      const bool order_kept = redundant_1 ? (origin_position <= u_position) : (origin_position >= u_position);
      if (!order_kept) continue;

      // side_N_placed_at_origin_from is also how the rest of the predictor knows this was done. It
      // has to be a field that is written to the GD file, not a '_' one: in the pipeline this
      // function runs once on the junction evidence before it is saved and again on what is read
      // back, and the second time the side is already at the origin, so nothing here would mark it.
      j[r_key + "_placed_at_origin_from"] = r_seq_id + ":" + s(r_position) + ":" + s(r_strand);
      j[r_key + "_seq_id"] = u_seq_id;
      j[r_key + "_position"] = s(origin_position);
      j[r_key + "_strand"] = s(origin_strand);
    }

		for (diff_entry_list_t::iterator jc_it=jc.begin(); jc_it!=jc.end(); jc_it++)
		{
			cDiffEntry& j = **jc_it;

			j["_side_1_read_side"] = "-1";
			j["_side_2_read_side"] = "1";
      
			for (uint32_t side = 1; side <= 2; side++)
			{
				string side_key = "side_" + s(side);
        int32_t this_max_distance_to_repeat = max_distance_to_repeat;
				cFeatureLocation* is = ref_seq_info.find_closest_repeat_region_boundary(
                                                                                  n(j[side_key + "_position"]),
                                                                                  ref_seq_info[j[side_key + "_seq_id"]].m_repeats,
                                                                                  this_max_distance_to_repeat,
                                                                                  n(j[side_key + "_strand"])
                                                                                  );
				if (is != NULL)
				{
					j["_" + side_key + "_is"] = "1";
					j["_" + side_key + "_is_start"] = s(is->get_start_1());
					j["_" + side_key + "_is_end"] = s(is->get_end_1());
          j["_" + side_key + "_is_name"] = (*(is->get_feature()))["name"];
          j["_" + side_key + "_is_strand"] = s(is->get_strand());
          j["_" + side_key + "_is_distance"] = s(this_max_distance_to_repeat);
				}
				
				j[side_key + "_annotate_key"] = (j.entry_exists("_" + side_key + "_is_start") || (j.entry_exists(side_key + "_redundant") && n(j[side_key + "_redundant"]))) ? "repeat" : "gene";
			}
      
			// by default, we are sorted by this coord
			j["_unique_interval"] = "side_1";
      
			// Determine which side of the junction is the IS and which is unique
			// these point to the correct initial interval...
			if (j.entry_exists("_side_1_is"))
			{
        //cout << n(j["_side_1_is_start"]) << " " << n(j["_side_1_is_end"]) << " " << n(j["side_1_position"]) << endl;
        
				if (abs(n(j["_side_1_is_start"]) - n(j["side_1_position"])) <= max_distance_to_repeat)
				{
					j["_is_interval"] = "side_1";
					j["_is_interval_closest_side_key"] = "start";
					j["_unique_interval"] = "side_2";
				}
				else if (abs(n(j["_side_1_is_end"]) - n(j["side_1_position"])) <= max_distance_to_repeat)
				{
					j["_is_interval"] = "side_1";
					j["_is_interval_closest_side_key"] = "end";
					j["_unique_interval"] = "side_2";
				}
			}
      
      if (j.entry_exists("_side_2_is"))
			{
        //cout << n(j["_side_2_is_start"]) << " " << n(j["_side_2_is_end"]) << " " << n(j["side_2_position"]) << endl;
        
				if (abs(n(j["_side_2_is_start"]) - n(j["side_2_position"])) <= max_distance_to_repeat)
				{
					j["_is_interval"] = "side_2";
					j["_is_interval_closest_side_key"] = "start";
					j["_unique_interval"] = "side_1";
				}
				else if (abs(n(j["_side_2_is_end"]) - n(j["side_2_position"])) <= max_distance_to_repeat)
				{
					j["_is_interval"] = "side_2";
					j["_is_interval_closest_side_key"] = "end";
					j["_unique_interval"] = "side_1";
				}
			}
      
      // add in the rest of the unique interval information
      j["_unique_interval_seq_id"] = j[j["_unique_interval"] + "_seq_id"];
      j["_unique_interval_position"] = j[j["_unique_interval"] + "_position"];
      j["_unique_interval_strand"] = j[j["_unique_interval"] + "_strand"];
    }
    
  }
  
  void MutationPredictor::predictMCplusJCtoDEL(Settings& settings, Summary& summary, cGenomeDiff& gd, diff_entry_list_t& jc, diff_entry_list_t& mc)
  {
    (void) summary;
    bool verbose = false; // for debugging
    
    int32_t read_length_max = summary.sequence_conversion.read_length_max;

    // The count of bases without any reads that identify_mutations left on each MC, for case (2).
    // It is taken off every MC in the diff here, the ignored and rejected ones that are not in `mc`
    // included, so that it does not reach the output.
    map<string, int32_t> mc_zero_coverage_length;
    diff_entry_list_t all_mc = gd.get_list(make_vector<gd_entry_type>(MC));
    for (diff_entry_list_t::iterator it = all_mc.begin(); it != all_mc.end(); it++) {
      cDiffEntry& item = **it;
      if (!item.entry_exists("zero_coverage_length")) continue;
      mc_zero_coverage_length[item._id] = n(item["zero_coverage_length"]);
      item.erase("zero_coverage_length");
    }
    
		// DEL prediction:
		// (1) there is a junction that exactly crosses the deletion boundary
		// (2) there is no junction, but both ends of the deletion are in repeat sequences
		// (3) there is a junction between unique sequence and a repeat element
    
    if (verbose)
      cout << "DEL PREDICTION" << endl;
    
    for(diff_entry_list_t::iterator mc_it = mc.begin(); mc_it != mc.end(); mc_it++)
    {
      cDiffEntry& mc_item = **mc_it;
      
      if (verbose)
        cout << mc_item << endl;
      
			if (mc_item.entry_exists("reject"))
			  continue;
      
			// set up generic deletion item
			cDiffEntry mut;
      mut._type = DEL;
      mut._evidence = make_vector<string>(mc_item._id);
      int32_t size = n(mc_item["end"]) - n(mc_item["start"]) + 1;
			mut
      ("seq_id", mc_item["seq_id"])
      ("position", mc_item["start"])
      ("size", s(size));
			;
      
      if (settings.polymorphism_prediction) {
        mut[FREQUENCY] = "1";
      }
      
			///
			// (0) this is a deletion of an entire fragment
			///     
      
      uint32_t tid = ref_seq_info.seq_id_to_index(mut[SEQ_ID]); 
      if ( (n(mut[POSITION]) == 1) && (n(mut[POSITION]) + n(mut["size"]) - 1 == static_cast<int32_t>(ref_seq_info[tid].m_length)) )
      {
        gd.add(mut);
        continue;
      }
      
      
			///
			// (1) there is a junction that exactly crosses the deletion boundary 
			///
      ///
      if (verbose)
        cout << "(1) Checking for JC with same boundaries as MC." << endl;
      
      bool done = false;
			for(diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); jc_it++) //JC
			{
				cDiffEntry& jc_item = **jc_it;
        
        if (verbose)
          cout << "  " << jc_item << endl;
        
				if (jc_item["side_1_seq_id"] != mut["seq_id"] || jc_item["side_2_seq_id"] != mut["seq_id"])  {
          continue;  
        }
        
        // Due to overlap resolution, this can change from the time when we sorted this way... *Ugh* .. 
        // so we fix it here so that the lower coordinate part of the junction is first.
        
        int32_t side_1_position = n(jc_item["side_1_position"]);
        int32_t side_2_position = n(jc_item["side_2_position"]);
        int32_t side_1_strand = n(jc_item["side_1_strand"]);
        int32_t side_2_strand = n(jc_item["side_2_strand"]);
        
        if (side_2_position < side_1_position) {
          swap(side_1_position, side_2_position);
          swap(side_1_strand, side_2_strand);
        }
        
				if (
            (side_1_position == n(mut["position"])-1)
            && (side_1_strand == -1)
            && (side_2_position == n(mut["position"])+n(mut["size"]))
            && (side_2_strand == +1)
            )
				{
          
          //it's possible that one or both sides are in repeat elements
          cFeatureLocation* r1_pointer = within_repeat(jc_item["side_1_seq_id"], side_1_position);
          cFeatureLocation* r2_pointer = within_repeat(jc_item["side_2_seq_id"], side_2_position);
          
          // one repeat cases where the end matches up exactly
          if (r1_pointer) 
          {
            // must match up to an end of the repeat
            if (side_1_position == static_cast<int32_t>(r1_pointer->get_start_1())
                || (side_1_position == static_cast<int32_t>(r1_pointer->get_end_1())))
            {
              mut["mediated"] = (*r1_pointer->get_feature())["name"];
            }
          }
          // if it didn't match, then check possibility of a second repeat
          if (!mut.count("mediated") && r2_pointer) 
          {
            // must match up to an end of the repeat
            if ((side_2_position == static_cast<int32_t>(r2_pointer->get_start_1())
                 || (side_2_position) == static_cast<int32_t>(r2_pointer->get_end_1())))
            {
              mut["mediated"] = (*r2_pointer->get_feature())["name"];
            }
          }    
          
					mut._evidence.push_back(jc_item._id);
          
          // If there is unique sequence in the junction, then it is actually a SUB
          JunctionInfo ji(jc_item["key"]);
          if (ji.unique_read_sequence.size() > 0) {
            mut._type = SUB;
            mut[NEW_SEQ] = junction_unique_sequence_on_reference_strand(ji);
          }
          
          jc_it = jc.erase(jc_it);
          
					gd.add(mut);
          mc_it = mc.erase(mc_it); // iterator is now past the erased element
          mc_it--;                //We just removed the current jc, do not iterate.
          
          if (verbose)
            cout << "**** Junction precisely matching deletion boundary found ****\n";
          done = true;
          
          break; // out of jc item loop;
				}
			}
      if (done) continue; // to next mc item
      
      
      cFeatureLocation* r1_pointer = within_repeat(mut["seq_id"], n(mut["position"]));
      cFeatureLocation* r2_pointer = within_repeat(mut["seq_id"], n(mut["position"]) + n(mut["size"]));
      
			///
			// (2) there is no junction, but both ends of the deletion are in different copies of the same repeat sequence
			///
      ///
      if (verbose)
        cout << "(2) Checking for MC between two repeats." << endl;
      
      // This case has no junction and no pairs behind it: the MC is all the evidence there is, so it
      // has to show that something is gone. An MC is seeded by a few bases with no reads and then
      // grows for as long as UNIQUE coverage stays low, and in a repeated element that is the whole
      // element: two copies of an IS with a stretch between them that is itself repeated elsewhere,
      // all copies present, has no uniquely placed read from one IS to the other. One base of that
      // copy that the reads do not carry (a small error in the reference, or a gene conversion)
      // leaves a dip one read wide, which seeds the MC, and the whole copy used to be called
      // deleted. So at least a tenth of the MC must have no reads at all, unique or redundant. An
      // MC without the count (a Genome Diff from an older run) is taken as it always was.
      bool mc_shows_no_loss = false;
      {
        map<string, int32_t>::const_iterator z = mc_zero_coverage_length.find(mc_item._id);
        if (z != mc_zero_coverage_length.end())
          mc_shows_no_loss = (10 * z->second < n(mc_item["end"]) - n(mc_item["start"]) + 1);
      }

			// Then we will adjust the coordinates to remove...
			if  (
           !mc_shows_no_loss
           && (r1_pointer != r2_pointer) 
           && (r1_pointer != NULL) 
           && (r2_pointer != NULL) 
           && ((*r1_pointer->get_feature())["name"] == (*r2_pointer->get_feature())["name"])
           )
			{
				cFeatureLocation& r1 = *r1_pointer, r2 = *r2_pointer;
        
				// there may be more evidence that one or the other is deleted...
				int32_t r1_overlap_end = n(mc_item["start"]) + n(mc_item["start_range"]);
				if (r1_overlap_end > r1.get_end_1())
					r1_overlap_end = r1.get_end_1();
				int32_t r1_overlap = r1_overlap_end - n(mc_item["start"]) + 1;
        
				int32_t r2_overlap_start = n(mc_item["end"]) - n(mc_item["end_range"]);
				if (r2_overlap_start < r1.get_start_1())
					r2_overlap_start = r2.get_start_1();
				int32_t r2_overlap = n(mc_item["end"]) - r2_overlap_start + 1;
        
				// it may be really close...defined by read length of genome in which case
				uint32_t slop_distance = read_length_max;
        
				// prefer to delete the second copy
				if ( (static_cast<uint32_t>(abs(r1_overlap - r2_overlap)) <= slop_distance) || (r2_overlap > r1_overlap ))
				{
					mut["position"] = s(r1.get_end_1() + 1);
					mut["size"] = s(r2.get_end_1() - r1.get_end_1());
				}
				else // delete the first copy
				{
					mut["position"] = s(r1.get_start_1());
          mut["size"] = s(r2.get_start_1() - r1.get_start_1());
				}
        
        // @JEB 2014-01-07
        // It's possible for this to be in the SAME copy of the element,
        // in which case the deletion size here is zero bases
        if (n(mut["size"]) > 0) {
         
          // @JEB 2016-03-26
          // Its possible that NOW after this adjustment the MC ends exactly match a JC item
          // This is the loop to find that JC item!
          for(diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); jc_it++) //JC
          {
            cDiffEntry& jc_item = **jc_it;
            
            if (jc_item["side_1_seq_id"] != mut["seq_id"] || jc_item["side_2_seq_id"] != mut["seq_id"])  {
              continue;
            }
            
            // Due to overlap resolution, this can change from the time when we sorted this way... *Ugh* ..
            // so we fix it here so that the lower coordinate part of the junction is first.
            
            int32_t side_1_position = n(jc_item["side_1_position"]);
            int32_t side_2_position = n(jc_item["side_2_position"]);
            int32_t side_1_strand = n(jc_item["side_1_strand"]);
            int32_t side_2_strand = n(jc_item["side_2_strand"]);
            
            if (side_2_position < side_1_position) {
              swap(side_1_position, side_2_position);
              swap(side_1_strand, side_2_strand);
            }
            
            if (
                (side_1_position == n(mut["position"])-1)
                && (side_1_strand == -1)
                && (side_2_position == n(mut["position"])+n(mut["size"]))
                && (side_2_strand == +1)
                )
            {
              mut._evidence.push_back(jc_item._id);
              
              // If there is unique sequence in the junction, then it is actually a SUB
              JunctionInfo ji(jc_item["key"]);
              if (ji.unique_read_sequence.size() > 0) {
                mut._type = SUB;
                mut[NEW_SEQ] = junction_unique_sequence_on_reference_strand(ji);
              }
              
              // do not re-use the junction
              jc_it = jc.erase(jc_it);
              
              if (verbose)
                cout << "**** Junction matching MC deletion between repeats found ****\n";
              done = true;
              
              break; // out of jc item loop;
            }
          } // End of JC loop
          
          // remember the name of the element
          mut["between"] = (*r1.get_feature())["name"];
          gd.add(mut);
          
          mc_it = mc.erase(mc_it); // iterator is now past the erased element
          mc_it--;                //We just removed the current jc, do not iterate.
          
          if (verbose)
            cout << "**** Ends of junction in copies of same repeat element ****\n";
          continue; // to next mc_item
        }
			}
      
      // Both MC ends inside IS elements but case (2) did not match
      if (r1_pointer != NULL && r2_pointer != NULL)
        continue; // to next mc_item

      ///
      // (2b) Both boundaries are in unique sequence, but each is connected by a JC to the
      //      same IS element — predict a MOB (IS insertion, duplication_size=0) at the left
      //      boundary, plus an IS-mediated DEL for the MC region.
      ///
      if (r1_pointer == NULL && r2_pointer == NULL) {
        if (verbose)
          cout << "(2b) Checking for MC flanked by two IS-element junctions." << endl;

        int32_t needed_left  = n(mut["position"]) - 1;              // MC.start - 1
        int32_t needed_right = n(mut["position"]) + n(mut["size"]); // MC.end   + 1

        cDiffEntry* jc_left  = NULL;
        cDiffEntry* jc_right = NULL;
        diff_entry_list_t::iterator jc_left_it, jc_right_it;

        for (diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); jc_it++) {
          cDiffEntry& j = **jc_it;
          if (!j.entry_exists("_is_interval")) continue;
          if (j[j["_unique_interval"] + "_seq_id"] != mut["seq_id"]) continue;

          int32_t uniq_pos    = n(j[j["_unique_interval"] + "_position"]);
          int32_t uniq_strand = n(j[j["_unique_interval"] + "_strand"]);

          if (jc_left == NULL && uniq_pos == needed_left && uniq_strand == -1) {
            jc_left    = &j;
            jc_left_it = jc_it;
          } else if (jc_right == NULL && uniq_pos == needed_right && uniq_strand == +1) {
            jc_right    = &j;
            jc_right_it = jc_it;
          }
          if (jc_left != NULL && jc_right != NULL) break;
        }

        if (jc_left != NULL && jc_right != NULL) {
          string is_name  = (*jc_left) ["_" + (*jc_left) ["_is_interval"] + "_is_name"];
          string is_name2 = (*jc_right)["_" + (*jc_right)["_is_interval"] + "_is_name"];

          if (is_name == is_name2) {
            // MOB strand from JC_left (unique_interval_strand == -1)
            int32_t is_strand = -(
              n((*jc_left)[(*jc_left)["_is_interval"] + "_strand"])
              * n((*jc_left)["_" + (*jc_left)["_is_interval"] + "_is_strand"])
              * n((*jc_left)[(*jc_left)["_unique_interval"] + "_strand"])
            );

            // MOB: IS inserted at left boundary with no TSD; evidence = JC_left only
            cDiffEntry mut_mob;
            mut_mob._type = MOB;
            mut_mob._evidence.push_back(jc_left->_id);
            mut_mob
              ("seq_id",                         mut["seq_id"])
              ("repeat_name",                    is_name)
              ("strand",                         s(is_strand))
              ("duplication_size",               "0")
              ("indeterminate_duplication_size", "1")
              ("position",                       s(n(mut["position"]) - 1));

            // In polymorphism mode every mutation must carry a frequency (checked at the end of
            // predict()). It is 1 here, like the deletion this case predicts alongside: the case only
            // fires because there is missing coverage, and MC is not predicted unless the region is
            // fully absent -- so the insertion that replaced it is fixed, whatever the junction's own
            // fitted frequency says.
            if (settings.polymorphism_prediction) mut_mob[FREQUENCY] = "1";

            // DEL: evidence = MC (already in mut._evidence) + JC_right
            mut["mediated"] = is_name;
            mut._evidence.push_back(jc_right->_id);

            // Erase later iterator first to keep earlier one valid (std::list guarantee)
            jc.erase(jc_right_it);
            jc.erase(jc_left_it);

            gd.add(mut_mob);
            gd.add(mut);

            mc_it = mc.erase(mc_it);
            mc_it--;

            if (verbose)
              cout << "**** Double IS-mediated deletion: MOB + DEL predicted ****\n";
            continue;
          }
        }
        // (2b) did not fire. Fall through to case (3), which can still recover an IS-mediated
        // deletion here: a boundary that missed its repeat by a few bases reads as unique to
        // within_repeat() but is found by the relaxed probe below.
      }

			///
			// (3) there is a junction between unique sequence and a repeat element
			///
      ///
      if (verbose)
        cout << "(3) Checking for MC between unique sequence and repeat." << endl;

      // Relaxed probes, used ONLY by case (3). An MC boundary can stop a few bases short of the IS
      // element that mediated the deletion -- reads from an excised-element transposition
      // intermediate carry the target-site duplication and map there uniquely, and a pair-resolved
      // multicopy read does the same -- which leaves within_repeat() above returning NULL for a
      // boundary that plainly belongs to that element. Fall back to the boundary-distance probe,
      // which also returns distance 0 for an interior position, so nothing within_repeat() found is
      // lost. Cases (1), (2) and (2b) deliberately keep the strict pointers.
      cFeatureLocation* side_repeat[2] = {
        r1_pointer ? r1_pointer : near_repeat_boundary(mut["seq_id"], n(mut["position"]), -1),
        r2_pointer ? r2_pointer : near_repeat_boundary(mut["seq_id"], n(mut["position"]) + n(mut["size"]), +1)
      };

      // With a tolerance both probes can hit, so which side is the repeat side is no longer decided
      // by a single ternary. Try the left first, which is what the strict pointers used to pick.
      for (int side = 0; (side < 2) && !done; side++)
      {
      if (side_repeat[side] == NULL) continue;

			cFeatureLocation& r = *side_repeat[side];
			int32_t redundant_deletion_side = (side == 0) ? -1 : +1;
			int32_t unique_deletion_strand = -redundant_deletion_side;
			int32_t needed_coord = (side == 0)
      ? n(mut["position"]) + n(mut["size"])
      : n(mut["position"]) - 1;
      
			for(diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); jc_it++) //JUNCTION
			{
				cDiffEntry& j = **jc_it;
        
        if (verbose)
          cout << j << endl;
        
				if (!j.entry_exists("_is_interval")) continue;
        
				if (verbose)
					cout << "Check 1: " << j[j["_unique_interval"] + "_seq_id"] << " ne " << mut["seq_id"] << endl;
				if (j[j["_unique_interval"] + "_seq_id"] != mut["seq_id"])
					continue;
				if (verbose)
					cout << "Pass 1" << endl;
        
				// check type of IS
				if (verbose)
					cout << "Check 2: " << (*r.get_feature())["name"] << " ne " << j["_" + j["_is_interval"] + "_is_name"] << endl;
				if ((*r.get_feature())["name"] != j["_" + j["_is_interval"] + "_is_name"])
					continue;
        
				if (verbose) cout << "Pass 2" << endl;
        
				// check that the unique side matches coordinate
				if (verbose)
					cout << "Check 3: " << j[j["_unique_interval"] + "_position"] << " != " << needed_coord << endl;
				if (n(j[j["_unique_interval"] + "_position"]) != needed_coord)
					continue;
				if (verbose)
					cout << "Pass 3" << endl;
        
        
				// check that IS is on the right strand
				if (verbose)
					cout << "Check 4: " << redundant_deletion_side << " * " << to_string(r.get_strand()) << " != " << j[j["_is_interval"] + "_strand"] << " * " << j["_" + j["_is_interval"] + "_is_strand"] << endl;
				if ( (redundant_deletion_side * r.get_strand()) != (n(j[j["_is_interval"] + "_strand"]) * n(j["_" + j["_is_interval"] + "_is_strand"])) )
					continue;
				if (verbose)
					cout << "Pass 4" << endl;
        
				// check that the unique side is on the right strand
				if (verbose)
					cout << "Check 5: " << unique_deletion_strand << " != " << j[j["_unique_interval"] + "_strand"] << endl;
				if ( unique_deletion_strand != n(j[j["_unique_interval"] + "_strand"]) )
					continue;
				if (verbose)
					cout << "Pass 5" << endl;
        
        
				// need to adjust the non-unique coords // mut has the MC coordinates at this point
				// SIGNED: move_dist is negative when the MC boundary stopped SHORT of the element, in which
				// case the deletion has to be extended back to it rather than trimmed. The junction, not the
				// coverage, is what locates this breakpoint, and it does so at base-pair resolution.
				int32_t is_distance = n(j["_" + j["_is_interval"] + "_is_distance"]);
				int32_t move_dist = (redundant_deletion_side == -1)
				? (static_cast<int32_t>(r.get_end_1()) + 1 - n(mut["position"]) + is_distance)
				: ((n(mut["position"]) + n(mut["size"]) - 1) - (static_cast<int32_t>(r.get_start_1()) - 1) + is_distance);

        // Never swallow more covered sequence than the probe that found this repeat was willing to
        // reach across. near_repeat_boundary() already bounds it, so this only fires if the strict
        // pointer supplied a repeat the relaxed probe would have rejected.
        if (move_dist < -(kMaxMCBoundaryDistanceToRepeat + is_distance))
          continue;

        // Computed before assigning, so a rejected junction leaves mut's coordinates untouched for
        // the next junction and the other side to try.
        int32_t new_position = (redundant_deletion_side == -1) ? n(mut["position"]) + move_dist : n(mut["position"]);
        int32_t new_size = n(mut["size"]) - move_dist;

        // Don't predict zero length deletions!
        if (new_size <= 0)
          continue;

        mut["position"] = s(new_position);
        mut["size"] = s(new_size);

				// OK, we're good!
				mut["mediated"] = (*r.get_feature())["name"];
				mut._evidence.push_back(j._id);
				jc.erase(jc_it);
				gd.add(mut);
        
        mc_it = mc.erase(mc_it); // iterator is now past the erased element
        mc_it--;                //We just removed the current jc, do not iterate.
        
        if (verbose)
          cout << "**** Junction with repeat element corresponding to deletion boundaries found ****\n";
        
        done = true;
        break; // done looking at jc_items
			}
      } // end of side loop
		}

    
    // DEL prediction (separate case):
    // (4) the reference is circular, there is missing coverage at one or both ends,
    //     AND there is junction connecting those ends
    
    if (verbose)
      cout << "(4) Checking for MC crossing circular genome ends." << endl;
    
    for(diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); jc_it++) //JC
    {
      cDiffEntry& jc_item = **jc_it;
      
      if (verbose)
        cout << jc_item << endl;
      
      // They have to be for the same seq_id
      if (jc_item["side_1_seq_id"] != jc_item["side_2_seq_id"] )  {
        continue;
      }
      string& seq_id = jc_item["side_1_seq_id"];
      int32_t seq_length = static_cast<int32_t>(ref_seq_info[seq_id].get_sequence_length());
      
      // This seq_id must be circular
      if (!ref_seq_info[seq_id].is_circular())
        continue;
      
      // They have to connect across the origin of the sequence
      // ---> assumes position_1 is lower
      
      int32_t side_1_position = n(jc_item[SIDE_1_POSITION]);
      int32_t side_2_position = n(jc_item[SIDE_2_POSITION]);
      int32_t side_1_strand = n(jc_item[SIDE_1_STRAND]);
      int32_t side_2_strand = n(jc_item[SIDE_2_STRAND]);
      
      // There should not be any overlap
      int32_t overlap = n(jc_item[OVERLAP]);
      if (overlap > 0) continue;
      
      //This is not necessarily true
      //ASSERT(side_1_position <= side_2_position, "Junction has side_1_position > side_2_position\n" + jc_item.as_string());
      
      if (! ((side_1_strand == +1) &&  (side_2_strand == -1)) ) {
        continue;
      }
      
      // Now we have to find matching MC items
      cDiffEntry* start_seq_mc(NULL);
      cDiffEntry* end_seq_mc(NULL);
      
      for(diff_entry_list_t::iterator mc_it = mc.begin(); mc_it != mc.end(); mc_it++)
      {
        cDiffEntry& mc_item = **mc_it;
        
        if (verbose)
          cout << mc_item << endl;
        
        if (mc_item.entry_exists("reject"))
          continue;
        
        if (mc_item[SEQ_ID] != seq_id)
          continue;
        
        if (n(mc_item[START]) - n(mc_item[START_RANGE]) <= 1)
          start_seq_mc = &mc_item;
        
        if (n(mc_item[END]) + n(mc_item[END_RANGE]) >= seq_length)
          end_seq_mc = &mc_item;
      }
      
      
      if (verbose) {
        if (start_seq_mc)
          cout << "START_SEQ_MC" << endl << *start_seq_mc << endl;
        if (end_seq_mc)
          cout << "END_SEQ_MC" << endl << *end_seq_mc << endl;
      }
      
      // We have to have found MC on both ends unless the junctions are flush to the ends
      if (!start_seq_mc && (side_1_position != 1))
          continue;
      if (!end_seq_mc && (side_2_position != seq_length))
          continue;
      
      // Did we find both missing coverage pieces and they match up with the junction?
      // Then we get to create a mutation! It will extend past the end of the fragment.

      // Note: some additional slop could be added here
      int32_t start_seq_mc_end_start_range_1(0), start_seq_mc_end_end_range_1(0);
      if (start_seq_mc) {
        start_seq_mc_end_start_range_1 = n((*start_seq_mc)[END]);
        start_seq_mc_end_end_range_1 = start_seq_mc_end_start_range_1 + n((*start_seq_mc)[END_RANGE]);
      }
      
      int32_t end_seq_mc_start_start_range_1(0), end_seq_mc_start_end_range_1(0);
      if (end_seq_mc) {
        end_seq_mc_start_end_range_1 = n((*end_seq_mc)[START]);
        end_seq_mc_start_start_range_1 = end_seq_mc_start_end_range_1 - n((*end_seq_mc)[START_RANGE]);
      }
      
      if (verbose)
        cout << "Passed Checks" << endl;
      
      if (
          (!start_seq_mc || ((side_1_position-1 >= start_seq_mc_end_start_range_1) && (side_1_position-1 <= start_seq_mc_end_end_range_1)) )
       && (!end_seq_mc || ((side_2_position+1 >= end_seq_mc_start_start_range_1) && (side_2_position+1 <= end_seq_mc_start_end_range_1)) )
          )
      {
        cDiffEntry mut;
        mut._evidence = make_vector<string>(jc_item._id);
        
        int32_t size = (side_1_position - 1) + (seq_length - side_2_position);
        int32_t position = side_2_position+1;
        // Necessary for case where the deletion is only at the start
        if (position > seq_length) position -= seq_length;
        
        // If there is unique read sequence, then it is a substitution
        if ( jc_item.entry_exists(UNIQUE_READ_SEQUENCE)) {
          
          if (verbose)
            cout << "Predicting SUB" << endl;
          
          mut._type = SUB;

          // If the size is zero then it wil be marked as a normal circular read later,
          // in predictJCtoINSorSUBorDEL
          if (size == 0) continue;
          
          mut
          (SEQ_ID, seq_id)
          (POSITION, s(position))
          (SIZE, s(size))
          // The junction's side 1 is its +1 side here, so its unique sequence reads against the
          // reference strand: the same rule predictJCtoINSorSUBorDEL applies.
          (NEW_SEQ, reverse_complement(jc_item[UNIQUE_READ_SEQUENCE]))
          ;
          
        // Otherwise it is a deletion
        } else {
          
          if (verbose)
            cout << "Predicting DEL" << endl;
          
          mut._type = DEL;

          // If the size is zero then it wil be marked as a normal circular read later,
          // in predictJCtoINSorSUBorDEL
          if (size == 0) continue;
          
          mut
          (SEQ_ID, seq_id)
          (POSITION, s(position))
          (SIZE, s(size));
          ;
        }
        
        if (settings.polymorphism_prediction) {
          mut[FREQUENCY] = "1";
        }
        
        if (start_seq_mc) mut._evidence.push_back(start_seq_mc->_id);
        if (end_seq_mc) mut._evidence.push_back(end_seq_mc->_id);
        
        gd.add(mut);
        
        // Not really necessary to delete
        
        if (verbose)
          cout << "Deleting JC" << endl;
        
        jc_it = jc.erase(jc_it);
        jc_it--;
      }
    }
    
  }
  
  void MutationPredictor::predictJCplusJCtoMOB(Settings& settings, Summary& summary, cGenomeDiff& gd, diff_entry_list_t& jc, diff_entry_list_t& mc)
  {
    (void)summary;
    bool verbose = false;
    
    // Built through the shared factory so this function's counters cannot drift out of step with
    // the ones in assign_junction_read_counts(). That mattered: this function re-counts entries
    // that were already counted there, and it runs later, so a counter configured differently
    // here silently overwrites the earlier results -- with no error and no failing assertion.
    counted_ptr<junction_read_counter> reference_jrc, junction_jrc;
    make_junction_read_counters(settings, reference_jrc, junction_jrc);

    
    // Prepare the lists
    for(diff_entry_list_t::iterator it = jc.begin(); it != jc.end(); it++) //JC
		{
			cDiffEntry& j = **it;
      
			// Junction isn't near an IS. Move on.
			if (!j.entry_exists("_is_interval")) continue;
      
			// There is no overlap to correct. Move on.
			if (n(j["overlap"]) <= 0) continue;
      
			// The following code implies n(j["overlap"]) > 0
      
			/// first, adjust the repetitive sequence boundary to get as close to the IS as possible
			int32_t is_interval_position = n(j[j["_is_interval"] + "_position"]);
			uint32_t move_dist = abs(is_interval_position - n(j[j["_is_interval"] + "_is_" + j["_is_interval_closest_side_key"]])); //  + "_position" ?
			uint32_t overlap = n(j["overlap"]);
			if (move_dist > overlap) move_dist = overlap;
      
			is_interval_position += n(j[j["_is_interval"] + "_strand"]) * move_dist;
			j[j["_is_interval"] + "_position"] = s(is_interval_position);
			overlap -= move_dist;
      
			/// second, adjust the unique sequence side with any remaining overlap
			int32_t unique_interval_position = n(j[j["_unique_interval"] + "_position"]);
			unique_interval_position += n(j[j["_unique_interval"] + "_strand"]) * overlap;
			j[j["_unique_interval"] + "_position"] = s(unique_interval_position);
      
			j["overlap"] = "0";
		}
    
    // This sorts by seq_id matched then by position of unique coordinate side
		jc.sort(MutationPredictor::sort_by_hybrid);
    
    // @JEB: Notice that we don't advance the iterator here. This happens at the end of the JC1 loop 
    // (which is never skipped) because we sometimes delete entries in ways that are hard for list iterators to deal with
    for(diff_entry_list_t::iterator jc1_it = jc.begin(); jc1_it != jc.end(); ) //JC1
		{
      bool jc1_erased = false;
			cDiffEntry& j1 = **jc1_it;
     
      if (verbose) {
        cout << j1.as_string() << endl;
      }
      
			// Compile a list of the next possibilities within a certain length of bases
      vector<diff_entry_ptr_t> j2_list;
      
      // start looking at the next JC entry
      diff_entry_list_t::iterator jc2_it = jc1_it;
      for(jc2_it++ ; jc2_it != jc.end(); jc2_it++) //JC2
			{
				cDiffEntry& j2 = **jc2_it;
        
				// must be close together in real coords
				if ( (j1[j1["_unique_interval"] + "_seq_id"] != j2[j2["_unique_interval"] + "_seq_id"])
            || (abs(n(j1[j1["_unique_interval"] + "_position"]) - n(j2[j2["_unique_interval"] + "_position"])) > 20 ) )
					break;
        
				if ( (!j1.entry_exists("_is_interval") || !j2.entry_exists("_is_interval"))
            || (j1["_" + j1["_is_interval"] + "_is_name"] != j2["_" + j2["_is_interval"] + "_is_name"]) )
					continue;
        
				j2_list.push_back(*jc2_it);
			}
      if (verbose)
        cout << "Size of J2 list: " << j2_list.size() << endl;
      
			//sort the $j2_list by reject reason and score
      
			sort(j2_list.begin(), j2_list.end(), sort_by_reject_score);
      
			// We need to go through all with the same coordinate (or within a certain coordinate stretch)
			// because sometimes a failed junction will be in between the successful junctions
      for(size_t i=0; i<j2_list.size(); i++)
			{        
				cDiffEntry& j2 = *(j2_list[i]);
        
        if (verbose) 
        {
          cout << "Sorted: == J1 ==" << endl;
          for(map<string,string>::iterator it=j1.begin(); it!=j1.end(); it++)
          {
            cout << it->first << " = " << it->second << endl; 
          }
          cout << "Sorted: == J2 ==" << endl;
          for(map<string,string>::iterator it=j2.begin(); it!=j2.end(); it++)
          {
            cout << it->first << " = " << it->second << endl; 
          }
        }
        
        // If both are rejects, then don't keep (one _can_ be a reject!)
        if (j1.is_rejected_and_not_user_defined() && j2.is_rejected_and_not_user_defined())
        {
          if (verbose)
          {
            cout << "Both are rejected junctions. No prediction." << endl;
          }
          continue;
        }
        
        
				// positive overlap should be resolved by now
				assert(n(j1["overlap"]) <= 0);
				assert(n(j2["overlap"]) <= 0);
        
				// the first unique coords are going into the IS element
				int32_t uc1_strand = n(j1[j1["_unique_interval"] + "_strand"]);
				int32_t uc2_strand = n(j2[j2["_unique_interval"] + "_strand"]);
				if (uc1_strand != -uc2_strand) continue;
        
				// What strand is the IS on relative to the top strand of the genome
				int32_t is1_strand = - (n(j1[j1["_is_interval"] + "_strand"]) * n(j1["_" + j1["_is_interval"] + "_is_strand"]) * n(j1[j1["_unique_interval"] + "_strand"]));
				int32_t is2_strand = - (n(j2[j2["_is_interval"] + "_strand"]) * n(j2["_" + j2["_is_interval"] + "_is_strand"]) * n(j2[j2["_unique_interval"] + "_strand"]));

				// Create the mutation, with evidence
        
        if (verbose) {
          cout << "Predicting mutation from junctions:" << endl << j1 << endl << j2 << endl;
        }
        
				cDiffEntry mut;
        mut._type = MOB;
				mut._evidence.push_back(j1._id);
				mut._evidence.push_back(j2._id);
				mut
        ("seq_id", j1[j1["_unique_interval"] + "_seq_id"])
				;
				mut["_start"] = (uc1_strand == -1) ? j2[j2["_unique_interval"] + "_position"] : j1[j1["_unique_interval"] + "_position"];
				mut["_end"] = (uc1_strand == -1) ? j1[j1["_unique_interval"] + "_position"] : j2[j2["_unique_interval"] + "_position"];
				mut["repeat_name"] = j1["_" + j1["_is_interval"] + "_is_name"];
        
				mut["position"] = mut["_start"]; // - 1; //position is the first duplicated base...
				mut["duplication_size"] = s(n(mut["_end"]) - n(mut["_start"]) + 1);
        
				// ok, we're actually missing a base of the reference...
				if (n(mut["duplication_size"]) < 0)
				{
					mut["position"] = s(n(mut["position"]) + n(mut["duplication_size"]));
				}
        // @JEB 2014-01-05
        // Special case of no duplicated bases, we shift the position by one backward
        // so that the MOB is inserted AFTER this position (rather than BEFORE).
        else if (n(mut["duplication_size"]) == 0)
        {
          mut["position"] = s(n(mut["_start"])-1);
        }
        
				// get any unique junction sequence
        string j1_unique_read_sequence;
        if (j1.entry_exists("key")) {
          JunctionInfo j1i(j1["key"]);
           j1_unique_read_sequence = j1i.unique_read_sequence;
        }
        
        string j2_unique_read_sequence;
        if (j2.entry_exists("key")) {
          JunctionInfo j2i(j2["key"]);
          j2_unique_read_sequence = j2i.unique_read_sequence;
        }
        
				// _gap_left and _gap_right also refer to the top strand of the genome
        
				mut["_ins_start"] = "";
				mut["_ins_end"] = "";
        
				mut["_del_start"] = "0";
				mut["_del_end"] = "0";
        
        uint32_t start_1 = 0, end_1 = 0, pos_1 = 0;
        
        
        ///////////////////////////////////////////////////////
        // Figuring out bases *inserted* next to the IS element
        ///////////////////////////////////////////////////////
        
        // j1_not_flush_seq is for an insertion
        
				string j1_not_flush_seq = "";
				if (n(j1[j1["_is_interval"] + "_strand"]) == -1)
				{
					mut["_gap_left"] = s(n(j1[j1["_is_interval"] + "_position"]) - n(j1["_" + j1["_is_interval"] + "_is_end"]));
					if (n(mut["_gap_left"]) > 0)
          {
            start_1 = n(j1["_" + j1["_is_interval"] + "_is_end"]) + 1;
            end_1   = n(j1[j1["_is_interval"] + "_position"]);
						j1_not_flush_seq = ref_seq_info.get_sequence_1 (
                                                            j1[j1["_is_interval"] + "_seq_id"],
                                                            start_1,
                                                            end_1
                                                            );
					}
				}
				else
				{
					mut["_gap_left"] = s(n(j1["_" + j1["_is_interval"] + "_is_start"]) - n(j1[j1["_is_interval"] + "_position"]));          
					if (n(mut["_gap_left"]) > 0)
					{
            start_1 = n(j1[j1["_is_interval"] + "_position"]);
            end_1   = n(j1["_" + j1["_is_interval"] + "_is_start"]) - 1;
            j1_not_flush_seq = ref_seq_info.get_sequence_1 (
                                                            j1[j1["_is_interval"] + "_seq_id"],
                                                            start_1,
                                                            end_1
                                                            );
					}
				}
        
        if (n(mut["_gap_left"]) < 0)
				{
					mut["_del_start"] = s(abs(n(mut["_gap_left"])));
				}
        
        
        if (verbose)
          cout << "J1 NF:" << j1_not_flush_seq << " U:" << j1_unique_read_sequence << endl;
        
        if (n(j1["_" + j1["_is_interval"] + "_read_side"]) != n(j1[j1["_is_interval"] + "_strand"]))
        {
          j1_not_flush_seq = reverse_complement(j1_not_flush_seq);
        }
        
        if (n(j1["_" + j1["_is_interval"] + "_read_side"]) == -1)
        {
          mut["_ins_start"] = j1_not_flush_seq + j1_unique_read_sequence;
        }
        else
        {
          mut["_ins_start"] = j1_unique_read_sequence + j1_not_flush_seq;
        }
        
        
				string j2_not_flush_seq = "";
				if (n(j2[j2["_is_interval"] + "_strand"]) == -1)
				{
					mut["_gap_right"] = s(n(j2[j2["_is_interval"] + "_position"]) - n(j2["_" + j2["_is_interval"] + "_is_end"]));
					if (n(mut["_gap_right"]) > 0)
					{
            start_1 = n(j2["_" + j2["_is_interval"] + "_is_end"]) + 1;
            end_1   = n(j2[j2["_is_interval"] + "_position"]);
            j2_not_flush_seq = ref_seq_info.get_sequence_1 (
                                                            j1[j2["_is_interval"] + "_seq_id"],
                                                            start_1,
                                                            end_1
                                                            );
					}
				}
				else
				{
					mut["_gap_right"] = s(n(j2["_" + j2["_is_interval"] + "_is_start"]) - n(j2[j2["_is_interval"] + "_position"]));          
					if (n(mut["_gap_right"]) > 0)
					{
            start_1 = n(j2[j2["_is_interval"] + "_position"]);
            end_1   = n(j2["_" + j2["_is_interval"] + "_is_start"]) - 1;
            j2_not_flush_seq = ref_seq_info.get_sequence_1 (
                                                            j1[j2["_is_interval"] + "_seq_id"],
                                                            start_1,
                                                            end_1
                                                            );
					}
				}
        
        if (n(mut["_gap_right"]) < 0)
				{
					mut["_del_end"] = s(abs(n(mut["_gap_right"])));
				}
        
        if (verbose)
          cout << "J2 NF:" << j2_not_flush_seq << " U:" << j2_unique_read_sequence << endl;
        
        if ( n(j2["_" + j2["_is_interval"] + "_read_side"]) * n(j2[j2["_is_interval"] + "_strand"]) == -1)
        {
          j2_not_flush_seq = reverse_complement(j2_not_flush_seq);
        }
        
        if (n(j2["_" + j2["_is_interval"] + "_read_side"]) == -1)
        {
          mut["_ins_end"] = j2_not_flush_seq + j2_unique_read_sequence;
        }
        else
        {
          mut["_ins_end"] = j2_unique_read_sequence + j2_not_flush_seq;
        }
        
        
				// At this point any added junction sequences are on the strand as you would see them in the alignment.
				// we may need to reverse complement. Note that we never swap sides because these changes are with respect to
        // the reference and do not change if the mobile element is inserted in the reverse orientation.
        
				if (verbose)
					cout << mut["_gap_left"] << " :: " << mut["_gap_right"] << endl;
        
				if ( n(j1[j1["_unique_interval"] + "_strand"]) != n(j1["_" + j1["_unique_interval"] + "_read_side"]))
				{
					if (verbose) cout << "RC left" << endl;
					mut["_ins_start"] = reverse_complement(mut["_ins_start"]);
				}
        
				if ( n(j2[j2["_unique_interval"] + "_strand"]) != n(j2["_" + j2["_unique_interval"] + "_read_side"]))
				{
					if (verbose) cout << "RC right" << endl;
					mut["_ins_end"] = reverse_complement(mut["_ins_end"]);
				}
        
				//// Check for ambiguous insertion direction!
				// Sometimes a strand will be assigned just because there is a 50-50 chance of getting the correct sides of the IS.
				// We need to actually check the sequence on each side of the repeat element on the end as far in as the maximum overlap on that side.
				// Use:			{max_left"] {max_right"]
				// Retrieve sequence on unique side and compare to sequence on the other side of a repeat element
        
        uint32_t j1_not_flush_length = j1_not_flush_seq.size();
				uint32_t j2_not_flush_length = j2_not_flush_seq.size();
				uint32_t max_not_flush_length = max(j1_not_flush_length, j2_not_flush_length);
        
        if (verbose) {
					cout << "J1 not flush length: " << j1_not_flush_length << endl;
					cout << "J2 not flush length: " << j2_not_flush_length << endl;
					cout << "Max not flush length: " << max_not_flush_length << endl;
				}
        
        int32_t j1_is_overlap_length(0);
        if (j1.entry_exists("_is_interval") && j1.entry_exists("_" + j1["_is_interval"] + "_read_side") && j1.entry_exists("max_left") && j1.entry_exists("max_right")) {
          j1_is_overlap_length = (n(j1["_" + j1["_is_interval"] + "_read_side"]) == -1) ? n(j1["max_left"]) : n(j1["max_right"]);
        }

        int32_t j2_is_overlap_length(0);
        if (j2.entry_exists("_is_interval") && j2.entry_exists("_" + j2["_is_interval"] + "_read_side") && j2.entry_exists("max_left") && j2.entry_exists("max_right")) {
          j2_is_overlap_length = (n(j2["_" + j2["_is_interval"] + "_read_side"]) == -1) ? n(j2["max_left"]) : n(j2["max_right"]);
        }
      
				if (verbose) {
					cout << "J1 IS overlap length: " << j1_is_overlap_length << endl;
					cout << "J2 IS overlap length: " << j2_is_overlap_length << endl;
				}
        
        
        bool j1_is_ambiguous = false;
          
        // what are the actual sequences of this length at the end of the IS elements?
        start_1 = n(j1["_" + j1["_is_interval"] + "_is_start"]);
        end_1   = start_1 + j1_is_overlap_length - 1;
        string j1_left_is_sequence;
        if (end_1 >= start_1) {
          j1_left_is_sequence = ref_seq_info.get_sequence_1 (
                                                                  j1[j1["_is_interval"] + "_seq_id"],
                                                                  start_1,
                                                                  end_1
                                                                  );
        }
        
        end_1   = n(j1["_" + j1["_is_interval"] + "_is_end"]);
        start_1 = end_1 - j1_is_overlap_length - 1;
        string j1_right_is_sequence;
        if (end_1 >= start_1) {
          j1_right_is_sequence = ref_seq_info.get_sequence_1 (
                                                                   j1[j1["_is_interval"] + "_seq_id"],
                                                                   start_1,
                                                                   end_1
                                                                   );
        }
        j1_right_is_sequence = reverse_complement(j1_right_is_sequence);
        
        if (verbose) {
          cout << "J1 LEFT : " << j1_left_is_sequence << endl;
          cout << "J1 RIGHT: " << j1_right_is_sequence << endl;
        }
        
        // believe the direction if the sequences are different
        j1_is_ambiguous = (j1_left_is_sequence == j1_right_is_sequence);

        
        bool j2_is_ambiguous = false;
          
        start_1 = n(j2["_" + j2["_is_interval"] + "_is_start"]);
        end_1   = start_1 +j2_is_overlap_length - 1;
        string j2_left_is_sequence;
        if (end_1 >= start_1) {
          j2_left_is_sequence = ref_seq_info.get_sequence_1 (
                                                                  j2[j2["_is_interval"] + "_seq_id"],
                                                                  start_1,
                                                                  end_1
                                                                  );
        }
        
        end_1   = n(j2["_" + j2["_is_interval"] + "_is_end"]);
        start_1 = end_1 - j2_is_overlap_length - 1;
        string j2_right_is_sequence;
        if (end_1 >= start_1) {
          j2_right_is_sequence = ref_seq_info.get_sequence_1 (
                                                                   j2[j2["_is_interval"] + "_seq_id"],
                                                                   start_1,
                                                                   end_1
                                                                   );
        }
        j2_right_is_sequence = reverse_complement(j2_right_is_sequence);
        
        // believe the direction if the sequences are different
        j2_is_ambiguous = (j2_left_is_sequence == j2_right_is_sequence);
        
        if (verbose) {
          cout << "J2 LEFT : " << j2_left_is_sequence << endl;
          cout << "J2 RIGHT: " << j2_right_is_sequence << endl;
          
          //cout << "J1 IS matched length " << j1_is_overlap_length << ": " << j1_is_seq_matched << endl;
          //cout << "J2 IS matched length " << j2_is_overlap_length << ": " << j2_is_seq_matched << endl;
        }
				
				// if the matched IS element sequences are the same then the direction is AMBIGUOUS
				int32_t is_strand = 0;
				if (j1_is_ambiguous && j2_is_ambiguous)
				{
					if (verbose) cout << "AMBIGUOUS strand for mobile element insertion" << endl;
				}
				else if (j1_is_ambiguous)
				{
					is_strand = is2_strand;
				}
				else if (j2_is_ambiguous)
				{
					is_strand = is1_strand;
				}
				else // neither is ambiguous and the strands don't agree (this is not a simple IS insertion)
				{
					if (is1_strand != is2_strand) continue;
          is_strand = is1_strand;
				}
				mut["strand"] = s(is_strand);
        
				////
				//// We are still not checking for a case where one junction side extends far enough to uniquely define the
				//// side of the IS, but the other side does not (giving it the wrong strand).
				////
        
				// Finally, do this AFTER checking for the IS-matched sequences...
				// side_1 of the junction may be the left side, rather than the right side of the insertion, if so we need
        // to swap coords (but not reverse complement anything
				if (uc1_strand == +1)
				{
					if (verbose) cout << "reverse right and left" << endl;
          
          swap(mut["_ins_start"], mut["_ins_end"]);
          swap(mut["_del_start"], mut["_del_end"]);          
				}
        
        
				// only transfer the hidden _keys to normal keys that will be printed if they are different from 0
        if (mut.entry_exists("_del_start") && (mut["_del_start"] != "0")) mut["del_start"] = mut["_del_start"];
        if (mut.entry_exists("_del_end")   && (mut["_del_end"] != "0"))   mut["del_end"] = mut["_del_end"];
        
        if (mut.entry_exists("_ins_start") && (mut["_ins_start"].length() != 0)) mut["ins_start"] = mut["_ins_start"];
        if (mut.entry_exists("_ins_end")   && (mut["_ins_end"].length() != 0))   mut["ins_end"] = mut["_ins_end"];
        
				if (verbose)
					cout << mut["_gap_left"] << " :: " << mut["_gap_right"] << endl;
        
        // print out everything
        if (verbose)
        {
          cout << "== J1 ==" << endl << j1 << endl;
          for(map<string,string>::iterator it=j1.begin(); it!=j1.end(); it++)
          {
            cout << it->first << " = " << it->second << endl; 
          }
          
          cout << "== J2 ==" << endl;
          for(map<string,string>::iterator it=j2.begin(); it!=j2.end(); it++)
          {
            cout << it->first << " = " << it->second << endl; 
          }
          
          cout << "== Mut ==" << endl;
          for(map<string,string>::iterator it=mut.begin(); it!=mut.end(); it++)
          {
            cout << it->first << " = " << it->second << endl; 
          }
        }
        
        // @JEB 08-06-13 
        // Reassign read counts with required overlap to avoid counting reads that go into the
        // target site duplication from counting against the IS element (giving a non-100% value).
        // This value must be positive...
        
        int32_t duplication_require_overlap = max(n(mut["duplication_size"]), 0);
        
        // Snapshot before recounting, so the consensus-mode rejection path below can put the
        // entries back by assignment instead of running the whole pileup a second time to undo
        // itself. Recounting is not free: each call re-fetches every read overlapping three
        // windows across two BAMs.
        cDiffEntry j1_before_offset(j1);
        cDiffEntry j2_before_offset(j2);

        if (verbose) cerr << "Before 1:" << endl << j1 << endl;
        j1["read_count_offset"] = to_string(duplication_require_overlap);
        assign_one_junction_read_counts(settings, summary, j1, reference_jrc, junction_jrc);
        if (verbose) cerr << "After 1:" << endl << j1 << endl;
        
        if (verbose) cerr << "Before 2:" << endl << j2 << endl;
        j2["read_count_offset"] = to_string(duplication_require_overlap);
        assign_one_junction_read_counts(settings, summary, j2, reference_jrc, junction_jrc);
        if (verbose) cerr << "After 2:" << endl << j2 << endl;
        
        if (!settings.polymorphism_prediction) { // consensus mode
          // at this point the prediction type (CONSENSUS/POLYMORPHISM) should be honored
          // in determining whether to include this mutation.
          // Both junctions must be consensus. This previously tested j1 twice and never looked
          // at j2, so a MOB whose second junction was not consensus was accepted regardless.
          if ( (j1[PREDICTION]!="consensus") || (j2[PREDICTION]!="consensus") ) {
            
            // Restore the pre-offset entries. This used to re-run the counting to undo itself.
            j1 = j1_before_offset;
            j2 = j2_before_offset;
            continue;
          }
          
        } else { // polymorphism mode
          // @JEB 01-04-13 updated 09-22-17
          // Calculate a frequency for the mobile element insertion from the reads supporting the new and old junctions on each side
          
          // ref_read_count_1 is the total reads supporting either old junction (side 1/2) in the reference normalized by the number of sides
          // new_read_count_1 a1 is total counts supporting old junctions (added together)
          // function returns false if it cannot determine the counts for/against, which happens when both ref junctions are in repeats
          double new_read_count_1, total_read_count_1;
          bool j1_has_ref_reads = gd.read_counts_for_entry(j1, new_read_count_1, total_read_count_1);
          
          double new_read_count_2, total_read_count_2;
          bool j2_has_ref_reads = gd.read_counts_for_entry(j2, new_read_count_2, total_read_count_2);

          double frequency;
          if (j1_has_ref_reads || j2_has_ref_reads) {
            frequency = (new_read_count_1 + new_read_count_2) / (total_read_count_1 + total_read_count_2);
            mut[FREQUENCY] = formatted_double(frequency, settings.polymorphism_precision_places, true).to_string();
          } else {
            // Can't calculate a frequency if no sides of the junction fall in unique sequence
            mut[FREQUENCY] = "NA";
          }
          
          if (mut[FREQUENCY] == "NA") {
            //Don't predict mutations that have no frequency
            continue;
          }
          
          // Determine consensus vs. polymorphism from exact (Clopper-Pearson) confidence bounds on
          // the combined read counts, matching how RA and JC evidence are classified: the lower
          // bound gates "is this a real variant at all", the upper bound gates "is it fixed rather
          // than polymorphic". Testing the high side with the lower bound would require
          // ln(alpha)/ln(cutoff) reads even at 100% frequency and would drop real mutations for
          // want of depth.
          double combined_new = new_read_count_1 + new_read_count_2;
          double combined_total = total_read_count_1 + total_read_count_2;
          double freq_lower = binomial_frequency_lower_bound(combined_new, combined_total);
          double freq_upper = binomial_frequency_upper_bound(combined_new, combined_total);

          if ((settings.polymorphism_frequency_cutoff > 0.0)
              && (freq_lower < settings.polymorphism_frequency_cutoff)) {
            mut.add_reject_reason("FREQUENCY_CUTOFF");
            // @JEB 08-08-13 we might want to keep the mutation as rejected. This discards completely.
            continue;
          }
          // Consensus mode tests the frequency estimate itself, as for RA and JC evidence.
          const double consensus_test_frequency = settings.polymorphism_prediction ? freq_upper : frequency;
          if ((settings.consensus_frequency_cutoff > 0.0)
              && (consensus_test_frequency >= settings.consensus_frequency_cutoff)) {
            mut[FREQUENCY] = "1";
          } else if (!settings.polymorphism_prediction) {
            // Consensus mode reports only fixed differences; an intermediate frequency it cannot
            // call fixed is still not a consensus mutation.
            mut.add_reject_reason("FREQUENCY_CUTOFF");
            continue;
          }
        }
        
        // @JEB 12-22-12
        // Add link to missing coverage evidence that corresponds to the deleted region for negative overlap          
        if ( n(mut["duplication_size"]) < 0 ) {
          
          for(diff_entry_list_t::iterator mc_it = mc.begin(); mc_it != mc.end(); mc_it++) {
            cDiffEntry& mc_item = **mc_it;
            
            if  (  ( mc_item[SEQ_ID] == mut[SEQ_ID])
                 && ( n(mc_item[START]) == n(mut[POSITION]) ) 
                 && ( -n(mut["duplication_size"]) == n(mc_item[END]) - n(mc_item[START]) + 1)
                 )
            {
              mut._evidence.push_back(mc_item._id);
              mc.erase(mc_it);
              break; // If you don't break here, you may be past the end of the array
            }
          }
          
        }
        
        // Remove the two JC evidence items that we used from the list.
        // --> be sure to remove JC2 first so we don't invalidate JC1
        diff_entry_list_t::iterator jc2_it(jc1_it);
        do  {
          ASSERT(jc2_it != jc.end(), "Could not find 2nd junction used to predict MOB.");
          jc2_it++;
        } while (**jc2_it != j2);
          
        jc.erase(jc2_it);
        jc1_it = jc.erase(jc1_it); // iterator is now past element erased
        jc1_erased = true; // this tells us to not increment the iterator
        
				gd.add(mut);
				break; // next JC1
			}
      
      // because this is a list, we only advance if we didn't delete the current entry
      if (!jc1_erased) jc1_it++;
		}

    // @JEB 2019-11-29
    // We need to assign "unique=X" tags when the same MOB mutations are predicted
    // because two IS element copies can have the same name but different sequences
    // and these two copies can insert in the exact same way!
    
    diff_entry_list_t mobs_to_add_ids;
    diff_entry_list_t mobs = gd.get_list(make_vector<gd_entry_type>(MOB));
    
    diff_entry_list_t::iterator it2;
    for (diff_entry_list_t::iterator it1 = mobs.begin(); it1 != mobs.end(); it1++) {
      
      it2 = it1;
      it2++;
      
      if ((it2 != mobs.end()) && (**it1 == **it2)) {
        mobs_to_add_ids.push_back(*it2);
      }
    }

    // Now give them unique IDs that are numbered
    uint32_t mob_id = 1;
    for (diff_entry_list_t::iterator it = mobs_to_add_ids.begin(); it != mobs_to_add_ids.end(); it++) {
      cDiffEntry & de = **it;
      de["unique"] = "mob" + to_string(mob_id);
      mob_id++;
    }
    
  }
  
  // Deletions between two homologous copies of a sequence -- paralogous genes, an rRNA operon, any
  // repeat that is not an annotated repeat_region -- leave NO split-read junction: a read crossing the
  // breakpoint aligns just as well to either copy, so there is nothing for candidate-junction
  // identification to find. predictMCplusJCtoDEL therefore drops them (its case (2) requires annotated
  // repeats and everything else requires a JC), and the mutation is lost even though the coverage
  // evidence is unambiguous.
  //
  // What survives such a deletion is a single HYBRID copy: the left copy up to the crossover, the right
  // copy after it. Every step below follows from that. The register d (which is also the deletion size)
  // is the offset that aligns the two copies, and it can be read straight off the reference sequence,
  // seeded by the MC boundaries. The crossover is then the one place where the reads stop showing the
  // left copy's bases and start showing the right copy's, measured at the columns where the two copies
  // actually differ. See homologous_deletion.h for why pooling the two copies' piles recovers that
  // series at full depth, and why the reads carrying it are invisible as RA evidence.
  //
  // A discordant pair, when the library is paired and one is present, gives a better seed than the MC
  // boundaries and is worth recording as evidence -- but it is not required, and nothing else here
  // depends on it.
  void MutationPredictor::predictMCtoDELbyHomology(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                                   diff_entry_list_t& mc, diff_entry_list_t& dp, diff_entry_list_t& ra)
  {
    if (!settings.predict_homologous_deletions) return;
    if (mc.empty()) return;

    int32_t read_length = static_cast<int32_t>(summary.sequence_conversion.read_length_avg + 0.5);
    if (read_length <= 0) return;

    // A DP side is placed at the innermost aligned end of its supporting pairs and an MC boundary is
    // where coverage falls off, so against a homologous boundary they disagree by up to about one read.
    const int32_t kMCtoDPSlop = read_length;

    // Window for measuring whether a candidate register really is a homologous alignment. Deliberately
    // narrow and NOT scaled by read length: at +/-75 the true register scores 0.95-0.98 on the REL606
    // colanic-acid deletion while the best wrong one scores 0.40, and widening it runs the measurement
    // off the end of the homologous block into unrelated sequence (at +/-150 one of these MCs, whose
    // boundary sits only 50 bp inside the block, drops to 0.80 and would be rejected).
    const int32_t kRegisterWindow = 75;

    // The MC boundaries can be wrong by as much as the homologous block is long, because that is the
    // stretch over which redundancy suppresses unique coverage. The worst real case seen is 1181 bp;
    // this leaves room for blocks up to rRNA-operon scale. Scoring one register is ~300 byte
    // comparisons, so a scan this wide is still only single-digit milliseconds per MC.
    const int32_t kRegisterSearchHalfWidth = max(2 * read_length, 5000);

    // A high identity on its own means nothing between paralogs that are identical in long stretches
    // everywhere; what marks the true register is that nothing else comes close. Note this deliberately
    // does NOT use settings.consensus_frequency_cutoff, which the user can lower.
    const double kMinRegisterIdentity = 0.85;
    const double kMinRegisterMargin = 0.25;
    const int32_t kRegisterMarginExclusion = 2 * read_length;

    const int32_t kBlockStep = 50;
    const double kBlockIdentity = 0.80;
    const int32_t kBlockMaxExtent = 20000;
    // Anything a single read can span is a junction, and belongs to predictMCplusJCtoDEL.
    const int32_t kMinBlockLength = max(read_length, 50);

    // The false-positive gate. Under the deletion hypothesis only one copy exists in the sample and a
    // column reads ~1.0; with both copies still present it reads ~0.5.
    const double kMinAlleleFraction = 0.80;
    // Two calls could come from a single mismapped pile; three spanning more than the typical distance
    // between discriminating columns could not.
    const int32_t kMinColumnsEachSide = 3;
    const double kMinReadConsistency = 0.90;

    // The reads that carry this signal are exactly the ones base calling discards as redundant, so the
    // BAM is the primary source. RA evidence can still bracket the crossover when the reads happened to
    // place uniquely, which is the only thing available to callers that have no BAM at all (gdtools).
    bool have_bam = file_exists(settings.reference_bam_file_name.c_str())
                 && file_exists(settings.reference_fasta_file_name.c_str());
    homology_base_counter* counter = NULL;

    // Observed base per position, for every RA that called something different from the reference. At a
    // deletion between near-identical copies these are not mutations at all: they are the surviving
    // hybrid showing the OTHER copy's base where reads mapped to this one, which is exactly the signal
    // that locates the crossover.
    map<string, map<int32_t, string> > ra_base;
    for (diff_entry_list_t::iterator it = ra.begin(); it != ra.end(); it++) {
      cDiffEntry& r = **it;
      if (!r.entry_exists(NEW_BASE) || !r.entry_exists(SEQ_ID) || !r.entry_exists(POSITION)) continue;
      if (r[NEW_BASE].size() != 1) continue;          // only substitutions are informative here
      if (r.entry_exists(INSERT_POSITION) && (n(r[INSERT_POSITION]) != 0)) continue;
      // Only FIXED differences say anything about which copy the hybrid inherited. In polymorphism mode
      // the same list also carries variants at any frequency down to polymorphism_frequency_cutoff, and
      // a minority allele that happens to match the other copy would place the crossover wherever it
      // sits. Require consensus support, the same bar used to call a base at all.
      if (r.entry_exists(FREQUENCY)
          && (from_string<double>(r[FREQUENCY]) < settings.consensus_frequency_cutoff)) continue;
      ra_base[r[SEQ_ID]][n(r[POSITION])] = r[NEW_BASE];
    }

    for (diff_entry_list_t::iterator mc_it = mc.begin(); mc_it != mc.end(); mc_it++) {
      cDiffEntry& mc_item = **mc_it;
      const string& seq_id = mc_item[SEQ_ID];
      int32_t mc_start = n(mc_item["start"]), mc_end = n(mc_item["end"]);

      // --- find a DP with deletion geometry at these boundaries -------------------------------------
      // side_1 strand -1 keeps the flank at coords <= p (the left flank survives); side_2 strand +1
      // keeps coords >= p (the right flank survives). That is a deletion of what lies between them.
      cDiffEntry* dp_item = NULL;
      for (diff_entry_list_t::iterator dp_it = dp.begin(); dp_it != dp.end(); dp_it++) {
        cDiffEntry& d = **dp_it;
        if (d.entry_exists(REJECT)) continue;
        if (d[SIDE_1_SEQ_ID] != seq_id || d[SIDE_2_SEQ_ID] != seq_id) continue;
        if (n(d[SIDE_1_STRAND]) != -1 || n(d[SIDE_2_STRAND]) != +1) continue;
        if (abs(n(d[SIDE_1_POSITION]) - mc_start) > kMCtoDPSlop) continue;
        if (abs(n(d[SIDE_2_POSITION]) - mc_end) > kMCtoDPSlop) continue;
        dp_item = &d;
        break;
      }

      cAnnotatedSequence& seq = ref_seq_info[seq_id];
      int32_t seq_len = static_cast<int32_t>(seq.m_length);

      // --- find the homologous register ---------------------------------------------------------------
      // The deletion joins x to x + d, so the two copies are the same sequence offset by d. That is a
      // property of the reference alone, and the MC gives a seed good to a few hundred bases -- a DP,
      // when there is one, gives a better one. Neither the MC boundaries nor the longest run of
      // identical bases IS the answer: coverage falls off gradually through homology, and between two
      // 95%-identical paralogs long identity runs are everywhere, most of them nowhere near the
      // crossover. What identifies the register is that nothing else comes close to it.
      int32_t d_seed = mc_end - mc_start + 1;
      if (dp_item != NULL)
        d_seed = n((*dp_item)[SIDE_2_POSITION]) - n((*dp_item)[SIDE_1_POSITION]);
      if (d_seed <= 0) continue;

      double best_identity = 0.0, runner_up_identity = 0.0;
      int32_t best_d = find_homologous_register(seq, mc_start, mc_end, d_seed,
                                                kRegisterSearchHalfWidth, kRegisterWindow,
                                                kMinRegisterIdentity, kMinRegisterMargin,
                                                kRegisterMarginExclusion,
                                                best_identity, runner_up_identity);
      if (best_d == 0) continue;

      // --- measure the homologous block ---------------------------------------------------------------
      // Either MC boundary may have fallen outside the block, so grow from both and keep the better.
      int32_t block_start = 0, block_end = 0;
      homologous_block_extent(seq, best_d, mc_start, kBlockStep, kBlockIdentity, kBlockMaxExtent,
                              block_start, block_end);
      {
        int32_t alt_start = 0, alt_end = 0;
        homologous_block_extent(seq, best_d, mc_end - best_d, kBlockStep, kBlockIdentity, kBlockMaxExtent,
                                alt_start, alt_end);
        if ((alt_end - alt_start) > (block_end - block_start)) {
          block_start = alt_start; block_end = alt_end;
        }
      }
      int32_t block_length = block_end - block_start + 1;
      if (block_length < kMinBlockLength) continue;
      if ((block_start < 1) || (block_end + best_d > seq_len)) continue;
      // The two copies have to be separate stretches of the genome. If they overlap, this is a tandem
      // array rather than a pair of copies, the block and its image are the same reference positions,
      // and pooling them would count the same reads twice. Tandem repeats are handled elsewhere.
      if (best_d < block_length) continue;

      // The MC boundaries can only be wrong by as much as the block is long -- that is the stretch over
      // which redundancy suppresses unique coverage -- plus about a read at each end.
      if (abs(d_seed - best_d) > block_length + 2 * read_length) continue;

      vector<int32_t> positions;
      discriminating_positions(seq, best_d, block_start, block_end, positions);
      if (positions.empty()) continue;

      // --- read out which copy the hybrid carries at each discriminating column ------------------------
      homology_columns_t columns;
      int32_t last_left = 0, first_right = 0, n_left = 0, n_right = 0, n_violations = 0;
      bool found = false;

      if (have_bam) {
        if (counter == NULL)
          counter = new homology_base_counter(settings.reference_bam_file_name,
                                              settings.reference_fasta_file_name,
                                              settings.base_quality_cutoff);

        set<int32_t> left_positions, right_positions;
        for (size_t i = 0; i < positions.size(); i++) {
          left_positions.insert(positions[i]);
          right_positions.insert(positions[i] + best_d);
        }

        counter->clear();
        counter->set_read_recording(left_positions, 0);
        counter->count_region(seq_id, block_start, block_end);
        counter->set_read_recording(right_positions, best_d);
        counter->count_region(seq_id, block_start + best_d, block_end + best_d);

        // Scale the per-column floor to the run's own depth, so this works at 10x and at 100x. The
        // surviving flank contributes essentially full coverage to whichever side of the flip a column
        // falls on; well below a fifth of average there is noise or mismapping, not the hybrid.
        uint32_t min_column_coverage = 3;
        CoverageSummaries::const_iterator cov = summary.unique_coverage.find(seq_id);
        if (cov != summary.unique_coverage.end())
          min_column_coverage = max(min_column_coverage,
                                    static_cast<uint32_t>(0.20 * cov->second.average));

        build_homology_columns(seq, best_d, positions, counter->tallies(),
                               min_column_coverage, kMinAlleleFraction, columns);

        // A real crossover is a perfect step. Allow one column of slop for an error or a homopolymer
        // artifact, and 5% once the block is long enough for that to be the looser bound.
        int32_t n_called = 0;
        for (size_t i = 0; i < columns.size(); i++)
          if (columns[i].call != 0) n_called++;

        found = find_crossover_interval(columns, kMinColumnsEachSide,
                                        max(1, static_cast<int32_t>(0.05 * n_called)),
                                        last_left, first_right, n_left, n_right, n_violations);

        // A read that shows the right copy's allele and then the left copy's further along cannot have
        // come from the hybrid. If that keeps happening, whatever is here is not one clean crossover.
        if (found) {
          int32_t informative_reads = 0;
          double consistency = read_allele_consistency(seq, best_d, counter->read_alleles(),
                                                       informative_reads);
          if (consistency < kMinReadConsistency) found = false;
        }
      }

      // Reads that placed uniquely still leave RA evidence, which is all a caller with no BAM has, and
      // it can bracket the crossover from a handful of calls. That is a much thinner basis than the
      // columns above, so only lean on it when there is no BAM to consult, or when a discordant pair
      // has independently confirmed the deletion geometry.
      if (!found && (!have_bam || (dp_item != NULL))) {
        map<string, map<int32_t, string> >::const_iterator rb = ra_base.find(seq_id);
        if (rb == ra_base.end()) continue;
        build_homology_columns_from_ra(seq, best_d, positions, rb->second, columns);
        found = find_crossover_interval(columns, 1, 0,
                                        last_left, first_right, n_left, n_right, n_violations);
      }
      if (!found) continue;

      // The crossover lies in (last_left, first_right]; every position in there yields identical
      // sequence, so the START is ambiguous by that much while the SIZE is exact -- both endpoints
      // slide together. Emit the rightmost consistent start, matching the right-shift convention
      // normalize_to_sequence() applies to DEL, which is also the one choice in that interval that
      // does not need to be qualified.
      int32_t position = first_right;
      if ((position < 1) || (position + best_d - 1 > seq_len)) continue;

      vector<string> evidence_ids = make_vector<string>(mc_item._id);
      if (dp_item != NULL) evidence_ids.push_back(dp_item->_id);

      gd.add(make_homologous_deletion(seq, position, best_d, evidence_ids,
                                      settings.polymorphism_prediction));
      mc_it = mc.erase(mc_it);
      mc_it--;
    }

    if (counter != NULL) delete counter;
  }

  void MutationPredictor::predictJCtoINSorSUBorDEL(Settings& settings, Summary& summary, cGenomeDiff& gd, diff_entry_list_t& jc, diff_entry_list_t& mc, bool use_redundant_sides)
  {
    (void)summary;
    (void)mc;
    bool verbose = false;
    
    // variables pulled from the summary
    // JEB 2022-11-19 changed to use kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation below
    // int32_t read_length_avg = static_cast<int32_t>(summary.sequence_conversion.read_length_avg);
    
    // @JEB 03-09-2014 Changed this section to produce INS and DEL instead of AMP,
    //                 when the mutation size is less than or equal to threshold in settings. 
		///
    for(diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); jc_it++) //JC
		{
			cDiffEntry& j = **jc_it;
      
      if (verbose) {
        cout << j.as_string() << endl;
      }
      //cout << j["side_1_seq_id"] << " " << j["side_2_seq_id"] << endl;
      //cout << j["side_1_strand"] << " " << j["side_2_strand"] << endl;
      
      // must be on same sequence
      if ((j["side_1_seq_id"] != j["side_2_seq_id"]))
        continue;
      
      // must be in same orientation (implies strands are opposite)
      int32_t side_1_strand = n(j["side_1_strand"]);
      int32_t side_2_strand = n(j["side_2_strand"]);
      
      // to be safe about making predictions, neither can be ambiguous, unless we're in the pass
      // when we check for ignoring indels
      // (A junction that joins the two ends of a circular sequence is not ambiguous in the way that
      // matters here even if a side is redundant, because the origin lies inside a repeat. Of that
      // side's equal placements this is the one that needs no rearrangement: prepare_junctions()
      // moves the side there when the aligner reported another copy, and when it reported this
      // one there was nothing to move -- so this asks where the junction IS, not whether it was
      // moved.)
      const bool at_origin = junction_joins_origin(j, kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation);
      if (!use_redundant_sides && !at_origin) {
        if ( (n(j["side_1_redundant"]) == 1) || (n(j["side_2_redundant"]) == 1) )
          continue;
      }
      
      if (side_1_strand == side_2_strand)
				continue;
      
			string seq_id = j["side_1_seq_id"];
      int32_t side_1_position = n(j["side_1_position"]);
      int32_t side_2_position = n(j["side_2_position"]);
      
			// We can assume that the lower coordinate will be first since this is NOT a deletion
			// (which would be handled above)
      // By this point any positive overlap should have been resolved.
			ASSERT(n(j["overlap"]) <= 0, "Non-zero overlap in junction when predicting INS/SUB.");
      
			// mutation will always be after this position
			// Special case of circular chromosome
			const cAnnotatedSequence& this_ref_seq = ref_seq_info[ref_seq_info.seq_id_to_index(j["side_2_seq_id"])];
			const int32_t seq_length = static_cast<int32_t>(this_ref_seq.m_length);
			// Only where the sequence is declared circular. On a sequence marked linear, a junction
			// joining its two ends is not an artifact of the coordinate system: it is evidence that
			// the molecule is circular (or circularly permuted) after all, and it stays visible as
			// unassigned junction evidence, like the discordant-pair item for the same breakpoint.
			if ( this_ref_seq.is_circular() && (side_1_position == 1) && (side_2_position == seq_length) && !j.entry_exists("unique_read_sequence") )
			{
				j[IGNORE] = "CIRCULAR_CHROMOSOME";
				continue;
			}

      // A junction that joins the two ends of a circular sequence but is NOT flush to both of them
      // (or carries unique read sequence) is a small mutation sitting on the origin, e.g.
      //
      //   CM189243 1 +1 / CM189243 5056683 -1   (length 5056684, resolved from a 1-bp overlap)
      //
      // is the deletion of one T from the TTT run made by the last base and the first two. Read as
      // an ordinary within-sequence junction it looks like a tandem duplication of the entire
      // chromosome, which the size cutoff below throws away, leaving the JC unassigned -- neither a
      // mutation nor CIRCULAR_CHROMOSOME. predictMCplusJCtoDEL's case (4) covers the same geometry
      // but needs missing coverage on each non-flush end, which a deletion this short never has.
      // Coordinates follow case (4): the mutation starts after the high side and runs past the end.
      {
        const bool side_1_is_low = (side_1_position <= side_2_position);
        const int32_t low_position = side_1_is_low ? side_1_position : side_2_position;
        const int32_t high_position = side_1_is_low ? side_2_position : side_1_position;
        const int32_t low_strand = side_1_is_low ? side_1_strand : side_2_strand;
        const int32_t origin_size = (low_position - 1) + (seq_length - high_position);
        const int32_t within_size = high_position - low_position + 1;

        // The junction alone cannot tell a deletion across the origin from a duplication of
        // everything else, so take whichever is the smaller event.
        if ( this_ref_seq.is_circular() && (low_strand == +1)
            && (origin_size <= kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation)
            && (origin_size < within_size) )
        {
          cDiffEntry mut;
          mut._evidence = make_vector<string>(j._id);

          string new_seq;
          if (j.entry_exists("unique_read_sequence")) {
            new_seq = j["unique_read_sequence"];
            // Same convention as below: decided by the strand of the ORIGINAL side 1
            if (side_1_strand == 1) new_seq = reverse_complement(new_seq);
          }

          int32_t position = high_position + 1;
          if (position > seq_length) position -= seq_length;

          if (origin_size == 0) {
            // Flush to both ends, so there must be unique read sequence: inserted at the origin
            mut._type = INS;
            mut
            ("seq_id", seq_id)
            ("position", s(seq_length))
            ("new_seq", new_seq)
            ;
          } else if (new_seq.empty()) {
            mut._type = DEL;
            mut
            ("seq_id", seq_id)
            ("position", s(position))
            ("size", s(origin_size))
            ;
          } else {
            mut._type = SUB;
            mut
            ("seq_id", seq_id)
            ("position", s(position))
            ("size", s(origin_size))
            ("new_seq", new_seq)
            ;
          }

          // Neither side of a junction on the origin has countable reference reads (they would
          // have to run off the end of the sequence), so its frequency is NA. Like case (4),
          // report the mutation at 1 rather than propagating that.
          if (settings.polymorphism_prediction) {
            string frequency = j.mutation_frequency();
            mut[FREQUENCY] = ((frequency == "NA") || frequency.empty()) ? "1" : frequency;
          }

          gd.add(mut);
          continue;
        }
      }
      
      // If we are predicting a very big insertion (longer than read length), 
      // it is likely spurious. Require other evidence to convert to a mutation.
      
      // Decide whether we are reverse complementing unique sequence
      // based on the original left side coords!! -- before swap below.
      bool reverse_complement_unique_sequence = (side_1_strand == 1);
      
      // * We change everything here so that the side with the lower coordinate is first
      // Due to overlap resolution, this can change from the time when we sorted this way... *Ugh* .. so we fix it here.
      if (side_2_position < side_1_position) {
        swap(side_1_position, side_2_position);
        swap(side_1_strand, side_2_strand);
      }
      int32_t size = side_2_position - side_1_position + 1;
      
      // This implies a deletion, and not counting the endpoint nucleotides (hence -1 instead of +1)
      // Note that this is a negative number!
      if (side_1_strand == -1 )
        size = side_1_position - side_2_position + 1;
      
      // Insertion or deletion must be smaller than this setting to be predicted by this evidence alone.
      // @JEB 2022-11-19 changed from being dependent on read length to this constant
      if (abs(size) > kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation)
        continue;
      
      // At this point, we have committed to adding a mutation...
      cDiffEntry mut;
      mut._evidence = make_vector<string>(j._id);
    
      if (size < 0) // this is a deletion!
      {

        if (!j.entry_exists("unique_read_sequence"))
        {    
          //'DEL' if there is no read-only sequence
          //
          // Example (reverse_complement = false)
          //   REL606 2103888 -1 REL606 2103911 1
          //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 22
          //   Output
          //     DEL . . REL606 2103889 22
          //
          // Example (reverse_complement = true)
          //   REL606 2103911 1 REL606 2103888 -1 
          //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 22
          //   Output
          //     DEL . . REL606 2103889 22
          
          mut._type = DEL;
          
          mut
          ("seq_id", seq_id)
          ("position", s(side_1_position+1))
          ("size", s(-size))
          ;
        }
        else {
          //'SUB' = deletion with some unique sequence inserted in its place
          //
          // Example (reverse_complement = false)
          //   REL606 2103888 -1 REL606 2103911 1 unique_read_sequence=TTTTT
          //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 22
          //   Output
          //     SUB . . REL606 2103889 22 TTTTT
          //
          // Example (reverse_complement = true)
          //   REL606 2103911 1 REL606 2103888 -1 REL606 unique_read_sequence=AAAAA
          //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 22
          //   Output
          //     SUB . . REL606 2103889 22 TTTTT
          
          mut._type = SUB;
          string new_seq = j["unique_read_sequence"];  
          if (reverse_complement_unique_sequence) new_seq = reverse_complement(new_seq);
          
          mut
          ("seq_id", seq_id)
          ("position", s(side_1_position+1))
          ("size", s(-size))
          ("new_seq", new_seq)
          ;
        }
      } 

      else // (size >= 0)
      {		 
        // 'INS' otherwise
        //
        // Example (reverse_complement = false)
        //   REL606 2103888 1 REL606 2103911 -1
        //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 24
        //   Output
        //     INS . . REL606 2103911 CAGCCAGCCAGCCAGCCAGCCAGC
        //
        // Example (reverse_complement_unique_sequence = true)
        //   REL606 2103888 1 REL606 2103911 -1
        //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 24
        //   Output
        //     INS . . REL606 2103911 CAGCCAGCCAGCCAGCCAGCCAGC
        //
        // Example with unique_read_sequence (reverse_complement = false)
        //   REL606 2103911 -1 REL606 2103888 1 unique_read_sequence=CAA
        //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 24
        //   Output
        //     INS . . REL606 2103911 CAA|CAGCCAGCCAGCCAGCCAGCCAGC 
        //
        // Example with unique_read_sequence (reverse_complement = true)
        //   REL606 2103888 1 REL606 2103911 -1 unique_read_sequence=TTG
        //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 24
        //   Output
        //     INS . . REL606 2103911 CAA|CAGCCAGCCAGCCAGCCAGCCAGC
        //
        // Example with unique_read_sequence 
        //   2108470	-1	REL606	2108471	1	-8	unique_read_sequence=CAGCCAGC
        //    side_1_pos, side_1_strand    side_2_pos, side_2_strand    size = 0

        
        mut._type = INS;
        
        string ins_seq;
      
        // Special case of size = 0 means that we don't add any reference sequence positions
        if (size != 0)
          ins_seq = ref_seq_info.get_sequence_1(seq_id, side_1_position, side_2_position);
      
        if (j.entry_exists("unique_read_sequence")) {
          string unique_seq = j["unique_read_sequence"];  
          if (reverse_complement_unique_sequence) unique_seq = reverse_complement(unique_seq);
          ins_seq = unique_seq + ins_seq;
        }
        
        mut		
        ("seq_id", seq_id)		
        ("position", (size != 0) ? s(side_2_position) : s(side_1_position))	
        // previously was side_2_position
        //
        // If there is a size, then we are really adding some repeated bases
        //  ===========0123
        //              123=========
        //  and we insert after position 3
        //
        //  If there was not a size, then we have completely novel sequence in between
        //
        //   ==========01
        //                 23==========
        //  and we insert after position 1
        //
        /// If there was both a size and unique sequence, then we still insert after position 3
        //   ==========0123
        //                 AB
        //                   123==========
        //
        ("new_seq", ins_seq)		
        ;		
      }
      
      // If we are in polymorphism mode, propagate the frequency from JC evidence to mutation.
      // mutation_frequency() re-applies the consensus snap: evidence keeps its fitted estimate in
      // [frequency] and records the call in [prediction], while a mutation reports a consensus
      // junction as exactly 1.
      if (settings.polymorphism_prediction)
        mut[FREQUENCY] = j.mutation_frequency();
      
      // Finally, add it
      gd.add(mut);
		}

  }
  
  void MutationPredictor::predictRAtoSNPorDELorINSorSUB(Settings& settings, Summary& summary, cGenomeDiff& gd, diff_entry_list_t& ra, diff_entry_list_t& mc)
  {
    (void)summary;
    (void)mc;
    bool verbose = false;
    
		///
		// Ignore RA that overlap DEL, MC unless they are user
		// They are due to low spurious coverage in deleted regions or replicate bases changed!
		///
    
    vector<gd_entry_type> del_types = make_vector<gd_entry_type>(DEL)(INS)(SUB);
    diff_entry_list_t del = gd.get_list(del_types);
    
    // Don't add deleted flags if we are in targeted sequencing mode
    if (!settings.targeted_sequencing) {
      
      for(diff_entry_list_t::iterator ra_it = ra.begin(); ra_it != ra.end(); ra_it++) //RA
      {
        cDiffEntry& ra_item = **ra_it;
        
        bool next_ra = false;
        
        // don't remove these, no matter what!
        if (ra_item.entry_exists(USER_DEFINED))
          continue;
        
        for(diff_entry_list_t::iterator del_it = del.begin(); del_it != del.end(); del_it++) //DEL
        {
          cDiffEntry& del_item = **del_it;
          
          if (ra_item.located_within(del_item))
          {
            ra_item["deleted"] = "1";
            next_ra = true;
            break;
          }
        }
        if (next_ra) continue;
        
        // @JEB Unless an option is supplied, mark anything that overlaps MC as 'deleted' so it will be ignored
        if (!settings.call_mutations_overlapping_missing_coverage) {
          for(diff_entry_list_t::iterator mc_it = mc.begin(); mc_it != mc.end(); mc_it++) //MC
          {
            cDiffEntry& mc_item = **mc_it;
            
            if (ra_item.located_within(mc_item))
            {
              ra_item["deleted"] = "1";
              break;
            }
          }
        }
        
      }
    }
    
		ra.sort(MutationPredictor::sort_by_pos);

    ///
    // Read linkage (LN): which adjacent RA columns the pileup found to sit in the same reads.
    //
    // In polymorphism mode a usable LN takes its columns over from the per-column join below:
    // every haplotype the LN calls (haplotype_predictions) becomes one mutation carrying that
    // haplotype's fitted frequency, so an A-only lineage and an AC lineage at one site are
    // reported as INS A and INS AC rather than as one column's frequency and a nested second
    // insertion. An LN names its columns by coordinate, not by RA id (ids are reassigned when the
    // evidence files are merged). It is usable only if EVERY column of its span survived as an RA
    // in this list -- one column rejected for strand bias, coverage or a homopolymer voids it --
    // and at least one haplotype is called. A user-defined RA column counts as present, and is
    // ALSO still reported on its own below, as user evidence always is.
    //
    // In consensus mode (LN exists there only under --realign all) the same takeover applies, but
    // only a haplotype called CONSENSUS counts and becomes a mutation, as only a consensus column
    // does below; an LN with no consensus haplotype is set aside and its columns fall through to
    // the per-column join, so a run whose refined fit is not a majority never silences columns
    // that pass on their own.
    ///
    struct usable_linkage {
      diff_entry_ptr_t ln;
      vector<diff_entry_ptr_t> span;      //!< the RA of each column, in order
      vector<string> haplotypes;          //!< allele strings, [0] = reference
      vector<string> predictions;         //!< per haplotype: consensus / polymorphism / none ("" for [0])
      vector<string> frequencies;         //!< per haplotype fitted frequency, as written
    };
    vector<usable_linkage> linkages;
    set<string> consumed_columns;                  // "seq_id:position.insert_position" taken over by an LN
    // A haplotype call that lets its LN take over, and is reported as a mutation.
    const string ln_called_prediction = settings.polymorphism_prediction ? "" : "consensus";   // "" = any call
    if (settings.polymorphism_prediction || settings.realign_all()) {
      map<string, diff_entry_ptr_t> ra_by_column;
      for (diff_entry_list_t::iterator ra_it = ra.begin(); ra_it != ra.end(); ra_it++) {
        cDiffEntry& item = **ra_it;
        if (!item.entry_exists(USER_DEFINED) && (item.entry_exists("reject") || item.entry_exists("deleted"))) continue;
        ra_by_column[item[SEQ_ID] + ":" + item[POSITION] + "." + item[INSERT_POSITION]] = *ra_it;
      }

      // "<hap>:<value>,<hap>:<value>" -> parallel name and value lists.
      struct hap_list {
        static void parse(const string& s, vector<string>& names, vector<string>& values) {
          names.clear(); values.clear();
          if (s.empty()) return;
          vector<string> items = split(s, ",");
          for (size_t k = 0; k < items.size(); k++) {
            size_t colon = items[k].rfind(':');
            if (colon == string::npos) continue;
            names.push_back(items[k].substr(0, colon));
            values.push_back(items[k].substr(colon + 1));
          }
        }
      };

      diff_entry_list_t ln_list = gd.get_list(make_vector<gd_entry_type>(LN));
      for (diff_entry_list_t::iterator ln_it = ln_list.begin(); ln_it != ln_list.end(); ln_it++) {
        cDiffEntry& ln = **ln_it;

        // A nearby-pair LN is informational only. It was written before either run's columns were
        // classified, so mark it rejected when the first column of either run did not survive as
        // an RA: a cis/trans reading between two rejected columns is noise, not evidence.
        if (ln.entry_exists(LN_CONTIGUOUS) && (ln[LN_CONTIGUOUS] == "0")) {
          if (!ra_by_column.count(ln[SEQ_ID] + ":" + ln[POSITION] + "." + ln[INSERT_POSITION])
              || !ra_by_column.count(ln[SEQ_ID] + ":" + ln[LN_POSITION_2] + "." + ln[LN_INSERT_POSITION_2])) {
            ln["reject"] = "RA_REJECTED";
          }
          continue;
        }
        if (!ln.entry_exists(LN_CONTIGUOUS) || (ln[LN_CONTIGUOUS] != "1")) continue;

        // Walk the span column by column with the adjacency rule used below, requiring an RA at
        // each step: after insert column k comes insert column k+1 if an RA exists there, otherwise
        // the next position's base column.
        const string seq_id = ln[SEQ_ID];
        int32_t position = from_string<int32_t>(ln[POSITION]);
        int32_t insert = from_string<int32_t>(ln[INSERT_POSITION]);
        const int32_t end_position = from_string<int32_t>(ln[END]);
        const int32_t end_insert = from_string<int32_t>(ln[LN_INSERT_END]);
        usable_linkage u;
        u.ln = *ln_it;
        bool usable = true;
        while (usable) {
          map<string, diff_entry_ptr_t>::iterator found = ra_by_column.find(seq_id + ":" + to_string(position) + "." + to_string(insert));
          if (found == ra_by_column.end()) { usable = false; break; }
          u.span.push_back(found->second);
          if ((position == end_position) && (insert == end_insert)) break;
          if ((position > end_position) || ((position == end_position) && (insert > end_insert))) { usable = false; break; }
          if (ra_by_column.count(seq_id + ":" + to_string(position) + "." + to_string(insert + 1))) insert++;
          else { position++; insert = 0; }
        }

        vector<string> pred_names, freq_names;
        hap_list::parse(ln.entry_exists(LN_HAPLOTYPE_PREDICTIONS) ? ln[LN_HAPLOTYPE_PREDICTIONS] : "", pred_names, u.predictions);
        hap_list::parse(ln.entry_exists(LN_HAPLOTYPE_FREQUENCIES) ? ln[LN_HAPLOTYPE_FREQUENCIES] : "", u.haplotypes, u.frequencies);
        // predictions cover haplotypes [1..]; frequencies cover [0..]. Line them up.
        u.predictions.insert(u.predictions.begin(), "");
        bool any_called = false;
        for (size_t h = 1; h < u.predictions.size(); h++) {
          if (u.predictions[h] == "none") continue;
          if (ln_called_prediction.empty() || (u.predictions[h] == ln_called_prediction)) any_called = true;
        }
        bool consistent = (u.haplotypes.size() == u.predictions.size()) && (u.haplotypes.size() >= 2)
                          && (u.haplotypes[0].size() == u.span.size());
        for (size_t h = 0; consistent && (h < u.haplotypes.size()); h++) consistent = (u.haplotypes[h].size() == u.span.size());

        if (!usable || (u.span.size() < 2) || !consistent || !any_called) {
          ln["reject"] = "RA_REJECTED";
          continue;
        }
        for (size_t k = 0; k < u.span.size(); k++) {
          consumed_columns.insert(seq_id + ":" + (*u.span[k])[POSITION] + "." + (*u.span[k])[INSERT_POSITION]);
        }
        linkages.push_back(u);
      }
    }
    
		///
		// Gather together read alignment mutations that occur next to each other
		// ...unless they are polymorphisms
		///
    
		bool first_time = true;
		cDiffEntry mut;
		vector<cDiffEntry> muts;
    
    
    for(diff_entry_list_t::iterator ra_it = ra.begin(); ra_it != ra.end(); ra_it++) //RA
    {
      cDiffEntry& item = **ra_it;
      
      ///DEBUG
      //cout << item.as_string() << endl;
      
      string ra_seq_id = item[SEQ_ID];
      int32_t ra_position = from_string<int32_t>(item[POSITION]);
      string ra_ref_base;
      if (item.entry_exists(INSERT_POSITION) && (from_string<int32_t>(item[INSERT_POSITION]) != 0)) {
        ra_ref_base = ".";
      } else {
        ra_ref_base = ref_seq_info.get_sequence_1(ra_seq_id, ra_position, ra_position);
      }
      string ra_new_base = (item[MAJOR_BASE] == ra_ref_base) ? item[MINOR_BASE] : item[MAJOR_BASE];
      
      // Whether this position was called fixed or mixed. Read from [prediction] rather than by
      // testing [frequency] against 1: evidence stores its fitted estimate there, so a fixed call
      // reads back as 0.982 rather than 1 and a frequency test would see every consensus SNP as a
      // polymorphism. The mutation built below re-snaps via mutation_frequency().
      bool ra_is_consensus = (item[PREDICTION] == "consensus");
      
      // Sometimes a SNP might be called in a deleted area because the end was wrong,
			// but it was corrected using a junction. (This catches this case.)
			if ( (!item.entry_exists(USER_DEFINED)) && (item.entry_exists("reject") || item.entry_exists("deleted")) )
			  continue;
      
      // If we are predicting mixed bases and not polymorphisms, then don't create
      // mutations for mixed frequency predictions (leave them as unassigned RA evidence)
      if (!settings.polymorphism_prediction && !ra_is_consensus) {
        continue;
      }

      // A column taken over by a usable LN is reported through the LN's haplotypes (below), unless
      // the user asked about it, in which case it is also reported on its own.
      if (!item.entry_exists(USER_DEFINED)
          && consumed_columns.count(ra_seq_id + ":" + item[POSITION] + "." + item[INSERT_POSITION])) {
        continue;
      }

			bool same = false;
			if (!first_time)
			{
        // @JEB: 2015-11-25 comments enable joining discontinguous INS evidence
        // which can lead to multiple insertions at same position+insert_position
				if ( ((mut["end"] == item["position"]) && (n(mut["insert_end"]) + 1 == n(item["insert_position"])))
						|| ((n(mut["end"]) + 1 == n(item["position"])) && (item["insert_position"] == "0")) )
					same = true;
        
        // This code is only safe if every mutation has a frequency
        if (settings.polymorphism_prediction) {
          if ( !ra_is_consensus || (mut[FREQUENCY] != "1") //don't join polymorphisms
              || (mut[SEQ_ID] != item[SEQ_ID]) )
            same = false;
        }
			}
      
			if (!same)
			{
				if (!first_time) muts.push_back(mut);
				first_time = false;
				cDiffEntry new_mut;
        new_mut._evidence = make_vector<string>(item._id);
				new_mut
        ("seq_id", item["seq_id"])
        ("position", item["position"])
        ("start", item["position"])
        ("end", item["position"])
        ("insert_start", item["insert_position"])
        ("insert_end", item["insert_position"])
        ("ref_seq", (ra_ref_base != ".") ? ra_ref_base : "")
        ("new_seq", (ra_new_base != ".") ? ra_new_base : "")
				;
        
        if (settings.polymorphism_prediction) {
          new_mut[FREQUENCY] = item.entry_exists(FREQUENCY) ? item.mutation_frequency() : "1";
        }
        if (item.entry_exists(USER_DEFINED)) new_mut["_user_defined"] = "1";
				mut = new_mut;
			}
			else
			{
				mut
        ("insert_end", item["insert_position"])
        ("end", item["position"])
				;
        mut["ref_seq"] += (ra_ref_base != ".") ? ra_ref_base : "";
				mut["new_seq"] += (ra_new_base != ".") ? ra_new_base : "";
				mut._evidence.push_back(item._id);
			}
		}
		//don't forget the last one
		if (!first_time) muts.push_back(mut);

    ///
    // One mutation per called haplotype of each usable LN. A haplotype's mutation is built from
    // the columns where its allele string differs from the reference string, split into maximal
    // adjacent groups (a haplotype that is reference at a middle column gives two mutations, as
    // the per-column join would), and typed by the same code below. A haplotype identical to a
    // user-defined mutation from the same columns is not emitted twice: the user's stays, with the
    // column's frequency as user evidence always reports, and the LN still carries the haplotype's
    // fitted frequency.
    ///
    for (size_t l = 0; l < linkages.size(); l++) {
      const usable_linkage& u = linkages[l];
      const string& ref_string = u.haplotypes[0];
      for (size_t h = 1; h < u.haplotypes.size(); h++) {
        if (u.predictions[h] == "none") continue;
        if (!ln_called_prediction.empty() && (u.predictions[h] != ln_called_prediction)) continue;
        const string& hap = u.haplotypes[h];
        const string frequency = (u.predictions[h] == "consensus") ? "1" : u.frequencies[h];

        vector<cDiffEntry> groups;
        bool open = false;
        for (size_t c = 0; c < hap.size(); c++) {
          if (hap[c] == ref_string[c]) { open = false; continue; }
          cDiffEntry& column = *u.span[c];
          string ref_base = (ref_string[c] == '.') ? "" : string(1, ref_string[c]);
          string new_base = (hap[c] == '.') ? "" : string(1, hap[c]);
          if (!open) {
            cDiffEntry g;
            g._evidence = make_vector<string>(column._id);
            g("seq_id", column[SEQ_ID])
             ("position", column[POSITION])
             ("start", column[POSITION])
             ("end", column[POSITION])
             ("insert_start", column[INSERT_POSITION])
             ("insert_end", column[INSERT_POSITION])
             ("ref_seq", ref_base)
             ("new_seq", new_base);
            // Consensus-mode mutations carry no frequency, as in the per-column join above.
            if (settings.polymorphism_prediction) g[FREQUENCY] = frequency;
            g["_linked"] = "1";
            groups.push_back(g);
            open = true;
          } else {
            cDiffEntry& g = groups.back();
            g("end", column[POSITION])("insert_end", column[INSERT_POSITION]);
            g["ref_seq"] += ref_base;
            g["new_seq"] += new_base;
            g._evidence.push_back(column._id);
          }
        }
        for (size_t g = 0; g < groups.size(); g++) {
          groups[g]._evidence.push_back(u.ln->_id);
          bool duplicate_of_user = false;
          for (size_t k = 0; k < muts.size(); k++) {
            const cDiffEntry& um = muts[k];
            if (!um.entry_exists("_user_defined")) continue;
            if ((um.get(SEQ_ID) == groups[g][SEQ_ID]) && (um.get("start") == groups[g]["start"]) && (um.get("end") == groups[g]["end"])
                && (um.get("insert_start") == groups[g]["insert_start"]) && (um.get("insert_end") == groups[g]["insert_end"])
                && (um.get("ref_seq") == groups[g]["ref_seq"]) && (um.get("new_seq") == groups[g]["new_seq"])) {
              duplicate_of_user = true;
            }
          }
          if (!duplicate_of_user) muts.push_back(groups[g]);
        }
      }
    }

		///
		// Finally, convert these items into the fields needed for the various types of mutations
		///
    
    cDiffEntry last_mut;
		for (uint32_t i = 0; i < muts.size(); i++) {
      
      if (i>0) last_mut = mut;
			mut = muts[i];
      
      // insertion and amplification
			if (mut["ref_seq"].size() == 0)
			{
        mut._type = INS;
				// unused fields
				mut.erase("ref_seq");
        
        if (settings.polymorphism_prediction) {
          // This is a special case to keep ordering of multiple inserted bases after 
          // the same base (without it the order is unknown in poly mode
          
          ASSERT( (mut[FREQUENCY]=="1") || (mut["insert_start"] == mut["insert_end"]) || mut.entry_exists("_linked"), "Polymorphism has incorrectly merged INS mutations.");
          string debug_ins_pos = mut["insert_start"];           
          mut["insert_position"] = mut["insert_start"];
        } else { // CONSENSUS mode
          

          // We have a problem sometimes with certain non-adjacent columns passing the
          // score threshold for example, due to differences in error rates
          // the C columns might pass with insert_positions 3, 6, 9.
          //
          //   *  *  *
          // TTCTTCTTC
          
#define NO_DISCONTIGUOUS_INSERTS
          
#ifdef NO_DISCONTIGUOUS_INSERTS
          //
          // Do not accept predictions that don't start at an insert position of 1
          if (n(mut["insert_start"]) != 1) {
            continue;
          }
#else
          // Number insert_positions for INS mutations continuously
          // (starting with implicit nothing = 1) for failing the next condition...
          if ( (last_mut._type == INS) && (last_mut[POSITION] == mut[POSITION]) ) {
            //cout << last_mut.as_string() << endl << mut.as_string() << endl;
            
            uint32_t last_insert_position = (last_mut.entry_exists(INSERT_POSITION) ? n(last_mut[INSERT_POSITION]) : 1);
            last_insert_position++;
            mut["insert_position"] = s(last_insert_position);
          }
#endif
        }
			}
			// deletion
			else if (mut["new_seq"].size() == 0)
			{
        mut._type = DEL;
				mut["size"] = s(n(mut["end"]) - n(mut["start"]) + 1);
        
				// unused fields
				mut.erase("new_seq");
				mut.erase("ref_seq");
			}
			// block substitution
			else if ((mut["ref_seq"].size() > 1) || (mut["new_seq"].size() > 1))
			{
        // This loop will go through the RA evidence for this SUB, and find the lowest
        // RA that has a ref_base of A,C,T, or G.        
        int32_t iRefPos = -1;
        for(diff_entry_list_t::iterator ra_it = ra.begin(); ra_it != ra.end(); ra_it++)
        {
          cDiffEntry& ra_evid = **ra_it;
          
          if((find(mut._evidence.begin(), mut._evidence.end(), ra_evid._id) != mut._evidence.end()) && (iRefPos < 0 || iRefPos > from_string<int32_t>(ra_evid["position"])) && ra_evid["ref_base"] != ".")
            iRefPos = from_string<int32_t>(ra_evid["position"]);
        }
        
        if(iRefPos > -1)mut["position"] = to_string(iRefPos);
        
        mut._type = SUB;
				mut["size"] = s(mut["ref_seq"].size());
				mut.erase("ref_seq");
			}
			//snp
			else
			{
				mut.erase("ref_seq");
        mut._type = SNP;
			}
      
			mut.erase("start");
			mut.erase("end");
			mut.erase("insert_start");
			mut.erase("insert_end");
      mut.erase("_linked");
      mut.erase("_user_defined");

			gd.add(mut);
		}

  }

  void MutationPredictor::filter_JC_indel_evidence(Settings& settings, Summary& summary, cGenomeDiff& gd, diff_entry_list_t& jc, diff_entry_list_t& mc)
  {
    (void) summary;
    
    // Filter out JC that predict hompolymer indels and/or polymorphisms
    // Also remove junctions that predicted for nanopore data
    
    cGenomeDiff junction_indel_gd;
    predictJCtoINSorSUBorDEL(settings, summary, junction_indel_gd, jc, mc, true);
    normalize_and_annotate_tandem_repeat_mutations(settings, summary, junction_indel_gd);

      
    vector<gd_entry_type> ins_del_types = make_vector<gd_entry_type>(INS)(DEL);
    diff_entry_list_t jc_prediction = junction_indel_gd.get_list(ins_del_types);
    for (diff_entry_list_t::iterator it=jc_prediction.begin(); it != jc_prediction.end(); it++) {
      diff_entry_ptr_t& mut = *it;
      
      // There should be only one evidence item and it better be a JC
      ASSERT(mut->_evidence.size() == 1, "Expected only one JC evidence item supporting INS/DEL mutation.");
      diff_entry_ptr_t ev = gd.find_by_id(mut->_evidence[0]);
      ASSERT(ev->_type == JC, "Expected only one JC evidence item supporting INS/DEL mutation.");
      
      // Figure out if it is a polymorphism or not...
      //cout << mut->as_string() << endl;
      //cout << ev->as_string() << endl;
      
      // Only check repeats of length one
      if (settings.consensus_reject_indel_homopolymer_length || settings.polymorphism_reject_indel_homopolymer_length) {
        
        if (mut->entry_exists("repeat_length") && ((*mut)["repeat_length"] == "1")) {
          
          ASSERT(mut->entry_exists("repeat_ref_copies"), "Expected 'repeat_ref_copies' field for JC evidence for INS/DEL.");
          uint32_t repeat_ref_copies = n((*mut)["repeat_ref_copies"]);
          
          ASSERT(ev->entry_exists("prediction"), "Expected 'prediction' field for JC evidence for INS/DEL.");
          
          bool reject = false;
          if ((*ev)["prediction"] == "consensus") {
            reject = (repeat_ref_copies >= settings.consensus_reject_indel_homopolymer_length);
          } else if ((*ev)["prediction"] == "polymorphism") {
            reject = (repeat_ref_copies >= settings.polymorphism_reject_indel_homopolymer_length);
          } else if ((*ev)["prediction"] != "unknown") {
            ERROR("Expected 'prediction' field for JC evidence for INS/DEL to be 'consensus', 'polymorphism', or 'unknown'\n"+ev->as_string());
          }
          
          // Add reject reasons to the JC entries, so that they will not be used below to re-predict these mutations
          if (reject) {
            ev->add_reject_reason("INDEL_HOMOPOLYMER");
          }
        }
      }
      
      // If the 'polymorphism_no_indels' option is set:
      // also hide any polymorphic indels (prediction=polymorphism)
      // and any with undetermined frequencies (prediction=unknown).
      // It's possible we should add SUB mutation here?
      
      if (settings.polymorphism_no_indels) {
        ASSERT(ev->entry_exists("prediction"), "Expected 'prediction' field for JC evidence for INS/DEL.");
        if ( ((*ev)["prediction"] == "polymorphism") || ((*ev)["prediction"] == "unknown") )
          ev->add_reject_reason("POLYMORPHIC_INDEL");
      }
    }
  }


  
  void MutationPredictor::remove_mutations_on_deleted_reference_sequences(Settings& settings, Summary& summary, cGenomeDiff& gd)
  {
    (void)settings;
    
    for (map<string,CoverageSummary>::iterator it=summary.unique_coverage.begin(); it!=summary.unique_coverage.end(); it++) {
      
      // This is how we know it was deleted
      if (it->second.deletion_coverage_propagation_cutoff >= 0.0) continue;
      gd.remove_mutations_on_deleted_reference_sequence(it->first, ref_seq_info[it->first].get_sequence_length());

    }
  }


  // DP is deliberately absent from every list below, and must stay that way.
  //
  // The types handled here are marked at a contig end because a contig end is where their statistic
  // stops being measurable: coverage falls off, reads stop being placeable, and the artifact appears
  // with no event present. PD and MP set their own equivalent for the same reason -- a linear sequence
  // end truncates the distance/window distribution they are built on.
  //
  // A DP has no such artifact, and a DP whose two sides are on different reference sequences sits at
  // two contig ends BY CONSTRUCTION: that is what a chromosome-to-plasmid junction or a translocation
  // between two contigs looks like. Extending this rule to DP would silently ignore every one of them.
  // Missing coverage that is only the origin of a circular sequence lying inside a repeat.
  //
  // A read that crosses the origin is split at the junction between the last base and the first.
  // The piece on a junction's REDUNDANT side is not written to the reference alignment, since
  // which copy it belongs to is not known. When the origin is inside a repeat that is the side at
  // position 1 (or at the last base), so the first bases of the sequence get no coverage of any
  // kind -- every read that covers them crosses the origin -- and that zero seeds an MC, which
  // then runs through the whole repeat because unique coverage is zero all the way across it. The
  // result is an MC several kb long of which only a base or two is actually uncovered.
  //
  // Such an MC is an artifact of the coordinate system, like the origin junction, when: it touches
  // an end of a circular sequence; all but a few of its bases are in its redundant range; and the
  // reads do join the two ends there, through a junction with a redundant side.
  void MutationPredictor::ignore_missing_coverage_at_repeat_origin(cGenomeDiff& gd)
  {
    const int32_t window = kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation;
    const int32_t max_definite_size = 10;

    // Sequences whose two ends the reads join, through a junction with a redundant side
    set<string> origin_joined;
    diff_entry_list_t jc = gd.get_list(make_vector<gd_entry_type>(JC));
    for (diff_entry_list_t::iterator it = jc.begin(); it != jc.end(); it++) {
      cDiffEntry& j = **it;
      if (j.entry_exists(REJECT)) continue;
      if (!j.entry_exists("side_1_redundant") || !j.entry_exists("side_2_redundant")) continue;
      if ((n(j["side_1_redundant"]) != 1) && (n(j["side_2_redundant"]) != 1)) continue;
      if (junction_joins_origin(j, window)) origin_joined.insert(j["side_1_seq_id"]);
    }
    if (origin_joined.empty()) return;

    diff_entry_list_t mc = gd.get_list(make_vector<gd_entry_type>(MC));
    for (diff_entry_list_t::iterator it = mc.begin(); it != mc.end(); it++) {
      cDiffEntry& m = **it;
      if (m.entry_exists(IGNORE)) continue;
      if (!origin_joined.count(m[SEQ_ID])) continue;
      const int32_t seq_length = static_cast<int32_t>(ref_seq_info[m[SEQ_ID]].get_sequence_length());
      const int32_t start = n(m[START]), end = n(m[END]);
      if ((start != 1) && (end != seq_length)) continue;
      const int32_t definite_size = (end - start + 1) - n(m[START_RANGE]) - n(m[END_RANGE]);
      if (definite_size > max_definite_size) continue;
      m[IGNORE] = "CIRCULAR_CHROMOSOME";
    }
  }

  // The linear-sequence counterpart: missing coverage that is only the end of a linear sequence
  // lying inside a repeat, such as a phage's direct terminal repeat.
  //
  // Read depth tapers to nothing at the end of a linear molecule, since no read runs past it, so the
  // last base or two often have no coverage at all and seed an MC. Where the end is one copy of a
  // repeat (the first and last 4,470 bases of Bacillus phage PP579742 are identical), unique coverage
  // is zero across the whole copy, so that MC runs on through it: MC 149482-152110, 2,626 of whose
  // 2,629 bases are its redundant range, although total depth there is normal. The other end, the
  // first copy, came out clean only because one read happened to reach position 1.
  //
  // Such an MC is tagged SEQUENCE_END when it touches an end of a non-circular sequence, all but a
  // few of its bases (10) are definite, and its redundant range is what makes up the rest. A tapering
  // MC with no redundant range (MC 1-2 at a phage end) is left as it was, and so is one with real
  // uncovered bases next to the repeat.
  void MutationPredictor::ignore_missing_coverage_at_linear_end_repeat(cGenomeDiff& gd)
  {
    const int32_t max_definite_size = 10;

    diff_entry_list_t mc = gd.get_list(make_vector<gd_entry_type>(MC));
    for (diff_entry_list_t::iterator it = mc.begin(); it != mc.end(); it++) {
      cDiffEntry& m = **it;
      if (m.entry_exists(IGNORE) || m.entry_exists(REJECT)) continue;
      if (!ref_seq_info.seq_id_exists(m[SEQ_ID])) continue;
      cAnnotatedSequence& seq = ref_seq_info[m[SEQ_ID]];
      if (seq.is_circular()) continue;
      const int32_t seq_length = static_cast<int32_t>(seq.get_sequence_length());
      const int32_t start = n(m[START]), end = n(m[END]);
      if ((start != 1) && (end != seq_length)) continue;
      const int32_t redundant_size = n(m[START_RANGE]) + n(m[END_RANGE]);
      const int32_t definite_size = (end - start + 1) - redundant_size;
      if (definite_size > max_definite_size) continue;
      if (redundant_size <= max_definite_size) continue;
      m[IGNORE] = "SEQUENCE_END";
    }
  }

  // The other linear-end case: missing coverage that is only the coverage taper at the physical end
  // of a linear molecule, with no repeat to explain it.
  //
  // No read runs past the end of a linear molecule, so depth falls off over about one fragment length
  // of it, and the last few bases may have no reads at all. Those seed an MC, which then propagates
  // inward through the taper until unique depth passes the propagation cutoff (half the average). At
  // the ends of Vibrio phage vB_VcorM_GR28A (MT366762, 117x, cutoff 60) depth ran 0 x20, 1, 1, 3, 7,
  // 14, 22 ... 56 at base 181, and gave MC 1-186 and MC 153878-154046. The only uncovered bases were its
  // 20-bp terminal repeat, which the molecule probably lacks. At the right end of Vibrio phage B1_1
  // (HG992588) a 247-bp direct terminal repeat runs to the last base: reads that fit both copies are
  // written at both, so unique depth there was 5-11, but total depth was 13-30 and reached zero only
  // in the last 4 bases. MC 76688-77004 had no redundant range, because unique depth was not zero, so
  // ignore_missing_coverage_at_linear_end_repeat did not apply.
  //
  // A real loss at an end has no reads over nearly its whole length, so the test is how many of an
  // end MC's bases have no reads at all, counting repeat reads as reads. identify_mutations writes that
  // as sequence_end_zero_coverage_length when those bases are one run against the end, and the MC's
  // length otherwise. An MC is tagged SEQUENCE_END when its sequence is not circular, it touches
  // exactly one end, and at most half the average read length of its bases are uncovered, all
  // against that end. The average is over the reads breseq aligns -- after trimming, and the
  // 200-bp pieces of split long reads -- and the limit is never fewer than kMinMaxZero. The average,
  // not the longest read, because a long-read file also holds unsplit reads up to the split trigger
  // (1000 bp), which would set the limit by a few outliers.
  //   - Illumina libraries lack the last tens of bases of a real molecule end: 46 uncovered bases at
  //     the end of the linear Agrobacterium chromosome CP067033, and 70 at the end of the linear
  //     Rhodococcus plasmid AP028675, whose HiFi reads run to the last base. Both are 2x301
  //     libraries. A loss that short cannot be told from that end processing anyway.
  //   - The MC's LENGTH does not matter. A long-read taper runs about one original read length:
  //     the HiFi tapers at AP028675's ends were MC 1-9240 and 246151-257365, each with one uncovered
  //     base. A partly lost end with low but non-zero depth over kilobases (a polymorphic terminal
  //     deletion, say) is ignored the same way; a whole loss has no reads and is still called.
  // A contig with no reads at all (lambda_mixed_pop_bad_contigs) is all zero and is still called.
  // Without a read-length summary (pre-aligned SAM input) the rule does nothing.
  void MutationPredictor::ignore_missing_coverage_taper_at_linear_end(Settings& settings, Summary& summary, cGenomeDiff& gd)
  {
    (void) settings;
    const int32_t kMinMaxZero = 25;

    const double read_length_avg = summary.sequence_conversion.read_length_avg;
    if (!(read_length_avg > 0.0)) return;
    const int32_t max_zero = max(kMinMaxZero, static_cast<int32_t>(read_length_avg / 2.0));

    diff_entry_list_t mc = gd.get_list(make_vector<gd_entry_type>(MC));
    for (diff_entry_list_t::iterator it = mc.begin(); it != mc.end(); it++) {
      cDiffEntry& m = **it;
      if (m.entry_exists(IGNORE) || m.entry_exists(REJECT)) continue;
      if (!m.entry_exists(SEQUENCE_END_ZERO_COVERAGE_LENGTH)) continue;
      if (!ref_seq_info.seq_id_exists(m[SEQ_ID])) continue;
      cAnnotatedSequence& seq = ref_seq_info[m[SEQ_ID]];
      if (seq.is_circular()) continue;
      const int32_t seq_length = static_cast<int32_t>(seq.get_sequence_length());
      const int32_t start = n(m[START]), end = n(m[END]);
      if ((start == 1) == (end == seq_length)) continue;      // touches neither end, or both
      if (n(m[SEQUENCE_END_ZERO_COVERAGE_LENGTH]) > max_zero) continue;
      m[IGNORE] = "SEQUENCE_END";
    }
  }

  // The copy number (CN) counterpart of ignore_missing_coverage_taper_at_linear_end: CNery calls the
  // end tiles of a linear sequence CN 0, because no read runs past the molecule end and depth there
  // is low, though not zero (relative coverage 0.07-0.19 in the cases below). A CN item is tagged
  // SEQUENCE_END when:
  //   - its sequence is linear. A circular sequence has no end to taper, so a CN below 1 at its ends
  //     is a real loss across the origin, or a sequence mislabelled circular, and stays called;
  //   - its copy number is below 1;
  //   - it is the outermost call at exactly one end (sequence_end=start or end, written by
  //     CNEvidence::ingest_csv_for_seq_id, where repeat windows at an end and CNery's dropped partial
  //     window already belong to no item);
  //   - it is no longer than twice the largest per-file average ORIGINAL read length (before long
  //     reads are split), rounded up to a whole tile. Depth climbs back over about one read --
  //     about a fragment for Illumina, whose tapers here ran 400-600 bp with 2x301 reads, and one
  //     original read for long reads, whose HiFi tapers were 7.8 and 9.3 kb -- so twice that covers
  //     the taper while a partly lost end longer than it stays called. CN items are whole tiles, so
  //     an unrounded limit would effectively drop most of a tile;
  //   - no MC touching that end is still called. A real loss of the end has no reads and keeps its
  //     MC, and with it its CN.
  // dcasm cases: Agrobacterium CP067033 CN 1-400 and 2075001-2075400 (2x297 -> limit 600);
  // Rhodococcus AP028675 Illumina CN 1-600 and 256901-257300 (2x299 -> 600), HiFi CN 1-7800 and
  // 248001-257300 (2x9525 -> 19100).
  void MutationPredictor::ignore_copy_number_taper_at_linear_end(Settings& settings, Summary& summary, cGenomeDiff& gd)
  {
    (void) settings;

    double max_read_length_avg = 0.0;
    for (map<string, AnalyzeFastqSummary>::const_iterator it = summary.sequence_conversion.reads.begin();
         it != summary.sequence_conversion.reads.end(); it++) {
      const AnalyzeFastqSummary& s = it->second;
      // Synthetic long-read mate files record no original reads; their source file carries them.
      if (s.num_original_reads == 0) continue;
      max_read_length_avg = max(max_read_length_avg, static_cast<double>(s.num_original_bases) / static_cast<double>(s.num_original_reads));
    }
    if (!(max_read_length_avg > 0.0)) return;   // no read summary (pre-aligned SAM input)

    diff_entry_list_t mc = gd.get_list(make_vector<gd_entry_type>(MC));
    diff_entry_list_t cn = gd.get_list(make_vector<gd_entry_type>(CN));
    for (diff_entry_list_t::iterator it = cn.begin(); it != cn.end(); it++) {
      cDiffEntry& c = **it;
      if (c.entry_exists(IGNORE) || c.entry_exists(REJECT)) continue;
      if (!c.entry_exists("sequence_end")) continue;
      const string which_end = c["sequence_end"];
      if ((which_end != "start") && (which_end != "end")) continue;
      if (!ref_seq_info.seq_id_exists(c[SEQ_ID])) continue;
      cAnnotatedSequence& seq = ref_seq_info[c[SEQ_ID]];
      if (seq.is_circular()) continue;
      if (!(from_string<double>(c[COPY_NUMBER]) < 1.0)) continue;

      const int32_t tile_size = c.entry_exists("tile_size") ? n(c["tile_size"]) : 0;
      double limit = 2.0 * max_read_length_avg;
      if (tile_size > 0) limit = ceil(limit / tile_size) * tile_size;
      const int32_t length = n(c[END]) - n(c[START]) + 1;
      if (static_cast<double>(length) > limit) continue;

      // Any MC at that end still called means the end may really be lost.
      const int32_t seq_length = static_cast<int32_t>(seq.get_sequence_length());
      bool called_mc_at_end = false;
      for (diff_entry_list_t::iterator m_it = mc.begin(); m_it != mc.end(); m_it++) {
        cDiffEntry& m = **m_it;
        if (m[SEQ_ID] != c[SEQ_ID]) continue;
        if (m.entry_exists(IGNORE) || m.entry_exists(REJECT)) continue;
        if ((which_end == "start") ? (n(m[START]) == 1) : (n(m[END]) == seq_length)) {
          called_mc_at_end = true;
          break;
        }
      }
      if (called_mc_at_end) continue;

      c[IGNORE] = "SEQUENCE_END";
    }
  }

  // A discordant pair (DP) item that is only the origin of a circular sequence lying inside a
  // repeat -- the DP counterpart of the junction re-placement in prepare_junctions().
  //
  // Pairs that span the origin have one mate just inside one end of the sequence and the other
  // just inside the other end. When the far end is a repeat (a tandem array running up to the last
  // base, say), those mates match every copy equally well and are placed on whichever copy the
  // aligner returned, so the DP comes out joining position 1 to a point inside an EARLIER copy,
  // at frequency 1, with that side flagged redundant. dp_evidence.cpp recognises the origin only
  // when both sides are within its snap window of the two ends, and this one is a whole number of
  // repeat units away.
  //
  // When a DP has one side at an end of a circular sequence (facing inward) and its other side is
  // redundant, the far end of the sequence may hold an equally good placement for that side: one
  // where the reference reads the same, AWAY from the breakpoint, as where the side was reported
  // (away_from_breakpoint_sequence). That placement needs no rearrangement, so the side is moved
  // there (side_N_placed_at_origin_from records where it was reported, as seq:position:strand) and
  // the DP is tagged CIRCULAR_CHROMOSOME like any other origin DP. A DP coordinate is placed from
  // read pairs, not to the base, so the match is looked for in a window around the reported
  // position. Three shapes reach this:
  //
  //   - a tandem array running up to the last base, the side reported a whole number of units in
  //     (Aquabacterium AP046529, DP 1 / 3742982 on a 3,765,902 bp chromosome);
  //   - an IS copy that ends a few bases SHORT of the end, the side reported on another copy that is
  //     INVERTED relative to it, so both sides face the same way (Dyella CP192735, DP 1 (+1) /
  //     1225066 (+1): the copy at 3977470-3978661 ends 30 bases before the last base and every other
  //     copy is its reverse complement). The far-end placement is therefore searched for inward
  //     from the end, as far as the window the unique side must be within;
  //   - the side reported on ANOTHER SEQUENCE that carries a copy of the end (Klebsiella, DP
  //     JBUBNP010000003 6300 (-1) / JBUBNP010000004 1 (+1): the plasmid's last 750 bases are an IS
  //     fragment also present on plasmid 3). Only the unique side's sequence must be circular.
  void MutationPredictor::ignore_discordant_pairs_at_repeat_origin(cGenomeDiff& gd)
  {
    const int32_t max_end_window = 1000; // how close to an end the unique side, and the far copy, must be (less on a short sequence)
    const int32_t search_window = 300;   // how far from the reported position to look for the match
    const int32_t match_length = 100;    // bases of reference that must be identical

    diff_entry_list_t dp = gd.get_list(make_vector<gd_entry_type>(DP));
    for (diff_entry_list_t::iterator it = dp.begin(); it != dp.end(); it++) {
      cDiffEntry& d = **it;
      if (d.entry_exists(REJECT) || d.entry_exists(IGNORE)) continue;

      const bool redundant_1 = d.entry_exists("side_1_redundant") && (n(d["side_1_redundant"]) == 1);
      const bool redundant_2 = d.entry_exists("side_2_redundant") && (n(d["side_2_redundant"]) == 1);
      if (!redundant_1 && !redundant_2) continue;

      // Which side stays put (u, the anchor at an end) and which is re-placed (r). Normally the
      // anchor is the unique side. When BOTH sides are redundant -- the sequence starts inside a
      // repeat, so the mates on both sides of the origin each have another equally good copy --
      // either side may be the anchor, and the first that has a far-end placement is used.
      // Bifidobacterium CM143382 starts in an rRNA operon whose copy at 2435529-2441223 ends 528
      // bases before the last base; HiFi split-read pairs across the origin had their end-side mate
      // placed in the start copy instead, giving DP 37 (+1) / 5664 (-1), both sides redundant.
      vector<pair<string, string> > roles; // (u_key, r_key)
      if (!redundant_1 || redundant_2) roles.push_back(make_pair(string("side_1"), string("side_2")));
      if (!redundant_2 || redundant_1) roles.push_back(make_pair(string("side_2"), string("side_1")));

      string u_key, r_key, u_seq_id, r_seq_id;
      int32_t origin_position = 0, origin_strand = 0, r_position = 0, r_strand = 0;
      for (size_t role = 0; (role < roles.size()) && (origin_position == 0); role++) {
        u_key = roles[role].first;
        r_key = roles[role].second;

        u_seq_id = d[u_key + "_seq_id"];
        r_seq_id = d[r_key + "_seq_id"];
        if (!ref_seq_info.seq_id_exists(u_seq_id) || !ref_seq_info.seq_id_exists(r_seq_id)) continue;
        cAnnotatedSequence& u_seq = ref_seq_info[u_seq_id];
        cAnnotatedSequence& r_seq = ref_seq_info[r_seq_id];
        if (!u_seq.is_circular()) continue;
        const int32_t u_length = static_cast<int32_t>(u_seq.get_sequence_length());
        const int32_t r_length = static_cast<int32_t>(r_seq.get_sequence_length());
        if (u_length < 4 * match_length) continue;
        const int32_t end_window = min(max_end_window, u_length / 4);

        const int32_t u_position = n(d[u_key + "_position"]), u_strand = n(d[u_key + "_strand"]);
        r_position = n(d[r_key + "_position"]);
        r_strand = n(d[r_key + "_strand"]);

        // The anchor side at the start facing in (+1) means the pairs leave by the END, and vice versa.
        const bool u_at_start = (u_strand == +1) && (u_position <= end_window);
        const bool u_at_end = (u_strand == -1) && (u_position > u_length - end_window);
        if (!u_at_start && !u_at_end) continue;
        // At the far end the re-placed side must face back across the origin, toward the anchor.
        origin_strand = -u_strand;

        // Already near the far end and facing the right way: there is nothing to re-place.
        if ((r_seq_id == u_seq_id) && (r_strand == origin_strand)) {
          const bool near_far_end = u_at_start ? (r_position > u_length - end_window - search_window)
                                               : (r_position <= end_window + search_window);
          if (near_far_end) continue;
        }

        // The bases the re-placed side's reads could sit on, read away from the breakpoint, for every
        // placement within search_window of where it was reported. Reversed for a -1 side, so that a
        // placement's away-from-breakpoint string is a substring of `around` either way.
        int32_t lo = (r_strand == +1) ? (r_position - search_window) : (r_position - search_window - match_length + 1);
        int32_t hi = (r_strand == +1) ? (r_position + search_window + match_length - 1) : (r_position + search_window);
        lo = max(1, lo);
        hi = min(r_length, hi);
        if (hi - lo + 1 < match_length) continue;
        string around = r_seq.get_sequence_1(lo, hi);
        if (r_strand == -1) around = reverse_complement(around);

        // The far-end placement nearest the end whose reference reads the same.
        for (int32_t offset = 0; (offset < end_window) && (origin_position == 0); offset++) {
          const int32_t candidate = u_at_start ? (u_length - offset) : (1 + offset);
          const string target = away_from_breakpoint_sequence(u_seq, candidate, origin_strand, match_length);
          if (target.empty()) break;
          if (around.find(target) != string::npos) origin_position = candidate;
        }
      }
      if (origin_position == 0) continue;

      d[r_key + "_placed_at_origin_from"] = r_seq_id + ":" + s(r_position) + ":" + s(r_strand);
      d[r_key + "_seq_id"] = u_seq_id;
      d[r_key + "_position"] = s(origin_position);
      d[r_key + "_strand"] = s(origin_strand);
      d[IGNORE] = "CIRCULAR_CHROMOSOME";

      // Both sides are now on one sequence, where side_1 is the lower coordinate (dp_evidence.cpp).
      // Moving a side over from another sequence can break that, so swap every side field back.
      if (n(d["side_1_position"]) > n(d["side_2_position"])) {
        map<string, string> swapped;
        for (diff_entry_map_t::iterator k = d.begin(); k != d.end(); ) {
          const bool is_1 = (k->first.compare(0, 7, "side_1_") == 0);
          const bool is_2 = (k->first.compare(0, 7, "side_2_") == 0);
          if (!is_1 && !is_2) { k++; continue; }
          swapped[string(is_1 ? "side_2_" : "side_1_") + k->first.substr(7)] = k->second;
          d.erase(k++);
        }
        for (map<string, string>::iterator k = swapped.begin(); k != swapped.end(); k++) d[k->first] = k->second;
      }
    }
  }

  void MutationPredictor::ignore_evidence_near_contig_ends(Settings& settings, Summary& summary, cGenomeDiff& gd)
  {
    (void) summary;
    
    int32_t contig_end_distance = settings.ignore_within_this_multiple_of_average_read_length_of_contig_end
      * static_cast<int32_t>(round(summary.sequence_conversion.read_length_avg));
    
    // RA evidence
    vector<gd_entry_type> ra_types = make_vector<gd_entry_type>(RA);
    diff_entry_list_t ra = gd.get_list(ra_types);
    
    for (diff_entry_list_t::iterator ra_it=ra.begin(); ra_it!=ra.end(); ra_it++)
    {
      cDiffEntry& ra = **ra_it;
      
      if (!ref_seq_info[ra[SEQ_ID]].m_is_contig)
        continue;
      
      int32_t seq_length = ref_seq_info.get_sequence_length(ra[SEQ_ID]);

      bool near_contig_end = false;
      if (n(ra[POSITION]) <= contig_end_distance)
        near_contig_end = true;
          
      if (n(ra[POSITION]) >= seq_length-contig_end_distance)
        near_contig_end = true;
      
      if (near_contig_end) {
        ra[IGNORE] = "CONTIG_END";
      }
    }
    
    // MC evidence
    vector<gd_entry_type> mc_types = make_vector<gd_entry_type>(MC);
    diff_entry_list_t mc = gd.get_list(mc_types);
    
    for (diff_entry_list_t::iterator mc_it=mc.begin(); mc_it!=mc.end(); mc_it++)
    {
      cDiffEntry& mc = **mc_it;
      
      if (!ref_seq_info[mc[SEQ_ID]].m_is_contig)
        continue;
      
      int32_t seq_length = ref_seq_info.get_sequence_length(mc[SEQ_ID]);

      bool near_contig_end = false;
      if (n(mc[START]) <= contig_end_distance)
        near_contig_end = true;
          
      if (n(mc[END]) + n(mc[END_RANGE]) >= seq_length-contig_end_distance)
        near_contig_end = true;
      
      if (near_contig_end) {
        mc[IGNORE] = "CONTIG_END";
      }
    }
    
    // JC evidence
    vector<gd_entry_type> jc_types = make_vector<gd_entry_type>(JC);
    diff_entry_list_t jc = gd.get_list(jc_types);
    
    for (diff_entry_list_t::iterator jc_it=jc.begin(); jc_it!=jc.end(); jc_it++)
    {
      cDiffEntry& j = **jc_it;
      //cout << j.as_string() << endl;
      
      if (!ref_seq_info[j[SIDE_1_SEQ_ID]].m_is_contig)
        continue;
      if (!ref_seq_info[j[SIDE_2_SEQ_ID]].m_is_contig)
        continue;
      
      int32_t side_1_seq_length = ref_seq_info.get_sequence_length(j[SIDE_1_SEQ_ID]);
      int32_t side_2_seq_length = ref_seq_info.get_sequence_length(j[SIDE_2_SEQ_ID]);

      bool side_1_near_contig_end = false;
      if (n(j[SIDE_1_POSITION]) <= contig_end_distance)
        side_1_near_contig_end = true;
          
      if (n(j[SIDE_1_POSITION]) >= side_1_seq_length-contig_end_distance)
        side_1_near_contig_end = true;

      bool side_2_near_contig_end = false;
      if (n(j[SIDE_2_POSITION]) <= contig_end_distance)
        side_2_near_contig_end = true;
          
      if (n(j[SIDE_2_POSITION]) >= side_2_seq_length-contig_end_distance)
        side_2_near_contig_end = true;
      
      if (side_1_near_contig_end && side_2_near_contig_end) {
        j[IGNORE] = "CONTIG_END";
      }
    }

    // SC evidence
    diff_entry_list_t sc = gd.get_list(make_vector<gd_entry_type>(SC));

    for (diff_entry_list_t::iterator sc_it = sc.begin(); sc_it != sc.end(); sc_it++) {
      cDiffEntry& s = **sc_it;

      if (!ref_seq_info[s[SEQ_ID]].m_is_contig)
        continue;

      int32_t seq_length = ref_seq_info.get_sequence_length(s[SEQ_ID]);

      bool near_contig_end = false;
      if (n(s[POSITION]) <= contig_end_distance)
        near_contig_end = true;

      if (n(s[POSITION]) >= seq_length - contig_end_distance)
        near_contig_end = true;

      if (near_contig_end) {
        s[IGNORE] = "CONTIG_END";
      }
    }

  }


  void MutationPredictor::remove_mutations_near_contig_ends(Settings& settings, Summary& summary, cGenomeDiff& gd)
  {
    
    (void) summary;
    
    int32_t contig_end_distance = settings.ignore_within_this_multiple_of_average_read_length_of_contig_end
      * static_cast<int32_t>(round(summary.sequence_conversion.read_length_avg));
    
    diff_entry_list_t* mutable_entry_list = gd.get_mutable_list_ptr();

    diff_entry_list_t::iterator it=mutable_entry_list->begin();
    bool advance_it = true;
    
    while (it != mutable_entry_list->end())
    {
      advance_it = true;

      cDiffEntry& de = **it;
      if (de.is_mutation()) {
        
        if (ref_seq_info[de[SEQ_ID]].m_is_contig) {
          
          int32_t seq_length = ref_seq_info.get_sequence_length(de[SEQ_ID]);
          
          bool near_contig_end = false;
          if (de.get_reference_coordinate_start() <= contig_end_distance)
            near_contig_end = true;
          
          if (de.get_reference_coordinate_end() >= seq_length-contig_end_distance)
            near_contig_end = true;
          
          
          if (near_contig_end) {
            it = gd.remove(it);
            advance_it = false;
          }
        }
      }

      if (advance_it) ++it;
    }

  }


  // Remove SC (soft-clipping) evidence that is already explained by nearby
  // evidence. For an SC entry at POSITION clipped in direction STRAND, look at the
  // reference "clip window" of soft_clipping_minimum_bases bases immediately in the
  // clip direction (POSITION+1..POSITION+N for STRAND>0, POSITION-N..POSITION-1 for
  // STRAND<0). If any predicted mutation OR rejected RA evidence on the same seq_id
  // overlaps that window, the soft-clipping is redundant and the SC entry is
  // removed entirely. Rejected RA is included because a variant was detected at
  // that position but not promoted to a mutation, which still explains the clip.
  void MutationPredictor::remove_soft_clipping_near_mutations(Settings& settings, cGenomeDiff& gd)
  {
    const int32_t N = static_cast<int32_t>(settings.soft_clipping_minimum_bases);

    // Collect the reference spans that can explain a soft-clipping event:
    // predicted mutations plus rejected RA evidence. Copies of the pointer lists
    // stay valid while we erase SC entries from the underlying entry list below.
    struct explaining_span { string seq_id; int32_t start; int32_t end; };
    vector<explaining_span> spans;

    diff_entry_list_t muts = gd.mutation_list();
    for (diff_entry_list_t::iterator mit = muts.begin(); mit != muts.end(); mit++) {
      cDiffEntry& de = **mit;
      explaining_span span;
      span.seq_id = de[SEQ_ID];
      span.start  = de.get_reference_coordinate_start().get_position();
      span.end    = de.get_reference_coordinate_end().get_position();
      spans.push_back(span);
    }

    diff_entry_list_t ra = gd.get_list(make_vector<gd_entry_type>(RA));
    for (diff_entry_list_t::iterator rit = ra.begin(); rit != ra.end(); rit++) {
      cDiffEntry& de = **rit;
      if (!de.is_rejected()) continue;   // only standard "reject" field counts
      explaining_span span;
      span.seq_id = de[SEQ_ID];
      span.start  = de.get_reference_coordinate_start().get_position();
      span.end    = de.get_reference_coordinate_end().get_position();
      spans.push_back(span);
    }

    diff_entry_list_t* mutable_entry_list = gd.get_mutable_list_ptr();

    diff_entry_list_t::iterator it = mutable_entry_list->begin();
    while (it != mutable_entry_list->end())
    {
      cDiffEntry& sc = **it;
      if (sc._type != SC) { ++it; continue; }

      const string& seq_id = sc[SEQ_ID];
      int32_t position = n(sc[POSITION]);
      int32_t strand = n(sc[STRAND]);

      int32_t window_start, window_end;
      if (strand > 0) {
        window_start = position + 1;
        window_end   = position + N;
      } else {
        window_start = position - N;
        window_end   = position - 1;
      }

      bool explained = false;
      for (vector<explaining_span>::iterator sp = spans.begin(); sp != spans.end(); sp++) {
        if (sp->seq_id != seq_id) continue;
        if (sp->start <= window_end && sp->end >= window_start) {
          explained = true;
          break;
        }
      }

      if (explained) {
        it = gd.remove(it);
      } else {
        ++it;
      }
    }
  }




  // Normalizes INS/DEL mutations by shifting them to the highest coordinates possible
  // by repeat units.
  
  // Adds additional fields "repeat_length", "repeat_ref_copies", and "repeat_new_copies"
  // to any repeat that is above a certain threshold length in the original sequence (by default 6 bp).
  
  // There are some difficulties dealing with deletions that have been split into two
  // e.g. deletion of one G and then another G from a larger G repeat, for now we skip those!
  // Insertions don't have the same problem. We could correct the final repeat number and
  // so on, but it's not obvious how to do this: set it to the final state for all mutations)
  // or set it to the state after each mutation and make that the original state for the next one.
  
  // * 2016-11-26
  // Fixed incorrect overlapping mutations after shifts possible in breseq output
  //
  // For example CCAAAAGT => CCAAATGT will be predicted as two mutations (DEL and SNP) initially
  // like this: CC(-A)AA(A=>T)GT. These two events will be shifted to the same position if we are
  // not careful about looking at the next mutation in the list. The best annotation is a SUB
  // like this: CCAA(AA=>T)GT
  
  // * Polymorphic mutations
  // Two of these at one place may be alternatives in different genomes instead of changes to the
  // same one, so they can overlap (one base both deleted and substituted) and an insertion must
  // not be renumbered to come after another. They follow stricter rules, in polymorphism mode and
  // for any mutation with a frequency that is not 0 or 1:
  //   - INS written at the same position are alternative alleles. Each is shifted on its own.
  //   - Any other mutation is a barrier that a shift stops before reaching.
  //   - One that overlapped another mutation as it was written is not shifted.
  //
  // * Insertions split across several entries (insert_position > 1) have an order that only means
  // something where they are, so none of the pieces is shifted.
  
  namespace {

    // Where a mutation was written, before anything was shifted
    struct cWrittenPlace {
      bool overlaps;     // shares bases with another mutation that is not an alternative INS
      bool split_piece;  // one of several entries for one insertion
      cWrittenPlace() : overlaps(false), split_piece(false) {}
    };

    bool alternative_insertions(const cDiffEntry& a, const cDiffEntry& b)
    {
      return (a._type == INS) && (b._type == INS) && (a.get(SEQ_ID) == b.get(SEQ_ID)) && (a.get(POSITION) == b.get(POSITION));
    }

    // [muts] must be sorted. Entries that are 'within' another are not at reference coordinates.
    map<const cDiffEntry*, cWrittenPlace> find_written_places(const diff_entry_list_t& muts)
    {
      map<const cDiffEntry*, cWrittenPlace> places;
      set<pair<string, string> > split_sites;
      vector<const cDiffEntry*> placed;
      for (diff_entry_list_t::const_iterator it = muts.begin(); it != muts.end(); it++) {
        const cDiffEntry& mut = **it;
        if (mut.entry_exists("within")) continue;
        placed.push_back(&mut);
        if ((mut._type == INS) && mut.entry_exists(INSERT_POSITION) && (from_string<int32_t>(mut.get(INSERT_POSITION)) > 1))
          split_sites.insert(make_pair(mut.get(SEQ_ID), mut.get(POSITION)));
      }

      // The entry reaching furthest right so far, and the furthest among those written before the
      // current group of alternative insertions
      const cDiffEntry* furthest(NULL);
      const cDiffEntry* furthest_before_group(NULL);
      for (size_t i = 0; i < placed.size(); i++) {
        const cDiffEntry& mut = *placed[i];
        cWrittenPlace& place = places[&mut];
        place.split_piece = (mut._type == INS) && split_sites.count(make_pair(mut.get(SEQ_ID), mut.get(POSITION)));

        if (furthest && (furthest->get(SEQ_ID) != mut.get(SEQ_ID))) furthest = NULL;
        if ((i == 0) || !alternative_insertions(*placed[i-1], mut)) furthest_before_group = furthest;

        if (furthest_before_group && (furthest_before_group->get_reference_coordinate_end() >= mut.get_reference_coordinate_start()))
          place.overlaps = true;

        const cReferenceCoordinate end = mut.get_reference_coordinate_end();
        for (size_t j = i + 1; j < placed.size(); j++) {
          if (alternative_insertions(mut, *placed[j])) continue;
          if (placed[j]->get(SEQ_ID) == mut.get(SEQ_ID)) place.overlaps = place.overlaps || (placed[j]->get_reference_coordinate_start() <= end);
          break;
        }

        if (!furthest || (end >= furthest->get_reference_coordinate_end())) furthest = &mut;
      }
      return places;
    }

    // Moves an INS or DEL right, one base at a time, to its last equivalent position before
    // [barrier] (NULL when there is none).
    void shift_right_before(cAnnotatedSequence& ref_seq, cDiffEntry& mut, const cReferenceCoordinate* barrier)
    {
      const int32_t length = static_cast<int32_t>(ref_seq.get_sequence_length());
      const int32_t original_position = from_string<int32_t>(mut[POSITION]);
      int32_t position = original_position;

      if (mut._type == INS) {
        string new_seq = mut[NEW_SEQ];
        size_t turn = 0;
        while ((position + 1 <= length) && (ref_seq.get_sequence_1(position + 1) == new_seq[turn])
               && (!barrier || (position + 1 < barrier->get_position()))) {
          position++;
          turn = (turn + 1) % new_seq.size();
        }
        mut[NEW_SEQ] = new_seq.substr(turn) + new_seq.substr(0, turn);
      } else {
        const int32_t size = from_string<int32_t>(mut[SIZE]);
        while ((position + size <= length) && (ref_seq.get_sequence_1(position) == ref_seq.get_sequence_1(position + size))
               && (!barrier || (cReferenceCoordinate(position + size) < *barrier)))
          position++;
      }

      if (position != original_position) {
        mut["_original_aligned_position"] = mut[POSITION]; // Save the original position for marking in alignments
        mut[POSITION] = to_string<int32_t>(position);
      }
    }
  }

  void MutationPredictor::normalize_and_annotate_tandem_repeat_mutations(Settings& settings, Summary& summary, cGenomeDiff& gd)
  { 
    (void) summary;

    // Sort to absolutely guarantee reproducibility
    // and having mutations in the proper order for merges
    gd.sort();
    
    uint32_t minimum_tandem_repeat_length = 5;
    uint32_t minimum_repeat_ref_copies = 2;
    uint32_t maximum_repeat_sequence_length_to_show = 40;
    
    diff_entry_list_t test_muts = gd.mutation_list();
    
    // Add additional fields for INS or DEL mutations that are in tandem repeats
    
    // We iterate in reverse order, because our normalize functions are moving
    // mutations to the HIGHEST coordinates possible when they are in tandem repeats.
    const cDiffEntry* last_mut(NULL);

    const map<const cDiffEntry*, cWrittenPlace> written_places = find_written_places(test_muts);

    // For polymorphic mutations: the lowest start of any mutation already processed on this
    // sequence, leaving out the current group of alternative insertions, which is added to it
    // once we are past them.
    string barrier_seq_id;
    string group_position;   // position the current group of INS was written at, empty if none
    bool has_barrier(false), has_group_barrier(false);
    cReferenceCoordinate barrier(0), group_barrier(0);
    
    for(diff_entry_list_t::reverse_iterator it = test_muts.rbegin(); it != test_muts.rend(); it++) {
      
      cDiffEntry& mut = **it;
      
      // If we are annotated as 'within', do not shift the coordinates,
      // because the reference sequence is actually different by the time we are applied
      
      // We are still potentially in danger of doing the wrong thing here,
      // because a mutation could be applied only after one with the 'before' tag, making the shift
      // incorrect. So, setting 'no_normalize' is an out that can be used.

      // A 'within' mutation is skipped entirely -- it is not shifted, and it does not become
      // 'last_mut'. Its POSITION is not a reference coordinate: for 'within=<MOB id>' it is the
      // MOB's position plus an offset into the newly inserted element, so it names bases that do
      // not exist in the reference and cannot legitimately bound a neighbor's shift. The mutation
      // it is within is itself in this list and provides the real barrier at its real coordinates.
      if (mut.entry_exists("within")) continue;

      const cWrittenPlace& written = written_places.at(&mut);
      // An AMP that was converted to an INS has to pass whatever is inside the block it amplifies
      const bool polymorphic = (settings.polymorphism_prediction || mut.is_polymorphism()) && !mut.entry_exists("_was_AMP");

      if (mut[SEQ_ID] != barrier_seq_id) {
        barrier_seq_id = mut[SEQ_ID];
        has_barrier = has_group_barrier = false;
        group_position = "";
      }
      {
        const string this_group_position = (mut._type == INS) ? mut[POSITION] : "";
        if (this_group_position.empty() || (this_group_position != group_position)) {
          if (has_group_barrier && (!has_barrier || (group_barrier < barrier))) {
            barrier = group_barrier;
            has_barrier = true;
          }
          has_group_barrier = false;
          group_position = this_group_position;
        }
      }

      if (mut.entry_exists("no_normalize")) goto next_mutation;

      if (mut._type == INS) {
        
        int32_t size = mut["new_seq"].size();
        int32_t position = from_string<int32_t>(mut["position"]);
        int32_t insert_position = mut.entry_exists("insert_position") ? from_string<int32_t>(mut["insert_position"]) : 1;

        string mutation_sequence = mut["new_seq"];
        uint32_t repeat_unit_size(0);
        string repeat_unit_sequence;
        find_repeat_unit(mutation_sequence, repeat_unit_size, repeat_unit_sequence);
        
        uint32_t num_repeat_units = size / repeat_unit_size;
        
        // Note shift to +1 to get to where the first unit of a repeat would be for INS
        uint32_t original_num_repeat_units = find_original_num_repeat_units(ref_seq_info[mut["seq_id"]], position+1, repeat_unit_sequence);
        
        if (written.split_piece) {
          // stays where it is
        } else if (polymorphic) {
          if (!written.overlaps) {
            shift_right_before(ref_seq_info[mut["seq_id"]], mut, has_barrier ? &barrier : NULL);
            position = from_string<int32_t>(mut["position"]);
            mutation_sequence = mut["new_seq"];
            find_repeat_unit(mutation_sequence, repeat_unit_size, repeat_unit_sequence);
            num_repeat_units = size / repeat_unit_size;
            original_num_repeat_units = find_original_num_repeat_units(ref_seq_info[mut["seq_id"]], position+1, repeat_unit_sequence);
          }
        } else { // Begin shifting of consensus mutations ---->
          normalizeINSposition(ref_seq_info[mut["seq_id"]], mut, repeat_unit_sequence);
          int32_t new_position = from_string<int32_t>(mut["position"]);
          string new_mutation_sequence = mut["new_seq"];
          int32_t new_insert_position = mut.entry_exists("insert_position") ? from_string<int32_t>(mut["insert_position"]) : 1;
          
          // Did we get shifted into the position of the next mutation? Then back off
          // Note: We don't do this with converted AMPs as this creates problems (an insertion within them can shift their position)
          // As in the DEL case below, only back off when the shift is what created the overlap --
          // an insertion that already sat at or past last_mut in the input is not ours to move.
          bool ins_overlap_existed_before_shift =
              last_mut && (mut[SEQ_ID] == last_mut->get(SEQ_ID))
              && (cReferenceCoordinate(position, insert_position) >= last_mut->get_reference_coordinate_start());

          if (last_mut && !ins_overlap_existed_before_shift && (mut[SEQ_ID] == last_mut->get(SEQ_ID)) && (mut.get_reference_coordinate_end() >= last_mut->get_reference_coordinate_start()) && !mut.entry_exists("_was_AMP")) {
            // The position of this insert mutation should be one before the mutation, unless it is another INS,
            // In the INS case, we need to properly update all of the insert positions
            
            if (last_mut->_type == INS) {
              
              // Don't directly change the position in here... it gets assigned afterward
              int32_t assign_insert_position = 1;
              new_position = n(last_mut->get(POSITION));
              new_insert_position = assign_insert_position;
              
              // Walk back over the mutations already processed this pass, bumping each INS that
              // now shares this position. We came from rbegin() via ++, so -- walks back toward
              // rbegin() and the bound has to be rbegin(), tested BEFORE each decrement: -- moves
              // away from rend(), so a test against rend() can never fire, and stepping past
              // rbegin() is undefined -- reachable whenever the two highest-coordinate mutations
              // are both INS that back off onto the same position. The first decrement is safe
              // without a test because last_mut is non-NULL, which means at least one mutation
              // has already been processed.
              diff_entry_list_t::reverse_iterator it_ins = it;
              while (it_ins != test_muts.rbegin()) {
                it_ins--;
                cDiffEntry* ins_mut = (*it_ins).get();
                if ((ins_mut->_type != INS) || (n((*ins_mut)["position"]) != new_position))
                  break;
                assign_insert_position++;
                (*ins_mut)["insert_position"] = s(assign_insert_position);
              }

            } else {
              new_position = n(last_mut->get(POSITION)) - 1;
            }
          }
          
          // repeat info may have changed, so reload
          position = new_position;
          insert_position = new_insert_position;
          mutation_sequence = new_mutation_sequence;
          find_repeat_unit(mutation_sequence, repeat_unit_size, repeat_unit_sequence);
          num_repeat_units = size / repeat_unit_size;
          
          // Note shift to +1 to get to where the first unit of a repeat would be for INS
          original_num_repeat_units = find_original_num_repeat_units(ref_seq_info[mut["seq_id"]], position+1, repeat_unit_sequence);

          // save normalized position even if we aren't a repeat
          mut["position"] = to_string<int32_t>(position);
          mut["insert_position"] = to_string<int32_t>(insert_position);
          mut["new_seq"] = mutation_sequence;
          
        } // <-------  End of shifting of consensus mutations
        
        if (original_num_repeat_units * repeat_unit_size < minimum_tandem_repeat_length)
          goto next_mutation;
        
        if (original_num_repeat_units + num_repeat_units < minimum_repeat_ref_copies)
          goto next_mutation;
        
        mut.erase("repeat_seq");
        if (repeat_unit_size <= maximum_repeat_sequence_length_to_show)
          mut["repeat_seq"] = repeat_unit_sequence;
        mut["repeat_length"] = s(repeat_unit_size);
        mut["repeat_ref_copies"] = s(original_num_repeat_units);
        mut["repeat_new_copies"] = s(original_num_repeat_units + num_repeat_units);
      }
      
      else if (mut._type == DEL) {
        
        int32_t size = from_string<int32_t>(mut["size"]);
        
        int32_t position = from_string<int32_t>(mut["position"]);
        
        string mutation_sequence = ref_seq_info.get_sequence_1_start_size(mut["seq_id"], position, size);
        
        uint32_t repeat_unit_size;
        string repeat_unit_sequence;
        find_repeat_unit(mutation_sequence, repeat_unit_size, repeat_unit_sequence);
        
        find_repeat_unit(mutation_sequence, repeat_unit_size, repeat_unit_sequence);
        uint32_t num_repeat_units = size / repeat_unit_size;
        
        // Note shift to +size to get to the spot immediately past all reference repeats
        uint32_t original_num_repeat_units = find_original_num_repeat_units(ref_seq_info[mut["seq_id"]], position+size, repeat_unit_sequence);
        
        if (polymorphic) {
          if (!written.overlaps && !mut.entry_exists("mediated") && !mut.entry_exists("between")) {
            shift_right_before(ref_seq_info[mut["seq_id"]], mut, has_barrier ? &barrier : NULL);
          }
        } else { // Begin shifting of consensus mutations ---->
        
          // Remember where the author put it, so we can tell a shift-induced overlap from one
          // that was already in the input.
          int32_t position_before_shift = position;

          normalizeDELposition(ref_seq_info[mut["seq_id"]], mut, repeat_unit_sequence);

          // Did we get shifted into the position of the next mutation? Then back off.
          // Only if the shift is what created the overlap: a deletion that already covered
          // last_mut in the input is not ours to move. Backing off from that pushes the deletion
          // LEFT of where the author put it, onto bases it was never equivalent to, and the
          // distance moved tracks last_mut's coordinate -- so the same authored deletion lands
          // somewhere different in every sample that happens to carry a mutation inside it.
          // Requiring the original interval to end before last_mut also bounds the result from
          // below: position_before_shift <= last_mut position - size whenever this fires.
          bool overlap_existed_before_shift =
              last_mut && (mut[SEQ_ID] == last_mut->get(SEQ_ID))
              && (cReferenceCoordinate(position_before_shift + size - 1) >= last_mut->get_reference_coordinate_start());

          if (last_mut && !overlap_existed_before_shift && !gd.applied_before_id(last_mut->_id, mut._id) && (mut[SEQ_ID] == last_mut->get(SEQ_ID)) && (mut.get_reference_coordinate_end() >= last_mut->get_reference_coordinate_start())) {
            // The position of this insert mutation should be as many bases as the
            // deletion is long before the next mutation
            mut["position"] = s(n(last_mut->get("position")) - size);
          }
        } // <-------  End of shifting of consensus mutations

        // Normalize may actually change the sequence used for the repeat... so call again here.
        position = from_string<int32_t>(mut["position"]);
        mutation_sequence = ref_seq_info.get_sequence_1_start_size(mut["seq_id"], position, size);

        find_repeat_unit(mutation_sequence, repeat_unit_size, repeat_unit_sequence);
        num_repeat_units = size / repeat_unit_size;
        
        // Note shift to +size to get to the spot immediately past all reference repeats
        original_num_repeat_units = find_original_num_repeat_units(ref_seq_info[mut["seq_id"]], position+size, repeat_unit_sequence);

        if (original_num_repeat_units * repeat_unit_size < minimum_tandem_repeat_length)
          goto next_mutation;
        
        if (original_num_repeat_units < minimum_repeat_ref_copies)
          goto next_mutation;
        
        // We only count if there is at least one unit remaining...
        if (original_num_repeat_units - num_repeat_units == 0)
          goto next_mutation;
        
        mut.erase("repeat_seq");
        if (repeat_unit_size <= maximum_repeat_sequence_length_to_show)
          mut["repeat_seq"] = repeat_unit_sequence;
        mut["repeat_length"] = s(repeat_unit_size);
        mut["repeat_ref_copies"] = s(original_num_repeat_units);
        mut["repeat_new_copies"] = s(original_num_repeat_units - num_repeat_units);
      }
      
      // always save this mutation as the last one
      next_mutation: {
        last_mut = &**it;

        const cReferenceCoordinate start = mut.get_reference_coordinate_start();
        if (group_position.empty()) {
          if (!has_barrier || (start < barrier)) barrier = start;
          has_barrier = true;
        } else {
          if (!has_group_barrier || (start < group_barrier)) group_barrier = start;
          has_group_barrier = true;
        }
      }
    }
  }
  
  void MutationPredictor::normalize_INS_to_AMP(Settings& settings, Summary& summary, cGenomeDiff& gd) {
    (void) summary;
    
    int32_t AMP_size_cutoff = settings.size_cutoff_AMP_becomes_INS_DEL_mutation;
    
    // Convert all AMP to INS
    //   so that INS/DEL normalization can take care of them
    diff_entry_list_t mut_list = gd.mutation_list();
    
    // Convert some INS back to AMP
    //   because they are too big to treat as INS
    for(diff_entry_list_t::iterator it=mut_list.begin(); it!=mut_list.end(); it++) {
      cDiffEntry& mut = **it;
      if (mut._type != INS)
        continue;

      // Neither is ours to rewrite: one is kept as it is written, and the position of the other
      // is not a reference coordinate.
      if (mut.entry_exists("no_normalize") || mut.entry_exists("within"))
        continue;
      
      if (!mut.entry_exists("repeat_length"))
        continue;
      
      int32_t unit_size = from_string<int32_t>(mut["repeat_length"]);
      
      // bail if the repeat length is not long enough
      // even if it could be if we broke into sub-repeats
      if (unit_size <= AMP_size_cutoff)
        continue;
      
      int32_t new_copy_number = from_string<uint32_t>(mut["repeat_new_copies"]);
      
      mut._type = AMP;
      int32_t pos = from_string<uint32_t>(mut[POSITION]) - unit_size * from_string<uint32_t>(mut["repeat_ref_copies"]) + 1;
      // note shift back up of position by one is correct
      // because INS are after this position, but AMP start at this position
      mut["position"] = to_string<int32_t>(pos);
      mut["new_copy_number"] = mut["repeat_new_copies"];
      mut["size"] = mut["repeat_length"];
      
      // delete all the repeat information...
      mut.erase(NEW_SEQ);
      mut.erase("insert_position");
      mut.erase("repeat_length");
      mut.erase("repeat_sequence");
      mut.erase("repeat_new_copies");
      mut.erase("repeat_ref_copies");
    }
  }

  //////////////////////////////////////////////////////////////////////////////
  // Gene conversion detection -- see predict_gene_conversions in the header.
  //////////////////////////////////////////////////////////////////////////////

  namespace {

    bool gc_all_ACGT(const string& s)
    {
      if (s.empty()) return false;
      for (size_t i = 0; i < s.size(); i++) {
        char c = s[i];
        if ((c != 'A') && (c != 'C') && (c != 'G') && (c != 'T')) return false;
      }
      return true;
    }

    // Only consensus SNP/INS/DEL/SUB with nothing that pins them to another mutation or a repeat.
    bool gc_eligible(cDiffEntry& mut)
    {
      if ((mut._type != SNP) && (mut._type != INS) && (mut._type != DEL) && (mut._type != SUB))
        return false;
      if (mut.is_polymorphism()) return false;
      if (mut.entry_exists("within") || mut.entry_exists("before") || mut.entry_exists("no_normalize")
          || mut.entry_exists("mediated") || mut.entry_exists("between"))
        return false;

      if ((mut._type == DEL) || (mut._type == SUB)) {
        if (!mut.entry_exists(SIZE)) return false;
        if (from_string<int32_t>(mut[SIZE]) < 1) return false;
      }
      if ((mut._type == SNP) || (mut._type == INS) || (mut._type == SUB)) {
        if (!mut.entry_exists(NEW_SEQ)) return false;
        if (!gc_all_ACGT(to_upper(mut[NEW_SEQ]))) return false;
      }
      return true;
    }

    int32_t gc_start(cDiffEntry& mut) { return mut.get_reference_coordinate_start().get_position(); }
    int32_t gc_end(cDiffEntry& mut)   { return mut.get_reference_coordinate_end().get_position(); }

    // An eligible mutation and where it lands in its sequence's mutated form. The footprint is
    // always a pair of indices of REFERENCE bases (ref_pos != 0): a SNP's own base, or for
    // INS/DEL/SUB the reference base just left and just right of the changed run.
    // footprint_start == -1 means the member could not be placed (an anchor fell off the end of
    // the sequence) and can never be explained.
    struct cGCMember {
      diff_entry_ptr_t mut;
      uint32_t         tid;
      int32_t          footprint_start;
      int32_t          footprint_end;
      bool             removed;
      cGCMember(diff_entry_ptr_t m, uint32_t t) : mut(m), tid(t), footprint_start(-1), footprint_end(-1), removed(false) {}
    };

    // One reference sequence with every eligible mutation applied, and the bookkeeping that ties
    // its bases back to reference coordinates and keeps tracts off other mutations.
    struct cGCMutatedSequence {
      string          seq;            // the mutated bases
      vector<int32_t> ref_pos;        // per mutated base: reference coordinate, 0 if inserted
      vector<int32_t> index_of_ref;   // per reference coordinate (1-based): mutated index, -1 if deleted
      vector<uint8_t> blocked;        // per mutated base: 1 = a tract may not include it
      vector<uint8_t> no_cross;       // per mutated base i: 1 = a tract may not span both i and i+1
      bool            usable;
    };

    // Applies the members on one sequence (sorted by position) to it. Returns false when two
    // members claim the same reference bases, which a validated Genome Diff never does but an
    // unchecked one (NORMALIZE -x) might; that sequence is then left alone.
    bool gc_build_mutated_sequence(const cAnnotatedSequence& seq, vector<cGCMember>& members,
                                   const vector<size_t>& ids, cGCMutatedSequence& ms)
    {
      const int32_t len = seq.get_sequence_length();
      map<int32_t, size_t> snp_at;                            // ref pos -> member
      map<int32_t, vector<pair<int32_t, size_t> > > ins_at;  // ref pos -> (insert_position, member)
      map<int32_t, size_t> replace_at;                        // ref pos -> member (DEL or SUB)
      const size_t kCovered = members.size();                 // a base inside a run, not its start

      for (size_t i = 0; i < ids.size(); i++) {
        size_t m = ids[i];
        cDiffEntry& mut = *members[m].mut;
        int32_t pos = from_string<int32_t>(mut[POSITION]);
        if ((pos < 1) || (pos > len)) return false;
        if (mut._type == SNP) {
          if (snp_at.count(pos) || replace_at.count(pos)) return false;
          snp_at[pos] = m;
        } else if (mut._type == INS) {
          int32_t insert_position = mut.entry_exists(INSERT_POSITION) ? from_string<int32_t>(mut[INSERT_POSITION]) : 1;
          ins_at[pos].push_back(make_pair(insert_position, m));
        } else {
          int32_t size = from_string<int32_t>(mut[SIZE]);
          if (pos + size - 1 > len) return false;
          for (int32_t p = pos; p < pos + size; p++) {
            if (snp_at.count(p) || replace_at.count(p)) return false;
          }
          replace_at[pos] = m;
          for (int32_t p = pos + 1; p < pos + size; p++) replace_at[p] = kCovered;
        }
      }
      for (map<int32_t, vector<pair<int32_t, size_t> > >::iterator it = ins_at.begin(); it != ins_at.end(); it++)
        sort(it->second.begin(), it->second.end());

      ms.seq.clear();
      ms.ref_pos.clear();
      ms.seq.reserve(len);
      ms.ref_pos.reserve(len);
      ms.index_of_ref.assign(len + 1, -1);

      int32_t last_ref_index = -1;         // mutated index of the last emitted reference base
      vector<size_t> pending_right_anchor; // members waiting for the next reference base

      int32_t p = 1;
      while (p <= len) {
        map<int32_t, size_t>::iterator rit = replace_at.find(p);
        if (rit != replace_at.end()) {
          size_t m = rit->second;
          if (m == kCovered) return false;
          cDiffEntry& mut = *members[m].mut;
          int32_t size = from_string<int32_t>(mut[SIZE]);
          members[m].footprint_start = last_ref_index;
          if (mut._type == SUB) {
            string new_seq = to_upper(mut[NEW_SEQ]);
            for (size_t i = 0; i < new_seq.size(); i++) { ms.seq += new_seq[i]; ms.ref_pos.push_back(0); }
          }
          pending_right_anchor.push_back(m);
          p += size;
          continue;
        }

        map<int32_t, size_t>::iterator sit = snp_at.find(p);
        ms.seq += (sit != snp_at.end()) ? to_upper(members[sit->second].mut->get(NEW_SEQ))[0] : seq.get_sequence_1(p);
        ms.ref_pos.push_back(p);
        int32_t index = ms.seq.size() - 1;
        ms.index_of_ref[p] = index;
        if (sit != snp_at.end()) {
          members[sit->second].footprint_start = index;
          members[sit->second].footprint_end = index;
        }
        for (size_t i = 0; i < pending_right_anchor.size(); i++)
          members[pending_right_anchor[i]].footprint_end = index;
        pending_right_anchor.clear();
        last_ref_index = index;

        map<int32_t, vector<pair<int32_t, size_t> > >::iterator iit = ins_at.find(p);
        if (iit != ins_at.end()) {
          for (size_t i = 0; i < iit->second.size(); i++) {
            size_t m = iit->second[i].second;
            members[m].footprint_start = last_ref_index;
            string new_seq = to_upper(members[m].mut->get(NEW_SEQ));
            for (size_t j = 0; j < new_seq.size(); j++) { ms.seq += new_seq[j]; ms.ref_pos.push_back(0); }
            pending_right_anchor.push_back(m);
          }
        }
        p++;
      }

      for (size_t i = 0; i < ids.size(); i++) {
        cGCMember& m = members[ids[i]];
        if ((m.footprint_start < 0) || (m.footprint_end < 0)) { m.footprint_start = -1; m.footprint_end = -1; }
      }
      ms.blocked.assign(ms.seq.size(), 0);
      ms.no_cross.assign(ms.seq.size(), 0);
      return true;
    }

    // One candidate donor: mutated index i aligns to index i + offset of the donor string (the
    // reference sequence target_id, forward or reverse-complemented). [start, end] is the
    // identical stretch around the seed, in mutated indices.
    struct cGCDonorHit {
      uint32_t       target_id;
      bool           reverse;
      int32_t        offset;
      int32_t        start;
      int32_t        end;
      vector<size_t> explained;            // members whose footprints lie inside the stretch
      int32_t        donor_forward_start;  // lowest forward coordinate of the identical stretch

      int32_t identical_length() const { return end - start + 1; }
    };

    // Order candidate donors: most explained, longest identical stretch, forward strand first,
    // reference order, lowest coordinate.
    bool gc_hit_better(const cGCDonorHit& a, const cGCDonorHit& b)
    {
      if (a.explained.size() != b.explained.size()) return a.explained.size() > b.explained.size();
      if (a.identical_length() != b.identical_length()) return a.identical_length() > b.identical_length();
      if (a.reverse != b.reverse) return !a.reverse;
      if (a.target_id != b.target_id) return a.target_id < b.target_id;
      return a.donor_forward_start < b.donor_forward_start;
    }

    // The reference k-mer index, shared with junction scoring (kmer_index.h).
    typedef cKmerIndex cGCKmerIndex;

    // The eligible mutations of a diff applied to their sequences, ready for donor searches.
    struct cGCContext {
      vector<cGCMember>                       members;
      vector<cGCMutatedSequence>              mutated;   // per reference sequence
      vector<vector<pair<int32_t, size_t> > > starts;    // per sequence: (footprint_start, member), sorted
    };

    void gc_build_context(cGenomeDiff& gd, cReferenceSequences& ref_seq_info, bool warn, cGCContext& ctx)
    {
      const size_t num_seqs = ref_seq_info.size();
      vector<cGCMember>& members = ctx.members;
      vector<cGCMutatedSequence>& mutated = ctx.mutated;
      vector<vector<pair<int32_t, size_t> > >& starts = ctx.starts;
      members.clear();

      // Sort the mutations into the eligible ones, which become the mutated sequences, and the
      // rest, which become bases no tract may cover.
      gd.sort();
      diff_entry_list_t muts = gd.mutation_list();
      vector<vector<size_t> > members_on(num_seqs);
      vector<pair<uint32_t, diff_entry_ptr_t> > others;
      for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
        cDiffEntry& mut = **it;
        uint32_t tid = 0;
        while ((tid < num_seqs) && (ref_seq_info[tid].m_seq_id != mut[SEQ_ID])) tid++;
        if (tid == num_seqs) continue;
        if (gc_eligible(mut)) {
          members_on[tid].push_back(members.size());
          members.push_back(cGCMember(*it, tid));
        } else {
          others.push_back(make_pair(tid, *it));
        }
      }

      mutated.assign(num_seqs, cGCMutatedSequence());
      for (size_t tid = 0; tid < num_seqs; tid++) {
        mutated[tid].usable = gc_build_mutated_sequence(ref_seq_info[tid], members, members_on[tid], mutated[tid]);
        if (!mutated[tid].usable && warn) {
          WARN("Mutations on reference sequence " + ref_seq_info[tid].m_seq_id + " overlap, so no gene conversions were looked for there.");
        }
      }
      for (size_t i = 0; i < others.size(); i++) {
        cGCMutatedSequence& ms = mutated[others[i].first];
        if (!ms.usable) continue;
        cDiffEntry& other = *others[i].second;
        const int32_t len = ms.index_of_ref.size() - 1;
        int32_t s = max(1, min(len, gc_start(other)));
        int32_t e = max(1, min(len, gc_end(other)));
        if (other._type == INS) {
          // An insertion after base s sits between s and s+1: a tract may end at s or begin at
          // s+1, but not contain both.
          if (ms.index_of_ref[s] >= 0) ms.no_cross[ms.index_of_ref[s]] = 1;
        } else {
          for (int32_t p = s; p <= e; p++) {
            if (ms.index_of_ref[p] >= 0) ms.blocked[ms.index_of_ref[p]] = 1;
          }
        }
      }

      // Members of each sequence ordered by where they start, for finding the ones a stretch covers.
      starts.assign(num_seqs, vector<pair<int32_t, size_t> >());
      for (size_t m = 0; m < members.size(); m++) {
        if (members[m].footprint_start >= 0)
          starts[members[m].tid].push_back(make_pair(members[m].footprint_start, m));
      }
      for (size_t tid = 0; tid < num_seqs; tid++) sort(starts[tid].begin(), starts[tid].end());
    }

    // Every place in the reference, on either strand, that the mutated sequence around member m
    // matches exactly over at least minimum_identical_length bases that contain the member. Hits
    // come in the order the index gives them.
    void gc_find_donor_hits(const cGCContext& ctx, size_t m, const vector<string>& fwd, const vector<string>& rc,
                            const cGCKmerIndex& index, int32_t k, int32_t minimum_identical_length,
                            vector<cGCDonorHit>& hits)
    {
      hits.clear();
      const cGCMember& member = ctx.members[m];
      if (member.footprint_start < 0) return;
      const uint32_t self_tid = member.tid;
      const cGCMutatedSequence& ms = ctx.mutated[self_tid];
      if (!ms.usable) return;
      const string& M = ms.seq;
      const int32_t M_size = M.size();
      if (M_size < k) return;
      vector<uint32_t> found;

      // The seed: k bases of the mutated sequence centered on this mutation.
      int32_t s = (member.footprint_start + member.footprint_end) / 2 - k / 2;
      s = max(0, min(s, M_size - k));
      string seed = M.substr(s, k);
      if (!gc_all_ACGT(seed)) return;
      bool seed_touches_other = false;
      for (int32_t i = s; i < s + k; i++) {
        if (ms.blocked[i] || ((i + 1 < s + k) && ms.no_cross[i])) { seed_touches_other = true; break; }
      }
      if (seed_touches_other) return;

      // A seed on the reverse strand of a sequence is the reverse complement of the seed on
      // its forward strand, which is the only strand indexed.
      const string seed_rc = reverse_complement(seed);

      set<pair<pair<uint32_t, bool>, int32_t> > seen;
      for (int strand = 0; strand < 2; strand++) {
        const bool reverse = (strand == 1);
        index.find(reverse ? seed_rc : seed, found);

        for (size_t f = 0; f < found.size(); f++) {
          uint32_t tid, fpos;
          index.locate(found[f], tid, fpos);
          const string& D = reverse ? rc[tid] : fwd[tid];
          const int32_t L = D.size();
          if (static_cast<int32_t>(fpos) + k > L) continue;
          // The index only matched the first key_length bases; check the whole seed.
          if (fwd[tid].compare(fpos, k, reverse ? seed_rc : seed) != 0) continue;
          // Where that forward occurrence sits in the strand string we extend along.
          const int32_t pos = reverse ? (L - static_cast<int32_t>(fpos) - k) : static_cast<int32_t>(fpos);
          const int32_t offset = pos - s;
          if (!seen.insert(make_pair(make_pair(tid, reverse), offset)).second) continue;

          // Extend the exact match in both directions along the mutated sequence, never onto
          // another mutation's bases. N never matches.
          int32_t l = s, dl = s + offset;
          while ((l > 0) && (dl > 0) && (M[l-1] == D[dl-1]) && (M[l-1] != 'N')
                 && !ms.blocked[l-1] && !ms.no_cross[l-1]) { l--; dl--; }
          int32_t r = s + k - 1, dr = r + offset;
          while ((r + 1 < M_size) && (dr + 1 < L) && (M[r+1] == D[dr+1]) && (M[r+1] != 'N')
                 && !ms.blocked[r+1] && !ms.no_cross[r]) { r++; dr++; }

          cGCDonorHit hit;
          hit.target_id = tid;
          hit.reverse = reverse;
          hit.offset = offset;
          hit.start = l;
          hit.end = r;
          hit.donor_forward_start = reverse ? (L - dr) : (dl + 1);
          const int32_t donor_forward_end = reverse ? (L - dl) : (dr + 1);

          // The recipient bases this stretch covers, in forward reference coordinates.
          int32_t recip_start = 0, recip_end = 0;
          for (int32_t i = l; i <= r; i++) {
            if (ms.ref_pos[i] == 0) continue;
            if (recip_start == 0) recip_start = ms.ref_pos[i];
            recip_end = ms.ref_pos[i];
          }
          // A donor that overlaps the stretch it explains is the same locus seen through a
          // tandem repeat's register shift, not a second copy.
          if ((tid == self_tid) && (recip_start != 0)
              && (hit.donor_forward_start <= recip_end) && (donor_forward_end >= recip_start))
            continue;

          const vector<pair<int32_t, size_t> >& on = ctx.starts[self_tid];
          for (vector<pair<int32_t, size_t> >::const_iterator it = lower_bound(on.begin(), on.end(), make_pair(l, size_t(0)));
               (it != on.end()) && (it->first <= r); it++) {
            const cGCMember& candidate = ctx.members[it->second];
            if (!candidate.removed && (candidate.footprint_end <= r)) hit.explained.push_back(it->second);
          }
          // One mutation is enough to propose a tract; whether it stands is decided once every
          // tract is known (gc_take_back_unsupported).
          if (hit.explained.empty()) continue;
          if (hit.identical_length() < minimum_identical_length) continue;

          hits.push_back(hit);
        }
      }
    }

    // One entry of a POSSIBLE_DONORS list: forward-strand coordinates, low to high, and the
    // donor's strand relative to the recipient.
    string possible_donor_string(const string& seq_id, int32_t lo, int32_t hi, bool reverse)
    {
      return seq_id + ":" + to_string(lo) + ((hi != lo) ? "-" + to_string(hi) : "") + (reverse ? "(-)" : "(+)");
    }

    // Take back the proposed tracts that rest on too little, putting the mutations each replaced
    // back in the diff. Returns how many were taken back and removes their ids from `proposed`.
    //
    // A mutation that happens to produce what another copy has is not a conversion. A random base
    // change at a position where two copies differ lands on the other copy's base one time in three.
    // An insertion or deletion at a repeat usually leaves a junction that reads like some other copy
    // of the repeat: a deletion between two short direct repeats, with a third copy elsewhere, used
    // to be rewritten as a CON that replaced hundreds of bases with a shorter "donor". Several
    // mutations that all read as one donor are a different matter, so a tract stands when its EVENT
    // explains at least minimum_mutations. An event is a run of neighbouring proposed tracts on one
    // sequence with the same donor in the same ungapped frame: a mutation of its own inside a
    // converted region splits the conversion into two tracts around it, and the two halves vouch
    // for each other. A tract listed in `confirmed` (the reads confirmed it) always stands.
    int32_t gc_take_back_unsupported(cGenomeDiff& gd, cReferenceSequences& ref, const vector<string>& fwd,
                                     set<string>& proposed, map<string, vector<cDiffEntry> >& replaced,
                                     const set<string>& confirmed, int32_t minimum_mutations, bool verbose)
    {
      if (minimum_mutations <= 1) return 0;
      gd.sort();
      diff_entry_list_t cons = gd.get_list(make_vector<gd_entry_type>(CON));

      // The frame of each proposed tract: donor, strand, and the offset from a recipient coordinate
      // to its index in the donor's strand string. A tract that nets an indel has no single frame.
      struct Frame {
        static string of(const cDiffEntry& con, cReferenceSequences& ref, const vector<string>& fwd) {
          const int64_t P = from_string<int64_t>(con.get(POSITION));
          const int64_t size = from_string<int64_t>(con.get(SIZE));
          uint32_t donor_tid, region_start, region_end;
          ref.parse_region(con.get(REGION), donor_tid, region_start, region_end);
          const bool reverse = region_start > region_end;
          const int64_t donor_size = (reverse ? (region_start - region_end) : (region_end - region_start)) + 1;
          if (donor_size != size) return "";
          const int64_t offset = reverse ? (static_cast<int64_t>(fwd[donor_tid].size()) - region_start) - (P - 1)
                                         : static_cast<int64_t>(region_start - 1) - (P - 1);
          return to_string(donor_tid) + (reverse ? "-" : "+") + to_string(offset);
        }
      };

      // Walk the proposed tracts in order; neighbours on one sequence with one frame are one event.
      vector<vector<diff_entry_ptr_t> > events;
      string last_seq_id, last_frame;
      for (diff_entry_list_t::iterator it = cons.begin(); it != cons.end(); it++) {
        cDiffEntry& con = **it;
        if (!proposed.count(con._id) || !replaced.count(con._id)) { last_frame = ""; continue; }
        string frame = Frame::of(con, ref, fwd);
        if (!frame.empty() && (frame == last_frame) && (con[SEQ_ID] == last_seq_id)) events.back().push_back(*it);
        else events.push_back(vector<diff_entry_ptr_t>(1, *it));
        last_seq_id = con[SEQ_ID];
        last_frame = frame;
      }

      int32_t num_taken_back = 0;
      for (size_t e = 0; e < events.size(); e++) {
        size_t explained = 0;
        bool stands = false;
        for (size_t i = 0; i < events[e].size(); i++) {
          explained += replaced[events[e][i]->_id].size();
          if (confirmed.count(events[e][i]->_id)) stands = true;
        }
        if (stands || (static_cast<int32_t>(explained) >= minimum_mutations)) continue;
        for (size_t i = 0; i < events[e].size(); i++) {
          const string id = events[e][i]->_id;
          if (verbose) cerr << "  taken back (" << explained << " mutation(s), not confirmed by reads): " << events[e][i]->as_string() << endl;
          diff_entry_list_t* entries = gd.get_mutable_list_ptr();
          for (diff_entry_list_t::iterator d = entries->begin(); d != entries->end(); d++) {
            if (&(**d) == &(*events[e][i])) { gd.remove(d); break; }
          }
          // The mutations come back as they were; mark_possible_donors marks them afterwards.
          vector<cDiffEntry>& kept = replaced[id];
          for (size_t j = 0; j < kept.size(); j++) gd.add(kept[j], false);
          proposed.erase(id);
          num_taken_back++;
        }
      }
      if (num_taken_back) gd.sort();
      return num_taken_back;
    }

  } // anonymous namespace

  int32_t MutationPredictor::predict_gene_conversions(cGenomeDiff& gd, const cGeneConversionOptions& options,
                                                      map<string, vector<cDiffEntry> >* replaced_by_con)
  {
    const int32_t k = options.seed_length;
    const size_t num_seqs = ref_seq_info.size();

    // Marks left on mutations and their RA evidence by an earlier prediction on this diff are
    // stale. A mark on missing coverage is not: only the pipeline, which has the reads, can make it.
    {
      diff_entry_list_t* entries = gd.get_mutable_list_ptr();
      for (diff_entry_list_t::iterator it = entries->begin(); it != entries->end(); it++) {
        if ((*it)->is_mutation() || ((*it)->_type == RA)) (*it)->erase(POSSIBLE_DONORS);
      }
    }

    // Not calling: nothing is proposed, and what could have been is only marked.
    if (!options.call_conversions) {
      if (!replaced_by_con) mark_possible_donors(gd, options);
      return 0;
    }

    // The two strands of every reference sequence, and a k-mer index of the forward strand.
    vector<string> fwd(num_seqs);
    vector<string> rc(num_seqs);
    for (size_t tid = 0; tid < num_seqs; tid++) {
      fwd[tid] = ref_seq_info[tid].m_fasta_sequence.get_sequence();
      rc[tid] = reverse_complement(fwd[tid]);
    }
    cGCKmerIndex index;
    index.build(fwd, k);

    cGCContext ctx;
    gc_build_context(gd, ref_seq_info, true, ctx);
    vector<cGCMember>& members = ctx.members;
    vector<cGCMutatedSequence>& mutated = ctx.mutated;

    if (options.verbose)
      cerr << "  " << members.size() << " mutation(s) eligible for gene conversion." << endl;

    int32_t num_created = 0;
    map<string, vector<cDiffEntry> > replaced_here;
    map<string, vector<cDiffEntry> >& replaced = replaced_by_con ? *replaced_by_con : replaced_here;

    for (size_t m = 0; m < members.size(); m++) {
      cGCMember& member = members[m];
      if (member.removed || (member.footprint_start < 0)) continue;
      const uint32_t self_tid = member.tid;
      cGCMutatedSequence& ms = mutated[self_tid];
      if (!ms.usable) continue;
      const string& M = ms.seq;
      const int32_t M_size = M.size();
      if (M_size < k) continue;

      // Every donor that explains this mutation; the best one is proposed.
      vector<cGCDonorHit> hits;
      gc_find_donor_hits(ctx, m, fwd, rc, index, k, options.minimum_identical_length, hits);
      bool accepted = false;
      cGCDonorHit best;
      for (size_t h = 0; h < hits.size(); h++) {
        if (!accepted || gc_hit_better(hits[h], best)) { best = hits[h]; accepted = true; }
      }
      if (!accepted) continue;

      // The tract is the whole identical stretch: every base the donor and the converted
      // recipient share, not just the span of the replaced mutations. That is the maximal extent
      // rule -- the conversion could have happened anywhere within it -- and it is what gives a
      // one-base conversion a tract long enough to say which strand the donor is on.
      //
      // The stretch may begin or end on a base the cluster inserted (an INS or SUB whose other
      // anchor lies outside it, and which therefore stays a separate mutation). The tract has to
      // start and end on reference bases, so it is trimmed inward to the first and last reference
      // bases of the stretch; the leftover mutation then sits just outside it.
      int32_t ma = best.start;
      while ((ma <= best.end) && (ms.ref_pos[ma] == 0)) ma++;
      int32_t mb = best.end;
      while ((mb >= ma) && (ms.ref_pos[mb] == 0)) mb--;
      if (ma > mb) continue;

      const int32_t position = ms.ref_pos[ma];
      const int32_t size = ms.ref_pos[mb] - position + 1;
      const int32_t da = ma + best.offset;
      const int32_t db = mb + best.offset;
      if (db - da + 1 < 2) continue;   // APPLY rejects a one-base donor region
      const int32_t donor_len = static_cast<int32_t>(fwd[best.target_id].size());
      const string& donor_seq_id = ref_seq_info[best.target_id].m_seq_id;
      int32_t region_start, region_end;
      if (!best.reverse) { region_start = da + 1; region_end = db + 1; }
      else               { region_start = donor_len - da; region_end = donor_len - db; }

      // Read the donor back exactly the way APPLY will, and insist it is the mutated tract.
      string donor = ref_seq_info[best.target_id].get_sequence_1(min(region_start, region_end), max(region_start, region_end));
      if (best.reverse) donor = reverse_complement(donor);
      ASSERT(donor == M.substr(ma, mb - ma + 1), "Gene conversion donor does not reproduce the mutated sequence at " + ref_seq_info[self_tid].m_seq_id + ":" + to_string(position));

      cDiffEntry con(CON);
      con[SEQ_ID] = ref_seq_info[self_tid].m_seq_id;
      con[POSITION] = to_string(position);
      con[SIZE] = to_string(size);
      con[REGION] = donor_seq_id + ":" + to_string(region_start) + "-" + to_string(region_end);

      // The CON inherits every piece of evidence the mutations it replaces had.
      for (size_t j = 0; j < best.explained.size(); j++) {
        cGCMember& replaced = members[best.explained[j]];
        replaced.removed = true;
        for (size_t e = 0; e < replaced.mut->_evidence.size(); e++) {
          const string& id = replaced.mut->_evidence[e];
          if (find(con._evidence.begin(), con._evidence.end(), id) == con._evidence.end())
            con._evidence.push_back(id);
        }
      }
      diff_entry_list_t* entries = gd.get_mutable_list_ptr();
      for (diff_entry_list_t::iterator it = entries->begin(); it != entries->end(); ) {
        bool replaced = false;
        for (size_t j = 0; j < best.explained.size(); j++) {
          if (&(**it) == &(*members[best.explained[j]].mut)) { replaced = true; break; }
        }
        if (replaced) it = gd.remove(it);
        else it++;
      }
      diff_entry_ptr_t added = gd.add(con, true);
      num_created++;
      {
        vector<cDiffEntry>& kept = replaced[added->_id];
        for (size_t j = 0; j < best.explained.size(); j++) kept.push_back(*members[best.explained[j]].mut);
      }

      // No later tract may overlap this one.
      for (int32_t i = ma; i <= mb; i++) ms.blocked[i] = 1;

      if (options.verbose) {
        cerr << "  " << best.explained.size() << " mutation(s) explained by " << best.identical_length()
             << " bp identical to " << con[REGION] << ": " << added->as_string() << endl;
      }
    }

    gd.sort();
    // A caller that asked for the replaced mutations decides for itself which tracts stand.
    if (!replaced_by_con) {
      set<string> ids;
      for (map<string, vector<cDiffEntry> >::iterator it = replaced.begin(); it != replaced.end(); it++) ids.insert(it->first);
      num_created -= gc_take_back_unsupported(gd, ref_seq_info, fwd, ids, replaced, set<string>(), options.minimum_mutations, options.verbose);
      mark_possible_donors(gd, options);
    }
    return num_created;
  }

  void MutationPredictor::mark_possible_donors(cGenomeDiff& gd, const cGeneConversionOptions& options)
  {
    const int32_t k = options.seed_length;
    const size_t num_seqs = ref_seq_info.size();
    vector<string> fwd(num_seqs);
    vector<string> rc(num_seqs);
    for (size_t tid = 0; tid < num_seqs; tid++) {
      fwd[tid] = ref_seq_info[tid].m_fasta_sequence.get_sequence();
      rc[tid] = reverse_complement(fwd[tid]);
    }
    cGCKmerIndex index;
    index.build(fwd, k);

    gd.sort();
    cGCContext ctx;
    gc_build_context(gd, ref_seq_info, false, ctx);

    map<string, diff_entry_ptr_t> ra_by_id;
    {
      diff_entry_list_t ra = gd.get_list(make_vector<gd_entry_type>(RA));
      for (diff_entry_list_t::iterator it = ra.begin(); it != ra.end(); it++) ra_by_id[(*it)->_id] = *it;
    }

    int32_t num_marked = 0;
    vector<cGCDonorHit> hits;
    for (size_t m = 0; m < ctx.members.size(); m++) {
      const cGCMember& member = ctx.members[m];
      gc_find_donor_hits(ctx, m, fwd, rc, index, k, options.minimum_identical_length, hits);

      // The donor bases that correspond to the mutation itself: a SNP's base, the new bases of an
      // INS or SUB, the two bases on either side of a deletion point.
      int32_t a = member.footprint_start, b = member.footprint_end;
      if (b - a >= 2) { a++; b--; }
      set<pair<pair<uint32_t, int32_t>, pair<int32_t, bool> > > donors;   // sequence, low, high, reverse
      for (size_t h = 0; h < hits.size(); h++) {
        const cGCDonorHit& hit = hits[h];
        if (find(hit.explained.begin(), hit.explained.end(), m) == hit.explained.end()) continue;
        const int32_t L = fwd[hit.target_id].size();
        const int32_t da = a + hit.offset, db = b + hit.offset;
        const int32_t lo = hit.reverse ? (L - db) : (da + 1);
        const int32_t hi = hit.reverse ? (L - da) : (db + 1);
        donors.insert(make_pair(make_pair(hit.target_id, lo), make_pair(hi, hit.reverse)));
      }
      if (donors.empty()) continue;

      string value;
      for (set<pair<pair<uint32_t, int32_t>, pair<int32_t, bool> > >::const_iterator d = donors.begin(); d != donors.end(); d++) {
        if (!value.empty()) value += ",";
        value += possible_donor_string(ref_seq_info[d->first.first].m_seq_id, d->first.second, d->second.first, d->second.second);
      }
      cDiffEntry& mut = *member.mut;
      mut[POSSIBLE_DONORS] = value;
      for (size_t v = 0; v < mut._evidence.size(); v++) {
        map<string, diff_entry_ptr_t>::iterator r = ra_by_id.find(mut._evidence[v]);
        if (r != ra_by_id.end()) (*r->second)[POSSIBLE_DONORS] = value;
      }
      num_marked++;
      if (options.verbose) cerr << "  possible donors of " << mut.as_string() << endl;
    }
    if (options.verbose) cerr << "  " << num_marked << " mutation(s) marked with possible gene conversion donors." << endl;
  }

  //////////////////////////////////////////////////////////////////////////////
  // Gene conversions in the pipeline: evidence claiming and read-based extents.
  //////////////////////////////////////////////////////////////////////////////

  namespace {

    // How a recipient sequence lines up with its donor: recipient coordinate x (1-based) is aligned
    // to index x-1+offset of the donor's strand string (its forward sequence, or the reverse
    // complement of the whole sequence). The same frame cGCDonorHit uses.
    struct cGCMapping {
      uint32_t donor_tid;
      bool     reverse;
      int64_t  offset;
      bool operator==(const cGCMapping& o) const { return (donor_tid == o.donor_tid) && (reverse == o.reverse) && (offset == o.offset); }
    };

    char gc_complement(char c)
    {
      switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default:  return 'N';
      }
    }

    // The donor base aligned to recipient x, written in the recipient's frame; N when off the donor.
    char gc_donor_base(const cGCMapping& m, const vector<string>& fwd, const vector<string>& rc, int32_t x)
    {
      const string& D = m.reverse ? rc[m.donor_tid] : fwd[m.donor_tid];
      int64_t i = x - 1 + m.offset;
      if ((i < 0) || (i >= static_cast<int64_t>(D.size()))) return 'N';
      return D[i];
    }

    // The forward donor coordinate aligned to recipient x.
    int32_t gc_donor_pos(const cGCMapping& m, int32_t donor_len, int32_t x)
    {
      int64_t i = x - 1 + m.offset;
      return m.reverse ? static_cast<int32_t>(donor_len - i) : static_cast<int32_t>(i + 1);
    }

    // The mapping a CON entry describes, if one ungapped frame carries both of its ends (the tract
    // nets no indel). Returns false otherwise.
    bool gc_con_mapping(const cDiffEntry& con, cReferenceSequences& ref, const vector<string>& fwd, cGCMapping& m)
    {
      const int32_t P = n(con.get(POSITION));
      const int32_t Q = P + n(con.get(SIZE)) - 1;
      uint32_t donor_tid, region_start, region_end;
      ref.parse_region(con.get(REGION), donor_tid, region_start, region_end);
      const int32_t donor_len = fwd[donor_tid].size();
      m.donor_tid = donor_tid;
      m.reverse = region_start > region_end;
      m.offset = m.reverse ? (static_cast<int64_t>(donor_len) - region_start) - (P - 1) : static_cast<int64_t>(region_start - 1) - (P - 1);
      return gc_donor_pos(m, donor_len, Q) == static_cast<int32_t>(region_end);
    }

    // Intervals of one sequence that a tract may not include.
    typedef vector<pair<int32_t, int32_t> > gc_interval_list_t;

    bool gc_intervals_hit(const gc_interval_list_t& v, int32_t lo, int32_t hi)
    {
      for (size_t i = 0; i < v.size(); i++) {
        if ((v[i].first <= hi) && (v[i].second >= lo)) return true;
      }
      return false;
    }

    // How many places in the reference, on either strand, carry the k-mer centered on position pos
    // of sequence tid. A count of one means no other copy's reads can tie there.
    int32_t gc_kmer_multiplicity(const cGCKmerIndex& index, const vector<string>& fwd, uint32_t tid, int32_t pos, int32_t k)
    {
      const int32_t L = fwd[tid].size();
      if (L < k) return 1;
      int32_t s = max(0, min(pos - 1 - k / 2, L - k));
      string seed = fwd[tid].substr(s, k);
      if (!gc_all_ACGT(seed)) return 1;
      int32_t count = 0;
      vector<uint32_t> found;
      for (int strand = 0; strand < 2; strand++) {
        string probe = strand ? reverse_complement(seed) : seed;
        index.find(probe, found);
        for (size_t f = 0; f < found.size(); f++) {
          uint32_t t, p;
          index.locate(found[f], t, p);
          if ((static_cast<int32_t>(p) + k <= static_cast<int32_t>(fwd[t].size())) && (fwd[t].compare(p, k, probe) == 0)) count++;
        }
      }
      return max(1, count);
    }

    // Grow [start, end] outward from the middle of the seed in steps, starting with the window around
    // the middle itself, while each window matches the mapped donor at min_identity or better and
    // both sequences last that far. Returns false when not even the first window is homologous.
    bool gc_block_extent(const string& R, const cGCMapping& m, const vector<string>& fwd, const vector<string>& rc,
                         int32_t seed_lo, int32_t seed_hi, int32_t step, double min_identity, int32_t max_extent,
                         int32_t& start, int32_t& end)
    {
      const int32_t len = R.size();
      const int32_t mid = (seed_lo + seed_hi) / 2;
      start = max(1, mid - step / 2);
      end = min(len, mid + step / 2);
      for (int side = -1; side < 2; side++) {
        while (true) {
          int32_t lo, hi;
          if (side < 0)       { lo = start; hi = end; }               // the first window, once
          else if (side == 0) { lo = start - step; hi = start - 1; }
          else                { lo = end + 1; hi = end + step; }
          if ((lo < 1) || (hi > len)) break;
          if ((side > 0) && (hi - start > max_extent)) break;
          if ((side == 0) && (end - lo > max_extent)) break;
          int32_t measurable = 0, matches = 0;
          for (int32_t x = lo; x <= hi; x++) {
            char d = gc_donor_base(m, fwd, rc, x);
            char r = R[x-1];
            if ((d == 'N') || (r == 'N')) continue;
            measurable++;
            if (d == r) matches++;
          }
          bool ok = (measurable >= step / 2) && (matches >= min_identity * measurable);
          if (side < 0) { if (!ok) return false; break; }
          if (!ok) break;
          if (side > 0) end = hi; else start = lo;
        }
      }
      return true;
    }

    // One column where the recipient and its donor differ, and what the reads say there.
    struct cGCColumn {
      int32_t  x;          // recipient coordinate
      int32_t  y;          // forward donor coordinate
      char     native;     // recipient's base
      char     donor;      // donor's base, in the recipient's frame
      uint32_t native_x, donor_x, total_x;   // pile at x
      uint32_t native_y, donor_y, total_y;   // pile at y
      bool     covered_x;
      bool     x_unique;   // no other copy in the reference carries the k-mer around x
      bool     y_unique;   // ... or around y
      int32_t  call;       // +1 reads carry the donor base, -1 the native base, 0 neither cleanly
    };

    // Calls every discriminating column of the block from the two piles.
    //
    // At a column where the copies differ, a read from the converted recipient carries the donor's
    // base, so it fits the donor exactly and the recipient with a mismatch. Whether it is placed at
    // the recipient depends on the reads: a pair whose mate anchors it in the recipient's unique flank
    // is kept there and shows the donor base AT x; a read with no such anchor is placed at the donor,
    // leaving x empty and doubling the depth at y. A column is therefore read from x when x has
    // coverage, and from y otherwise.
    //
    // A third copy of the family that shares the recipient's base can put its own tied reads on x,
    // making a converted column look native, so only columns whose k-mer is unique in the reference
    // are trusted to bound a tract (x_unique); likewise only columns whose donor k-mer is unique are
    // trusted to measure the donor's depth (y_unique), because sister copies inflate the rest.
    void gc_build_columns(const string& R, uint32_t recip_tid, const cGCMapping& m, const vector<string>& fwd, const vector<string>& rc,
                          const cGCKmerIndex& index, int32_t k,
                          int32_t block_start, int32_t block_end,
                          const base_tally_map_t& tallies_x, const base_tally_map_t& tallies_y,
                          uint32_t min_cov_x, uint32_t min_cov_y, double min_fraction,
                          vector<cGCColumn>& columns)
    {
      columns.clear();
      const int32_t donor_len = fwd[m.donor_tid].size();
      for (int32_t x = block_start; x <= block_end; x++) {
        cGCColumn c;
        c.native = R[x-1];
        c.donor = gc_donor_base(m, fwd, rc, x);
        if ((c.native == 'N') || (c.donor == 'N') || (c.native == c.donor)) continue;
        uint8_t native_idx = basechar2index(c.native), donor_idx = basechar2index(c.donor);
        if ((native_idx > 3) || (donor_idx > 3)) continue;
        c.x = x;
        c.y = gc_donor_pos(m, donor_len, x);
        c.native_x = c.donor_x = c.total_x = 0;
        c.native_y = c.donor_y = c.total_y = 0;

        base_tally_map_t::const_iterator tx = tallies_x.find(c.x);
        if (tx != tallies_x.end()) {
          c.native_x = tx->second.n[native_idx];
          c.donor_x = tx->second.n[donor_idx];
          c.total_x = tx->second.total;
        }
        // On the donor's forward strand the two alleles are complemented when the donor is reverse.
        uint8_t native_y_idx = basechar2index(m.reverse ? gc_complement(c.native) : c.native);
        uint8_t donor_y_idx = basechar2index(m.reverse ? gc_complement(c.donor) : c.donor);
        base_tally_map_t::const_iterator ty = tallies_y.find(c.y);
        if (ty != tallies_y.end()) {
          c.native_y = ty->second.n[native_y_idx];
          c.donor_y = ty->second.n[donor_y_idx];
          c.total_y = ty->second.total;
        }

        c.x_unique = (gc_kmer_multiplicity(index, fwd, recip_tid, c.x, k) == 1);
        c.y_unique = (gc_kmer_multiplicity(index, fwd, m.donor_tid, c.y, k) == 1);

        c.covered_x = (c.total_x >= min_cov_x);
        c.call = 0;
        if (c.covered_x) {
          if (c.donor_x >= min_fraction * c.total_x) c.call = +1;
          else if (c.native_x >= min_fraction * c.total_x) c.call = -1;
        } else if ((c.total_y >= min_cov_y) && (c.donor_y >= min_fraction * c.total_y)) {
          c.call = +1;
        }
        columns.push_back(c);
      }
    }

    // What the reads said about one candidate.
    struct cGCReadTract {
      bool    is_conversion;
      bool    is_candidate;             // too few columns to call, but the donor's alleles are there at doubled depth
      int32_t tract_start, tract_end;   // recipient coordinates, maximal identical extent
      int32_t block_start, block_end;   // recipient coordinates, the homology with the donor around the seed
      int32_t n_columns;                // informative columns in the run
      vector<int32_t> run_positions;    // every discriminating position from the run's first column to its last
      double  depth_ratio;              // donor-allele depth inside the run over its baseline
      string  reason;                   // why not, when !is_conversion
    };

    // Every base in [lo, hi] where the recipient (with its donor-reading SNPs applied) differs from
    // the donor must be a column the reads said was converted, or lie inside a CON of the same event;
    // anything else means the tract would rewrite bases nothing supports.
    bool gc_tract_is_supported(const string& R, const cGCMapping& m, const vector<string>& fwd, const vector<string>& rc,
                               const map<int32_t, char>& snp_base, const set<int32_t>& supported, int32_t lo, int32_t hi)
    {
      for (int32_t x = lo; x <= hi; x++) {
        map<int32_t, char>::const_iterator s = snp_base.find(x);
        char r = (s != snp_base.end()) ? s->second : R[x-1];
        if (r == gc_donor_base(m, fwd, rc, x)) continue;
        if (!supported.count(x)) return false;
      }
      return true;
    }

    // Read one candidate tract out of the alignments. The seed is a recipient interval that the
    // caller believes converted (a CON's tract, or an MC). Returns the maximal identical stretch
    // around the run of donor-reading columns that overlaps the seed, bounded by the first trusted
    // column reading otherwise, by any other mutation (a SNP is passed over only where it reads the
    // donor base), and by the end of homology.
    cGCReadTract gc_read_tract(const string& R, uint32_t recip_tid, const cGCMapping& m, const vector<string>& fwd, const vector<string>& rc,
                               const cGCKmerIndex& index, int32_t seed_lo, int32_t seed_hi,
                               const gc_interval_list_t& bounds, const map<int32_t, char>& snp_base,
                               homology_base_counter& counter, const string& recip_seq_id, const string& donor_seq_id,
                               double avg_cov_x, double avg_cov_y, int32_t k,
                               bool verbose, const string& label)
    {
      const int32_t kBlockStep = 50;
      const double  kBlockIdentity = 0.80;
      const int32_t kBlockMaxExtent = 20000;
      const double  kMaxColumnDensity = 0.25;
      const double  kMinAlleleFraction = 0.80;
      const int32_t kMinColumns = 3;
      const int32_t kMinOutsideColumns = 3;
      // A deleted recipient leaves the donor allele at exactly its single-copy depth (ratio 1); a
      // converted one doubles it in principle, and 1.6-2.0 in practice, depending on how many of
      // its reads the aligner discarded as discordant pairs. Halfway, with margin on both sides.
      const double  kMinDepthRatio = 1.4;

      cGCReadTract result;
      result.is_conversion = false;
      result.is_candidate = false;
      result.tract_start = result.tract_end = 0;
      result.block_start = result.block_end = 0;
      result.n_columns = 0;
      result.depth_ratio = 0.0;

      int32_t block_start, block_end;
      if (!gc_block_extent(R, m, fwd, rc, seed_lo, seed_hi, kBlockStep, kBlockIdentity, kBlockMaxExtent, block_start, block_end)) {
        result.reason = "not homologous to the donor at the seed";
        return result;
      }
      result.block_start = block_start;
      result.block_end = block_end;
      // The homology must cover the seed, give or take the overshoot an MC edge can have.
      {
        int32_t overlap = min(block_end, seed_hi) - max(block_start, seed_lo) + 1;
        if (2 * overlap < seed_hi - seed_lo + 1) { result.reason = "homology covers less than half the seed"; return result; }
      }

      const int32_t donor_len = fwd[m.donor_tid].size();
      int32_t y1 = gc_donor_pos(m, donor_len, block_start), y2 = gc_donor_pos(m, donor_len, block_end);
      int32_t donor_lo = max(1, min(y1, y2)), donor_hi = min(donor_len, max(y1, y2));
      // A donor that overlaps the recipient is the same locus seen through a tandem repeat's register
      // shift; the vote excluded such hits at the seed, but homology grows the block into them.
      if ((m.donor_tid == recip_tid) && (donor_lo <= block_end) && (donor_hi >= block_start)) {
        result.reason = "the donor overlaps the recipient (a tandem repeat)";
        return result;
      }

      counter.clear();
      counter.count_region(recip_seq_id, block_start, block_end);
      base_tally_map_t tallies_x = counter.tallies();
      counter.clear();
      counter.count_region(donor_seq_id, donor_lo, donor_hi);
      const base_tally_map_t& tallies_y = counter.tallies();

      uint32_t min_cov_x = max(3u, static_cast<uint32_t>(0.20 * avg_cov_x));
      uint32_t min_cov_y = max(3u, static_cast<uint32_t>(0.20 * avg_cov_y));
      vector<cGCColumn> columns;
      gc_build_columns(R, recip_tid, m, fwd, rc, index, k, block_start, block_end, tallies_x, tallies_y, min_cov_x, min_cov_y, kMinAlleleFraction, columns);
      if (columns.empty()) { result.reason = "no discriminating columns"; return result; }
      if (columns.size() > kMaxColumnDensity * (block_end - block_start + 1)) { result.reason = "too divergent from the donor to be its copy"; return result; }

      // A SNP that reads the donor base is part of the conversion; one that does not, or any other
      // mutation, is a wall. A column whose k-mer another copy shares cannot be read and is skipped.
      vector<bool> wall(columns.size(), false), informative(columns.size(), false);
      for (size_t i = 0; i < columns.size(); i++) {
        map<int32_t, char>::const_iterator s = snp_base.find(columns[i].x);
        if ((s != snp_base.end()) && (s->second != columns[i].donor)) wall[i] = true;
        if (gc_intervals_hit(bounds, columns[i].x, columns[i].x)) wall[i] = true;
        informative[i] = columns[i].x_unique;
        // The ungapped frame cannot be trusted where the homology ends. An insertion or deletion
        // between the copies shifts it, so every base from there on differs; when that happens in
        // the last few bases of a homology window the window still passes, and the shifted bases
        // look like a run of columns. No read of the recipient's own sequence can sit across them
        // either, so they all "read the donor". Five such columns in six bases at the edge of an
        // rRNA copy once passed for a conversion. Columns within k of a block end are not read.
        if ((columns[i].x - block_start < k) || (block_end - columns[i].x < k)) informative[i] = false;
      }

      // Maximal runs of donor-reading informative columns that neither a wall nor a trusted column
      // reading otherwise interrupts; pick the one that holds the most seed columns, then the longest.
      int32_t best_first = -1, best_last = -1, best_in_seed = -1, best_count = 0;
      for (size_t i = 0; i < columns.size(); i++) {
        if (!informative[i] || (columns[i].call != +1) || wall[i]) continue;
        size_t j = i;
        int32_t count = 1;
        while (j + 1 < columns.size()) {
          size_t nx = j + 1;
          if (wall[nx]) break;
          if (gc_intervals_hit(bounds, columns[j].x + 1, columns[nx].x - 1)) break;
          if (informative[nx]) {
            if (columns[nx].call != +1) break;
            count++;
          }
          j = nx;
        }
        // Trim trailing uninformative columns so the run ends on a read one.
        while ((j > i) && !informative[j]) j--;
        int32_t in_seed = 0;
        for (size_t t = i; t <= j; t++) if (informative[t] && (columns[t].x >= seed_lo) && (columns[t].x <= seed_hi)) in_seed++;
        if ((in_seed > best_in_seed) || ((in_seed == best_in_seed) && (count > best_count))) {
          best_in_seed = in_seed; best_first = i; best_last = j; best_count = count;
        }
        i = j;
      }
      if ((best_first < 0) || (best_in_seed == 0)) { result.reason = "no donor-reading column in the seed"; return result; }
      result.n_columns = best_count;
      for (int32_t i = best_first; i <= best_last; i++) result.run_positions.push_back(columns[i].x);
      auto set_maximal_extent = [&]() {
        // The maximal extent: from the run's outermost columns, every base that still matches the donor
        // (a SNP reading the donor base counts as matching), up to the next difference, the next other
        // mutation, or the end of homology.
        int32_t lo = columns[best_first].x, hi = columns[best_last].x;
        const int32_t len = R.size();
        while (lo - 1 >= 1) {
          int32_t x = lo - 1;
          if (gc_intervals_hit(bounds, x, x)) break;
          char d = gc_donor_base(m, fwd, rc, x);
          if (d == 'N') break;
          map<int32_t, char>::const_iterator s = snp_base.find(x);
          char r = (s != snp_base.end()) ? s->second : R[x-1];
          if (r != d) break;
          lo = x;
        }
        while (hi + 1 <= len) {
          int32_t x = hi + 1;
          if (gc_intervals_hit(bounds, x, x)) break;
          char d = gc_donor_base(m, fwd, rc, x);
          if (d == 'N') break;
          map<int32_t, char>::const_iterator s = snp_base.find(x);
          char r = (s != snp_base.end()) ? s->second : R[x-1];
          if (r != d) break;
          hi = x;
        }
        result.tract_start = lo;
        result.tract_end = hi;
      };

      // Depth: inside the run, reads carrying the donor's base come from both copies, so there are
      // twice as many of them as the donor alone provides; a deleted recipient provides none. They
      // are counted wherever they were placed -- at the donor, or at the recipient when a mate held
      // them there -- so the measure does not depend on the read layout. Only columns whose donor
      // k-mer is unique in the reference are used, so sister copies cannot inflate either side; the
      // baseline is such columns outside the run when there are enough, else the sequence's average.
      double inside = 0.0;
      int32_t n_inside = 0;
      for (int32_t i = best_first; i <= best_last; i++) {
        if (!columns[i].y_unique) continue;
        inside += columns[i].donor_y + columns[i].donor_x;
        n_inside++;
      }
      double baseline = avg_cov_y;
      bool depth_from_unique = (n_inside > 0);
      if (depth_from_unique) {
        inside /= n_inside;
        vector<double> outside;
        for (size_t i = 0; i < columns.size(); i++) {
          if ((static_cast<int32_t>(i) >= best_first) && (static_cast<int32_t>(i) <= best_last)) continue;
          if (columns[i].y_unique && (columns[i].total_y >= min_cov_y)) outside.push_back(columns[i].total_y);
        }
        if (static_cast<int32_t>(outside.size()) >= kMinOutsideColumns) {
          sort(outside.begin(), outside.end());
          baseline = outside[outside.size() / 2];
        }
      } else {
        // Every donor column is shared with sister copies, whose tied reads inflate it. The best
        // that can be done is to expect one copy's worth per place the k-mer occurs, and one more
        // for the converted recipient; the test weakens as the family grows, which is the honest
        // outcome, and it can only fail to call, never miscall a deletion (which adds nothing).
        double expected = 0.0;
        for (int32_t i = best_first; i <= best_last; i++) {
          inside += columns[i].donor_y + columns[i].donor_x;
          expected += gc_kmer_multiplicity(index, fwd, m.donor_tid, columns[i].y, k) * avg_cov_y;
          n_inside++;
        }
        inside /= n_inside;
        baseline = expected / n_inside;
      }
      result.depth_ratio = (baseline > 0) ? inside / baseline : 0.0;

      if (verbose) {
        cerr << "  " << label << ": block " << recip_seq_id << ":" << block_start << "-" << block_end
             << " -> " << donor_seq_id << ":" << donor_lo << "-" << donor_hi << (m.reverse ? " (reverse)" : "")
             << ", " << columns.size() << " columns, run of " << result.n_columns
             << " at " << columns[best_first].x << "-" << columns[best_last].x
             << ", donor-allele depth " << inside << " vs " << baseline << " (ratio " << result.depth_ratio
             << (depth_from_unique ? "" : ", from shared columns") << ")" << endl;
        for (size_t i = 0; i < columns.size(); i++) {
          const cGCColumn& c = columns[i];
          cerr << "    " << c.x << " " << c.native << ">" << c.donor << " x:" << c.native_x << "/" << c.donor_x << "/" << c.total_x
               << " y:" << c.native_y << "/" << c.donor_y << "/" << c.total_y << " call " << c.call
               << (informative[i] ? "" : " shared") << (c.y_unique ? "" : " donor-shared")
               << (wall[i] ? " wall" : "") << ((static_cast<int32_t>(i) >= best_first && static_cast<int32_t>(i) <= best_last) ? " *" : "") << endl;
        }
      }

      // Too few columns to call. With the donor's alleles at doubled depth all the same, the place is
      // worth marking as a possible conversion; without that it is an ordinary repeat, where a column
      // no read covers "reads the donor" for free.
      if (result.n_columns < kMinColumns) {
        result.reason = "fewer than " + to_string(kMinColumns) + " donor-reading columns";
        if (result.depth_ratio >= kMinDepthRatio) { result.is_candidate = true; set_maximal_extent(); }
        return result;
      }
      if (result.depth_ratio < kMinDepthRatio) { result.reason = "donor-allele depth not doubled (ratio " + to_string(result.depth_ratio, 2) + ")"; return result; }

      set_maximal_extent();
      result.is_conversion = true;
      return result;
    }

    // Vote for the donor of a recipient interval: sample k-mers of the reference across it, look
    // each up on both strands, and rank the mappings by how many samples agree on them. Self hits
    // and hits that overlap the interval itself (tandem copies) do not count. Ties go to the forward
    // strand, then reference order, then the lowest coordinate.
    struct cGCVote { cGCMapping mapping; int32_t votes; };

    void gc_vote_donor(const string& R, uint32_t recip_tid, const vector<string>& fwd, const cGCKmerIndex& index,
                       int32_t lo, int32_t hi, int32_t k, int32_t step, int32_t exclusion,
                       vector<cGCVote>& ranked, int32_t& samples)
    {
      map<pair<pair<uint32_t, bool>, int64_t>, int32_t> tally;
      samples = 0;
      vector<uint32_t> found;
      for (int32_t x = lo; x + k - 1 <= hi; x += step) {
        string seed = R.substr(x - 1, k);
        if (!gc_all_ACGT(seed)) continue;
        samples++;
        string seed_rc = reverse_complement(seed);
        for (int strand = 0; strand < 2; strand++) {
          const bool reverse = (strand == 1);
          index.find(reverse ? seed_rc : seed, found);
          set<pair<pair<uint32_t, bool>, int64_t> > seen;
          for (size_t f = 0; f < found.size(); f++) {
            uint32_t tid, fpos;
            index.locate(found[f], tid, fpos);
            const int32_t L = fwd[tid].size();
            if (static_cast<int32_t>(fpos) + k > L) continue;
            if (fwd[tid].compare(fpos, k, reverse ? seed_rc : seed) != 0) continue;
            if ((tid == recip_tid) && (static_cast<int32_t>(fpos) + k > lo - exclusion) && (static_cast<int32_t>(fpos) + 1 < hi + exclusion)) continue;
            int64_t pos = reverse ? (L - static_cast<int32_t>(fpos) - k) : fpos;
            int64_t offset = pos - (x - 1);
            pair<pair<uint32_t, bool>, int64_t> key(make_pair(tid, reverse), offset);
            if (seen.insert(key).second) tally[key]++;
          }
        }
      }
      ranked.clear();
      for (map<pair<pair<uint32_t, bool>, int64_t>, int32_t>::iterator it = tally.begin(); it != tally.end(); it++) {
        cGCVote v;
        v.mapping.donor_tid = it->first.first.first;
        v.mapping.reverse = it->first.first.second;
        v.mapping.offset = it->first.second;
        v.votes = it->second;
        ranked.push_back(v);
      }
      struct ByVotes {
        static bool better(const cGCVote& a, const cGCVote& b)
        {
          if (a.votes != b.votes) return a.votes > b.votes;
          if (a.mapping.reverse != b.mapping.reverse) return !a.mapping.reverse;
          if (a.mapping.donor_tid != b.mapping.donor_tid) return a.mapping.donor_tid < b.mapping.donor_tid;
          return a.mapping.offset < b.mapping.offset;
        }
      };
      sort(ranked.begin(), ranked.end(), ByVotes::better);
    }

    // Everything on one sequence a tract must respect, rebuilt from the diff whenever it changes:
    // the bases of every other mutation (walls), the consensus SNPs the reads decide about column
    // by column, and the CONs that describe the same event (same donor and frame), which a wider
    // tract may absorb rather than stop at.
    struct cGCWalls {
      vector<gc_interval_list_t>            walls;
      vector<map<int32_t, char> >           snp_base;
      map<string, diff_entry_ptr_t>         snp_by_key;
      vector<vector<diff_entry_ptr_t> >     same_event;   // per sequence

      void rebuild(cGenomeDiff& gd, cReferenceSequences& ref, const vector<string>& fwd,
                   const string& except_id, const cGCMapping* same_mapping)
      {
        size_t n = ref.size();
        walls.assign(n, gc_interval_list_t());
        snp_base.assign(n, map<int32_t, char>());
        same_event.assign(n, vector<diff_entry_ptr_t>());
        snp_by_key.clear();
        diff_entry_list_t muts = gd.mutation_list();
        for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
          cDiffEntry& mut = **it;
          if (mut._id == except_id) continue;
          uint32_t tid = 0;
          while ((tid < n) && (ref[tid].m_seq_id != mut[SEQ_ID])) tid++;
          if (tid == n) continue;
          int32_t s = gc_start(mut), e = gc_end(mut);
          if ((mut._type == SNP) && gc_eligible(mut)) {
            snp_base[tid][s] = to_upper(mut[NEW_SEQ])[0];
            snp_by_key[mut[SEQ_ID] + ":" + to_string(s)] = *it;
          } else if (mut._type == INS) {
            walls[tid].push_back(make_pair(s, s + 1));
          } else if ((mut._type == CON) && (same_mapping != NULL)) {
            cGCMapping cm;
            if (gc_con_mapping(mut, ref, fwd, cm) && (cm == *same_mapping)) same_event[tid].push_back(*it);
            else walls[tid].push_back(make_pair(s, e));
          } else {
            walls[tid].push_back(make_pair(s, e));
          }
        }
      }
    };

    // Remove a mutation from the diff by identity.
    void gc_remove_entry(cGenomeDiff& gd, const diff_entry_ptr_t& entry)
    {
      diff_entry_list_t* entries = gd.get_mutable_list_ptr();
      for (diff_entry_list_t::iterator e = entries->begin(); e != entries->end(); e++) {
        if (&(**e) == &(*entry)) { gd.remove(e); return; }
      }
    }

    void gc_merge_evidence(cDiffEntry& into, const cDiffEntry& from)
    {
      for (size_t e = 0; e < from._evidence.size(); e++) {
        if (find(into._evidence.begin(), into._evidence.end(), from._evidence[e]) == into._evidence.end())
          into._evidence.push_back(from._evidence[e]);
      }
    }

  } // anonymous namespace

  void MutationPredictor::attach_gene_conversion_evidence(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                                          cDiffEntry& con, diff_entry_list_t& mc,
                                                          diff_entry_list_t& dp, diff_entry_list_t& cn)
  {
    const string seq_id = con[SEQ_ID];
    const int32_t P = n(con[POSITION]);
    const int32_t Q = P + n(con[SIZE]) - 1;

    uint32_t donor_tid, region_start, region_end;
    ref_seq_info.parse_region(con[REGION], donor_tid, region_start, region_end);
    const string donor_seq_id = ref_seq_info[donor_tid].m_seq_id;
    const bool reverse = region_start > region_end;
    const int32_t a = region_start, b = region_end;           // a pairs with P, b with Q
    const int32_t donor_lo = min(a, b), donor_hi = max(a, b);

    // Scales: a read length for how far an MC edge or an RA may sit from the tract, a pair
    // distance for how far a discordant pair's sides sit from the ends they bracket.
    const double read_length_avg = summary.sequence_conversion.read_length_avg;
    const int32_t read_length = (read_length_avg > 0) ? static_cast<int32_t>(read_length_avg + 0.5) : 150;
    const int32_t slop = read_length;
    double pair_cutoff = 0.0;
    for (PairedMappingDistanceDistributionSummaries::const_iterator it = summary.preliminary_paired_mapping_distance_distribution.begin();
         it != summary.preliminary_paired_mapping_distance_distribution.end(); it++)
      pair_cutoff = max(pair_cutoff, it->second.distance_cutoff);
    const int32_t T_dp = max(2 * read_length, static_cast<int32_t>(pair_cutoff));

    // MC: unique coverage lost over the tract, because its reads now tie with the donor's, or over
    // the donor, because the recipient's reads moved there. Either way most of the MC must lie
    // inside the region and its ends within a read length of it.
    for (diff_entry_list_t::iterator it = mc.begin(); it != mc.end(); ) {
      cDiffEntry& m = **it;
      int32_t s = n(m[START]), e = n(m[END]);
      int32_t lo = 0, hi = 0;
      if (m[SEQ_ID] == seq_id)             { lo = P; hi = Q; }
      else if (m[SEQ_ID] == donor_seq_id)  { lo = donor_lo; hi = donor_hi; }
      else { it++; continue; }
      int32_t overlap = min(hi, e) - max(lo, s) + 1;
      if ((s >= lo - slop) && (e <= hi + slop) && (2 * overlap >= e - s + 1)) {
        if (find(con._evidence.begin(), con._evidence.end(), m._id) == con._evidence.end())
          con._evidence.push_back(m._id);
        it = mc.erase(it);
      } else {
        it++;
      }
    }

    // DP: a pair with one read in the recipient's flank just outside the tract and its mate placed
    // at the donor, just past the corresponding end of the donor region. The recipient side is a
    // unique flank; the mate reached across the tract into the donor's copy of the sequence. For a
    // forward donor the two sides face opposite ways, for a reverse donor the same way, whichever
    // read of the pair the redundant placement happened to fall on. When donor and recipient are
    // close enough that a pair could bracket either, the geometry is ambiguous and nothing is claimed.
    const bool ambiguous = (donor_seq_id == seq_id)
      && (min(abs(P - a), abs(Q - b)) <= 2 * T_dp);
    for (diff_entry_list_t::iterator it = dp.begin(); !ambiguous && (it != dp.end()); it++) {
      cDiffEntry& d = **it;
      if (d.entry_exists(REJECT)) continue;
      bool matched = false;
      for (int order = 0; (order < 2) && !matched; order++) {
        const char* r_seq = order ? SIDE_2_SEQ_ID : SIDE_1_SEQ_ID;
        const char* r_pos = order ? SIDE_2_POSITION : SIDE_1_POSITION;
        const char* r_str = order ? SIDE_2_STRAND : SIDE_1_STRAND;
        const char* d_seq = order ? SIDE_1_SEQ_ID : SIDE_2_SEQ_ID;
        const char* d_pos = order ? SIDE_1_POSITION : SIDE_2_POSITION;
        const char* d_str = order ? SIDE_1_STRAND : SIDE_2_STRAND;
        if ((d[r_seq] != seq_id) || (d[d_seq] != donor_seq_id)) continue;
        int32_t rp = n(d[r_pos]), dpos = n(d[d_pos]);
        int32_t rs = n(d[r_str]), ds = n(d[d_str]);
        bool near_left = (abs(rp - P) <= T_dp) && (abs(dpos - a) <= T_dp);
        bool near_right = (abs(rp - Q) <= T_dp) && (abs(dpos - b) <= T_dp);
        if (!near_left && !near_right) continue;
        if (reverse ? (rs != ds) : (rs != -ds)) continue;
        matched = true;
      }
      if (matched && (find(con._evidence.begin(), con._evidence.end(), d._id) == con._evidence.end()))
        con._evidence.push_back(d._id);
    }

    // CN: copy number zero over the tract (its reads went to the donor), or a gain over the donor
    // (the recipient's reads came to it). Same containment rule add_matching_CN_evidence uses.
    for (diff_entry_list_t::iterator it = cn.begin(); it != cn.end(); it++) {
      cDiffEntry& c = **it;
      if (c.entry_exists(REJECT) || c.entry_exists(IGNORE)) continue;
      double copy_number = from_string<double>(c[COPY_NUMBER]);
      int32_t lo = 0, hi = 0;
      if ((c[SEQ_ID] == seq_id) && (copy_number == 0.0))              { lo = P; hi = Q; }
      else if ((c[SEQ_ID] == donor_seq_id) && (copy_number >= 2.0))   { lo = donor_lo; hi = donor_hi; }
      else continue;
      int32_t cs = n(c[START]), ce = n(c[END]);
      int32_t tile = c.entry_exists("tile_size") ? n(c["tile_size"]) : 0;
      if ((cs < lo - tile) || (ce > hi + tile)) continue;
      int32_t overlap = min(hi, ce) - max(lo, cs) + 1;
      if (2 * overlap < ce - cs + 1) continue;
      if (find(con._evidence.begin(), con._evidence.end(), c._id) == con._evidence.end())
        con._evidence.push_back(c._id);
    }

    // RA inside the tract that read the donor base: the consensus calls at the edges that the
    // SNP-driven step already inherited, plus the ones predictRAtoSNPorDELorINSorSUB marked deleted
    // because they sat inside an MC. Only a tract without indels maps a position to its donor base
    // by offset; a tract with them is left to the evidence it already has.
    string donor = ref_seq_info[donor_tid].get_sequence_1(donor_lo, donor_hi);
    if (reverse) donor = reverse_complement(donor);
    if (static_cast<int32_t>(donor.size()) == Q - P + 1) {
      diff_entry_list_t ra = gd.get_list(make_vector<gd_entry_type>(RA));
      for (diff_entry_list_t::iterator it = ra.begin(); it != ra.end(); it++) {
        cDiffEntry& r = **it;
        if (r[SEQ_ID] != seq_id) continue;
        if (r.entry_exists(REJECT)) continue;
        if (!r.entry_exists(NEW_BASE) || (r[NEW_BASE].size() != 1)) continue;
        if (r.entry_exists(INSERT_POSITION) && (n(r[INSERT_POSITION]) != 0)) continue;
        if (r.entry_exists(FREQUENCY) && (from_string<double>(r[FREQUENCY]) < settings.consensus_frequency_cutoff)) continue;
        int32_t pos = n(r[POSITION]);
        if ((pos < P) || (pos > Q)) continue;
        if (toupper(r[NEW_BASE][0]) != donor[pos - P]) continue;
        if (find(con._evidence.begin(), con._evidence.end(), r._id) == con._evidence.end())
          con._evidence.push_back(r._id);
      }
    }
  }

  void MutationPredictor::predictGeneConversions(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                                 diff_entry_list_t& mc, diff_entry_list_t& dp, diff_entry_list_t& cn)
  {
    const bool verbose = (settings.verbose > 0);
    const int32_t k = 20;

    // CONs the input already carried (user-defined) keep their evidence as given.
    set<string> preexisting;
    {
      diff_entry_list_t cons = gd.get_list(make_vector<gd_entry_type>(CON));
      for (diff_entry_list_t::iterator it = cons.begin(); it != cons.end(); it++) preexisting.insert((*it)->_id);
    }

    // The SNP-driven step: whatever the RA evidence called that together is an exact copy of a donor.
    // One mutation is enough to PROPOSE a tract, because the reads get to confirm it: inside a
    // conversion breseq calls nothing, so a single SNP at its edge is often all the RA evidence
    // there is. A proposal that the reads then do not confirm, and that explains fewer mutations
    // than options.minimum_mutations, is taken back below.
    cGeneConversionOptions options;
    options.verbose = verbose;
    options.seed_length = k;
    // Off unless asked for (--predict-gene-conversions). Everything below still runs: with calling
    // off nothing is proposed, so no CON exists to extend, join or take back, and the missing
    // coverage step only marks.
    options.call_conversions = settings.predict_gene_conversions;
    map<string, vector<cDiffEntry> > replaced_by_con;
    set<string> confirmed;
    predict_gene_conversions(gd, options, &replaced_by_con);
    set<string> new_cons;
    {
      diff_entry_list_t cons = gd.get_list(make_vector<gd_entry_type>(CON));
      for (diff_entry_list_t::iterator it = cons.begin(); it != cons.end(); it++) {
        if (preexisting.count((*it)->_id)) continue;
        new_cons.insert((*it)->_id);
        if (settings.polymorphism_prediction) (**it)[FREQUENCY] = "1";
      }
    }

    // The reads. Without them (gdtools MUTATIONS) the SNP-driven CONs are all there is.
    const double read_length_avg = summary.sequence_conversion.read_length_avg;
    const bool have_bam = (read_length_avg > 0)
      && file_exists(settings.reference_bam_file_name.c_str())
      && file_exists(settings.reference_fasta_file_name.c_str());

    if (have_bam) {
      const int32_t read_length = static_cast<int32_t>(read_length_avg + 0.5);
      const size_t num_seqs = ref_seq_info.size();
      vector<string> fwd(num_seqs), rc(num_seqs);
      vector<double> avg_cov(num_seqs, 0.0);
      for (size_t tid = 0; tid < num_seqs; tid++) {
        fwd[tid] = ref_seq_info[tid].m_fasta_sequence.get_sequence();
        rc[tid] = reverse_complement(fwd[tid]);
        CoverageSummaries::const_iterator cov = summary.unique_coverage.find(ref_seq_info[tid].m_seq_id);
        if (cov != summary.unique_coverage.end()) avg_cov[tid] = cov->second.average;
      }
      cGCKmerIndex index;
      index.build(fwd, k);
      homology_base_counter counter(settings.reference_bam_file_name, settings.reference_fasta_file_name, settings.base_quality_cutoff);
      cGCWalls W;

      int32_t num_extended = 0, num_from_mc = 0;

      // (1) Extend every CON the SNPs made. Its interior is verified; the reads say how far past the
      // outermost SNP the conversion really reached. Another CON with the same donor and frame is
      // the other edge of the same event, split where a column had no call; it is absorbed.
      {
        diff_entry_list_t cons = gd.get_list(make_vector<gd_entry_type>(CON));
        for (diff_entry_list_t::iterator it = cons.begin(); it != cons.end(); it++) {
          cDiffEntry& con = **it;
          if (!new_cons.count(con._id)) continue;
          // Absorbed by an earlier extension?
          bool present = false;
          {
            diff_entry_list_t now = gd.get_list(make_vector<gd_entry_type>(CON));
            for (diff_entry_list_t::iterator jt = now.begin(); jt != now.end(); jt++) if (&(**jt) == &con) { present = true; break; }
          }
          if (!present) continue;

          const string seq_id = con[SEQ_ID];
          uint32_t recip_tid = 0;
          while ((recip_tid < num_seqs) && (ref_seq_info[recip_tid].m_seq_id != seq_id)) recip_tid++;
          if (recip_tid == num_seqs) continue;
          const int32_t P = n(con[POSITION]);
          const int32_t Q = P + n(con[SIZE]) - 1;
          cGCMapping m;
          if (!gc_con_mapping(con, ref_seq_info, fwd, m)) continue;   // nets an indel: interior stands as it is
          const int32_t donor_len = fwd[m.donor_tid].size();

          W.rebuild(gd, ref_seq_info, fwd, con._id, &m);
          cGCReadTract t = gc_read_tract(fwd[recip_tid], recip_tid, m, fwd, rc, index, P, Q, W.walls[recip_tid], W.snp_base[recip_tid],
                                         counter, seq_id, ref_seq_info[m.donor_tid].m_seq_id,
                                         avg_cov[recip_tid], avg_cov[m.donor_tid], k, verbose,
                                         "CON " + con._id + " " + seq_id + ":" + to_string(P) + "-" + to_string(Q));
          if (!t.is_conversion) { if (verbose) cerr << "    not extended: " << t.reason << endl; continue; }
          if ((t.tract_start > P) || (t.tract_end < Q)) { if (verbose) cerr << "    not extended: the reads' tract does not contain it" << endl; continue; }
          confirmed.insert(con._id);

          // Same-event CONs the tract reaches are absorbed whole: their interiors are verified too.
          set<int32_t> supported(t.run_positions.begin(), t.run_positions.end());
          for (int32_t x = P; x <= Q; x++) supported.insert(x);
          vector<diff_entry_ptr_t> absorbed;
          bool grew = true;
          while (grew) {
            grew = false;
            for (size_t i = 0; i < W.same_event[recip_tid].size(); i++) {
              diff_entry_ptr_t other = W.same_event[recip_tid][i];
              if (find(absorbed.begin(), absorbed.end(), other) != absorbed.end()) continue;
              int32_t os = n((*other)[POSITION]), oe = os + n((*other)[SIZE]) - 1;
              if ((oe < t.tract_start) || (os > t.tract_end)) continue;
              if (os < t.tract_start) { t.tract_start = os; grew = true; }
              if (oe > t.tract_end) { t.tract_end = oe; grew = true; }
              for (int32_t x = os; x <= oe; x++) supported.insert(x);
              absorbed.push_back(other);
            }
          }
          if ((t.tract_start == P) && (t.tract_end == Q)) continue;

          ASSERT((t.tract_start >= P || gc_tract_is_supported(fwd[recip_tid], m, fwd, rc, W.snp_base[recip_tid], supported, t.tract_start, P - 1))
                 && (t.tract_end <= Q || gc_tract_is_supported(fwd[recip_tid], m, fwd, rc, W.snp_base[recip_tid], supported, Q + 1, t.tract_end)),
                 "Extended gene conversion rewrites unsupported bases at " + seq_id + ":" + to_string(t.tract_start));

          for (size_t i = 0; i < absorbed.size(); i++) {
            gc_merge_evidence(con, *absorbed[i]);
            new_cons.erase(absorbed[i]->_id);
            gc_remove_entry(gd, absorbed[i]);
          }
          // Absorb the SNPs the wider tract now explains.
          for (map<int32_t, char>::const_iterator s = W.snp_base[recip_tid].lower_bound(t.tract_start);
               (s != W.snp_base[recip_tid].end()) && (s->first <= t.tract_end); s++) {
            if ((s->first >= P) && (s->first <= Q)) continue;
            diff_entry_ptr_t snp = W.snp_by_key[seq_id + ":" + to_string(s->first)];
            gc_merge_evidence(con, *snp);
            gc_remove_entry(gd, snp);
          }
          int32_t new_a = gc_donor_pos(m, donor_len, t.tract_start), new_b = gc_donor_pos(m, donor_len, t.tract_end);
          con[POSITION] = to_string(t.tract_start);
          con[SIZE] = to_string(t.tract_end - t.tract_start + 1);
          con[REGION] = ref_seq_info[m.donor_tid].m_seq_id + ":" + to_string(new_a) + "-" + to_string(new_b);
          num_extended++;
          if (verbose) cerr << "    extended to " << con.as_string() << endl;
          // Claim its missing coverage now, so the MC step below does not derive the same tract again.
          attach_gene_conversion_evidence(settings, summary, gd, con, mc, dp, cn);
        }
      }

      // (2) Missing coverage nothing else explained: the whole signature of a conversion whose reads
      // all went to the donor. Find the donor by vote, trying the best few in turn (a sister copy
      // can outvote the real donor and then fail the reads), and read the tract the same way.
      {
        const int32_t min_mc_length = max(read_length, 50);
        const int32_t kMaxDonorCandidates = 20;       // read and listed as possible donors
        const int32_t kMaxCalledDonorCandidates = 3;  // tried, in order, as the donor of a CON
        diff_entry_list_t candidates = mc;
        for (diff_entry_list_t::iterator it = candidates.begin(); it != candidates.end(); it++) {
          cDiffEntry& m_item = **it;
          // Still unclaimed?
          bool still = false;
          for (diff_entry_list_t::iterator jt = mc.begin(); jt != mc.end(); jt++) if (&(**jt) == &m_item) { still = true; break; }
          if (!still) continue;
          const string seq_id = m_item[SEQ_ID];
          uint32_t recip_tid = 0;
          while ((recip_tid < num_seqs) && (ref_seq_info[recip_tid].m_seq_id != seq_id)) recip_tid++;
          if (recip_tid == num_seqs) continue;
          const int32_t ms = n(m_item[START]), me = n(m_item[END]);
          if (me - ms + 1 < min_mc_length) continue;
          const string& R = fwd[recip_tid];
          if ((ms < 1) || (me > static_cast<int32_t>(R.size()))) continue;

          // Vote with the index's own key length: a 16-mer of a paralog 4% diverged matches exactly
          // about half the time, a 20-mer well under half, and the sampling is dense so the vote
          // has the numbers to be decisive either way.
          vector<cGCVote> ranked;
          int32_t samples = 0;
          gc_vote_donor(R, recip_tid, fwd, index, ms, me, index.key_length, 10, 2 * read_length, ranked, samples);
          const int32_t min_votes = max(3, static_cast<int32_t>(0.15 * samples));
          if (ranked.empty() || (ranked.front().votes < min_votes)) {
            if (verbose) cerr << "  MC " << m_item._id << " " << seq_id << ":" << ms << "-" << me << ": no donor ("
                              << (ranked.empty() ? 0 : ranked.front().votes) << "/" << samples << " votes)" << endl;
            continue;
          }

          bool made_con = false;
          vector<string> possible_donors;
          for (size_t c = 0; (c < ranked.size()) && (static_cast<int32_t>(c) < kMaxDonorCandidates) && (ranked[c].votes >= min_votes); c++) {
            const cGCMapping& m = ranked[c].mapping;
            W.rebuild(gd, ref_seq_info, fwd, "", &m);
            const int32_t donor_len = fwd[m.donor_tid].size();
            cGCReadTract t = gc_read_tract(R, recip_tid, m, fwd, rc, index, ms, me, W.walls[recip_tid], W.snp_base[recip_tid],
                                           counter, seq_id, ref_seq_info[m.donor_tid].m_seq_id,
                                           avg_cov[recip_tid], avg_cov[m.donor_tid], k, verbose,
                                           "MC " + m_item._id + " " + seq_id + ":" + to_string(ms) + "-" + to_string(me)
                                           + " (donor candidate " + to_string(c + 1) + ", " + to_string(ranked[c].votes) + "/" + to_string(samples) + " votes)");
            // A donor whose alleles the reads carry here is listed on the MC, whether that is enough
            // to call a conversion or not: the donor stretch homologous to the MC.
            if (t.is_conversion || t.is_candidate) {
              const int32_t y1 = gc_donor_pos(m, donor_len, max(ms, t.block_start));
              const int32_t y2 = gc_donor_pos(m, donor_len, min(me, t.block_end));
              possible_donors.push_back(possible_donor_string(ref_seq_info[m.donor_tid].m_seq_id, min(y1, y2), max(y1, y2), m.reverse));
            }
            if (!t.is_conversion) {
              if (verbose) cerr << "    not a conversion: " << t.reason << endl;
              continue;
            }
            if (!options.call_conversions || (static_cast<int32_t>(c) >= kMaxCalledDonorCandidates)) continue;
            // The tract must explain this MC: most of the shorter of the two lies inside the other.
            {
              int32_t overlap = min(me, t.tract_end) - max(ms, t.tract_start) + 1;
              int32_t shorter = min(me - ms + 1, t.tract_end - t.tract_start + 1);
              if (2 * overlap < shorter) { if (verbose) cerr << "    not a conversion: the tract and the MC barely overlap" << endl; continue; }
            }
            if (t.tract_end - t.tract_start + 1 < options.minimum_identical_length) continue;

            // Same-event CONs inside the tract are absorbed; their interiors are verified.
            set<int32_t> supported(t.run_positions.begin(), t.run_positions.end());
            vector<diff_entry_ptr_t> absorbed;
            bool grew = true;
            while (grew) {
              grew = false;
              for (size_t i = 0; i < W.same_event[recip_tid].size(); i++) {
                diff_entry_ptr_t other = W.same_event[recip_tid][i];
                if (find(absorbed.begin(), absorbed.end(), other) != absorbed.end()) continue;
                int32_t os = n((*other)[POSITION]), oe = os + n((*other)[SIZE]) - 1;
                if ((oe < t.tract_start) || (os > t.tract_end)) continue;
                if (os < t.tract_start) { t.tract_start = os; grew = true; }
                if (oe > t.tract_end) { t.tract_end = oe; grew = true; }
                for (int32_t x = os; x <= oe; x++) supported.insert(x);
                absorbed.push_back(other);
              }
            }

            int32_t a = gc_donor_pos(m, donor_len, t.tract_start), b = gc_donor_pos(m, donor_len, t.tract_end);
            if (abs(b - a) + 1 < 2) continue;
            ASSERT(gc_tract_is_supported(R, m, fwd, rc, W.snp_base[recip_tid], supported, t.tract_start, t.tract_end),
                   "Gene conversion from missing coverage rewrites unsupported bases at " + seq_id + ":" + to_string(t.tract_start));

            cDiffEntry con(CON);
            con[SEQ_ID] = seq_id;
            con[POSITION] = to_string(t.tract_start);
            con[SIZE] = to_string(t.tract_end - t.tract_start + 1);
            con[REGION] = ref_seq_info[m.donor_tid].m_seq_id + ":" + to_string(a) + "-" + to_string(b);
            if (settings.polymorphism_prediction) con[FREQUENCY] = "1";
            for (size_t i = 0; i < absorbed.size(); i++) {
              gc_merge_evidence(con, *absorbed[i]);
              new_cons.erase(absorbed[i]->_id);
              gc_remove_entry(gd, absorbed[i]);
            }
            // Absorb the SNPs inside the tract (each reads the donor base, or it would have been a wall).
            for (map<int32_t, char>::const_iterator s = W.snp_base[recip_tid].lower_bound(t.tract_start);
                 (s != W.snp_base[recip_tid].end()) && (s->first <= t.tract_end); s++) {
              diff_entry_ptr_t snp = W.snp_by_key[seq_id + ":" + to_string(s->first)];
              gc_merge_evidence(con, *snp);
              gc_remove_entry(gd, snp);
            }
            // The MC that led here is this CON's evidence whatever its extent: a repeat next to the
            // tract stretches the MC's uncertain ends far past it, and the containment rule of
            // attach_gene_conversion_evidence would then leave the CON citing nothing.
            con._evidence.push_back(m_item._id);
            for (diff_entry_list_t::iterator jt = mc.begin(); jt != mc.end(); jt++) {
              if (&(**jt) == &m_item) { mc.erase(jt); break; }
            }
            diff_entry_ptr_t added = gd.add(con, true);
            gd.sort();
            new_cons.insert(added->_id);
            num_from_mc++;
            made_con = true;
            if (verbose) cerr << "    predicted " << added->as_string() << endl;
            break;
          }
          m_item.erase(POSSIBLE_DONORS);
          if (!made_con && !possible_donors.empty()) {
            m_item[POSSIBLE_DONORS] = join(possible_donors, ",");
            if (verbose) cerr << "    marked as a possible gene conversion from " << m_item[POSSIBLE_DONORS] << endl;
          }
        }
      }

      if (verbose) cerr << "  " << num_extended << " CON extended by reads, " << num_from_mc << " predicted from missing coverage." << endl;
    }

    // One event, two frames: an indel between the paralogs shifts the register, and an ungapped
    // tract cannot cross it, so the reads produce two CONs that abut on the recipient and whose
    // donor regions abut, or are separated by the few bases the donor carries extra. Join them: the
    // recipient took the donor's sequence across the indel too, which is what the junction reads
    // aligned to. Overlapping donor regions are not joined; that would drop bases both tracts used.
    {
      const int32_t kMaxDonorGap = 10;
      gd.sort();
      bool merged = true;
      while (merged) {
        merged = false;
        diff_entry_list_t cons = gd.get_list(make_vector<gd_entry_type>(CON));
        for (diff_entry_list_t::iterator it = cons.begin(); (it != cons.end()) && !merged; it++) {
          cDiffEntry& a = **it;
          if (!new_cons.count(a._id)) continue;
          diff_entry_list_t::iterator jt = it; jt++;
          if (jt == cons.end()) break;
          cDiffEntry& b = **jt;
          if (!new_cons.count(b._id)) continue;
          if (a[SEQ_ID] != b[SEQ_ID]) continue;
          const int32_t a_end = n(a[POSITION]) + n(a[SIZE]) - 1;
          if (n(b[POSITION]) != a_end + 1) continue;
          uint32_t at, a1, a2, bt, b1, b2;
          ref_seq_info.parse_region(a[REGION], at, a1, a2);
          ref_seq_info.parse_region(b[REGION], bt, b1, b2);
          if (at != bt) continue;
          const bool a_rev = a1 > a2, b_rev = b1 > b2;
          if (a_rev != b_rev) continue;
          const int32_t gap = a_rev ? (static_cast<int32_t>(a2) - static_cast<int32_t>(b1) - 1)
                                    : (static_cast<int32_t>(b1) - static_cast<int32_t>(a2) - 1);
          if ((gap < 0) || (gap > kMaxDonorGap)) continue;
          a[SIZE] = to_string(n(a[SIZE]) + n(b[SIZE]));
          a[REGION] = ref_seq_info[at].m_seq_id + ":" + to_string(a1) + "-" + to_string(b2);
          gc_merge_evidence(a, b);
          {
            vector<cDiffEntry>& into = replaced_by_con[a._id];
            const vector<cDiffEntry>& from = replaced_by_con[b._id];
            into.insert(into.end(), from.begin(), from.end());
          }
          new_cons.erase(b._id);
          gc_remove_entry(gd, *jt);
          if (verbose) cerr << "  joined two frames of one conversion: " << a.as_string() << endl;
          merged = true;
        }
      }
    }

    // Take back the tracts that rest on too little: see gc_take_back_unsupported.
    {
      vector<string> fwd(ref_seq_info.size());
      for (size_t tid = 0; tid < ref_seq_info.size(); tid++) fwd[tid] = ref_seq_info[tid].m_fasta_sequence.get_sequence();
      int32_t num_taken_back = gc_take_back_unsupported(gd, ref_seq_info, fwd, new_cons, replaced_by_con, confirmed, options.minimum_mutations, verbose);
      if (verbose) cerr << "  " << num_taken_back << " CON taken back." << endl;
    }

    // Claim what a conversion leaves behind.
    diff_entry_list_t cons = gd.get_list(make_vector<gd_entry_type>(CON));
    for (diff_entry_list_t::iterator it = cons.begin(); it != cons.end(); it++) {
      if (!new_cons.count((*it)->_id)) continue;
      attach_gene_conversion_evidence(settings, summary, gd, **it, mc, dp, cn);
    }

    // What is still a mutation of its own and matches another copy is marked.
    mark_possible_donors(gd, options);

    gd.sort();
  }


	/*
	 Title   : predict
	 Usage   : $mp->predict();
	 Function: Predicts mutations from evidence in a GenomeDiff and adds them to it
	 Returns :

	*/
	void MutationPredictor::predict(Settings& settings, Summary& summary, cGenomeDiff& gd)
	{
    bool verbose = false; // for debugging
    
    // Setup
    vector<gd_entry_type> jc_types = make_vector<gd_entry_type>(JC);
    vector<gd_entry_type> mc_types = make_vector<gd_entry_type>(MC);

    
    // This checks for using a bad reference and warns
    {
      vector<gd_entry_type> ev_types = make_vector<gd_entry_type>(MC)(RA)(JC)(CN);
      diff_entry_list_t ev = gd.get_list(ev_types);
      
      ev.remove_if(cDiffEntry::field_exists(REJECT));
      ev.remove_if(cDiffEntry::field_exists(IGNORE));

      // Also remove consensus reject RA, which may be not rejected in CONSENSUS mode
      // There are many of these for MinION data.
      ev.remove_if(cDiffEntry::field_exists(CONSENSUS_REJECT));
      
      uint64_t num_evidence_items = ev.size();
      uint64_t total_ref_seq_length = summary.sequence_conversion.total_reference_sequence_length;
      double maximum_sequence_divergence = static_cast<double>(num_evidence_items)*100/static_cast<double>(total_ref_seq_length);
      // What was found, phrased once and shared by the warning and the two optional errors below.
      string divergence_description = to_string<uint64_t>(num_evidence_items) + " evidence items, suggesting approximately " + to_string(formatted_double(maximum_sequence_divergence,2)) + "% sequence divergence";
      string divergence_advice = "If this is unexpected, check that you are using the closest available reference sequence for this sample (for example, the correct strain of a bacterial species).";

      if ( (num_evidence_items > 0) && (maximum_sequence_divergence > 0.2) ) {
        WARN("Large number of differences detected between the sample and the reference sequence (" + divergence_description + "). " + divergence_advice + " Mutation prediction can become less accurate with too much divergence from the reference sequence. It may also take a long time to predict mutations and generate output files.");
      }

      // Optional hard limits on the same two quantities (both 0 = OFF). These exist so that an
      // automated pipeline can fail fast on a sample run against the wrong reference instead of
      // spending hours predicting and annotating 100,000s of spurious mutations. No backtrace:
      // this is a statement about the data, not a bug in breseq.
      if ( (settings.max_percent_divergence > 0) && (num_evidence_items > 0) && (maximum_sequence_divergence > settings.max_percent_divergence) ) {
        ERROR_NO_BACKTRACE("Sequence divergence from the reference sequence (" + divergence_description + ") is greater than the maximum allowed by --max-percent-divergence (" + to_string(formatted_double(settings.max_percent_divergence,2)) + "%). " + divergence_advice);
      }

      if ( (settings.max_evidence_items > 0) && (num_evidence_items > settings.max_evidence_items) ) {
        ERROR_NO_BACKTRACE("The number of evidence items (" + to_string<uint64_t>(num_evidence_items) + ") is greater than the maximum allowed by --max-evidence-items (" + to_string<uint64_t>(settings.max_evidence_items) + "). " + divergence_advice);
      }
    }
    

    // Do some filtering if certain options are in play
    if (settings.polymorphism_no_indels || settings.consensus_reject_indel_homopolymer_length || settings.polymorphism_reject_indel_homopolymer_length) {
      cGenomeDiff junction_indel_gd;
      diff_entry_list_t jc = gd.get_list(jc_types);
      jc.remove_if(cDiffEntry::ignored_and_not_user_defined());

      diff_entry_list_t mc = gd.get_list(mc_types);
      mc.remove_if(cDiffEntry::ignored_and_not_user_defined());
      
      filter_JC_indel_evidence(settings, summary, gd, jc, mc);
    }
    
    ignore_evidence_near_contig_ends(settings, summary, gd);
    
		///
		//  Preprocessing of JC evidence
    //  NB: This call is likely redundant in the normal pipeline, but preserved here so that 
    //  predict can be a stand-alone call that is not dependent on other processing.
		///
    
    cerr << "  Preparing junctions..." << endl;
    prepare_junctions(settings, summary, gd);
    ignore_missing_coverage_at_repeat_origin(gd);
    ignore_missing_coverage_at_linear_end_repeat(gd);
    ignore_missing_coverage_taper_at_linear_end(settings, summary, gd);
    ignore_copy_number_taper_at_linear_end(settings, summary, gd);
    ignore_discordant_pairs_at_repeat_origin(gd);

    ///
    // Create master lists of evidence that will be culled as they are used
    // by functions below.
    ///
    
    // Do not use rejected junctions unless they are user-defined
		diff_entry_list_t jc = gd.get_list(jc_types);
    jc.remove_if(cDiffEntry::ignored_and_not_user_defined());

    // Do not use rejected missing coverage evidence
		diff_entry_list_t mc = gd.get_list(mc_types);
    mc.remove_if(cDiffEntry::ignored_and_not_user_defined());
    mc.remove_if(cDiffEntry::rejected_and_not_user_defined());

    // Copy number evidence, present only under --predict-copy-number. Everything that consumes it
    // below is skipped when this is empty, so a run without the option is completely unaffected.
    diff_entry_list_t cn = gd.get_list(make_vector<gd_entry_type>(CN));
    // An ignored CN (the coverage taper at a linear end) supports no mutation. The CN predictors do
    // not check IGNORE themselves.
    cn.remove_if(cDiffEntry::field_exists(IGNORE));

    ///
    // evidence JC + JC = MOB mutation
    ///
    
    cerr << "  Predicting mobile element insertions..." << endl;
    predictJCplusJCtoMOB(settings, summary, gd, jc, mc);
    
    // Don't use rejected junctions for predicting DEL, INS, SUB, *just* MOB
    // because frequencies of rejected ones could be increased by recounting
    // after adjusting for overlap in this case!
    jc.remove_if(cDiffEntry::rejected_and_not_user_defined());
    
		///
		// evidence MC + JC => DEL mutation
		///
    cerr << "  Predicting large deletions..." << endl;
    predictMCplusJCtoDEL(settings, summary, gd, jc, mc);

    ///
    // evidence MC => DEL mutation (deletion between homologous copies, where no JC can exist)
    ///
    // Runs after the JC cases so split-read evidence, which locates a breakpoint to the base, always
    // wins; this only sees the MC items those cases left unexplained.
    cerr << "  Predicting large deletions between homologous sequences..." << endl;
    {
      diff_entry_list_t dp = gd.get_list(make_vector<gd_entry_type>(DP));
      diff_entry_list_t ra_for_crossover = gd.get_list(make_vector<gd_entry_type>(RA));
      predictMCtoDELbyHomology(settings, summary, gd, mc, dp, ra_for_crossover);
    }

    ///
    // evidence JC + CN, and CN + repeat => AMP mutations
    ///
    //
    // Deliberately ahead of the polymorphism filter below: an amplification is usually still growing
    // in the population, so its junction is exactly the sub-consensus kind that filter removes -- as
    // its own comment says. Both are no-ops without CN evidence.
    if (!cn.empty()) {
      cerr << "  Predicting amplifications from junctions and copy number..." << endl;
      predictJCplusCNtoAMP(settings, summary, gd, jc, cn);
      predictCNplusRepeatToAMP(settings, summary, gd, jc, cn);
      predictCNbetweenRepeatsToAMP(settings, summary, gd, cn);
    }

    ///
    // POLYMORPHISM MODE: evidence JC (+ CN below single copy), and CN + repeat => DEL mutations
    ///
    //
    // After the missing-coverage deletion paths, which consume every fixed deletion's MC and JC, so
    // only what a deletion present in PART of the population leaves behind reaches these. The
    // junction-only case runs without CN evidence too, so this is not inside the block above.
    if (settings.polymorphism_prediction) {
      cerr << "  Predicting polymorphic deletions from junctions and copy number..." << endl;
      set<cDiffEntry*> cn_used_for_deletions;
      predictJCplusCNtoDEL(settings, summary, gd, jc, cn, cn_used_for_deletions);
      predictCNplusRepeatToDEL(settings, summary, gd, cn, cn_used_for_deletions);
    }

		///
		// evidence JC => INS, SUB, DEL mutations
    ///
    
    // Do not use polymorphic junctions here in consensus mode
    // -- needs to be relaxed in the future for predicting amplifications!
    // IMPORTANT: they are used above because other evidence implies consensus
    // or predicting the mutation can re-adjust frequencies
    //
    // @JEB 11-12-2015 We don't add a reject reason to these, as they
    // still look like valid junctions even if their frequency is different
    
    if (!settings.polymorphism_prediction) {
      jc.remove_if(cDiffEntry::field_equals(PREDICTION, "polymorphism"));
    }
    cerr << "  Predicting small indels and substitutions from junctions..." << endl;
    predictJCtoINSorSUBorDEL(settings, summary, gd, jc, mc);
    
		///
		// evidence RA => SNP, DEL, INS, SUB
		///
    vector<gd_entry_type> ra_types = make_vector<gd_entry_type>(RA);
    diff_entry_list_t ra = gd.get_list(ra_types);
    ra.remove_if(cDiffEntry::rejected_and_not_user_defined());
    ra.remove_if(cDiffEntry::ignored_and_not_user_defined());
    
    cerr << "  Predicting small indels and substitutions from alignments..." << endl;
    predictRAtoSNPorDELorINSorSUB(settings, summary, gd, ra, mc);
    
    ///
    //  Check for completely deleted reference sequences
    //  we need to be careful and not predict any mutations on these
    //  as they can mess up shifting
    //  @JEB: It would be better to never add these to the GenomeDiff in the first
    //        place, but for now we strip them out at the end, leaving only
    //        the deletion of the entire fragment and no other muts on that reference
    ///
    remove_mutations_on_deleted_reference_sequences(settings, summary, gd);
    
    ///
    // Check for mutations predicted by a JC and by a combination of RA evidence
    ///
     cerr << "  Reconciling mutation predictions..." << endl;
    gd.reconcile_mutations_predicted_two_ways();
    
    cerr << "  Making final adjustments to mutations..." << endl;
    normalize_and_annotate_tandem_repeat_mutations(settings, summary, gd);
    
    // Combine INS/DEL mutations that have been shifted to be adjacent to other mutations.
    // But NOT in polymorphism mode where we are uncertain if they are different mutations!
    if (!settings.polymorphism_prediction) {
      combine_newly_adjacent_mutations(gd);
    }
    
    ///
		// mutation INS => mutation AMP
		///
    normalize_INS_to_AMP(settings, summary, gd);

    ///
    // mutations SNP/INS/DEL/SUB (+ evidence MC/DP/CN) => mutation CON
    ///
    // After the RA-derived mutations exist, have been reconciled and shifted, and INS have become
    // AMP (so amplified bases are off limits to a tract); before 'before'/'within' assignment, which
    // must never see a CON, and before the frequency check below.
    // Always run: without --predict-gene-conversions it calls nothing and only marks the mutations
    // and missing coverage that could come from one (POSSIBLE_DONORS).
    {
      cerr << (settings.predict_gene_conversions ? "  Predicting gene conversions..." : "  Marking possible gene conversions...") << endl;
      diff_entry_list_t dp = gd.get_list(make_vector<gd_entry_type>(DP));
      predictGeneConversions(settings, summary, gd, mc, dp, cn);
    }

    ///
    // Check for certain kinds of overlap that need 'before' or 'within' fields to resolve
    ///
    if (!settings.polymorphism_prediction) {
      assign_before_within_to_mutations(gd);
    }
    
    ///////////////////////////////////////////////////////
    // Check to be sure the "frequency" field is present //
    // as appropriate in consensus/polymorphism mode.    //
    ///////////////////////////////////////////////////////
    
    {
      diff_entry_list_t check_mut_list = gd.mutation_list();
      for (diff_entry_list_t::iterator it=check_mut_list.begin(); it != check_mut_list.end(); it++) {
        cDiffEntry& de = **it;
        if (settings.polymorphism_prediction) {
          ASSERT(de.entry_exists(FREQUENCY) && !de[FREQUENCY].empty(), "Expected polymorphism field [frequency] not found for mutation.\n" + de.as_string() );
        } else {
          ASSERT(!de.entry_exists(FREQUENCY) || !de[FREQUENCY].empty(), "Field [frequency] not expected in consensus mode for mutation.\n" + de.as_string() );
        }
      }
    }
    
    // Need to remove any mutations that overlap contig ends
    // This catches SUB from JC evidence.
    remove_mutations_near_contig_ends(settings, summary, gd);

    // Remove SC evidence that is redundant because a predicted mutation already
    // explains the reference bases in the clip direction.
    if (settings.predict_soft_clipping) {
      remove_soft_clipping_near_mutations(settings, gd);
    }
    // 32  189  51 bp→32 bp  57.0%  intergenic (–/+224)  – / ← INEPCCPE_03363  –/tRNA‑Ala(tgc)

    
    
    // In consensus mode, polish up the insert_position fields of INS predictions
    // so that if there is only one, then insert_position=1 is removed.
    if (!settings.polymorphism_prediction) {
      diff_entry_list_t ins_list = gd.get_list(make_vector<gd_entry_type>(INS));
      cDiffEntry* last_ins(NULL);
      for (diff_entry_list_t::iterator it=ins_list.begin(); it != ins_list.end(); it++) {
        cDiffEntry* ins = it->get();
        
        if (
            last_ins
            && ((*ins)[POSITION] != (*last_ins)[POSITION])
            && last_ins->entry_exists(INSERT_POSITION)
            && ( n(last_ins->get(INSERT_POSITION)) == 1)
            )
        {
          (*last_ins)["_dont_print_insert_position"] = "1";
          //last_ins->erase(INSERT_POSITION);
        }
        last_ins = ins;
      }
      
      // Catch the last INS mutation
      if (
          last_ins
          && last_ins->entry_exists(INSERT_POSITION)
          && ( n(last_ins->get(INSERT_POSITION)) == 1)
          )
      {
        (*last_ins)["_dont_print_insert_position"] = "1";
        //last_ins->erase(INSERT_POSITION);
      }

    }

    // Drop any discordant-pair (DP) item that a pair-distance (PD) item already describes, BEFORE
    // the DP attachment below, so a superseded DP is never attached to a mutation on its way out.
    remove_DP_superseded_by_PD(settings, summary, gd);

    // Attach a matching discordant-pair (DP) evidence item to each mutation whose JC it matches.
    add_matching_DP_evidence(gd);

    // Same for pair-distance (PD) evidence.
    add_matching_PD_evidence(gd);

    // Name the mobile element each PD insertion is consistent with, where the data supports naming
    // one. Annotation only -- see the function for why this stops short of predicting a MOB.
    annotate_PD_with_repeat_family(gd);

    // Same for copy number (CN) evidence, matched by span against a deletion rather than by
    // breakpoint against a junction.
    add_matching_CN_evidence(gd);

    // Also combine DP with MOBs by their unique side (IS sides may be on different copies); a DP that
    // localizes a specific non-consensus IS copy sets the MOB's mob_region.
    combine_DP_with_MOB_by_unique_side(gd);

	}

  // Canonical, side-order-independent key for a junction's two sides (seq_id|position|strand each),
  // so a DP and a JC describing the same breakpoint compare equal regardless of which side is side_1.
  static string junction_side_key(cDiffEntry& e)
  {
    string a = e[SIDE_1_SEQ_ID] + "|" + e[SIDE_1_POSITION] + "|" + e[SIDE_1_STRAND];
    string b = e[SIDE_2_SEQ_ID] + "|" + e[SIDE_2_POSITION] + "|" + e[SIDE_2_STRAND];
    return (a < b) ? (a + "#" + b) : (b + "#" + a);
  }

  // How far apart a DP's unique side and a JC's unique side may sit and still be the same breakpoint.
  // A DP side is placed at the innermost aligned end of its supporting read pairs, so it lands at or
  // just short of the split-read coordinate rather than exactly on it. Same value the MOB unique-side
  // match below has always used.
  static const int32_t kDPJCMatchSlop = 20;

  // Do side `ap` of a and side `bp` of b describe the same breakpoint -- same sequence and strand,
  // position within slop?
  static bool same_junction_side(cDiffEntry& a, const string& ap, cDiffEntry& b, const string& bp, int32_t slop)
  {
    return (a[ap + "_seq_id"] == b[bp + "_seq_id"])
        && (n(a[ap + "_strand"]) == n(b[bp + "_strand"]))
        && (abs(n(a[ap + "_position"]) - n(b[bp + "_position"])) <= slop);
  }

  // Split a junction-like entry (JC or DP) into its unique side and its repeat (IS) side. False unless
  // exactly one side is annotated "repeat" -- with neither or both there is no unique side to match on.
  static bool split_repeat_unique_sides(cDiffEntry& e, string& unique_prefix, string& repeat_prefix)
  {
    string ak1 = e.entry_exists("side_1_annotate_key") ? e["side_1_annotate_key"] : "";
    string ak2 = e.entry_exists("side_2_annotate_key") ? e["side_2_annotate_key"] : "";
    if      (ak1 == "repeat" && ak2 != "repeat") { repeat_prefix = "side_1"; unique_prefix = "side_2"; }
    else if (ak2 == "repeat" && ak1 != "repeat") { repeat_prefix = "side_2"; unique_prefix = "side_1"; }
    else return false;
    return true;
  }

  // An IS-mediated junction, matched by its UNIQUE side alone: each entry has exactly one repeat side
  // and one unique side, and the unique sides agree. The repeat sides are then allowed to sit on
  // different copies of the element -- a DP's IS side is chosen by the per-locus copy vote in
  // resolve_alignments, which has no reason to pick the same copy the split reads did, so requiring
  // both sides would miss every IS-mediated event. This is the same rule combine_DP_with_MOB_by_unique_side
  // already applies to MOB; here it reaches the DEL/AMP/... that an IS-mediated junction also produces.
  // The window stays tight: a DP whose unique side is further off than this is fixed at the source, by
  // the unique-side JC snap in dp_evidence.cpp, not by widening the match here.
  static bool same_breakpoint_by_unique_side(cDiffEntry& j, cDiffEntry& d)
  {
    string ju, jr, du, dr;
    if (!split_repeat_unique_sides(j, ju, jr)) return false;
    if (!split_repeat_unique_sides(d, du, dr)) return false;
    return same_junction_side(j, ju, d, du, kDPJCMatchSlop);
  }

  // Attach a discordant-pair (DP) evidence item as ALSO supporting a mutation when it describes the
  // same breakpoint as a JC that already supports that mutation -- e.g. a DP that snapped onto that
  // junction's split-read coordinates. This makes the mutation show a "DP" evidence link and drops the
  // DP from the "unassigned discordant pair evidence" table, both via the native evidence= machinery
  // (in_evidence_list / filter_used_as_evidence).
  //
  // Two ways to be the same breakpoint:
  //  (1) both sides match exactly (seq_id/position/strand, either side order);
  //  (2) it is IS-mediated -- each entry has exactly one repeat side -- and the UNIQUE sides match.
  //      An IS-mediated DEL is the common case: the JC and the DP agree on the unique boundary, but
  //      their IS sides sit on different copies of the element, so (1) alone never fires.
  void MutationPredictor::add_matching_DP_evidence(cGenomeDiff& gd)
  {
    // Non-rejected DP evidence only (rejected DP live in the marginal table, not the unassigned one,
    // so they are not promoted). Indexed by exact side key for (1); the list is walked for (2).
    map<string, vector<string> > dp_by_key;
    vector<diff_entry_ptr_t> dps;
    diff_entry_list_t dp_list = gd.get_list(make_vector<gd_entry_type>(DP));
    for (diff_entry_list_t::iterator it = dp_list.begin(); it != dp_list.end(); it++) {
      cDiffEntry& dp = **it;
      if (dp.entry_exists(REJECT)) continue;
      dp_by_key[junction_side_key(dp)].push_back(dp._id);
      dps.push_back(*it);
    }
    if (dps.empty()) return;

    diff_entry_list_t muts = gd.mutation_list();
    for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
      cDiffEntry& mut = **it;
      // Snapshot the current evidence ids (we append to mut._evidence inside the loop).
      vector<string> evidence_now = mut._evidence;
      for (vector<string>::iterator ev = evidence_now.begin(); ev != evidence_now.end(); ev++) {
        diff_entry_ptr_t e = gd.find_by_id(*ev);
        if (e.get() == NULL || e->_type != JC) continue;

        // (1) exact both-sides match
        map<string, vector<string> >::const_iterator m = dp_by_key.find(junction_side_key(*e));
        if (m != dp_by_key.end()) {
          for (vector<string>::const_iterator dpid = m->second.begin(); dpid != m->second.end(); dpid++) {
            if (find(mut._evidence.begin(), mut._evidence.end(), *dpid) == mut._evidence.end())
              mut._evidence.push_back(*dpid);
          }
        }

        // (2) IS-mediated: unique sides match, IS sides may be different copies
        for (vector<diff_entry_ptr_t>::iterator d = dps.begin(); d != dps.end(); d++) {
          if (!same_breakpoint_by_unique_side(*e, **d)) continue;
          if (find(mut._evidence.begin(), mut._evidence.end(), (*d)->_id) == mut._evidence.end())
            mut._evidence.push_back((*d)->_id);
        }
      }
    }
  }

  // Attach a pair-distance (PD) evidence item as ALSO supporting a mutation that describes the same
  // event, so an observation the run already accounted for is not reported a second time under
  // "unassigned pair distance evidence".
  //
  // Two passes, because one key does not reach every mutation:
  //
  //   by junction  The PD describes the same breakpoint as a JC the mutation already cites. The
  //                direct analogue of add_matching_DP_evidence, and it is exact when PD snapped onto
  //                that junction.
  //   by position  The mutation itself, matched on coordinates. Needed because the junction key
  //                cannot reach a MOB at all -- its junctions each have one side on the IS copy and
  //                one on the unique flank, while a PD insertion has two ADJACENT unique-flank sides,
  //                so the keys never agree -- nor a deletion predicted from MC+CN or from RA, which
  //                cites no junction. On a mate-pair library this left PD sitting 0 to 7 bases from a
  //                MOB reported as though nothing accounted for it.
  //
  // Attachment only. PD never moves a boundary and never creates a mutation: it cannot resolve either
  // to the base, which is what a mutation's coordinates require. See annotate_PD_with_repeat_family.
  /*! Name the mobile element a pair-distance insertion is consistent with.

   PD measures the SIZE and POSITION of an insertion but never its identity, so on a library where
   junction detection is weak a real mobile-element insertion is reported as a bare "N bases were
   added here" and reads like noise. On a 2x35 bp mate-pair run that is the normal case, not an edge
   case: a 35 bp read cannot carry a split-read junction with usable anchors on both sides, so the
   two junctions predictJCplusJCtoMOB needs are simply not in the data, and twenty-odd real IS
   insertions arrive with no mutation attached to any of them.

   This ANNOTATES; it does not predict, and it never will. Nothing here creates a mutation, removes
   evidence, changes a gate or touches a positional field.

   The reason is not caution, it is resolution. A MOB states where an element landed to the BASE, and
   PD cannot do that: its position_range is tens of bases wide, and its size estimates scatter by
   4-72 bases against a known element length. Pairing a lone IS junction with a PD call to mint a MOB
   -- which looks tempting on a library where junctions are scarce -- would produce a mutation whose
   coordinates are not determined by the evidence behind it. Two further things would have to be
   guessed rather than measured: whether the junction is an insertion at all (a lone IS junction is
   equally the far end of an IS-mediated deletion), and the target-site duplication, which is not
   even constant within a family -- measured across one clone, IS150 uses 0, 3 and 4; IS186 uses 6
   and 8; IS1 uses 9.

   So an insertion PD can see but JC cannot resolve stays PD evidence, carrying the name of the
   family it is consistent with. That is the whole of what the data supports.

   Two modes, in order of authority:

     junction  A junction whose other side lands in a repeat family, at this insertion point. The
               family is then known rather than inferred, and the size is only a consistency check.
     size      No such junction, so the size is all there is. This can only ever produce a CANDIDATE
               SET, and the code says so rather than pretending otherwise: across one clone the
               estimates deviate from the true element length by 4-72 bases while PD's own reported
               interval is 0-46 wide, and IS150 (1443) and IS186 (1343) are only 100 apart. So
               repeat_name is set only when exactly one family matches; otherwise the candidates are
               listed and the reader decides.
  */
  void MutationPredictor::annotate_PD_with_repeat_family(cGenomeDiff& gd)
  {
    diff_entry_list_t pd_list = gd.get_list(make_vector<gd_entry_type>(PD));
    if (pd_list.empty()) return;

    // Every annotated repeat family with at least two copies, and its consensus length. One copy is
    // not a mobile element for this purpose -- there is nothing for it to have copied from -- and a
    // reference with no repeat annotation at all yields an empty map, which makes mode "size" a
    // no-op and this whole function inert.
    map<string, uint32_t> family_length;
    {
      map<string, uint32_t> family_copies;
      for (uint32_t i = 0; i < ref_seq_info.size(); i++) {
        cAnnotatedSequence& seq = ref_seq_info[i];
        for (cFeatureLocationList::iterator it = seq.m_repeat_locations.begin(); it != seq.m_repeat_locations.end(); it++) {
          const string& name = (*it->get_feature())["name"];
          if (name.empty()) continue;
          family_copies[name]++;
        }
      }
      for (map<string, uint32_t>::iterator it = family_copies.begin(); it != family_copies.end(); it++) {
        if (it->second < 2) continue;
        string consensus = ref_seq_info.repeat_family_sequence(it->first, 1, NULL, NULL, NULL, false);
        if (!consensus.empty()) family_length[it->first] = static_cast<uint32_t>(consensus.size());
      }
    }

    diff_entry_list_t jc_list = gd.get_list(make_vector<gd_entry_type>(JC));

    for (diff_entry_list_t::iterator it = pd_list.begin(); it != pd_list.end(); it++) {
      cDiffEntry& pd = **it;
      if (pd.entry_exists(REJECT)) continue;
      if (!pd.entry_exists("size_shift")) continue;

      // Insertions only. A positive shift means reference bases are MISSING from the sample, which
      // an inserted element cannot explain.
      int32_t shift = from_string<int32_t>(pd["size_shift"]);
      if (shift >= 0) continue;
      int32_t inserted = -shift;

      string  seq_id = pd[SIDE_1_SEQ_ID];
      int32_t p1 = from_string<int32_t>(pd[SIDE_1_POSITION]);
      int32_t p2 = from_string<int32_t>(pd[SIDE_2_POSITION]);
      // PD's own stated localization uncertainty, floored at the slop that
      // combine_DP_with_MOB_by_unique_side already uses for the same kind of match.
      int32_t w = 20;
      if (pd.entry_exists("position_range"))
        w = max(w, from_string<int32_t>(pd["position_range"]));

      //// Mode 1: a junction at this point whose other side is in a repeat family.
      string matched_family;
      for (diff_entry_list_t::iterator jt = jc_list.begin(); jt != jc_list.end(); jt++) {
        cDiffEntry& jc = **jt;
        if (jc.is_rejected_and_not_user_defined()) continue;
        if (!jc.entry_exists("_is_interval")) continue;
        if (!jc.entry_exists("_unique_interval_seq_id")) continue;
        if (jc["_unique_interval_seq_id"] != seq_id) continue;
        int32_t up = from_string<int32_t>(jc["_unique_interval_position"]);
        if ((up < p1 - w) || (up > p2 + w)) continue;

        string name = jc["_" + jc["_is_interval"] + "_is_name"];
        if (name.empty()) continue;
        if (matched_family.empty()) { matched_family = name; continue; }
        if (matched_family == name) continue;
        // More than one family can have a junction here (a neighbouring event, or both ends of
        // different elements). Prefer the one whose length the measured insertion actually matches.
        map<string, uint32_t>::const_iterator a = family_length.find(matched_family);
        map<string, uint32_t>::const_iterator b = family_length.find(name);
        if (b == family_length.end()) continue;
        if ((a == family_length.end()) ||
            (abs(inserted - static_cast<int32_t>(b->second)) < abs(inserted - static_cast<int32_t>(a->second))))
          matched_family = name;
      }

      if (!matched_family.empty()) {
        pd["repeat_name"] = matched_family;
        pd["repeat_name_evidence"] = "junction";
        map<string, uint32_t>::const_iterator f = family_length.find(matched_family);
        if (f != family_length.end())
          pd["repeat_size_difference"] = to_string(inserted - static_cast<int32_t>(f->second));
        continue;
      }

      //// Mode 2: no junction, so the size is all there is.
      //
      // 10% rather than something tighter because the observed deviations already run to 5% of the
      // element length and their physical sources are not bounded in principle: breseq's own MOB
      // model carries del_start/del_end, so an insertion with an adjacent deletion legitimately
      // shifts by less than the element does. Discrimination is the uniqueness rule below, not the
      // tolerance.
      vector<string> candidates;
      for (map<string, uint32_t>::const_iterator f = family_length.begin(); f != family_length.end(); f++) {
        if (abs(inserted - static_cast<int32_t>(f->second)) <= 0.10 * static_cast<double>(f->second))
          candidates.push_back(f->first);
      }
      if (candidates.empty()) continue;

      pd["repeat_size_candidates"] = join(candidates, ",");
      if (candidates.size() == 1) {
        pd["repeat_name"] = candidates[0];
        pd["repeat_name_evidence"] = "size";
        pd["repeat_size_difference"] =
          to_string(inserted - static_cast<int32_t>(family_length[candidates[0]]));
      }
    }
  }

  void MutationPredictor::add_matching_PD_evidence(cGenomeDiff& gd)
  {
    map<string, vector<string> > pd_by_key;
    vector<diff_entry_ptr_t> pds;
    diff_entry_list_t pd_list = gd.get_list(make_vector<gd_entry_type>(PD));
    for (diff_entry_list_t::iterator it = pd_list.begin(); it != pd_list.end(); it++) {
      cDiffEntry& pd = **it;
      if (pd.entry_exists(REJECT)) continue;
      pd_by_key[junction_side_key(pd)].push_back(pd._id);
      pds.push_back(*it);
    }
    if (pds.empty()) return;

    diff_entry_list_t muts = gd.mutation_list();
    for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
      cDiffEntry& mut = **it;
      vector<string> evidence_now = mut._evidence;
      for (vector<string>::iterator ev = evidence_now.begin(); ev != evidence_now.end(); ev++) {
        diff_entry_ptr_t e = gd.find_by_id(*ev);
        if (e.get() == NULL || e->_type != JC) continue;

        map<string, vector<string> >::const_iterator m = pd_by_key.find(junction_side_key(*e));
        if (m == pd_by_key.end()) continue;
        for (vector<string>::const_iterator pdid = m->second.begin(); pdid != m->second.end(); pdid++) {
          if (find(mut._evidence.begin(), mut._evidence.end(), *pdid) == mut._evidence.end())
            mut._evidence.push_back(*pdid);
        }
      }
    }

    // Second pass: match the MUTATION directly, by position.
    //
    // The junction-keyed pass above can only reach a PD through a JC the mutation already cites, and
    // for a MOB the keys can never agree: the MOB's junctions each have one side on the IS copy and
    // one on the unique flank, while a PD insertion has two ADJACENT unique-flank sides. So a PD
    // sitting on top of a MOB -- measured 0 to 7 bases away on the mate-pair library -- was reported
    // as unassigned evidence, as though nothing accounted for it. A deletion predicted from MC+CN or
    // from RA cites no junction at all and was unreachable for the same reason.
    //
    // This attaches only. The mutation's coordinates continue to come entirely from the evidence that
    // placed it; PD is never allowed to move a boundary or to create a mutation, because it cannot
    // resolve either to the base. See annotate_PD_with_repeat_family.
    {
      const int32_t kSlop = 20;   // as combine_DP_with_MOB_by_unique_side uses for the same kind of match

      // MOB and AMP take a NEGATIVE shift (the sample gained bases); DEL takes a positive one. Every
      // other mutation type is either too small for PD to resolve or has no length PD could confirm.
      for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
        cDiffEntry& mut = **it;
        if ((mut._type != MOB) && (mut._type != DEL) && (mut._type != AMP)) continue;

        for (vector<diff_entry_ptr_t>::iterator pd_it = pds.begin(); pd_it != pds.end(); pd_it++) {
          cDiffEntry& pd = **pd_it;
          if (pd[SIDE_1_SEQ_ID] != mut[SEQ_ID]) continue;
          if (!pd.entry_exists("size_shift")) continue;

          int32_t shift = from_string<int32_t>(pd["size_shift"]);
          int32_t p1 = from_string<int32_t>(pd[SIDE_1_POSITION]);
          int32_t p2 = from_string<int32_t>(pd[SIDE_2_POSITION]);
          // PD's own stated localization uncertainty, floored at the shared slop.
          int32_t w = kSlop;
          if (pd.entry_exists("position_range"))
            w = max(w, from_string<int32_t>(pd["position_range"]));

          bool match = false;
          if (mut._type == MOB) {
            // An element was INSERTED, so only a negative shift can describe it, and the insertion
            // point has to be where the PD put it.
            int32_t mob_pos = from_string<int32_t>(mut[POSITION]);
            match = (shift < 0) && (mob_pos >= p1 - w) && (mob_pos <= p2 + w);
          } else if (mut._type == DEL) {
            // Reference bases are MISSING, so only a positive shift, and the PD's two sides have to
            // bracket the same span the deletion does. Requiring BOTH ends keeps a PD describing a
            // neighbouring event from being hung on a large deletion that merely contains it.
            int32_t del_start = from_string<int32_t>(mut[POSITION]);
            int32_t del_end   = del_start + from_string<int32_t>(mut[SIZE]) - 1;
            match = (shift > 0)
                 && (abs(p1 - del_start) <= w)
                 && (abs(p2 - (del_end + 1)) <= w);
          } else {
            // AMP. A tandem amplification reads to PD exactly as an insertion does, and for the same
            // reason: a fragment spanning the amplified segment carries the extra copies, which the
            // reference does not, so the pair maps SHORTER by the amplified amount. The sign is
            // therefore negative, like a MOB, and what distinguishes the two is the SIZE -- an
            // amplification has a predicted one, size * (new_copy_number - 1), where an insertion of
            // foreign sequence has none.
            //
            // The size test is required here rather than optional. PD cannot say where inside the
            // span the extra copy sits, so position alone would attach a PD to any amplification it
            // happened to land in; agreement on the amount is what makes it the same event. The
            // tolerance is the larger of 20% and the localization window, which covers both the
            // estimator's own scatter (4-72 bases against a known length) and an amplification whose
            // boundaries the copy-number tiling only resolves approximately.
            int32_t amp_start = from_string<int32_t>(mut[POSITION]);
            int32_t amp_size  = from_string<int32_t>(mut[SIZE]);
            int32_t copies    = mut.entry_exists(NEW_COPY_NUMBER)
                              ? from_string<int32_t>(mut[NEW_COPY_NUMBER]) : 0;
            if ((copies > 1) && (amp_size > 0)) {
              int32_t expected = amp_size * (copies - 1);
              int32_t tol = max(w, static_cast<int32_t>(0.20 * expected));
              match = (shift < 0)
                   && (abs(-shift - expected) <= tol)
                   && (p2 >= amp_start - w)
                   && (p1 <= amp_start + amp_size + w);
            }
          }
          if (!match) continue;

          if (find(mut._evidence.begin(), mut._evidence.end(), pd._id) == mut._evidence.end())
            mut._evidence.push_back(pd._id);
        }
      }
    }
  }

  // Attach a copy number (CN) item as ALSO supporting a deletion that already explains it.
  //
  // Prediction never uses CN to CALL a deletion -- that always comes from MC/JC/RA -- but a region
  // the HMM called at copy number zero across a deletion breseq already predicted is describing that
  // same event. Leaving it unattached reports it a second time under "unassigned copy number
  // evidence", as though it were an observation nothing accounted for.
  //
  // The match is made in TILES, not in percent. A CN boundary can only land on a multiple of CNery's
  // window (tile_size), while a deletion's boundaries come from base-resolution MC/JC/RA evidence, so
  // the two never agree exactly and the disagreement is bounded by the tiling rather than by the size
  // of the event. Percent overlap is the wrong statistic here: it makes a short deletion look like a
  // poor match purely because the tile is a large fraction of it. In the LTEE data a 407 bp deletion
  // pairs with a CN region that overhangs it by 81 bp -- under half a tile, but only 80% overlap,
  // while every large deletion trivially clears 99%.
  //
  // So the CN has to lie INSIDE the deletion, allowing one tile of slop at each end. Deliberately
  // one-directional: the deletion does not have to be mostly covered, which is what lets one long
  // deletion collect several CN regions when the HMM breaks it up, and lets a CN region sitting well
  // inside a longer deletion attach at all.
  //
  // Only copy number zero qualifies. One copy is the baseline and is never emitted; two or more is
  // the AMP paths' input (predictJCplusCNtoAMP and predictCNplusRepeatToAMP both require copies >= 2)
  // -- which is also why no CN item can end up cited by both an AMP and a DEL.
  //
  // Deletions at or below one tile are skipped: CNery cannot resolve an event smaller than its own
  // window, so a CN region overlapping a 1 bp deletion is a coincidence of position and not a
  // measurement of it. Without this a large amplified region would attach itself to any incidental
  // single-base deletion inside it.
  void MutationPredictor::add_matching_CN_evidence(cGenomeDiff& gd)
  {
    // The same two filters output.cpp applies when building the unassigned copy number table, so an
    // item hidden from that table here is exactly one it would otherwise have shown. Neither is set
    // on CN by the current pipeline; they are here so the two stay in step if that changes.
    vector<diff_entry_ptr_t> cns;
    diff_entry_list_t cn_list = gd.get_list(make_vector<gd_entry_type>(CN));
    for (diff_entry_list_t::iterator it = cn_list.begin(); it != cn_list.end(); it++) {
      cDiffEntry& cn = **it;
      if (cn.entry_exists(REJECT)) continue;
      if (cn.entry_exists(IGNORE)) continue;
      // copy_number is a positional field on CN, so it is always present. Read as a double because
      // in polymorphism mode it need not be a whole number; the test stays exact zero, which is the
      // only call that says the region is absent from every cell -- which is what a DEL asserts, and
      // what gdtools APPLY will act on. A region at 0.4 is a real observation and stays CN evidence.
      if (from_string<double>(cn[COPY_NUMBER]) != 0.0) continue;
      cns.push_back(*it);
    }
    // Leaves a run without --predict-copy-number bit-identical.
    if (cns.empty()) return;

    diff_entry_list_t dels = gd.get_list(make_vector<gd_entry_type>(DEL));
    for (diff_entry_list_t::iterator it = dels.begin(); it != dels.end(); it++) {
      cDiffEntry& mut = **it;

      int32_t del_size  = from_string<int32_t>(mut[SIZE]);
      int32_t del_start = from_string<int32_t>(mut[POSITION]);
      int32_t del_end   = del_start + del_size - 1;

      for (vector<diff_entry_ptr_t>::iterator cn_it = cns.begin(); cn_it != cns.end(); cn_it++) {
        cDiffEntry& cn = **cn_it;
        if (cn[SEQ_ID] != mut[SEQ_ID]) continue;

        // Read start/end directly -- get_reference_coordinate_start/end() are not implemented for CN.
        int32_t cn_start = from_string<int32_t>(cn[START]);
        int32_t cn_end   = from_string<int32_t>(cn[END]);

        // tile_size is written by CNEvidence on every CN item it creates, but it is not one of the
        // type's required fields, so a CN read back from a hand-made genome diff may not have it.
        // Falling back to zero slop degrades this to strict containment rather than asserting.
        int32_t tile = cn.entry_exists("tile_size") ? from_string<int32_t>(cn["tile_size"]) : 0;

        if (del_size <= tile) continue;               // below what CNery can resolve
        if (cn_start < del_start - tile) continue;    // hangs off the start by more than one tile
        if (cn_end   > del_end   + tile) continue;    // ... or off the end

        // A CN region abutting a boundary can satisfy the two tests above while overlapping the
        // deletion barely or not at all, so require most of it to actually be inside.
        int32_t overlap = min(del_end, cn_end) - max(del_start, cn_start) + 1;
        if (2 * overlap < cn_end - cn_start + 1) continue;

        // Append, never insert: output.cpp reads in_evidence_list().front() for INS mutations.
        if (find(mut._evidence.begin(), mut._evidence.end(), cn._id) == mut._evidence.end())
          mut._evidence.push_back(cn._id);
      }
    }
  }

  // Remove every discordant-pair (DP) item that a pair-distance (PD) item already describes.
  //
  // The two see the same event from opposite ends of the same distribution. When a deletion is large
  // enough, the tail of its spanning pairs crosses the discordant cutoff and DP seeds on that tail;
  // PD meanwhile uses the whole population. So the DP is built from a handful of the most extreme
  // pairs while the PD is built from all of them, and the PD is better in every respect that matters
  // -- it localizes from more evidence, it can snap to a junction, and it reports the event's size,
  // which DP cannot. Keeping both would list one event twice, with the weaker entry's coordinates
  // disagreeing with the stronger one's.
  //
  // The match window is deliberately much wider than the slop used for JC comparisons. A DP side is
  // placed at the innermost aligned edge of its few supporting pairs, which sits short of the true
  // breakpoint by however much of the fragment those pairs left unsequenced -- routinely tens to
  // hundreds of bases, and by construction never past it. One paired-mapping distance is the natural
  // scale of that error, and two distinct events closer together than that are not separable by pair
  // evidence in any case.
  // The CN entry whose span covers most of [start, end], or NULL. CN boundaries are tiled, so an
  // interval derived from base-resolution evidence never lines up with them exactly; requiring the
  // majority of the interval to be inside is the useful test rather than containment.
  static cDiffEntry* cn_covering(diff_entry_list_t& cn, const string& seq_id, int32_t start, int32_t end)
  {
    cDiffEntry* best = NULL;
    int32_t best_overlap = 0;
    int32_t length = end - start + 1;
    if (length <= 0) return NULL;

    for (diff_entry_list_t::iterator it = cn.begin(); it != cn.end(); it++) {
      cDiffEntry& c = **it;
      if (c[SEQ_ID] != seq_id) continue;
      int32_t overlap = min(end, from_string<int32_t>(c[END]))
                      - max(start, from_string<int32_t>(c[START])) + 1;
      if (overlap <= 0) continue;
      if (2 * overlap < length) continue;
      if (overlap > best_overlap) { best_overlap = overlap; best = &c; }
    }
    return best;
  }

  // A CN entry's copy number as the whole number of copies an AMP can assert.
  //
  // In consensus mode this is the value itself and the rounding never fires. In polymorphism mode
  // CNery calls a continuous level, and the two are then different kinds of statement: a level of
  // 2.4 is a measured relative depth, which may be three copies in most of the population or two in
  // all of it and some repeat spill, while an AMP's new_copy_number says how many copies of the
  // block the genome has. So the fractional value stays on the CN evidence, where it is what was
  // measured, and only a whole number crosses into the mutation.
  //
  // It has to be whole. new_copy_number is declared a positive integer in the Genome Diff format
  // (genome_diff_entry.cpp), and it is read as one by everything that acts on an AMP: it is the loop
  // bound that builds the duplicated sequence in gdtools APPLY and in GD2VCF, and the multiplier in
  // the mutation's own size change. A fractional value there would not be rejected -- it would be
  // truncated, silently, in each of those places separately.
  //
  // round(), so 2.5 becomes 3 rather than 2. Exact halves are on the grid at the default
  // --copy-number-resolution, so this is a case that happens rather than a limit.
  static int32_t cn_copies(cDiffEntry& cn_item)
  {
    return static_cast<int32_t>(round(from_string<double>(cn_item[COPY_NUMBER])));
  }

  // POLYMORPHISM MODE: the copy number and frequency of an amplification, from its junction and its
  // copy-number evidence together.
  //
  // In a population where a fraction f carries the block at N copies and the rest at one, neither
  // signal can tell f from N. What both measure is the MEAN copy number of the block per genome,
  // L = 1 + f (N - 1):
  //
  //  - The junction joining the end of one copy to the start of the next occurs N - 1 times in an
  //    amplified genome, and each reference boundary of the block once in every genome. So the JC's
  //    frequency, new / (new + reference), is j = (L - 1) / L, and L = 1 / (1 - j). Its variance, by
  //    the delta method on the binomial variance of j over the junction's effective depth n, is
  //    j / (n (1 - j)^3).
  //  - The CN entry's relative_coverage is L directly, and relative_coverage_se its standard error.
  //
  // The two are combined as an inverse-variance mean. Then, because only L is determined, the AMP
  // reports the SMALLEST whole new_copy_number (at least 2) that keeps the frequency at or below 1,
  // so [frequency] stays on the scale every consumer of a mutation's frequency assumes (APPLY,
  // PHYLOGENY, COUNT, VCF, the HTML tables all read exactly 1 as fixed). N is chosen from the LOWER
  // confidence bound of L, not from L itself: ceil(L) would turn a fixed duplication measured at
  // 2.03 into three copies in half the population. The frequency is then snapped to 1 when its upper
  // bound reaches the consensus cutoff, the same test MOB applies to its combined junction counts.
  struct cPolymorphicAmpEstimate {
    bool   have_jc, have_cn;
    double jc_L, cn_L;   // each signal's own mean copy number
    double L, se;        // combined, and its standard error (0 when no variance is known)
    cPolymorphicAmpEstimate() : have_jc(false), have_cn(false), jc_L(0), cn_L(0), L(0), se(0) {}
  };

  // The run's SYSTEMATIC coverage error, as a fraction of the level, for the variance terms below.
  //
  // relative_coverage_se says how well the windows of one segment pin down its mean, which for a
  // long segment is very well indeed -- 0.015 over 25 kb on an LTEE clone. It says nothing about the
  // coverage bias that survives CNery's GC and ori-ter corrections, and that bias is far larger: the
  // same clone's FIXED duplication measured 2.26 copies, and with only the standard error to go on
  // its lower bound cleared 2, so it was reported as three copies in 63% of the population.
  //
  // The run shows how big that bias is in the levels it called where nothing happened: segments
  // near single copy (CN between 0.5 and 1.5, other than 1) are, in a clone, coverage bias that beat
  // the HMM's state-change cost. The root mean square of their departure from 1 is the estimate
  // (0.11 on that clone). In a population, a real low-level event among them inflates it, which only
  // makes the copy-number call more cautious. When there are none, the bias was too small to produce
  // a level on the CN grid at all, so half the grid spacing bounds it.
  static double estimate_cn_relative_bias(const Settings& settings, diff_entry_list_t& cn)
  {
    double sum_sq = 0.0;
    uint32_t n = 0;
    for (diff_entry_list_t::iterator it = cn.begin(); it != cn.end(); it++) {
      cDiffEntry& c = **it;
      double level = from_string<double>(c[COPY_NUMBER]);
      if ((level <= 0.5) || (level >= 1.5) || (level == 1.0)) continue;
      if (!c.entry_exists("relative_coverage")) continue;
      double d = from_string<double>(c["relative_coverage"]) - 1.0;
      sum_sq += d * d;
      n++;
    }
    double floor = settings.copy_number_resolution / 2.0;
    return (n > 0) ? max(floor, sqrt(sum_sq / n)) : floor;
  }

  // relative_bias: estimate_cn_relative_bias(). Applied to BOTH estimates as (bias * L)^2 on top of
  // their sampling variance: junction read counts carry the same kind of error (mapping and
  // alignment differences between the new junction and the reference boundaries), which their
  // binomial variance does not see either.
  // loss: the event is a DELETION, not an amplification. The coverage term is the same -- the mean
  // copy number L of the region, 1 - f when a fraction f of genomes lack it -- but the junction maps
  // onto L differently. A deletion junction occurs once in each genome that has the deletion and
  // each reference boundary once in each genome that does not, so j = f and L_J = 1 - j, with
  // variance j (1 - j) / n directly.
  static bool estimate_polymorphic_copy_number(const cDiffEntry* jc, cDiffEntry* cn_ptr, double relative_bias,
                                               bool loss, cPolymorphicAmpEstimate& e)
  {
    e = cPolymorphicAmpEstimate();
    double jc_var = 0.0, cn_var = 0.0;
    bool jc_has_var = false, cn_has_var = false;

    if ((jc != NULL) && jc->entry_exists(FREQUENCY) && (jc->get(FREQUENCY) != "NA")) {
      double j = from_string<double>(jc->get(FREQUENCY));
      double n_eff = jc->entry_exists("junction_effective_depth")
                     ? from_string<double>(jc->get("junction_effective_depth")) : 0.0;
      if ((j >= 0.0) && (loss ? (j <= 1.0) : (j < 1.0))) {
        e.have_jc = true;
        e.jc_L = loss ? (1.0 - j) : (1.0 / (1.0 - j));
        if (n_eff > 0.0) {
          // A half-read pseudocount keeps the variance positive when no read (or every read)
          // supports the junction, where the plain binomial variance would claim certainty.
          double j_tilde = (j * n_eff + 0.5) / (n_eff + 1.0);
          jc_var = loss ? (j_tilde * (1.0 - j_tilde) / n_eff)
                        : (j_tilde / (n_eff * pow(1.0 - j_tilde, 3)));
          jc_has_var = true;
        }
      }
    }

    if ((cn_ptr != NULL) && cn_ptr->entry_exists("relative_coverage")) {
      cDiffEntry& cn = *cn_ptr;
      e.have_cn = true;
      e.cn_L = from_string<double>(cn["relative_coverage"]);
      if (cn.entry_exists("relative_coverage_se") && (cn["relative_coverage_se"] != "NA")) {
        double se = from_string<double>(cn["relative_coverage_se"]);
        if (se > 0.0) { cn_var = se * se; cn_has_var = true; }
      }
    }

    // The bias is measured as a departure from single copy, so a loss -- a level between 0 and 1 --
    // takes it as it is. A gain scales it with the level, coverage bias being multiplicative. Scaling
    // a loss would give a region at zero coverage zero variance, and an infinite weight.
    if (relative_bias > 0.0) {
      if (e.have_jc) { jc_var += pow(relative_bias * (loss ? 1.0 : e.jc_L), 2); jc_has_var = true; }
      if (e.have_cn) { cn_var += pow(relative_bias * (loss ? 1.0 : e.cn_L), 2); cn_has_var = true; }
    }
    // A variance of zero cannot be weighed against anything: treat it as unknown.
    if (jc_var <= 0.0) jc_has_var = false;
    if (cn_var <= 0.0) cn_has_var = false;

    if (jc_has_var && cn_has_var) {
      double w_jc = 1.0 / jc_var, w_cn = 1.0 / cn_var;
      e.L = (w_jc * e.jc_L + w_cn * e.cn_L) / (w_jc + w_cn);
      e.se = sqrt(1.0 / (w_jc + w_cn));
    } else if (jc_has_var) {
      e.L = e.jc_L; e.se = sqrt(jc_var);
    } else if (cn_has_var) {
      e.L = e.cn_L; e.se = sqrt(cn_var);
    } else if (e.have_cn) {
      e.L = e.cn_L;
    } else if (e.have_jc) {
      e.L = e.jc_L;
    } else {
      return false;
    }
    return true;
  }

  // Writes new_copy_number, frequency, jc_frequency and cn_frequency for an estimate that has passed
  // the --polymorphism-amplification-copy-number-cutoff gate (so e.L > 1). See above for the rule.
  static void assign_polymorphic_amp(const Settings& settings, const cPolymorphicAmpEstimate& e, cDiffEntry& mut)
  {
    const double z = 1.959964; // two-sided 95%
    double L_lo = e.L - z * e.se;
    double L_hi = e.L + z * e.se;

    int32_t N = max(2, static_cast<int32_t>(ceil(L_lo - 1e-9)));
    double f = min(1.0, (e.L - 1.0) / (N - 1));
    if ((settings.consensus_frequency_cutoff > 0.0)
        && ((L_hi - 1.0) / (N - 1) >= settings.consensus_frequency_cutoff))
      f = 1.0;

    const uint32_t places = settings.polymorphism_precision_places;
    mut[NEW_COPY_NUMBER] = to_string<int32_t>(N);
    mut[FREQUENCY] = (f == 1.0) ? "1" : formatted_double(f, places, true).to_string();
    if (e.have_jc) mut[JC_FREQUENCY] = formatted_double((e.jc_L - 1.0) / (N - 1), places, true).to_string();
    if (e.have_cn) mut[CN_FREQUENCY] = formatted_double((e.cn_L - 1.0) / (N - 1), places, true).to_string();
  }

  // The deletion counterpart, for an estimate made with loss = true: the frequency is f = 1 - L,
  // with no copy number to choose. Returns false -- predict nothing -- when the LOWER bound of f
  // falls short of --polymorphism-frequency-cutoff, the same lower-bound test MOB and the evidence
  // types apply, so a coverage dip that bias alone could explain is not called. Snaps to 1 when the
  // upper bound reaches the consensus cutoff.
  static bool assign_polymorphic_del(const Settings& settings, const cPolymorphicAmpEstimate& e, cDiffEntry& mut)
  {
    const double z = 1.959964; // two-sided 95%
    double f = 1.0 - e.L;
    double f_lo = f - z * e.se;
    double f_hi = f + z * e.se;

    if ((settings.polymorphism_frequency_cutoff > 0.0) && (f_lo < settings.polymorphism_frequency_cutoff))
      return false;
    f = max(0.0, min(1.0, f));
    if ((settings.consensus_frequency_cutoff > 0.0) && (f_hi >= settings.consensus_frequency_cutoff))
      f = 1.0;

    const uint32_t places = settings.polymorphism_precision_places;
    mut[FREQUENCY] = (f == 1.0) ? "1" : formatted_double(f, places, true).to_string();
    if (e.have_jc) mut[JC_FREQUENCY] = formatted_double(1.0 - e.jc_L, places, true).to_string();
    if (e.have_cn) mut[CN_FREQUENCY] = formatted_double(1.0 - e.cn_L, places, true).to_string();
    return true;
  }

  // Orientation, in reference coordinates, of the NEW element copy a junction reports. This is the
  // same quantity a MOB's "strand" field carries and the same one cFeatureLocation::get_strand()
  // gives for an annotated copy, so all three are directly comparable.
  //
  // Both prefixes carry their trailing underscore ("side_1_"). The triple product is not obvious:
  // the element's own strand says which way the copy the junction READ THROUGH sits, and the two
  // junction side strands then carry that over to where the new copy landed. predictMCplusJCtoDEL's
  // two-junction case fills a MOB's strand with exactly this, and so do both callers below, so an
  // orientation test and the MOB it is tested against cannot disagree about which way round the
  // element sits.
  static int32_t new_repeat_copy_strand(cDiffEntry& j, const string& unique_side, const string& is_side)
  {
    return -( n(j[is_side + "strand"])
            * n(j["_" + is_side + "is_strand"])
            * n(j[unique_side + "strand"]) );
  }

  // Build the MOB implied by a single IS junction, with the target-site duplication left undetermined.
  //
  // One junction fixes where the element landed and which way round it is, but the duplication size
  // needs the junction on the OTHER side of the element to measure against -- and at an amplification
  // boundary that junction lies inside a copy of the element, so it is redundant and gets discarded
  // before prediction. Same situation predictMCplusJCtoDEL's two-junction IS case is in, and the same
  // answer: emit duplication_size 0 flagged indeterminate rather than invent a number.
  //
  // THE RESULT IS A PROBE, NOT A MUTATION. Its only caller -- predictCNplusRepeatToAMP's far end --
  // reads it to learn that the junction really does place an element there and which way round, then
  // discards it. It must NOT be added to the genome diff: the element at that end is reported by the
  // amplification's own mediated= field, and gdtools APPLY lays one copy down per extra copy of the
  // block (genome_diff.cpp, the AMP case). Emitting a MOB beside it would insert the element twice
  // and shift every downstream coordinate. Verified on long_ltee_ara_m3_38k_se36, whose applied
  // genome carries exactly 9 IS186 copies: 5 from the reference, 3 from its IS186 MOBs, and 1 from
  // this amplification's mediated=.
  //
  // Returns false if the junction was never annotated with an IS interval.
  static bool mob_from_single_IS_junction(cDiffEntry& j, bool polymorphism_prediction, cDiffEntry& mob)
  {
    if (!j.entry_exists("_is_interval")) return false;

    const string& is_side     = j["_is_interval"];
    const string& unique_side = j["_unique_interval"];

    int32_t is_strand = new_repeat_copy_strand(j, unique_side + "_", is_side + "_");

    mob._type = MOB;
    mob._evidence.push_back(j._id);
    mob
      (SEQ_ID,                           j[unique_side + "_seq_id"])
      (REPEAT_NAME,                      j["_" + is_side + "_is_name"])
      (STRAND,                           to_string<int32_t>(is_strand))
      ("duplication_size",               "0")
      ("indeterminate_duplication_size", "1")
      (POSITION,                         j[unique_side + "_position"]);

    if (polymorphism_prediction) mob[FREQUENCY] = "1";
    return true;
  }

  // Nearest annotated copy of one repeat family to `position`, or NULL if none is within `slop`.
  // Filtering by family is the point: the closest element to a boundary is often not the family the
  // junction names (at one real boundary an IS150 sits 423 bp away and the IS186 actually involved
  // 2104 bp away).
  //
  // `direction` -- -1 for a copy expected at or before `position`, +1 at or after -- is a PREFERENCE
  // that breaks ties, not a filter. It used to reject every copy on the far side outright, which
  // contradicts the reason `slop` exists at all: `position` here is a CN boundary, and the HMM places
  // those only to within a few of its own tiles, so the element that really bounds the amplified unit
  // can land either side of where the boundary was drawn. That is not hypothetical -- when CNery
  // halved its default window (200 bp overlapping -> 100 bp non-overlapping) one LTEE clone's CN
  // boundary moved 1.7 kb short of the IS copy bounding it, well inside `slop`, and the hard test
  // silently dropped a 26.6 kb amplification that had been called for years.
  //
  // Distance is measured to the element itself rather than to one chosen edge, so a copy on the far
  // side is not penalized by its own length: measuring a downstream element from its far edge added
  // up to a full element's width to the distance and could push a genuine match past `slop`.
  //
  // `required_strand` (+1/-1, or 0 to accept either) is the orientation the caller needs. Filtering
  // HERE rather than rejecting the answer afterwards is deliberate: it returns the nearest copy that
  // could actually have produced the event, instead of returning the nearest copy and then refusing
  // an event a slightly more distant copy explains.
  static cFeatureLocation* closest_repeat_of_family(cAnnotatedSequence& seq, const string& family,
                                                    int32_t position, int32_t direction, int32_t slop,
                                                    int32_t required_strand = 0)
  {
    cFeatureLocation* best = NULL;
    int32_t best_d = slop + 1;
    bool best_preferred = false;

    for (cFeatureLocationList::iterator it = seq.m_repeat_locations.begin(); it != seq.m_repeat_locations.end(); it++) {
      cFeatureLocation& r = *it;
      if ((*r.get_feature())["name"] != family) continue;
      if (required_strand && (r.get_strand() != required_strand)) continue;

      // Distance from the point to the interval; zero when the point is inside the element.
      int32_t d;
      if (position < r.get_start_1())    d = r.get_start_1() - position;
      else if (position > r.get_end_1()) d = position - r.get_end_1();
      else                               d = 0;
      if (d > slop) continue;

      bool preferred = (d == 0)
                    || ((direction < 0) ? (r.get_end_1() <= position) : (r.get_start_1() >= position));

      // Nearest wins; a copy on the expected side breaks a tie.
      if ((d < best_d) || ((d == best_d) && preferred && !best_preferred)) {
        best_d = d; best = &r; best_preferred = preferred;
      }
    }
    return best;
  }

  static bool mc_fragment_start_lt(const cDiffEntry* a, const cDiffEntry* b)
  {
    return from_string<int32_t>((*const_cast<cDiffEntry*>(a))[START])
         < from_string<int32_t>((*const_cast<cDiffEntry*>(b))[START]);
  }

  void MutationPredictor::predictJCplusCNtoAMP(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                               diff_entry_list_t& jc, diff_entry_list_t& cn)
  {
    (void)summary;
    if (cn.empty()) return;
    const double cn_relative_bias = settings.polymorphism_prediction ? estimate_cn_relative_bias(settings, cn) : 0.0;

    for (diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); ) {
      cDiffEntry& j = **jc_it;

      // Rejected junctions reach this list only when user-defined; see predictJCplusCNtoDEL.
      if (j.number_reject_reasons() > 0) { jc_it++; continue; }

      // Same geometry predictJCtoINSorSUBorDEL derives, kept deliberately identical so the two agree
      // on what "points back upstream" means.
      if (j["side_1_seq_id"] != j["side_2_seq_id"]) { jc_it++; continue; }
      if ((n(j["side_1_redundant"]) == 1) || (n(j["side_2_redundant"]) == 1)) { jc_it++; continue; }

      int32_t side_1_strand = n(j["side_1_strand"]);
      int32_t side_2_strand = n(j["side_2_strand"]);
      if (side_1_strand == side_2_strand) { jc_it++; continue; }

      string seq_id = j["side_1_seq_id"];
      int32_t side_1_position = n(j["side_1_position"]);
      int32_t side_2_position = n(j["side_2_position"]);

      if (side_2_position < side_1_position) {
        swap(side_1_position, side_2_position);
        swap(side_1_strand, side_2_strand);
      }
      // Lower side on the minus strand is a deletion, not a duplication.
      if (side_1_strand == -1) { jc_it++; continue; }

      int32_t size = side_2_position - side_1_position + 1;

      // Below the cutoff this is predictJCtoINSorSUBorDEL's INS to make, not ours. Taking only the
      // junctions it drops is what keeps that path's output unchanged.
      if (size <= kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation) { jc_it++; continue; }

      cDiffEntry* cn_item = cn_covering(cn, seq_id, side_1_position, side_2_position);
      if (cn_item == NULL) { jc_it++; continue; }

      // Consensus mode: the CN call's whole copy number. Polymorphism mode: any gain, gated on the
      // mean copy number the junction and coverage imply together (see estimate_polymorphic_amp).
      int32_t copies = 0;
      cPolymorphicAmpEstimate poly_estimate;
      if (settings.polymorphism_prediction) {
        if (from_string<double>((*cn_item)[COPY_NUMBER]) <= 1.0) { jc_it++; continue; }
        if (!estimate_polymorphic_copy_number(&j, cn_item, cn_relative_bias, false, poly_estimate)
            || (poly_estimate.L < settings.polymorphism_amplification_copy_number_cutoff)) { jc_it++; continue; }
      } else {
        copies = cn_copies(*cn_item);
        if (copies < 2) { jc_it++; continue; }
      }

      // Right-shift to the highest coordinates that describe the same duplication, which is what
      // gdtools NORMALIZE enforces so that two runs reporting one event compare equal. A tandem block
      // [p, p+size-1] is indistinguishable from [p+1, p+size] exactly when ref[p] == ref[p+size], so
      // walk while that holds. Junction coordinates are not normalized to begin with: on the LTEE
      // rnk-citT amplification this moves 625889 to 625890, which is both where NORMALIZE lands it
      // and what the curated genome diff records.
      //
      // Capped at one full period -- a perfectly repeating block would otherwise walk a whole unit
      // and describe the same duplication all over again.
      int32_t position = side_1_position;
      int32_t seq_length = static_cast<int32_t>(ref_seq_info[seq_id].m_length);
      for (int32_t moved = 0; moved < size; moved++) {
        if (position + size > seq_length) break;
        if (ref_seq_info.get_sequence_1(seq_id, position, position)
            != ref_seq_info.get_sequence_1(seq_id, position + size, position + size)) break;
        position++;
      }

      cDiffEntry mut(AMP);
      mut._evidence = make_vector<string>(j._id)(cn_item->_id);
      mut[SEQ_ID] = seq_id;
      mut[POSITION] = to_string<int32_t>(position);
      mut[SIZE] = to_string<int32_t>(size);
      if (settings.polymorphism_prediction)
        assign_polymorphic_amp(settings, poly_estimate, mut);
      else
        mut[NEW_COPY_NUMBER] = to_string<int32_t>(copies);
      gd.add(mut);

      jc_it = jc.erase(jc_it);
    }
  }

  void MutationPredictor::predictCNplusRepeatToAMP(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                                   diff_entry_list_t& jc, diff_entry_list_t& cn)
  {
    (void)summary;
    if (cn.empty()) return;
    const double cn_relative_bias = settings.polymorphism_prediction ? estimate_cn_relative_bias(settings, cn) : 0.0;

    // How far from a CN boundary the pre-existing copy may sit. The HMM only resolves to its tile
    // size and the amplified unit does not have to end exactly on the element, so this is loose:
    // measured distances on real events are 223, 423 and 2104 bp.
    const int32_t kRepeatBoundarySlop = 3000;
    // How far a MOB or junction may sit from a CN boundary and still be that boundary. The anchor
    // itself is base-resolution; what is loose is the CN edge, which the HMM only places to within a
    // few of its tiles. Measured on real events: 26, 73, 755 and 1195 bp. The family match and the
    // requirement that the partner side lie in a repeat are what actually keep this specific.
    const int32_t kAnchorSlop = 2000;

    diff_entry_list_t mob_list = gd.get_list(make_vector<gd_entry_type>(MOB));

    for (diff_entry_list_t::iterator ci = cn.begin(); ci != cn.end(); ci++) {
      cDiffEntry& c = **ci;
      // Polymorphism mode takes any gain here and gates on the estimated mean copy number below,
      // once it is known which junction (if any) anchors the block.
      int32_t copies = cn_copies(c);
      if (settings.polymorphism_prediction) {
        if (from_string<double>(c[COPY_NUMBER]) <= 1.0) continue;
      } else if (copies < 2) {
        continue;
      }

      const string& seq_id = c[SEQ_ID];
      int32_t cn_start = from_string<int32_t>(c[START]);
      int32_t cn_end   = from_string<int32_t>(c[END]);

      if (ref_seq_info.seq_id_to_index(seq_id) >= ref_seq_info.size()) continue;
      cAnnotatedSequence& seq = ref_seq_info[seq_id];

      // Try each end as the NEW copy in turn; the other end then has to carry the annotated one.
      for (int end_choice = 0; end_choice < 2; end_choice++) {
        int32_t annotated_at = (end_choice == 0) ? cn_end : cn_start;
        int32_t anchor_at    = (end_choice == 0) ? cn_start : cn_end;

        // The new copy is not in the reference, so only a MOB or a junction reports it -- and it is
        // that anchor, not the nearest annotation, which says WHICH family recombined.
        bool mob_anchor = false;
        int32_t anchor_position = 0;
        // Which way round the NEW copy sits, in reference coordinates. An amplification arises by
        // recombination between two copies of the element, and only DIRECT repeats -- copies in the
        // same orientation -- give a tandem duplication; inverted copies give an inversion instead.
        // So this is what the copy at the other end has to match.
        int32_t anchor_strand = 0;
        string anchor_id, family;
        cDiffEntry* anchor_jc = NULL;
        diff_entry_ptr_t anchor_mob_ptr;

        for (diff_entry_list_t::iterator mi = mob_list.begin(); mi != mob_list.end(); mi++) {
          cDiffEntry& m = **mi;
          if (m[SEQ_ID] != seq_id) continue;
          int32_t p = from_string<int32_t>(m[POSITION]);
          if (abs(p - anchor_at) > kAnchorSlop) continue;
          mob_anchor = true; anchor_position = p; anchor_id = m._id; family = m[REPEAT_NAME];
          anchor_strand = from_string<int32_t>(m[STRAND]);
          anchor_mob_ptr = *mi;
          break;
        }

        if (!mob_anchor) {
          for (diff_entry_list_t::iterator ji = jc.begin(); ji != jc.end(); ji++) {
            cDiffEntry& j = **ji;
            for (int side = 1; side <= 2; side++) {
              string me    = "side_" + to_string(side) + "_";
              string other = "side_" + to_string(3 - side) + "_";
              if (j[me + "seq_id"] != seq_id) continue;
              int32_t p = n(j[me + "position"]);
              if (abs(p - anchor_at) > kAnchorSlop) continue;
              // The partner side has to sit in a repeat family -- that is the evidence a new copy of
              // one landed here. Read it from the _side_N_is_* fields prepare_junctions computes, NOT
              // from side_N_gene_name: gene names are filled in by annotate_mutations, which runs
              // after prediction, so at this point they are empty.
              if (!j.entry_exists("_" + other + "is")) continue;
              if (j["_" + other + "is_name"].empty()) continue;
              anchor_position = p; anchor_id = j._id; family = j["_" + other + "is_name"];
              // `me` is the unique side (it sits at the CN boundary), `other` the repeat side.
              anchor_strand = new_repeat_copy_strand(j, me, other);
              anchor_jc = &j;
              break;
            }
            if (!anchor_id.empty()) break;
          }
        }
        if (anchor_id.empty() || family.empty()) continue;

        // The other end. Usually a pre-existing copy of the same family, annotated in the reference,
        // and required to be in the SAME orientation as the new copy -- see anchor_strand above.
        cFeatureLocation* rep = closest_repeat_of_family(seq, family, annotated_at,
                                                         (end_choice == 0) ? -1 : 1,
                                                         kRepeatBoundarySlop, anchor_strand);

        // ...but both ends can be NEW copies, when a transposition dropped one element and the
        // amplification then recombined it against a second new copy. Nothing in the reference marks
        // either end, so the far end has to be anchored the same way this one was.
        //
        // The MOB minted for that far end below is read for two things -- that the junction really
        // does place an element there, and which way round it sits -- and then deliberately dropped.
        // See mob_from_single_IS_junction(): the element is reported by this amplification's
        // mediated= field, which APPLY expands into one copy per extra copy of the block, so adding
        // a MOB for it as well would lay the element down twice.
        bool far_mob_is_new = false;
        int32_t far_position = 0;
        string far_id;
        diff_entry_ptr_t far_mob_ptr;
        cDiffEntry* far_jc = NULL;

        if (rep == NULL) {
          for (diff_entry_list_t::iterator mi = mob_list.begin(); mi != mob_list.end(); mi++) {
            cDiffEntry& m = **mi;
            if (m[SEQ_ID] != seq_id) continue;
            if (m[REPEAT_NAME] != family) continue;
            // Direct repeats only, as at the annotated end.
            if (anchor_strand && (from_string<int32_t>(m[STRAND]) != anchor_strand)) continue;
            int32_t p = from_string<int32_t>(m[POSITION]);
            if (abs(p - annotated_at) > kAnchorSlop) continue;
            far_position = p; far_id = m._id; far_mob_ptr = *mi;
            break;
          }

          // Only a junction there: the element is real but its second junction lies inside a copy of
          // itself and was discarded, so mint the MOB it implies with the duplication size left
          // undetermined rather than leaving the insertion unreported.
          if (far_id.empty()) {
            for (diff_entry_list_t::iterator ji = jc.begin(); ji != jc.end(); ji++) {
              cDiffEntry& j2 = **ji;
              if (&j2 == anchor_jc) continue;
              for (int side = 1; side <= 2; side++) {
                string me    = "side_" + to_string(side) + "_";
                string other = "side_" + to_string(3 - side) + "_";
                if (j2[me + "seq_id"] != seq_id) continue;
                int32_t p = n(j2[me + "position"]);
                if (abs(p - annotated_at) > kAnchorSlop) continue;
                if (!j2.entry_exists("_" + other + "is")) continue;
                if (j2["_" + other + "is_name"] != family) continue;
                // A fresh entry each time: the minting appends to _evidence, so a candidate rejected
                // below would leave its junction id behind for the next one to inherit.
                cDiffEntry candidate;
                if (!mob_from_single_IS_junction(j2, settings.polymorphism_prediction, candidate)) continue;
                // Direct repeats only. The minted strand comes from the same triple product
                // anchor_strand does, so the two are on one scale and comparable.
                if (anchor_strand && (from_string<int32_t>(candidate[STRAND]) != anchor_strand)) continue;
                far_position = p; far_mob_is_new = true; far_jc = &j2;
                break;
              }
              if (far_mob_is_new) break;
            }
          }
          if (far_id.empty() && !far_mob_is_new) continue;
        }

        // Two shapes, and which one applies turns on whether the reference already contains a copy of
        // the element inside the amplified interval. Both were checked against the curated LTEE
        // genome diffs (barricklab/LTEE-Ecoli), which agree with the coordinates derived here to the
        // base in both cases.
        //
        //  (a) A pre-existing ANNOTATED copy at one end. Run the block from the new copy through the
        //      end of that element, so the element is inside the block and repeating it reproduces
        //      one between every pair of copies. Nothing else is needed -- no mediated=, no extra MOB.
        //      Curated form: plain "AMP REL606 2749275 26603 2".
        //
        //  (b) BOTH copies new. The reference has no element in the interval, so the block is pure
        //      unique sequence and the element has to come from mediated=, which lays one down with
        //      each new copy. The MOB that reports the first copy anchors the low end, and the AMP is
        //      placed within= its target-site duplication so the two are ordered: the insertion
        //      happened first, then recombination amplified the region between it and the second copy.
        //      Curated form: "MOB ... IS186 1 8" plus
        //      "AMP REL606 3517306 108140 2 mediated=IS186 mediated_strand=-1 within=<mob>:2".
        //      within= only means something when the MOB's duplication size is known; a MOB minted
        //      from a lone junction has an indeterminate one and therefore no second copy to sit in.
        //
        // Only evidence items go in _evidence -- a MOB is a mutation, and a non-evidence id is
        // silently dropped from the list, so the tie to it is carried by within=.
        int32_t position, last;
        string mediated_family;
        int32_t mediated_strand = 0;
        diff_entry_ptr_t order_after_mob;
        vector<string> evidence = make_vector<string>(c._id);
        if (anchor_jc != NULL) evidence.push_back(anchor_jc->_id);

        if (rep != NULL) {
          if (end_choice == 0) {        // annotated copy at the high-coordinate end
            position = anchor_position;
            last     = rep->get_end_1();
          } else {                      // annotated copy at the low-coordinate end
            position = rep->get_start_1();
            last     = anchor_position;
          }
        } else {
          // Needs a MOB to anchor and to order against; a pair of bare junctions says an element is
          // involved but not that it was ever placed.
          if (!mob_anchor) continue;
          // Written with the anchoring MOB at the low end, matching the curated layout.
          if (far_position <= anchor_position) continue;

          position = anchor_position;
          last     = far_position;
          mediated_family = family;
          mediated_strand = from_string<int32_t>((*anchor_mob_ptr)[STRAND]);
          if (far_jc != NULL) evidence.push_back(far_jc->_id);

          // Order the amplification after the insertion it recombined against, when there are two
          // copies of the target site to speak of.
          if (!anchor_mob_ptr->entry_exists("indeterminate_duplication_size")
              && (from_string<int32_t>((*anchor_mob_ptr)["duplication_size"]) > 0))
            order_after_mob = anchor_mob_ptr;
        }

        int32_t size = last - position + 1;
        if (size <= kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation) continue;

        cDiffEntry mut(AMP);
        mut._evidence = evidence;
        mut[SEQ_ID] = seq_id;
        mut[POSITION] = to_string<int32_t>(position);
        mut[SIZE] = to_string<int32_t>(size);

        if (settings.polymorphism_prediction) {
          // Coverage only. A MOB anchor's junctions measure the insertion, not the amplification.
          // An anchoring JC does join each block to the next, but its other side lies in a copy of
          // the element and is redundant, so its frequency rests on one reference side and is not on
          // the footing the estimate assumes: on an LTEE clone's fixed duplication it read 2.57
          // copies (j = 0.61 where 0.5 was right), enough to drag the combined value past 2.
          cPolymorphicAmpEstimate poly_estimate;
          if (!estimate_polymorphic_copy_number(NULL, &c, cn_relative_bias, false, poly_estimate)
              || (poly_estimate.L < settings.polymorphism_amplification_copy_number_cutoff)) continue;
          assign_polymorphic_amp(settings, poly_estimate, mut);
        } else {
          mut[NEW_COPY_NUMBER] = to_string<int32_t>(copies);
        }

        if (!mediated_family.empty()) {
          mut[MEDIATED] = mediated_family;
          mut[MEDIATED_STRAND] = to_string<int32_t>(mediated_strand);
          if (order_after_mob.get() != NULL)
            mut["within"] = order_after_mob->_id + ":2";
        }

        gd.add(mut);
        break; // this CN region is accounted for
      }
    }
  }

  // An unannotated DIRECT repeat with one copy within `slop` of each of two CN edges, found from the
  // reference alone: 25-mers shared, in the same orientation, between a window around each edge vote
  // for the offset between the copies, and the most-supported offset is grown into a block of at
  // least 80% identity. Returns false unless that block is at least `min_length` long and the two
  // copies are separate stretches. left_end is the last base of the first copy and offset what is
  // added to a first-copy position to reach the second, measured at the copies' right ends (where the
  // AMP unit ends) in case an indel between them makes it vary along the block.
  static bool find_flanking_direct_repeat(const cAnnotatedSequence& seq, int32_t cn_start, int32_t cn_end,
                                          int32_t slop, int32_t min_length,
                                          int32_t& left_start, int32_t& left_end, int32_t& offset)
  {
    const int32_t k = 25;
    const size_t max_kmer_copies = 4;   // a k-mer more common than this in one window is low complexity
    const int32_t seq_length = static_cast<int32_t>(seq.m_length);

    const int32_t l_lo = max(1, cn_start - slop), l_hi = min(seq_length, cn_start + slop);
    const int32_t r_lo = max(1, cn_end - slop),   r_hi = min(seq_length, cn_end + slop);
    if ((l_hi - l_lo + 1 < k) || (r_hi - r_lo + 1 < k)) return false;
    const string left = seq.get_sequence_1(l_lo, l_hi);
    const string right = seq.get_sequence_1(r_lo, r_hi);

    map<string, vector<int32_t> > left_kmers;
    for (int32_t i = 0; i + k <= static_cast<int32_t>(left.size()); i++)
      left_kmers[left.substr(i, k)].push_back(l_lo + i);

    // offset -> (k-mers supporting it, rightmost first-copy position supporting it)
    map<int32_t, pair<int32_t, int32_t> > votes;
    for (int32_t i = 0; i + k <= static_cast<int32_t>(right.size()); i++) {
      map<string, vector<int32_t> >::const_iterator f = left_kmers.find(right.substr(i, k));
      if (f == left_kmers.end() || (f->second.size() > max_kmer_copies)) continue;
      const int32_t q = r_lo + i;
      for (size_t j = 0; j < f->second.size(); j++) {
        const int32_t d = q - f->second[j];
        if (d < k) continue;   // the same bases, or an overlapping tandem copy
        pair<int32_t, int32_t>& v = votes[d];
        v.first++;
        v.second = max(v.second, f->second[j]);
      }
    }
    if (votes.empty()) return false;

    int32_t best_d = 0, best_votes = 0;
    for (map<int32_t, pair<int32_t, int32_t> >::const_iterator v = votes.begin(); v != votes.end(); v++)
      if (v->second.first > best_votes) { best_d = v->first; best_votes = v->second.first; }
    if (best_votes < min_length - k + 1) return false;

    // An indel between the copies splits the votes over neighbouring offsets; the unit ends where the
    // second copy ends, so take the offset of whichever nearby one reaches furthest right.
    int32_t end_d = best_d, end_p = votes[best_d].second;
    for (map<int32_t, pair<int32_t, int32_t> >::const_iterator v = votes.begin(); v != votes.end(); v++) {
      if (abs(v->first - best_d) > 50) continue;
      if (v->second.first < 10) continue;
      if (v->second.second > end_p) { end_d = v->first; end_p = v->second.second; }
    }

    // How far back the repeat reaches only sets repeat_length, so the 80%-identity block will do.
    int32_t block_start = 0, block_end = 0;
    homologous_block_extent(seq, best_d, votes[best_d].second, 50, 0.80, 20000, block_start, block_end);
    // It grows in 50-base steps, so finish the left edge base by base.
    while ((block_start > 1) && (seq.get_sequence_1(block_start - 1) == seq.get_sequence_1(block_start - 1 + best_d)))
      block_start--;

    // Where it ends sets the AMP's coordinates, so take it to the base: the last base after which the
    // copies stop being identical, walked out from the rightmost shared k-mer at the unit's offset.
    int32_t last = end_p + k - 1;
    while ((last + 1 + end_d <= seq_length) && (seq.get_sequence_1(last + 1) == seq.get_sequence_1(last + 1 + end_d)))
      last++;

    const int32_t block_length = last - block_start + 1;
    if (block_length < min_length) return false;
    if (end_d <= block_length) return false;   // copies overlap: a tandem array, not two copies

    left_start = block_start;
    left_end = last;
    offset = end_d;
    return true;
  }

  void MutationPredictor::predictCNbetweenRepeatsToAMP(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                                       diff_entry_list_t& cn)
  {
    (void)summary;
    if (cn.empty()) return;
    const double cn_relative_bias = settings.polymorphism_prediction ? estimate_cn_relative_bias(settings, cn) : 0.0;

    // The same allowance predictCNplusRepeatToAMP and predictCNplusRepeatToDEL make, for the same
    // reason: CNery censors the windows inside a repeat, so a segment's edge lands beside the copy.
    const int32_t kRepeatBoundarySlop = 3000;
    // Shortest unannotated repeat believed. A repeat a read can span leaves a junction or a pair
    // across the duplication and is predictJCplusCNtoAMP's to call; this only has to rule out chance.
    const int32_t kMinUnannotatedRepeatLength = 100;

    // A CN gain some AMP already cites is explained.
    set<string> cn_explained;
    diff_entry_list_t amps = gd.get_list(make_vector<gd_entry_type>(AMP));
    for (diff_entry_list_t::iterator it = amps.begin(); it != amps.end(); it++)
      for (size_t e = 0; e < (*it)->_evidence.size(); e++) cn_explained.insert((*it)->_evidence[e]);

    for (diff_entry_list_t::iterator ci = cn.begin(); ci != cn.end(); ci++) {
      cDiffEntry& c = **ci;
      if (cn_explained.count(c._id)) continue;
      int32_t copies = cn_copies(c);
      if (settings.polymorphism_prediction) {
        if (from_string<double>(c[COPY_NUMBER]) <= 1.0) continue;
      } else if (copies < 2) {
        continue;
      }

      const string& seq_id = c[SEQ_ID];
      if (ref_seq_info.seq_id_to_index(seq_id) >= ref_seq_info.size()) continue;
      cAnnotatedSequence& seq = ref_seq_info[seq_id];
      const int32_t cn_start = from_string<int32_t>(c[START]);
      const int32_t cn_end   = from_string<int32_t>(c[END]);

      // The closest pair of DIRECT annotated copies of one family, one at each end -- the search
      // predictCNplusRepeatToDEL makes. Inverted copies would invert the segment instead.
      cFeatureLocation* best_r1 = NULL;
      cFeatureLocation* best_r2 = NULL;
      int32_t best_distance = 0;
      for (cFeatureLocationList::iterator i1 = seq.m_repeat_locations.begin(); i1 != seq.m_repeat_locations.end(); i1++) {
        cFeatureLocation& r1 = *i1;
        int32_t d1 = (cn_start < r1.get_start_1()) ? (r1.get_start_1() - cn_start)
                   : ((cn_start > r1.get_end_1()) ? (cn_start - r1.get_end_1()) : 0);
        if (d1 > kRepeatBoundarySlop) continue;
        for (cFeatureLocationList::iterator i2 = seq.m_repeat_locations.begin(); i2 != seq.m_repeat_locations.end(); i2++) {
          cFeatureLocation& r2 = *i2;
          if (&r2 == &r1) continue;
          if (r2.get_start_1() <= r1.get_end_1()) continue;
          if ((*r2.get_feature())["name"] != (*r1.get_feature())["name"]) continue;
          if (r2.get_strand() != r1.get_strand()) continue;
          int32_t d2 = (cn_end < r2.get_start_1()) ? (r2.get_start_1() - cn_end)
                     : ((cn_end > r2.get_end_1()) ? (cn_end - r2.get_end_1()) : 0);
          if (d2 > kRepeatBoundarySlop) continue;
          if ((best_r1 == NULL) || (d1 + d2 < best_distance)) {
            best_r1 = &r1; best_r2 = &r2; best_distance = d1 + d2;
          }
        }
      }

      int32_t position = 0, size = 0, repeat_length = 0;
      int32_t second_copy_start = 0;   // the unit's unique sequence is [position, second_copy_start - 1]
      string between;
      if (best_r1 != NULL) {
        position = best_r1->get_end_1() + 1;
        size = best_r2->get_end_1() - best_r1->get_end_1();
        second_copy_start = best_r2->get_start_1();
        between = (*best_r1->get_feature())["name"];
      } else {
        int32_t left_start = 0, left_end = 0, offset = 0;
        if (!find_flanking_direct_repeat(seq, cn_start, cn_end, kRepeatBoundarySlop, kMinUnannotatedRepeatLength,
                                         left_start, left_end, offset)) continue;
        // Both copies have to be at the CN edges, not merely in the windows around them.
        const int32_t right_start = left_start + offset, right_end = left_end + offset;
        const int32_t d1 = (cn_start < left_start) ? (left_start - cn_start) : ((cn_start > left_end) ? (cn_start - left_end) : 0);
        const int32_t d2 = (cn_end < right_start) ? (right_start - cn_end) : ((cn_end > right_end) ? (cn_end - right_end) : 0);
        if ((d1 > kRepeatBoundarySlop) || (d2 > kRepeatBoundarySlop)) continue;
        position = left_end + 1;
        size = offset;
        second_copy_start = right_start;
        between = "repeat";
        repeat_length = left_end - left_start + 1;
      }
      if (size <= kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation) continue;

      // The gain has to BE the unit: it must cover everything between the two copies, and nothing
      // beyond them. The copies themselves are multicopy already, and CNery censors every window with
      // redundant coverage, so a segment's edge stops where those windows start; redundant_before /
      // redundant_after (cn_evidence.cpp) say how far the censored run goes on past each edge, and
      // the edge counts as reaching the copy if the CN plus that run gets to within a tile of it.
      // Without this, short CN segments that only sat near two copies were read as duplications: a
      // 900-bp gain beside a 140-bp repeat became a 147-bp AMP with 7 unique bases
      // (tests/tmv_plasmid_*), and 0.7-2.2 kb gains in an IS630-dense plasmid became 3-4 kb AMPs
      // (tests/jc_is_copy_merge_*).
      const int32_t unique_start = position, unique_end = second_copy_start - 1;
      if (unique_end < unique_start) continue;
      const int32_t tile = (c.entry_exists("tile_size") && (n(c["tile_size"]) > 0)) ? n(c["tile_size"]) : 100;
      const int32_t reach_start = cn_start - (c.entry_exists("redundant_before") ? n(c["redundant_before"]) : 0);
      const int32_t reach_end = cn_end + (c.entry_exists("redundant_after") ? n(c["redundant_after"]) : 0);
      if ((reach_start > unique_start + tile) || (reach_end < unique_end - tile)) continue;
      if ((cn_start < unique_start - tile) || (cn_end > unique_end + tile)) continue;

      cDiffEntry mut(AMP);
      mut._evidence = make_vector<string>(c._id);
      mut[SEQ_ID] = seq_id;
      mut[POSITION] = to_string<int32_t>(position);
      mut[SIZE] = to_string<int32_t>(size);

      if (settings.polymorphism_prediction) {
        // Coverage only, as in predictCNplusRepeatToAMP: there is no junction to combine it with.
        cPolymorphicAmpEstimate poly_estimate;
        if (!estimate_polymorphic_copy_number(NULL, &c, cn_relative_bias, false, poly_estimate)
            || (poly_estimate.L < settings.polymorphism_amplification_copy_number_cutoff)) continue;
        assign_polymorphic_amp(settings, poly_estimate, mut);
      } else {
        mut[NEW_COPY_NUMBER] = to_string<int32_t>(copies);
      }
      mut[BETWEEN] = between;
      if (repeat_length > 0) mut[REPEAT_LENGTH] = to_string<int32_t>(repeat_length);

      gd.add(mut);
    }
  }

  // CNery's window size, read off any CN entry. CN prediction's default window when there is no CN
  // entry to read it from -- in which case nothing below single copy was called either.
  static int32_t cn_tile_size(diff_entry_list_t& cn)
  {
    for (diff_entry_list_t::iterator it = cn.begin(); it != cn.end(); it++) {
      if ((*it)->entry_exists("tile_size")) {
        int32_t t = from_string<int32_t>((**it)["tile_size"]);
        if (t > 0) return t;
      }
    }
    return 100;
  }

  // Whether a deletion already predicted (by the missing-coverage paths, in practice) covers at least
  // half of [start, end]. CN entries are never consumed by the predictors that use them, so a fixed
  // deletion keeps its copy-number-0 CN entry beside the DEL its MC became.
  static bool covered_by_predicted_deletion(cGenomeDiff& gd, const string& seq_id, int32_t start, int32_t end)
  {
    int32_t length = end - start + 1;
    diff_entry_list_t dels = gd.get_list(make_vector<gd_entry_type>(DEL));
    for (diff_entry_list_t::iterator it = dels.begin(); it != dels.end(); it++) {
      cDiffEntry& d = **it;
      if (d[SEQ_ID] != seq_id) continue;
      int32_t d_start = from_string<int32_t>(d[POSITION]);
      int32_t d_end = d_start + from_string<int32_t>(d[SIZE]) - 1;
      int32_t overlap = min(end, d_end) - max(start, d_start) + 1;
      if (2 * overlap >= length) return true;
    }
    return false;
  }

  void MutationPredictor::predictJCplusCNtoDEL(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                               diff_entry_list_t& jc, diff_entry_list_t& cn, set<cDiffEntry*>& cn_used)
  {
    (void)summary;
    if (!settings.polymorphism_prediction) return;

    const double cn_relative_bias = estimate_cn_relative_bias(settings, cn);
    // A deletion this small spans at most a couple of CNery windows, too few for the HMM to call a
    // level over (and a window that overlaps it only partly averages the loss away), so the junction
    // has to stand alone. Above it, a deletion with no CN loss under it is not believed.
    const int32_t max_junction_only_size = 2 * cn_tile_size(cn);

    for (diff_entry_list_t::iterator jc_it = jc.begin(); jc_it != jc.end(); ) {
      cDiffEntry& j = **jc_it;

      // Rejected junctions survive into this list only when user-defined (--user-evidence-gd), which
      // asks for the junction to be REPORTED, not believed: such a one with no reads at all would
      // otherwise be paired with whatever CN loss lies under it.
      if (j.number_reject_reasons() > 0) { jc_it++; continue; }

      // Same geometry predictJCtoINSorSUBorDEL derives for its deletions, kept identical.
      if (j["side_1_seq_id"] != j["side_2_seq_id"]) { jc_it++; continue; }
      if ((n(j["side_1_redundant"]) == 1) || (n(j["side_2_redundant"]) == 1)) { jc_it++; continue; }
      int32_t side_1_strand = n(j["side_1_strand"]);
      int32_t side_2_strand = n(j["side_2_strand"]);
      if (side_1_strand == side_2_strand) { jc_it++; continue; }

      // Decided by the strand of the ORIGINAL side 1, before the swap -- as in predictJCtoINSorSUBorDEL.
      bool reverse_complement_unique_sequence = (side_1_strand == 1);

      string seq_id = j["side_1_seq_id"];
      int32_t side_1_position = n(j["side_1_position"]);
      int32_t side_2_position = n(j["side_2_position"]);
      if (side_2_position < side_1_position) {
        swap(side_1_position, side_2_position);
        swap(side_1_strand, side_2_strand);
      }
      // Lower side on the plus strand is a duplication (predictJCplusCNtoAMP's), not a deletion.
      if (side_1_strand != -1) { jc_it++; continue; }

      int32_t size = side_2_position - side_1_position - 1;
      // At or below the cutoff this is predictJCtoINSorSUBorDEL's to make, from the junction alone.
      if (size <= kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation) { jc_it++; continue; }
      int32_t del_start = side_1_position + 1;
      int32_t del_end = side_2_position - 1;
      // Mostly explained already, by a deletion the missing-coverage paths called.
      if (covered_by_predicted_deletion(gd, seq_id, del_start, del_end)) { jc_it++; continue; }

      cDiffEntry* cn_item = cn_covering(cn, seq_id, del_start, del_end);
      if ((cn_item != NULL) && (from_string<double>((*cn_item)[COPY_NUMBER]) >= 1.0)) cn_item = NULL;
      if ((cn_item == NULL) && (size > max_junction_only_size)) { jc_it++; continue; }

      cPolymorphicAmpEstimate estimate;
      if (!estimate_polymorphic_copy_number(&j, cn_item, cn_relative_bias, true, estimate)) { jc_it++; continue; }

      cDiffEntry mut;
      mut._evidence = make_vector<string>(j._id);
      if (cn_item != NULL) mut._evidence.push_back(cn_item->_id);
      if (j.entry_exists("unique_read_sequence")) {
        // A deletion with sequence of its own in the gap, written as predictJCtoINSorSUBorDEL does.
        mut._type = SUB;
        string new_seq = j["unique_read_sequence"];
        if (reverse_complement_unique_sequence) new_seq = reverse_complement(new_seq);
        mut[NEW_SEQ] = new_seq;
      } else {
        mut._type = DEL;
      }
      mut[SEQ_ID] = seq_id;
      mut[POSITION] = to_string<int32_t>(del_start);
      mut[SIZE] = to_string<int32_t>(size);

      if (!assign_polymorphic_del(settings, estimate, mut)) { jc_it++; continue; }

      gd.add(mut);
      if (cn_item != NULL) cn_used.insert(cn_item);
      jc_it = jc.erase(jc_it);
    }
  }

  void MutationPredictor::predictCNplusRepeatToDEL(Settings& settings, Summary& summary, cGenomeDiff& gd,
                                                   diff_entry_list_t& cn, set<cDiffEntry*>& cn_used)
  {
    (void)summary;
    if (!settings.polymorphism_prediction) return;
    if (cn.empty()) return;

    const double cn_relative_bias = estimate_cn_relative_bias(settings, cn);
    // How far a CN boundary may sit from the repeat copy it stands for. The same allowance
    // predictCNplusRepeatToAMP makes, for the same reason: CNery censors the windows inside a repeat,
    // so a segment's edge lands somewhere in or beside the element, not on its end.
    const int32_t kRepeatBoundarySlop = 3000;

    for (diff_entry_list_t::iterator ci = cn.begin(); ci != cn.end(); ci++) {
      cDiffEntry& c = **ci;
      if (cn_used.count(&c)) continue;
      double level = from_string<double>(c[COPY_NUMBER]);
      if ((level < 0.0) || (level >= 1.0)) continue;

      const string& seq_id = c[SEQ_ID];
      if (ref_seq_info.seq_id_to_index(seq_id) >= ref_seq_info.size()) continue;
      int32_t cn_start = from_string<int32_t>(c[START]);
      int32_t cn_end   = from_string<int32_t>(c[END]);
      if (covered_by_predicted_deletion(gd, seq_id, cn_start, cn_end)) continue;

      // The closest pair of DIRECT copies of one family, one at each end: recombination between
      // inverted copies inverts the region instead of deleting it.
      cAnnotatedSequence& seq = ref_seq_info[seq_id];
      cFeatureLocation* best_r1 = NULL;
      cFeatureLocation* best_r2 = NULL;
      int32_t best_distance = 0;
      for (cFeatureLocationList::iterator i1 = seq.m_repeat_locations.begin(); i1 != seq.m_repeat_locations.end(); i1++) {
        cFeatureLocation& r1 = *i1;
        int32_t d1 = (cn_start < r1.get_start_1()) ? (r1.get_start_1() - cn_start)
                   : ((cn_start > r1.get_end_1()) ? (cn_start - r1.get_end_1()) : 0);
        if (d1 > kRepeatBoundarySlop) continue;
        for (cFeatureLocationList::iterator i2 = seq.m_repeat_locations.begin(); i2 != seq.m_repeat_locations.end(); i2++) {
          cFeatureLocation& r2 = *i2;
          if (&r2 == &r1) continue;
          if (r2.get_start_1() <= r1.get_end_1()) continue;
          if ((*r2.get_feature())["name"] != (*r1.get_feature())["name"]) continue;
          if (r2.get_strand() != r1.get_strand()) continue;
          int32_t d2 = (cn_end < r2.get_start_1()) ? (r2.get_start_1() - cn_end)
                     : ((cn_end > r2.get_end_1()) ? (cn_end - r2.get_end_1()) : 0);
          if (d2 > kRepeatBoundarySlop) continue;
          if ((best_r1 == NULL) || (d1 + d2 < best_distance)) {
            best_r1 = &r1; best_r2 = &r2; best_distance = d1 + d2;
          }
        }
      }
      if (best_r1 == NULL) continue;

      // predictMCplusJCtoDEL case (2)'s default: one copy survives, and it is the second that goes.
      int32_t position = best_r1->get_end_1() + 1;
      int32_t size = best_r2->get_end_1() - best_r1->get_end_1();
      if (size <= kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation) continue;

      cPolymorphicAmpEstimate estimate;
      if (!estimate_polymorphic_copy_number(NULL, &c, cn_relative_bias, true, estimate)) continue;

      cDiffEntry mut(DEL);
      mut._evidence = make_vector<string>(c._id);
      mut[SEQ_ID] = seq_id;
      mut[POSITION] = to_string<int32_t>(position);
      mut[SIZE] = to_string<int32_t>(size);
      mut["between"] = (*best_r1->get_feature())["name"];
      if (!assign_polymorphic_del(settings, estimate, mut)) continue;

      gd.add(mut);
      cn_used.insert(&c);
    }
  }

  // Join MC fragments that one CN copy-number-0 region spans. See the header for why.
  //
  // Runs before mutation prediction (from breseq_cmdline, on the merged evidence genome diff) rather
  // than inside predict(), so the joined MC is what gets written to evidence.gd and shown in the
  // HTML. Doing it later would leave the on-disk evidence and the report disagreeing with the
  // deletion that was predicted from it.
  void merge_MC_fragments_spanned_by_CN(cGenomeDiff& gd, uint32_t fallback_max_island)
  {
    diff_entry_list_t cn_list = gd.get_list(make_vector<gd_entry_type>(CN));
    if (cn_list.empty()) return;
    diff_entry_list_t mc_list = gd.get_list(make_vector<gd_entry_type>(MC));
    if (mc_list.size() < 2) return;

    set<string> absorbed;

    for (diff_entry_list_t::iterator ci = cn_list.begin(); ci != cn_list.end(); ci++) {
      cDiffEntry& cn = **ci;

      // copy_number is a POSITIONAL field on CN, so it is always present; only a call of zero says
      // the region is deleted outright, which is the only thing that licenses bridging an island.
      // A double, since polymorphism mode can call a fractional level -- but still exactly zero
      // here: a region at 0.4 has coverage across it, so the islands are not one missing region.
      if (from_string<double>(cn[COPY_NUMBER]) != 0.0) continue;

      const string& seq_id = cn[SEQ_ID];
      int32_t cn_start = from_string<int32_t>(cn[START]);
      int32_t cn_end   = from_string<int32_t>(cn[END]);

      // One of CNery's own tiles, read from this region rather than compiled in, so the bound tracks
      // whatever resolution CNery was actually run at -- it halved from 200 bp to 100 bp in CNery
      // 1.1.0, and a literal would have silently stayed twice as permissive as the argument for it.
      uint32_t this_max_island = cn.entry_exists("tile_size")
                               ? from_string<uint32_t>(cn["tile_size"]) : fallback_max_island;

      // Fragments that are mostly inside this CN region. Overlap rather than containment: a fragment
      // routinely runs past the CN boundary, because the HMM only resolves to its tile size while the
      // MC is called per base (in the real manB/cpsG case the first fragment starts ~1 kb before the
      // CN does). Requiring the majority of the fragment to lie inside keeps a large MC that merely
      // clips the edge of the region from being dragged in.
      vector<cDiffEntry*> frags;
      for (diff_entry_list_t::iterator mi = mc_list.begin(); mi != mc_list.end(); mi++) {
        cDiffEntry& mc = **mi;
        if (mc[SEQ_ID] != seq_id) continue;
        if (absorbed.count(mc._id)) continue;

        int32_t mc_start = from_string<int32_t>(mc[START]);
        int32_t mc_end   = from_string<int32_t>(mc[END]);
        int32_t overlap  = min(mc_end, cn_end) - max(mc_start, cn_start) + 1;
        if (overlap <= 0) continue;
        if (2 * overlap < (mc_end - mc_start + 1)) continue;

        frags.push_back(&mc);
      }
      if (frags.size() < 2) continue;

      sort(frags.begin(), frags.end(), mc_fragment_start_lt);

      // Merge maximal runs of fragments separated by small islands, so one oversized gap costs only
      // the fragments across it rather than the whole region.
      size_t run_start = 0;
      for (size_t i = 1; i <= frags.size(); i++) {
        bool breaks_run = true;
        if (i < frags.size()) {
          int32_t island = from_string<int32_t>((*frags[i])[START])
                         - from_string<int32_t>((*frags[i - 1])[END]) - 1;
          breaks_run = (island > static_cast<int32_t>(this_max_island));
        }
        if (!breaks_run) continue;

        if (i - run_start >= 2) {
          cDiffEntry& first = *frags[run_start];
          cDiffEntry& last  = *frags[i - 1];

          // The joined entry keeps the outer extents and each end's own coverage numbers; the inner
          // boundaries the islands created are exactly what we are discarding.
          first[END] = last[END];
          if (last.entry_exists(END_RANGE))         first[END_RANGE]         = last[END_RANGE];
          if (last.entry_exists(RIGHT_INSIDE_COV))  first[RIGHT_INSIDE_COV]  = last[RIGHT_INSIDE_COV];
          if (last.entry_exists(RIGHT_OUTSIDE_COV)) first[RIGHT_OUTSIDE_COV] = last[RIGHT_OUTSIDE_COV];

          for (size_t k = run_start + 1; k < i; k++) absorbed.insert(frags[k]->_id);
        }
        run_start = i;
      }
    }

    if (absorbed.empty()) return;

    diff_entry_list_t* all = gd.get_mutable_list_ptr();
    for (diff_entry_list_t::iterator it = all->begin(); it != all->end(); ) {
      if (((*it)->_type == MC) && (absorbed.count((*it)->_id) > 0))
        it = gd.remove(it);
      else
        it++;
    }
  }

  void MutationPredictor::remove_DP_superseded_by_PD(Settings& settings, Summary& summary, cGenomeDiff& gd)
  {
    (void)settings;

    diff_entry_list_t pd_list = gd.get_list(make_vector<gd_entry_type>(PD));
    if (pd_list.empty()) return;
    diff_entry_list_t dp_list = gd.get_list(make_vector<gd_entry_type>(DP));
    if (dp_list.empty()) return;

    pair_geometry geometry;   // only the median is wanted here
    double D = 0.0, pair_median = 0.0;
    if (!paired_library_geometry(summary, geometry, D, pair_median)) return;
    int32_t window = max(1, static_cast<int32_t>(pair_median));

    // Each doomed DP remembers which PD displaced it, so a mutation that was resting on the DP can
    // be handed the PD instead. predictMCplusDPtoDEL builds a deletion out of an MC plus a DP, and
    // simply dropping that DP would leave the deletion standing on half the evidence it was
    // predicted from, with nothing in the output explaining where the other half went.
    map<string, string> superseded_by;
    for (diff_entry_list_t::iterator di = dp_list.begin(); di != dp_list.end(); di++) {
      cDiffEntry& dp = **di;
      for (diff_entry_list_t::iterator pi = pd_list.begin(); pi != pd_list.end(); pi++) {
        cDiffEntry& pd = **pi;
        if (pd.entry_exists(REJECT)) continue;
        if (!same_junction_side(dp, "side_1", pd, "side_1", window)) continue;
        if (!same_junction_side(dp, "side_2", pd, "side_2", window)) continue;
        superseded_by[dp._id] = pd._id;
        break;
      }
    }
    if (superseded_by.empty()) return;

    // Substitute in every mutation's evidence list first, so nothing is left pointing at an entry
    // that no longer exists.
    diff_entry_list_t muts = gd.mutation_list();
    for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
      cDiffEntry& mut = **it;
      vector<string> updated;
      for (size_t k = 0; k < mut._evidence.size(); k++) {
        map<string, string>::const_iterator s = superseded_by.find(mut._evidence[k]);
        const string& id = (s == superseded_by.end()) ? mut._evidence[k] : s->second;
        if (find(updated.begin(), updated.end(), id) == updated.end()) updated.push_back(id);
      }
      mut._evidence = updated;
    }

    diff_entry_list_t* all = gd.get_mutable_list_ptr();
    for (diff_entry_list_t::iterator it = all->begin(); it != all->end(); ) {
      if (((*it)->_type == DP) && (superseded_by.count((*it)->_id) > 0))
        it = gd.remove(it);
      else
        it++;
    }
  }

  // Repeat-copy region "seq:start-end" that (position, strand) sits in, if it belongs to repeat family
  // repeat_name; else "". Used to map a JC/DP IS side to its specific copy.
  static string mob_copy_region_for(cReferenceSequences& ref_seq_info, const string& seq_id, int32_t pos,
                                     int32_t strand, const string& repeat_name)
  {
    int32_t md = 50;
    cFeatureLocation* is = cReferenceSequences::find_closest_repeat_region_boundary(pos, ref_seq_info[seq_id].m_repeats, md, strand, true);
    if (is == NULL || is->get_feature()->SafeGet("name") != repeat_name) return "";
    return seq_id + ":" + to_string(is->get_start_1()) + "-" + to_string(is->get_end_1());
  }

  void MutationPredictor::combine_DP_with_MOB_by_unique_side(cGenomeDiff& gd)
  {
    // Collect non-rejected DP items, recording their unique side and IS side. The IS side is the one
    // whose annotate_key is "repeat" (NOT the redundant flag -- a side that uniquely matched a variant
    // copy is a repeat side but is flagged redundant=0).
    struct DPitem { string id; string useq; int32_t upos; int32_t ustr; string iseq; int32_t ipos; int32_t istr; int32_t count; };
    vector<DPitem> dps;
    diff_entry_list_t dp_list = gd.get_list(make_vector<gd_entry_type>(DP));
    for (diff_entry_list_t::iterator it = dp_list.begin(); it != dp_list.end(); it++) {
      cDiffEntry& dp = **it;
      if (dp.entry_exists(REJECT)) continue;
      string ak1 = dp.entry_exists("side_1_annotate_key") ? dp["side_1_annotate_key"] : "";
      string ak2 = dp.entry_exists("side_2_annotate_key") ? dp["side_2_annotate_key"] : "";
      string is, un;
      if      (ak1 == "repeat" && ak2 != "repeat") { is = "side_1"; un = "side_2"; }
      else if (ak2 == "repeat" && ak1 != "repeat") { is = "side_2"; un = "side_1"; }
      else continue;  // need exactly one IS (repeat) side and one unique side
      DPitem d; d.id = dp._id;
      d.iseq = dp[is + "_seq_id"]; d.ipos = n(dp[is + "_position"]); d.istr = n(dp[is + "_strand"]);
      d.useq = dp[un + "_seq_id"]; d.upos = n(dp[un + "_position"]); d.ustr = n(dp[un + "_strand"]);
      d.count = dp.entry_exists("discordant_count") ? n(dp["discordant_count"]) : 0;
      dps.push_back(d);
    }
    if (dps.empty()) return;

    // A DP whose IS side lands on a different copy than the MOB's IS side won't match by both sides, so
    // match by the UNIQUE side only, within a small window and the same strand.
    const int32_t SLOP = 20;
    diff_entry_list_t mobs = gd.get_list(make_vector<gd_entry_type>(MOB));
    for (diff_entry_list_t::iterator it = mobs.begin(); it != mobs.end(); it++) {
      cDiffEntry& mut = **it;
      string repeat_name = mut["repeat_name"];
      string consensus = ref_seq_info.repeat_family_sequence(repeat_name, 1, NULL, NULL, NULL, false);

      // Best NON-consensus (variant) copy that any supporting evidence localizes, driving mob_region:
      //  priority 3 = a supporting JC's IS side (uniquely matched, redundant=0 -> not canonicalized)
      //  priority 2 = a matched DP's IS side (tie-broken by discordant_count)
      // A JC IS side with redundant=1 is canonicalized to the consensus copy, so it never localizes a
      // variant. Higher priority wins; within a priority, higher tie wins.
      int best_prio = 0; int32_t best_tie = -1; string best_region;
      // Returns true and records the region when it is a non-consensus variant of this family.
      // (defined as a lambda so both the JC and DP loops can call it.)
      auto consider_variant = [&](const string& region, int prio, int32_t tie) {
        if (region.empty()) return;
        string reg = region;  // repeat_family_sequence takes a non-const string*
        string specific = ref_seq_info.repeat_family_sequence(repeat_name, 1, &reg, NULL, NULL, false);
        if (specific.empty() || specific == consensus) return;   // consensus copy -> no override
        if (prio > best_prio || (prio == best_prio && tie > best_tie)) {
          best_prio = prio; best_tie = tie; best_region = region;
        }
      };

      // The MOB's unique insertion loci come from its supporting JC(s)' unique side (annotate_key !=
      // "repeat"). Gather those AND any variant copy a JC IS side uniquely localizes.
      vector<pair<string, pair<int32_t, int32_t> > > jc_unique;  // (seq_id, (position, strand))
      for (vector<string>::iterator ev = mut._evidence.begin(); ev != mut._evidence.end(); ev++) {
        diff_entry_ptr_t e = gd.find_by_id(*ev);
        if (e.get() == NULL || e->_type != JC) continue;
        cDiffEntry& j = *e;
        string ak1 = j.entry_exists("side_1_annotate_key") ? j["side_1_annotate_key"] : "";
        string ak2 = j.entry_exists("side_2_annotate_key") ? j["side_2_annotate_key"] : "";
        string is, un;
        if      (ak1 == "repeat" && ak2 != "repeat") { is = "side_1"; un = "side_2"; }
        else if (ak2 == "repeat" && ak1 != "repeat") { is = "side_2"; un = "side_1"; }
        else continue;
        jc_unique.push_back(make_pair(j[un + "_seq_id"], make_pair(n(j[un + "_position"]), n(j[un + "_strand"]))));
        // A uniquely-matched (redundant=0) JC IS side is the strongest variant localization.
        bool is_redundant = j.entry_exists(is + "_redundant") && n(j[is + "_redundant"]);
        if (!is_redundant)
          consider_variant(mob_copy_region_for(ref_seq_info, j[is + "_seq_id"], n(j[is + "_position"]), n(j[is + "_strand"]), repeat_name), 3, 0);
      }
      if (jc_unique.empty()) continue;

      // Attach every DP whose unique side matches a JC unique side; a matched DP that localizes a
      // variant contributes a (weaker) mob_region candidate.
      for (vector<DPitem>::iterator d = dps.begin(); d != dps.end(); d++) {
        bool match = false;
        for (size_t k = 0; k < jc_unique.size(); k++) {
          if (d->useq == jc_unique[k].first
              && abs(d->upos - jc_unique[k].second.first) <= SLOP
              && d->ustr == jc_unique[k].second.second) { match = true; break; }
        }
        if (!match) continue;

        if (find(mut._evidence.begin(), mut._evidence.end(), d->id) == mut._evidence.end())
          mut._evidence.push_back(d->id);

        consider_variant(mob_copy_region_for(ref_seq_info, d->iseq, d->ipos, d->istr, repeat_name), 2, d->count);
      }

      if (!best_region.empty()) mut["mob_region"] = best_region;
    }
  }

  // Returns the size of the minimum repeated subseqence
  void MutationPredictor::find_repeat_unit(string& mutation_sequence, uint32_t& repeat_size, string& repeat_sequence)
  {
    // Find the shortest sub-repeat.
    repeat_size = mutation_sequence.size();
    
    // there's no need to test any size where two copies of the sub-repeat are longer than the sequence
    for (uint32_t i= static_cast<uint32_t>(trunc(mutation_sequence.size() / 2)); i>0; i--) {
      
      // Must evenly divide the sequence
      if (repeat_size % i != 0) continue;
      
      string unit = mutation_sequence.substr(0, i);
      bool is_repeat = true;
      uint32_t test_pos = i; // change to zero offset right past first repeat unit
      
      while(test_pos + i <= mutation_sequence.size()) {
        // compare new unit to original unit
        string test = mutation_sequence.substr(test_pos, i);
        if (unit != test) {
          is_repeat = false;
          break;
        }
        test_pos += i;
      }
      
      if (is_repeat) repeat_size = i;
    }
    
    repeat_sequence = mutation_sequence.substr(0, repeat_size);
  }
  
  void MutationPredictor::normalizeINSposition(cAnnotatedSequence& ref_seq, cDiffEntry& de, string& repeat_sequence)
  {

    int32_t test_position = 1 + from_string<int32_t>(de[POSITION]);   
    // The offset of 1 ensures we are on the first base of a possible repeat unit (relative to the reference).

    // attempt to move forward by repeat units at a time from the current position
    while ( test_position + repeat_sequence.size() - 1 <= ref_seq.get_sequence_length()) {
      
      string test_sequence = ref_seq.get_sequence_1(test_position, test_position + repeat_sequence.size() - 1);
      
      if (test_sequence != repeat_sequence) break;
      test_position += repeat_sequence.size();
    }
        
    string new_position = to_string<int32_t>(test_position - 1);
    
    if (new_position != de[POSITION]) {
      de["_original_aligned_position"] = de[POSITION]; // Save the original position for marking in alignments
      de[POSITION] = new_position;
    }
    
    // We still may need to move a fraction of the repeat to deal with 
    // equivalent cases being initially described in different ways:
    //
    // ATCG ATCG ATCG ATCG +(ATCG) AT  - INITIAL
    // ATCG ATCG ATCG ATCG  AT +(CGAT) - PREFERRED 
    
    // Recall that position is where it is inserted after
    int32_t size = repeat_sequence.size();
    if (size > 1) {
      int32_t test_size = size - 1;
      int32_t test_pos_ref = from_string<int32_t>(de[POSITION]) + 1;
      int32_t test_pos_ins = 0; // 0-indexed

      while (test_size > 0) {

        // Never past the end of the sequence. get_sequence_1 clamps out-of-range coordinates to the
        // last base, so an insertion at the end would otherwise 'match' that base and be shifted to
        // a position that does not exist (an INS after the last base of a circular sequence).
        if (test_pos_ref + test_size - 1 > static_cast<int32_t>(ref_seq.get_sequence_length())) {
          test_size--;
          continue;
        }

        string test_seq_1 = ref_seq.get_sequence_1(test_pos_ref, test_pos_ref+test_size-1);
        string test_seq_2 = repeat_sequence.substr(0, test_size);
        
        if (test_seq_1 == test_seq_2) {
          // If not already shifted
          if (!de.entry_exists("_original_aligned_position"))
            de["_original_aligned_position"] = de[POSITION];           
          de[POSITION] = to_string<int32_t>(test_pos_ref+test_size-1);
          string new_seq = de[NEW_SEQ];
          new_seq=  new_seq.substr(test_size) + new_seq.substr(0, test_size);
          de[NEW_SEQ] = new_seq;
          
          break;
        }
        
        test_size--;
      }
    }

  }
  
  // repeat_unit_sequence is the smallest repeated unit
  //
  
  void MutationPredictor::normalizeDELposition(cAnnotatedSequence& ref_seq, cDiffEntry& de, string& repeat_unit_sequence)
  {
    bool verbose = false;
    
    if (verbose)
      cout << de << endl;
    
    // Don't shift mediated or between mutations
    if (de.entry_exists("mediated") || de.entry_exists("between")) return;
    
    uint32_t mutation_size = from_string<uint32_t>(de[SIZE]);
    int32_t original_position = from_string<int32_t>(de[POSITION]);
    int32_t test_position(original_position);
    int32_t new_position(original_position);
    
    // Offset the test position to where the next repeat would fall.
    // Ex: initial del    GG
    //     genome       CTGGGTAAGCTAG
    //     mutation pos   ^
    //     test pos         *
    //     final del       GG
    
    test_position += mutation_size;
    
    // The offset of 1 ensures we are on the first base of a possible repeat unit (relative to the reference).
    
    // attempt to move forward by repeat units at a time from the current position
    // check to be sure the entire new repeat that we might shift mutation to is in bounds!!
    while ( test_position + repeat_unit_sequence.size() - 1 <= ref_seq.get_sequence_length()) {
      
      string test_sequence = ref_seq.get_sequence_1(test_position, test_position + repeat_unit_sequence.size() - 1);
      if (test_sequence == repeat_unit_sequence) {
        // New positon: remember, needs to be back at the start of the whole mutation
        test_position += repeat_unit_sequence.size();
        new_position = test_position - mutation_size;
      } else {
        break;
      }
    }
    
    if (new_position != original_position) {
      de["_original_aligned_position"] = de[POSITION]; // Save the original position for marking in alignments
      de[POSITION] = to_string<int32_t>(new_position);
    }
    
    // This section checks for rare cases where a DEL can be written in two ways 
    // because there is a repeat separated by unique bases that are also deleted
    //                     * test_position
    // REF : ATAA TCGCCAGC G TCGCCAGC ACTG
    // DEL1:      DDDDDDDD D
    // DEL2:               D DDDDDDDD
    //
    // REF : ATAA TCGCCAGC AGC TCGCCAGC ACTG
    // DEL1:      DDDDDDDD DDD 
    // DEL2:               DDD DDDDDDDD   
    //
    // REF : ATAA C CGCCAGCAGCTCGCCAGC C ACTG
    // DEL1:      D DDDDDDDDDDDDDDDDDD
    // DEL2:        DDDDDDDDDDDDDDDDDD D
    
    int32_t size = from_string<int32_t>(de[SIZE]);
    if (size > 1) {
      int32_t test_size = size;
      int32_t test_pos_1 = from_string<int32_t>(de[POSITION]);
      int32_t test_pos_2 = test_pos_1 + test_size;      
      test_size--;
      
      while (test_size > 0) {
        
        if (test_pos_2 + test_size - 1 > static_cast<int32_t>(ref_seq.get_sequence_length()))
          break;
        
        string test_seq_1 = ref_seq.get_sequence_1(test_pos_1, test_pos_1+test_size-1);
        string test_seq_2 = ref_seq.get_sequence_1(test_pos_2, test_pos_2+test_size-1);

        if (test_seq_1 == test_seq_2) {
          // If not already shifted
          if (!de.entry_exists("_original_aligned_position"))
              de["_original_aligned_position"] = de[POSITION];           
          de[POSITION] = to_string<int32_t>(test_pos_1+test_size);
          break;
        }
        test_size--;
      }
    }
  }
  
  
  ///
  // Expects position to be the first position of the repeat we are looking for
  // due to earlier normalization (shifting) of these mutations.
  //
  // For DEL it is the first deleted base (mutation position).
  //
  //          ***
  // ABCABCABCABC    => 4 repeats in reference
  //          ^
  //
  // For INS this is the position one past where the insertion starts (mutation position+1).
  //
  //          ABC
  // ABCABCABC   XYZ => 3 repeats in reference
  //             ^
  //
  ///
  
  uint32_t MutationPredictor::find_original_num_repeat_units(cAnnotatedSequence& ref_seq, int32_t position, string& repeat_sequence)
  {
    uint32_t num_repeat_units = 0;
    
    int32_t test_position = position;
    
    // count repeats backwards
    while ( test_position - repeat_sequence.size() > 1) {
      
      test_position -= repeat_sequence.size();
      
      // Safety valve for overflowing sequence
      if (test_position <= 1) break;
      
      string test_sequence = ref_seq.get_sequence_1_start_size(test_position, repeat_sequence.size());
      
      if (test_sequence != repeat_sequence) break;
      
      num_repeat_units++;
    }
    
    return num_repeat_units;
  }

  
  // We should only have to combine INS-SNP, DEL-SNP, and INS-DEL, DEL-INS combinations
  void MutationPredictor::combine_newly_adjacent_mutations(cGenomeDiff& gd)
  {
    diff_entry_list_t muts = gd.mutation_list();
    diff_entry_list_t new_muts;
    
    bool any_changes(false);
    cDiffEntry* last_mut(NULL);
    for (diff_entry_list_t::iterator it=muts.begin(); it != muts.end(); it++) {
      
      cDiffEntry& mut = **it;
      
      // Require both mutations to be one of these four types
      if ((mut._type != SNP) && (mut._type != DEL) && (mut._type != INS) && (mut._type != SUB)) {
        last_mut = NULL;
        continue;
      }
      
      // If they are directly adjacent on the same SEQ_ID (add one to the position)
      // Notice that we require muts to be of different types, this is to
      // prevent cases of two INS mutations that should have been combined previous
      // and would spuriously be combined based on our checking of positions here.
      if (last_mut && ((*last_mut)[SEQ_ID] == mut[SEQ_ID]) && (last_mut->_type != mut._type)) {
        if (mut.get_reference_coordinate_start() - last_mut->get_reference_coordinate_end() <= cReferenceCoordinate(1, 0) ) {
          
          //cout << "Combining:\n" + last_mut->as_string() + "\n" + mut.as_string() + "\n";
          
          any_changes = true;
          
          // We can only make a SUB mutation
          cDiffEntry* new_mut = new cDiffEntry(SUB);
          (*new_mut)[SEQ_ID] = mut[SEQ_ID];
          
          new_mut->_evidence.insert(new_mut->_evidence.end(), mut._evidence.begin(), mut._evidence.end());
          new_mut->_evidence.insert(new_mut->_evidence.end(), last_mut->_evidence.begin(), last_mut->_evidence.end());
          (*new_mut)[POSITION] = (last_mut->_type != INS) ? (*last_mut)[POSITION] : mut[POSITION];
          
          int32_t size(0);
          string new_seq;

          if (last_mut->_type == SNP) {
            size++;
            new_seq += (*last_mut)[NEW_SEQ];
          } else if (last_mut->_type == DEL) {
            size += from_string<int32_t>((*last_mut)[SIZE]);
          } else if (last_mut->_type == INS) {
            new_seq += (*last_mut)[NEW_SEQ];
          }
          
          if (mut._type == SNP) {
            size++;
            new_seq += mut[NEW_SEQ];
          } else if (mut._type == DEL) {
            size += from_string<int32_t>(mut[SIZE]);
          } else if (mut._type == INS) {
            new_seq += mut[NEW_SEQ];
          }
          
          (*new_mut)[SIZE] = to_string(size);
          (*new_mut)[NEW_SEQ] = new_seq;
          
          //cout << "New:\n" + new_mut->as_string() + "\n";
          
          // Erase both old entries
          it--;           // start on last_mut
          it = muts.erase(it); // advances to mut
          it = muts.erase(it); // now points past mut
          
          // Insert new mutation before the specified position
          diff_entry_ptr_t new_mut_p(new_mut);
          muts.insert(it, new_mut_p);
          it--;           // now go back to point at the inserted mutation
        }
      }
      
      last_mut = &**it;
    }
    
    
    
    // Sorts and fixes ID gaps
    if (any_changes) gd.reassign_unique_ids();
  }
  
  
  
  // Currently, only adds before tag to any small mutation predicted that is within the
  // duplication region of a MOB in consensus mode as 'before'
  
  void MutationPredictor::assign_before_within_to_mutations(cGenomeDiff& gd)
  {
    diff_entry_list_t muts = gd.mutation_list();
    
    // Since they are sorted, we only have to look around the MOB in the list, for efficiency.
    // IMPORTANT: MOBs with the same position get sorted after SNP, INS, DEL, etc., so we must check backwards.
    
    for (diff_entry_list_t::iterator it_mob=muts.begin(); it_mob != muts.end(); it_mob++) {
      
      cDiffEntry& mob = **it_mob;
      if (mob._type != MOB) continue;
      
      // Find the beginning
      diff_entry_list_t::iterator it_test_start = muts.begin();
      if (it_mob != muts.begin()) {
        it_test_start=it_mob;
        it_test_start--;
        while (it_test_start!=muts.begin()) {
          cDiffEntry& test = **it_test_start;
          if (test[SEQ_ID] != mob[SEQ_ID]) break;
          if (test.get_reference_coordinate_start() < mob.get_reference_coordinate_start()) break;
          it_test_start--;
        }
      }
      
      // Find the end
      diff_entry_list_t::iterator it_test_end = muts.end();
      if (it_mob != muts.end()) {
        it_test_end=it_mob;
        it_test_end++;
        while (it_test_end!=muts.end()) {
          cDiffEntry& test = **it_test_end;
          if (test[SEQ_ID] != mob[SEQ_ID]) break;
          if (test.get_reference_coordinate_start() > mob.get_reference_coordinate_end()) break;
          it_test_end++;
        }
      }
      
      if (it_test_start != it_test_end) {
        for (diff_entry_list_t::iterator it_test=it_test_start; it_test != it_test_end; it_test++) {
          if (it_test == it_mob) continue;
          cDiffEntry& test = **it_test;
          
          // Must be entirely within
          if ( test.located_within(mob) ) {
            test[BEFORE] = to_string(mob._id);
          }
        }
      }
      
    }
  }
  
  
  string BaseSubstitutionEffects::separator = ".";
  
  vector<base_char> BaseSubstitutionEffects::base_char_list = make_vector<base_char>
  ('A')('T')('C')('G')
  ;
  
  map<base_char, uint8_t> BaseSubstitutionEffects::base_char_to_base_index = make_map<base_char, uint8_t>
  ('A',0)('T',1)('C',2)('G',3)
  ;
  
  vector<string>  BaseSubstitutionEffects::base_change_list = make_vector<string>
  ("A.G")("T.C")("A.C")("T.G")("A.T")("T.A")("G.A")("C.T")("G.T")("C.A")("G.C")("C.G")
  ;
  
  map<string,uint8_t>  BaseSubstitutionEffects::base_change_to_base_pair_change_index = make_map<string,uint8_t>
  ("A.G",0)("A.C",1)("A.T",2)("G.A",3)("G.T",4)("G.C",5)
  ("T.C",0)("T.G",1)("T.A",2)("C.T",3)("C.A",4)("C.G",5)
  ;
  
  vector<string>  BaseSubstitutionEffects::base_pair_change_list = make_vector<string>
  ("AT.GC")("AT.CG")("AT.TA")("CG.TA")("CG.AT")("CG.GC")
  ;
  
  map<string,string>  BaseSubstitutionEffects::base_change_to_base_pair_change = make_map<string,string>
  ("A.G","AT.GC")("A.C","AT.CG")("A.T","AT.TA")
  ("C.T","CG.TA")("C.A","CG.AT")("C.G","CG.GC")
  ("T.C","AT.GC")("T.G","AT.CG")("T.A","AT.TA")
  ("G.A","CG.TA")("G.T","CG.AT")("G.C","CG.GC")
  ;
  
  vector<string> BaseSubstitutionEffects::base_change_type_list = make_vector<string> 
  ("INTERGENIC")("NONCODING")("PSEUDOGENE")("SYNONYMOUS")("NONSYNONYMOUS")("NONSENSE")("NO_CHANGE")("TOTAL")
  ;
 
   vector<string>  BaseSubstitutionEffects::base_type_list = make_vector<string>
  ("INTERGENIC")("NONCODING")("PSEUDOGENE")("PROTEIN")("TOTAL")
  ;  
  
  vector<string> BaseSubstitutionEffectCounts::base_pair_change_count_list = make_vector<string> 
  ("AT.GC")("AT.CG")("AT.TA")("CG.TA")("CG.AT")("CG.GC")("TOTAL")
  ;
  
  vector<string> BaseSubstitutionEffectCounts::base_change_type_count_list = make_vector<string> 
  ("INTERGENIC")("NONCODING")("PSEUDOGENE")("SYNONYMOUS")("NONSYNONYMOUS")("NONSENSE")("TOTAL")
  ;
  
  map<BaseSubstitutionEffect,BaseType>  BaseSubstitutionEffects::snp_type_to_base_type = make_map<BaseSubstitutionEffect,BaseType>
  (intergenic_base_substitution,intergenic_base)
  (pseudogene_base_substitution,pseudogene_base)
  (noncoding_base_substitution,noncoding_base)
  (synonymous_coding_base_substitution,protein_base)
  (nonsynonymous_coding_base_substitution,protein_base)
  (nonsense_coding_base_substitution,protein_base)
  (unknown_coding_base_substitution,protein_base)
  ;  
  
  
  void BaseSubstitutionEffects::initialize_from_sequence(cReferenceSequences& ref_seq_info) 
  {    
    bool count_synonymous_stop_codons = true;
    bool verbose = false;
    
    map<string,string> codon_synonymous_changes;
    map<string,string> codon_nonsynonymous_changes;
    map<string,string> codon_nonsense_changes;
    
    map<string,string> nonsynonymous_mutations;
    map<string,string> synonymous_mutations;
    
    uint32_t total_num_synonymous_changes = 0;
    uint32_t total_num_nonsynonymous_changes = 0;
    uint32_t total_num_nonsense_changes = 0;
    uint32_t total_codon_nt_positions = 0;
    uint32_t total_nt_position = 0;
    
    map<char,uint32_t> total_bases = make_map<char,uint32_t>('A',0)('T',0)('C',0)('G',0);
    
    uint32_t total_codons = 0;
    uint32_t total_orfs = 0;
    
    // Load sequence
    for(vector<cAnnotatedSequence>::iterator it=ref_seq_info.begin(); it!=ref_seq_info.end(); ++it) {
      cAnnotatedSequence& seq = *it;
      for(size_t i=1; i<=seq.get_sequence_length(); ++i) {
        char base = seq.get_sequence_1(i);
        if ((base != 'A') && (base != 'T') && (base != 'C') && (base != 'G'))
          cerr << "WARNING: Nonstandard base in sequence:" << base << "\n"; 
        else
          total_bases[base]++;
      }
      
      total_nt_position += seq.get_sequence_length();
      
      // Allocate the entire thing as default intergenic    
      SequenceBaseSubstitutionEffects& seq_bse = m_bse[seq.m_seq_id];
      seq_bse.resize(seq.get_sequence_length()*4, intergenic_base_substitution);
      
      // But set the bases that are no change to no_change
      for (uint32_t this_location_0 = 0; this_location_0 < seq.get_sequence_length(); ++this_location_0)
        for (size_t b=0; b<BaseSubstitutionEffects::base_char_list.size(); b++)
          if (BaseSubstitutionEffects::base_char_list[b] == seq.get_sequence_1(this_location_0+1) )
            seq_bse[this_location_0*4+b] = max(seq_bse[this_location_0*4+b], no_change_base_substitution);
      
      SequenceBaseCDSStrands& seq_bcs = m_bcs[seq.m_seq_id];
      seq_bcs.resize(seq.get_sequence_length(), no_CDS);
      
      for(cSequenceFeatureList::iterator it2=seq.m_features.begin(); it2!=seq.m_features.end(); ++it2) {
        cSequenceFeature& f = **it2;
        
        // Catches tRNA/rRNA/pseudogenes...
        // Things within introns are still called INTERGENIC
        if (f["type"] == "gene") {
          for (cFeatureLocationList::iterator it3=f.m_locations.begin(); it3!=f.m_locations.end(); ++it3) {
            cFeatureLocation& loc = *it3;
            
            if (verbose) cout << f.SafeGet("name") << " " << loc.get_start_1() << " " << loc.get_end_1() << " " << loc.get_strand() << endl;
            
            for (int32_t this_location_1=loc.get_start_1(); this_location_1<=loc.get_end_1(); this_location_1++) {
              int32_t this_location_0 = this_location_1-1;
              for (size_t b=0; b<BaseSubstitutionEffects::base_char_list.size(); b++)
                seq_bse[this_location_0*4+b] = max(seq_bse[this_location_0*4+b], f.m_pseudo ? pseudogene_base_substitution : noncoding_base_substitution);
            }
          }
        }
        
        // Remainder is only for coding sequences (and not pseudogenes)
        //
        if ((f["type"] != "CDS") || f.m_pseudo)
          continue;
        
        // We cannot have both an indeterminate start and end for a CDS
        // This should never happen because they are marked pseudo
        ASSERT(!(f.start_is_indeterminate() && f.end_is_indeterminate()), "CDS with indetermine start and end cannot be translated:" + f.SafeGet("locus_tag"));
        
        
        // initialize gene structure
        cGeneFeature gene(f);
        total_orfs++;
        
        const string locus_tag = gene.get_locus_tag();
        string gene_nt_sequence = gene.get_nucleotide_sequence(seq);
        
        // The position within a codon... indexed to start at 0.
        size_t indeterminate_codon_pos_offset_0 = 0;
        
        // Add padding to put us in-frame if we have an indeterminate start
        if (gene.start_is_indeterminate()) {
          indeterminate_codon_pos_offset_0 =  (3 - gene_nt_sequence.length() % 3) % 3;
          gene_nt_sequence = repeat_char('N', indeterminate_codon_pos_offset_0) + gene_nt_sequence;
        }
        if (gene.end_is_indeterminate()) {
          gene_nt_sequence += repeat_char('N', gene_nt_sequence.length() % 3);
        }
        
        // The position within a codon (bounds: 0-2)
        size_t on_codon_pos_0 = indeterminate_codon_pos_offset_0;
        // Positition withing gene_nt_sequence
        size_t on_nt_pos_0 = on_codon_pos_0;
        
        cFeatureLocationList& sub_locations = gene.m_locations;
        vector<int32_t> this_codon_locations_0(3, numeric_limits<int32_t>::max()); // 0-indexed
        vector<int8_t> this_codon_strands(3, 0);

        // This length includes any incomplete codons
        // at the end or beginning due to indeterminate codons
        // because we use it to bound our traversal of the sequence
        uint32_t total_amino_acid_length = gene_nt_sequence.size() / 3;
        
        // The number of the amino acid / codon indexed to start at 1
        uint32_t on_codon_number_1 = 1;
        string this_codon = "NNN";
        
        cFeatureLocationList::iterator it3=f.m_locations.begin();
        cFeatureLocation& loc = *it3;
        int8_t strand = loc.get_strand();
        int32_t pos_1 = loc.get_strand_aware_initial_position_1();
        
        // Decremented until zero to determine when to move to next location
        size_t location_position_count_down = loc.get_end_1() - loc.get_start_1() + 1;

        while (on_codon_number_1 <= total_amino_acid_length) {
          
          int32_t pos_0 = pos_1 - 1;
          
          // Prevent going out of range at the end of indeterminate genes
          if ((pos_1 >=1) && (pos_1 <= static_cast<int32_t>(seq.get_sequence_length()))) {
            //// Remember the strand of the gene overlapping this position
            if (seq_bcs[pos_0] == conflict) {
              // do nothing
            }
            // Don't count if we have genes on both strands overlapping same nucleotide
            else if (seq_bcs[pos_0] != no_CDS) {
              if ((loc.get_strand() == +1) && (seq_bcs[pos_0] == reverse) )
                seq_bcs[pos_0] = conflict;
              if ((loc.get_strand() == -1) && (seq_bcs[pos_0] == forward) )
                seq_bcs[pos_0] = conflict;
            }
            else {
              seq_bcs[pos_0] = (loc.get_strand() == +1 ? forward : reverse);
            }
            
            //// Handle codon synonymous/nonsynonymous changes
            this_codon_locations_0[on_codon_pos_0] = pos_0;
            this_codon[on_codon_pos_0] = gene_nt_sequence[on_nt_pos_0];
            this_codon_strands[on_codon_pos_0] = strand;
          }
          
          on_codon_pos_0++;
          
          // The codon is filled, now make all mutations and assign to proper nucleotides
          if (on_codon_pos_0 == 3) {
            
            // The adjustment to codon number is so that we don't count
            // the first codon of an indeterminate start as a start codon!
            char original_amino_acid = cReferenceSequences::translate_codon(this_codon, gene.translation_table, ( gene.start_is_indeterminate() && (on_codon_number_1 == 1) ) ? 2 : on_codon_number_1, locus_tag);
            
            for (int32_t test_codon_index=0; test_codon_index<3; test_codon_index++) {
              
              // Only do locations that are within range
              if (this_codon_locations_0[test_codon_index] != numeric_limits<int32_t>::max()) {
              
                // Check range to avoid problems writing to random memory
                if ( (this_codon_locations_0[test_codon_index] < 0) || (this_codon_locations_0[test_codon_index] >= static_cast<int32_t>(seq.get_sequence_length())) )
                  ERROR("Position within gene is out of range: " + locus_tag);
                
                for (size_t b=0; b<BaseSubstitutionEffects::base_char_list.size(); b++) {
                  
                  char mut_base = BaseSubstitutionEffects::base_char_list[b];
                  
                  // We have to complement the base we are changing in the codon if this
                  // part of the reading frame was on the reverse genomic strand!
                  if (this_codon_strands[test_codon_index] == -1)
                    mut_base = complement_base_char(mut_base);
                  
                  string test_codon = this_codon;
                  test_codon[test_codon_index] = mut_base;
                  
                  char mut_amino_acid = cReferenceSequences::translate_codon(test_codon, gene.translation_table, ( gene.start_is_indeterminate() && (on_codon_number_1 == 1) ) ? 2 : on_codon_number_1, locus_tag);
                  
                  // We are testing whether we defined this to avoid going out of position due to
                  // indeterminate coordinates
                  
                  
                  if ((mut_amino_acid == '?') || (original_amino_acid == '?'))
                    seq_bse[this_codon_locations_0[test_codon_index]*4+b] = max(seq_bse[this_codon_locations_0[test_codon_index]*4+b], unknown_coding_base_substitution);
                  else if (mut_amino_acid == original_amino_acid)
                    seq_bse[this_codon_locations_0[test_codon_index]*4+b] = max(seq_bse[this_codon_locations_0[test_codon_index]*4+b], synonymous_coding_base_substitution);
                  else if (mut_amino_acid == '*')
                    seq_bse[this_codon_locations_0[test_codon_index]*4+b] = max(seq_bse[this_codon_locations_0[test_codon_index]*4+b], nonsense_coding_base_substitution);
                  else
                    seq_bse[this_codon_locations_0[test_codon_index]*4+b] = max(seq_bse[this_codon_locations_0[test_codon_index]*4+b], nonsynonymous_coding_base_substitution);
                }
              }
            }
            
            // reset
            on_codon_pos_0 = 0;
            this_codon = "NNN";
            on_codon_number_1++;
            vector<int8_t> this_codon_strands(3, 0);
            this_codon_locations_0 = vector<int32_t>(3, numeric_limits<int32_t>::max()); // 0-indexed
          }
          
          // Move to the next location
          location_position_count_down--;
          on_nt_pos_0++;
        
          // we have to allow the countdown to go past the end of the
          // last location for indeterminate end features
          if (location_position_count_down == 0) {
            it3++;
            if (it3 != f.m_locations.end()) {
              loc = *it3;
              strand = loc.get_strand();
              location_position_count_down = loc.get_end_1() - loc.get_start_1() + 1;
              pos_1 = loc.get_strand_aware_initial_position_1();
              continue; // skips moving position below
            }
          }
          
          // otherwise increment
          pos_1 += strand;
          
        } // end location within gene loop

      
      } // end feature loop
      
      if (verbose) {
        for(size_t i=1; i<=seq.get_sequence_length(); ++i) {
          const size_t i_0 = i-1;
          char base = seq.get_sequence_1(i);
          cout << i << "\t" << base << "\t" << seq_bcs[i_0] << "\t"
          << seq_bse[i_0*4+0] << "\t" << seq_bse[i_0*4+1] << "\t" << seq_bse[i_0*4+2] << "\t" << seq_bse[i_0*4+3] << endl;
        }
      }
      
    } // end sequence loop
  }    
  
  void BaseSubstitutionEffectCounts::initialize_possible_totals(cReferenceSequences& ref_seq_info, BaseSubstitutionEffects& bse)
  {
    vector<string> seq_ids = ref_seq_info.seq_ids();
    for (vector<string>::iterator seq_id_it = seq_ids.begin(); seq_id_it != seq_ids.end(); ++seq_id_it) {
      const cAnnotatedSequence& seq = ref_seq_info[*seq_id_it];
      const SequenceBaseSubstitutionEffects& seq_bse = bse.m_bse[*seq_id_it];
      
      // What a position adds depends only on its base and the effects of its four substitutions, of
      // which there are few combinations. Count the positions with each one and add them together.
      map<string, pair<uint32_t,int32_t> > positions; // base and effects => (first position, count)
      string key(5, ' ');
      for (uint32_t i=1; i <= seq.get_sequence_length(); i++) {
        key[0] = seq.get_sequence_1(i);
        for (size_t b=0; b<4; b++) key[b+1] = static_cast<char>(seq_bse[(i-1)*4+b]);
        pair<uint32_t,int32_t>& these = positions[key];
        if (these.second++ == 0) these.first = i;
      }
      for (map<string, pair<uint32_t,int32_t> >::iterator it = positions.begin(); it != positions.end(); ++it)
        change_position_1_possible_totals(ref_seq_info, bse, *seq_id_it, it->second.first, it->second.second);
    }
  }
   
  void BaseSubstitutionEffectCounts::change_position_1_possible_totals(cReferenceSequences& ref_seq_info, BaseSubstitutionEffects& bse, string seq_id, uint32_t pos_1, int32_t inc)
  {
    BaseSubstitutionEffectPositionInfo pos_info = bse.position_info_1(ref_seq_info, seq_id, pos_1);
   
    // counts of the total number of bases in the genome in category
    m_base_counts[pos_info.m_base_type]["nt"] += inc;
    if ( (pos_info.m_base_char == 'G') || (pos_info.m_base_char == 'C') )
      m_base_counts[pos_info.m_base_type]["gc"] += inc;
    else
      m_base_counts[pos_info.m_base_type]["at"] += inc;
        
    // counts of the total number of base changes in the genome in category
    for (size_t this_base_index = 0; this_base_index < BaseSubstitutionEffects::base_char_list.size(); ++this_base_index) {
      
      base_char this_base_char = BaseSubstitutionEffects::base_char_list[this_base_index];
      
      // Don't try to count if the base is the same -- lookup of base pair change will fail
      if (pos_info.m_base_char == this_base_char) 
        continue;
      
      string base_key = pos_info.m_base_char + BaseSubstitutionEffects::separator + this_base_char;
      string base_pair_key = BaseSubstitutionEffects::base_change_to_base_pair_change[base_key];
      
      string base_change_type_key = BaseSubstitutionEffects::base_change_type_list[pos_info.m_base_substitution_effect[this_base_index]];
      
      m_possible_base_pair_change_counts[base_change_type_key][base_pair_key] += inc;
      m_possible_base_pair_change_counts[base_change_type_key]["TOTAL"] += inc;
      
      m_possible_base_pair_change_counts["TOTAL"][base_pair_key] += inc;
      m_possible_base_pair_change_counts["TOTAL"]["TOTAL"] += inc;
    }
   
  }
   
  void BaseSubstitutionEffectCounts::change_position_1_observed_totals(cReferenceSequences& ref_seq_info, BaseSubstitutionEffects& bse, string seq_id, uint32_t pos_1, string new_base, int32_t inc)
  {
    ASSERT(new_base.size()==1,"Unexpected base string size.");
    base_char new_base_char = new_base[0];
    BaseSubstitutionEffectPositionInfo pos_info = bse.position_info_1(ref_seq_info, seq_id, pos_1);
    string base_change = pos_info.m_base_char + BaseSubstitutionEffects::separator + new_base;
    
    size_t new_base_index = BaseSubstitutionEffects::base_char_to_base_index[new_base_char];
    string base_change_type_key = BaseSubstitutionEffects::base_change_type_list[pos_info.m_base_substitution_effect[new_base_index]];
    
    ASSERT(pos_info.m_base_substitution_effect[new_base_index] != no_change_base_substitution, "Attempt to count base substitution that does not change base");
    
    string base_pair_key = BaseSubstitutionEffects::base_change_to_base_pair_change[base_change];	
    
    m_observed_base_pair_change_counts[base_change_type_key][base_pair_key] += inc;
    m_observed_base_pair_change_counts[base_change_type_key]["TOTAL"] += inc;
    
    m_observed_base_pair_change_counts["TOTAL"][base_pair_key] += inc;
    m_observed_base_pair_change_counts["TOTAL"]["TOTAL"] += inc;
    
  }
   
  
  BaseSubstitutionEffectPositionInfo 
  BaseSubstitutionEffects::position_info_1(
                                           cReferenceSequences& ref_seq_info, 
                                           string seq_id, 
                                           uint32_t pos_1 
                                           )
  {
    uint32_t pos_0 = pos_1 - 1;
    BaseSubstitutionEffectPositionInfo pos_info;
   
    pos_info.m_base_char = ref_seq_info[seq_id].get_sequence_1(pos_1);
    
    SequenceBaseSubstitutionEffects::iterator bse_it = m_bse[seq_id].begin() + pos_0 * 4;
    

    for (size_t i=0; i<4; i++) {
      BaseSubstitutionEffect this_bse = *bse_it;
      if (this_bse != no_change_base_substitution) {
        pos_info.m_base_type = snp_type_to_base_type[this_bse];
        break;
      }
      ++bse_it;
    }
    
    bse_it = m_bse[seq_id].begin() + pos_0 * 4;
    
    /*
    cout << BaseSubstitutionEffects::base_change_type_list[m_bse[seq_id][pos_0 * 4]] << endl;
    cout << BaseSubstitutionEffects::base_change_type_list[m_bse[seq_id][pos_0 * 4+1]] << endl;
    cout << BaseSubstitutionEffects::base_change_type_list[m_bse[seq_id][pos_0 * 4+2]] << endl;
    cout << BaseSubstitutionEffects::base_change_type_list[m_bse[seq_id][pos_0 * 4+3]] << endl;
    */
    
    pos_info.m_base_substitution_effect.insert(
                                              pos_info.m_base_substitution_effect.begin(),
                                              bse_it, bse_it+4
                                              );

    
    
    SequenceBaseCDSStrands::iterator bcs_it = m_bcs[seq_id].begin() + pos_0;
    pos_info.m_base_cds_strand = *bcs_it;
    
    return pos_info;
  }
  
  

  
  void MutationCountFile(
                         cReferenceSequences& ref_seq_info, 
                         vector<cGenomeDiff>& genome_diffs, 
                         string& output_file_name,
                         string& detailed_output_file_name,
                         bool base_substitution_statistics,
                         bool count_polymorphisms,
                         bool calculate_genome_size,
                         bool verbose
                         )
  {
      
    // Figure out the names of all "repeat" columns
    map<string,bool> mob_name_hash;
    map<string,bool> mob_mediated_name_hash;
    map<string,bool> con_mediated_name_hash;
    
    // create a copy so we don't alter the original list
    vector<cGenomeDiff> sorted_genome_diffs(genome_diffs);
    cGenomeDiff::sort_gd_list_by_treatment_population_time(sorted_genome_diffs);
        
    for (vector<cGenomeDiff>::iterator it=sorted_genome_diffs.begin(); it != sorted_genome_diffs.end(); ++it) {
      cGenomeDiff &gd = *it;
      
      diff_entry_list_t muts = gd.mutation_list();
      for (diff_entry_list_t::iterator it=muts.begin(); it != muts.end(); ++it) {
        cDiffEntry& mut = **it;
        if (mut._type == MOB) {
          mob_name_hash[mut["repeat_name"]] = true;
        }
        if (mut._type == CON) {
          if (mut.entry_exists("mediated"))
            con_mediated_name_hash[mut["mediated"]] = true;
        }
        if ( (mut._type == DEL) || (mut._type == AMP) || (mut._type == SUB) || (mut._type == INS)) {
          if (mut.entry_exists("mediated"))
            mob_mediated_name_hash[mut["mediated"]] = true;
        }
      }
    }
    vector<string> mob_name_list = map_keys_to_list<string,bool>(mob_name_hash);
    sort(mob_name_list.begin(), mob_name_list.end());
    vector<string> mob_mediated_name_list = map_keys_to_list<string,bool>(mob_mediated_name_hash);
    sort(mob_mediated_name_list.begin(), mob_mediated_name_list.end());
    vector<string> con_mediated_name_list = map_keys_to_list<string,bool>(con_mediated_name_hash);
    sort(con_mediated_name_list.begin(), con_mediated_name_list.end());
    
    
    // Handle metadata
    bool has_metadata_treatment(false);
    bool has_metadata_population(false);
    bool has_metadata_time(false);
    bool has_metadata_clone(false);
    
    // Handle other #=ITEM metadata things in the header in a general way
    set<string> other_metadata_headers;
    
    for (vector<cGenomeDiff>::iterator it=sorted_genome_diffs.begin(); it != sorted_genome_diffs.end(); ++it) {
      cGenomeDiff &gd = *it;
      
      if (gd.metadata.treatment.size()) has_metadata_treatment = true;
      if (gd.metadata.population.size()) has_metadata_population = true;
      if (gd.metadata.time != -1.0) has_metadata_time = true;
      if (gd.metadata.clone.size()) has_metadata_clone = true;

      for (map<string,string>::iterator itd=gd.metadata.breseq_data.begin(); itd != gd.metadata.breseq_data.end(); ++itd) {
        const string &key = to_upper(itd->first);
        const string &value = itd->second;
        other_metadata_headers.insert(key);
      }
    }
    
    vector<string> column_headers;
    column_headers.push_back("file");
    column_headers.push_back("sample");
    if (has_metadata_treatment) column_headers.push_back("treatment");
    if (has_metadata_population) column_headers.push_back("population");
    if (has_metadata_time) column_headers.push_back("time");
    if (has_metadata_clone) column_headers.push_back("clone");
    // Handle other #=ITEM metadata things in the header in a general way
    for (set<string>::iterator it=other_metadata_headers.begin(); it!=other_metadata_headers.end(); it++) {
      column_headers.push_back(*it);
    }
    column_headers.push_back("total");
    column_headers.push_back("base_substitution");
    column_headers.push_back("small_indel");
    column_headers.push_back("large_deletion");
    column_headers.push_back("large_insertion");
    column_headers.push_back("large_amplification");
    column_headers.push_back("large_substitution");
    column_headers.push_back("mobile_element_insertion");
    column_headers.push_back("gene_conversion");
    column_headers.push_back("inversion");
    if (calculate_genome_size) {
      column_headers.push_back("changed_bp");
      column_headers.push_back("deleted_bp");
      column_headers.push_back("inserted_bp");
      column_headers.push_back("final_size_bp");
    }
    column_headers.push_back("reference_bp");
    column_headers.push_back("called_reference_bp");
    
    vector<string> header_snp_types = prefix_each_in_vector(snp_types, "base_substitution.");
    column_headers.insert(column_headers.end(),header_snp_types.begin(), header_snp_types.end());
    
    vector<string> header_mob_name_list = prefix_each_in_vector(mob_name_list, "mobile_element.");
    column_headers.insert(column_headers.end(),header_mob_name_list.begin(), header_mob_name_list.end());
    
    vector<string> header_mob_mediated_name_list = prefix_each_in_vector(mob_mediated_name_list, "mobile_element.mediated.");
    column_headers.insert(column_headers.end(),header_mob_mediated_name_list.begin(), header_mob_mediated_name_list.end());
    
    vector<string> header_con_mediated_name_list = prefix_each_in_vector(con_mediated_name_list, "gene_conversion.mediated.");
    column_headers.insert(column_headers.end(),header_con_mediated_name_list.begin(), header_con_mediated_name_list.end());
    
    ofstream output_file(output_file_name.c_str());
    ASSERT(output_file.good(), "Error writing to file: " + output_file_name);
    
    BaseSubstitutionEffectCounts total_bsec;
    BaseSubstitutionEffects bse;
    
    // Populate information about the effects of every base substitution in the genome.
    if (base_substitution_statistics) {
      //uout("Calculating base substitution effects in reference sequences") << endl;
      bse.initialize_from_sequence(ref_seq_info);
      total_bsec.initialize_possible_totals(ref_seq_info, bse);
    }
    
    // Create the column headings for the detailed base substitution counts.
    if (base_substitution_statistics) {
     
     for (vector<string>::const_iterator snp_type = BaseSubstitutionEffectCounts::base_change_type_count_list.begin();
          snp_type != BaseSubstitutionEffectCounts::base_change_type_count_list.end(); ++snp_type) {
       for (vector<string>::const_iterator bp_change = BaseSubstitutionEffectCounts::base_pair_change_count_list.begin();
            bp_change != BaseSubstitutionEffectCounts::base_pair_change_count_list.end(); ++bp_change) {
         column_headers.push_back("POSSIBLE." + *snp_type + BaseSubstitutionEffects::separator + *bp_change);
       }
     }
     
      for (vector<string>::const_iterator snp_type = BaseSubstitutionEffectCounts::base_change_type_count_list.begin();
           snp_type != BaseSubstitutionEffectCounts::base_change_type_count_list.end(); ++snp_type) {
        for (vector<string>::const_iterator bp_change = BaseSubstitutionEffectCounts::base_pair_change_count_list.begin();
             bp_change != BaseSubstitutionEffectCounts::base_pair_change_count_list.end(); ++bp_change) {
          column_headers.push_back("OBSERVED." + *snp_type + BaseSubstitutionEffects::separator + *bp_change);
        }
      }
     
    } //if (base_substitution_statistics)
    
    
    bool detailed_output = detailed_output_file_name.size() != 0;
    
    // For detailed output
    vector<string> base_substitution_lines;
    vector<string> small_indel_lines;
    vector<string> large_deletion_lines;
    vector<string> large_insertion_lines;
    vector<string> large_amplification_lines;
    vector<string> large_substitution_lines;
    vector<string> mobile_element_insertion_lines;
    vector<string> gene_conversion_lines;
    vector<string> inversion_lines;
    
    output_file << join(column_headers, ",") << endl;
    
    for (vector<cGenomeDiff>::iterator it=sorted_genome_diffs.begin(); it != sorted_genome_diffs.end(); ++it) {
      cGenomeDiff &gd = *it;
      cout << "    Counting mutations " + gd.get_title() << endl << endl;
      
      vector<string> line_prefix_items;
      line_prefix_items.push_back(gd.get_file_name());
      line_prefix_items.push_back(gd.metadata.title);
      
      if (has_metadata_treatment) line_prefix_items.push_back(gd.metadata.treatment);
      if (has_metadata_population) line_prefix_items.push_back(gd.metadata.population);
      if (has_metadata_time)
        line_prefix_items.push_back((gd.metadata.time != -1.0) ? to_string<double>(gd.metadata.time) : "");
      if (has_metadata_clone) line_prefix_items.push_back(gd.metadata.clone);
      
      // Handle other #=ITEM metadata things in the header in a general way
      for (set<string>::iterator it=other_metadata_headers.begin(); it!=other_metadata_headers.end(); it++) {
        if (gd.metadata.breseq_data.find(*it) != gd.metadata.breseq_data.end()) {
          line_prefix_items.push_back(gd.metadata.breseq_data[*it]);
        } else {
          line_prefix_items.push_back("");
        }
      }
      
      
      string detailed_line_prefix = join(line_prefix_items, "\t");
      
      BaseSubstitutionEffectCounts this_bsec;
      // deep copy totals of entire sequence
      if (base_substitution_statistics)
        this_bsec = total_bsec;

      int32_t total_bp = ref_seq_info.get_total_length();
      
      // Complicated map storing a bunch of counts
      map<string,map<string,int32_t> > count;
      
      for(vector<string>::const_iterator snp_type = snp_types.begin(); snp_type != snp_types.end(); ++snp_type) {
        count["type"][*snp_type] = 0;
      }
      for(vector<string>::const_iterator mob_name = mob_name_list.begin(); mob_name != mob_name_list.end(); ++mob_name) {
        count["mob"][*mob_name] = 0;
      }
      
      count["base_substitution"][""] = 0;
      count["large_deletion"][""] = 0;
      count["small_indel"][""] = 0;
      count["large_insertion"][""] = 0;
      count["large_amplification"][""] = 0;
      count["large_substitution"][""] = 0;
      count["gene_conversion"][""] = 0;
      count["mobile_element_insertion"][""] = 0;
      count["inversion"][""] = 0;
      
      // BEGIN for each mutation
      uint32_t total_mutations(0);
      diff_entry_list_t mut_list = gd.mutation_list();
      for (diff_entry_list_t::iterator it=mut_list.begin(); it != mut_list.end(); ++it) {		
        
        cDiffEntry& mut = **it;
        
        // Don't count polymorphisms - could make it an option to partially count them
        if (!count_polymorphisms && mut.entry_exists(FREQUENCY) && from_string<double>(mut[FREQUENCY]) != 1.0) {
          if (verbose) cerr << "Skipping polymorphic: " << mut << endl;
          continue;
        }
          
        if (verbose) cerr << "Counting: " << mut << endl;
        total_mutations++;
        
        // Main count
        ASSERT(mut.entry_exists("mutation_category"), "mutation_category entry does not exist in mutation\n" + mut.as_string());
        count[mut["mutation_category"]][""]++;
        
        
        // Below we save some classes of mutations for additional output and
        // count lists of things sliced and diced in different ways.
        if (mut._type == SNP) {
          count["base_substitution"][""]++;
          if (base_substitution_statistics) {
            this_bsec.change_position_1_observed_totals(ref_seq_info, bse, mut[SEQ_ID], from_string<int32_t>(mut[POSITION]), mut[NEW_SEQ], +1);					
          }
          
          // @JEB 2017-12-14 new code to account for multiple SNP types if it overlaps multiple genes
          // Return the highest category of base substitution effect, according to the normal heirarchy

          vector<string> _snp_type_list = split(mut["snp_type"], cReferenceSequences::multiple_separator);
          BaseSubstitutionEffect bse(intergenic_base_substitution);
          for (vector<string>::iterator it=_snp_type_list.begin(); it != _snp_type_list.end(); it++) {
            bse = max(string_to_bse(*it), bse);
          }
          string _snp_type = bse_to_string(bse);
          
          count["type"][_snp_type]++;
          base_substitution_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
        
        } else if (mut._type == DEL) {
          
          if (mut.entry_exists("mediated"))
            count["mob_mediated"][mut["mediated"]]++;
          
          if ( mut["mutation_category"] == "large_deletion" ) {
            large_deletion_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          } else {
            small_indel_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          }
          
        } else if (mut._type == INS) {
          
          if (mut.entry_exists("mediated"))
            count["mob_mediated"][mut["mediated"]]++;
          
          if ( mut["mutation_category"] == "large_insertion" ) {
            large_insertion_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          } else {
            small_indel_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          }
          
        } else if (mut._type == SUB) {
          
          if (mut.entry_exists("mediated"))
            count["mob_mediated"][mut["mediated"]]++;
          
          
          if ( mut["mutation_category"] == "large_substitution" ) {
            large_substitution_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          } else {
            small_indel_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          }
          
        } else if (mut._type == CON) {
          
          gene_conversion_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
        
        } else if (mut._type == MOB) {
          int32_t rpos = -1;
          // This includes the MOB and any ins/del start/end adjustments, NOT duplication size
          string mob_region;
          string repeat_seq = ref_seq_info.repeat_family_sequence(mut["repeat_name"], 1, mut.entry_exists("mob_region") ? &mut["mob_region"] : NULL);
          
          int32_t this_length = repeat_seq.size();
          this_length += from_string<int32_t>(mut["duplication_size"]);
          
          count["mob"][mut["repeat_name"]]++;
          mobile_element_insertion_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          
        } else if (mut._type == AMP) {
          int32_t this_size = from_string<uint32_t>(mut[SIZE]) * (from_string<uint32_t>(mut["new_copy_number"]) - 1);
          
          if (mut.entry_exists("mediated"))
            count["mob_mediated"][mut["mediated"]]++;
          
          if ( mut["mutation_category"] == "large_amplification" ) {
            large_amplification_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          } else {
            small_indel_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          }
        
        } else if (mut._type == INV) {
          
          inversion_lines.push_back(detailed_line_prefix + "\t" + mut.as_string());
          
        } else {
          ERROR("Could not count mutation:\n" + mut.as_string());
        }
      }
      
      // statistics for UN
      int32_t un_bp = 0;
      
      diff_entry_list_t un_list = gd.get_list(make_vector<gd_entry_type>(UN));
      for (diff_entry_list_t::iterator it=un_list.begin(); it!= un_list.end(); ++it) {
        cDiffEntry& un = **it;
        un_bp += from_string<int32_t>(un[END]) - from_string<int32_t>(un[START]) + 1;
        
        // subtract these positions from the possible observations of base pair statistics
        if (base_substitution_statistics)
          for (uint32_t pos_1 = from_string<uint32_t>(un[START]); pos_1 <= from_string<uint32_t>(un[END]); pos_1++)
            this_bsec.change_position_1_possible_totals(ref_seq_info, bse, un[SEQ_ID], pos_1, -1);					
        
      }
      // END for each mutation

      // USE APPLY TO CALCULATE SIZE CHANGES!!!
      // MUST BE DONE AFTER OTHER COUNTING BECAUSE IT CHANGES THE GENOME DIFF!!
      
      if (calculate_genome_size) {
        cReferenceSequences new_ref_seq_info = cReferenceSequences::deep_copy(ref_seq_info);
        gd.apply_to_sequences(ref_seq_info, new_ref_seq_info, false, 20);
      }
        
      int32_t called_bp = total_bp - un_bp;
      
      vector<string> this_columns = line_prefix_items;
      this_columns.push_back(to_string(total_mutations));
      this_columns.push_back(to_string(count["base_substitution"][""]));
      this_columns.push_back(to_string(count["small_indel"][""]));
      this_columns.push_back(to_string(count["large_deletion"][""]));
      this_columns.push_back(to_string(count["large_insertion"][""]));
      this_columns.push_back(to_string(count["large_amplification"][""]));
      this_columns.push_back(to_string(count["large_substitution"][""]));
      this_columns.push_back(to_string(count["mobile_element_insertion"][""]));
      this_columns.push_back(to_string(count["gene_conversion"][""]));
      this_columns.push_back(to_string(count["inversion"][""]));
      if (calculate_genome_size) {
        this_columns.push_back(gd.get_breseq_data("BASES-CHANGED"));
        this_columns.push_back(gd.get_breseq_data("BASES-DELETED"));
        this_columns.push_back(gd.get_breseq_data("BASES-INSERTED"));
        this_columns.push_back(gd.get_breseq_data("GENOME-SIZE-FINAL"));
      }
      this_columns.push_back(to_string(total_bp));
      this_columns.push_back(to_string(called_bp));
      
      vector<string> snp_type_counts = map_key_list_to_values_as_strings(count["type"], snp_types);
      this_columns.insert(this_columns.end(),snp_type_counts.begin(), snp_type_counts.end());
      
      vector<string> mob_type_counts = map_key_list_to_values_as_strings(count["mob"], mob_name_list);
      this_columns.insert(this_columns.end(),mob_type_counts.begin(), mob_type_counts.end());
      
      vector<string> mob_mediated_type_counts = map_key_list_to_values_as_strings(count["mob_mediated"], mob_mediated_name_list);
      this_columns.insert(this_columns.end(),mob_mediated_type_counts.begin(), mob_mediated_type_counts.end());
      
      vector<string> con_mediated_type_counts = map_key_list_to_values_as_strings(count["con_mediated"], con_mediated_name_list);
      this_columns.insert(this_columns.end(),con_mediated_type_counts.begin(), con_mediated_type_counts.end());
      
      
      if (base_substitution_statistics) {	
        
        for(vector<string>::iterator this_base_change_type = BaseSubstitutionEffectCounts::base_change_type_count_list.begin();
            this_base_change_type != BaseSubstitutionEffectCounts::base_change_type_count_list.end(); ++this_base_change_type) {
                    
          for(vector<string>::iterator this_base_pair_change = BaseSubstitutionEffectCounts::base_pair_change_count_list.begin();
              this_base_pair_change != BaseSubstitutionEffectCounts::base_pair_change_count_list.end(); ++this_base_pair_change) {
          
            this_columns.push_back( s( this_bsec.m_possible_base_pair_change_counts[*this_base_change_type][*this_base_pair_change] ) );
          }
          
        }
        
        for(vector<string>::iterator this_base_change_type = BaseSubstitutionEffectCounts::base_change_type_count_list.begin();
            this_base_change_type != BaseSubstitutionEffectCounts::base_change_type_count_list.end(); ++this_base_change_type) {
          
          for(vector<string>::iterator this_base_pair_change = BaseSubstitutionEffectCounts::base_pair_change_count_list.begin();
              this_base_pair_change != BaseSubstitutionEffectCounts::base_pair_change_count_list.end(); ++this_base_pair_change) {
            
            this_columns.push_back( s( this_bsec.m_observed_base_pair_change_counts[*this_base_change_type][*this_base_pair_change] ) );
          }          
        }
      } // if (base_substitution_statistics)
        
      output_file << join(this_columns, ",") << endl;
    }
    
    
    // Write the detailed output file
    if (detailed_output) {
      ofstream detailed_output_file(detailed_output_file_name.c_str());
      
      detailed_output_file << "BASE SUBSTITUTIONS: " << base_substitution_lines.size() << "\n";
      detailed_output_file << join(base_substitution_lines, "\n") << "\n\n";
      
      detailed_output_file << "SMALL INDELS: " << small_indel_lines.size() << "\n";
      detailed_output_file << join(small_indel_lines, "\n")<< "\n\n";
      
      detailed_output_file << "LARGE DELETIONS: " << large_deletion_lines.size() << "\n";
      detailed_output_file << join(large_deletion_lines, "\n")<< "\n\n";
      
      detailed_output_file << "LARGE INSERTIONS: " << large_insertion_lines.size() << "\n";
      detailed_output_file << join(large_insertion_lines, "\n")<< "\n\n";
      
      detailed_output_file << "LARGE AMPLIFICATIONS: " << large_amplification_lines.size() << "\n";
      detailed_output_file << join(large_amplification_lines, "\n")<< "\n\n";
      
      detailed_output_file << "LARGE SUBSTITUTIONS: " << large_substitution_lines.size() << "\n";
      detailed_output_file << join(large_substitution_lines, "\n")<< "\n\n";
      
      detailed_output_file << "MOBILE ELEMENT INSERTIONS: " << mobile_element_insertion_lines.size() << "\n";
      detailed_output_file << join(mobile_element_insertion_lines, "\n") << "\n\n";
      
      detailed_output_file << "GENE CONVERSIONS: " << gene_conversion_lines.size() << "\n";
      detailed_output_file << join(gene_conversion_lines, "\n")<< "\n";
      
      detailed_output_file << "INVERSIONS: " << inversion_lines.size() << "\n";
      detailed_output_file << join(inversion_lines, "\n")<< "\n";
    }
    
  }
  

} // namespace breseq
