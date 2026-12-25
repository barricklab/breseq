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

#include "reference_sequence.h"

#include "error_count.h"
#include "genome_diff.h"


using namespace std;

namespace breseq {
  
  const string cReferenceSequences::intergenic_separator = "/";
  const string cReferenceSequences::text_intergenic_separator = "/";
  const string cReferenceSequences::html_intergenic_separator = "/";

  const string cReferenceSequences::gene_list_separator = ",";
  const string cReferenceSequences::text_gene_list_separator = ",";
  const string cReferenceSequences::html_gene_list_separator = ",";

  const string cReferenceSequences::no_gene_name = "–"; //en-dash
  const string cReferenceSequences::gene_range_separator = "–"; //en-dash

  const string cReferenceSequences::multiple_separator = "|";
  const string cReferenceSequences::html_multiple_separator = "<br>";
  const string cReferenceSequences::text_multiple_separator = "|";

  const string cReferenceSequences::gene_strand_reverse_char = "<";
  const string cReferenceSequences::gene_strand_forward_char = ">";
  
  const double cReferenceSequences::k_inactivating_overlap_fraction = 0.8;
  const int32_t cReferenceSequences::k_inactivating_size_cutoff = 15;
  const int32_t cReferenceSequences::k_promoter_distance = 150;


  // ASCII only, on purpose: this is a byte set, so a multibyte character in it would admit
  // its bytes one at a time and let an unrelated character sharing one of them through
  // half-rewritten. (It carried a Unicode minus sign, U+2212, for years.)
  const string cReferenceSequences::safe_seq_id_name_characters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz1234567890._-+";
  const size_t cReferenceSequences::kMaxSeqIdLength; // value in the header; defined here since to_string() binds it by reference


  const vector<string> snp_types = make_vector<string>("synonymous")("nonsynonymous")("nonsense")("noncoding")("pseudogene")("intergenic");
  
  const string BULL_DUMMY_SEQ_ID = "__BULL_DUMMY_SEQ_ID__";
  
  
  MutationTableOptions::MutationTableOptions(const Settings& _settings)
  : repeat_header(0)
  , legend_row(false)
  , force_show_sample_headers(false)
  , one_ref_seq(false)
  , force_frequencies_for_one_reference(false)
  , shade_frequencies(false)
  , detailed(false)
  , max_nucleotides_to_show_in_tables(_settings.max_nucleotides_to_show_in_tables)
  , no_javascript(_settings.no_javascript)
  {}
  
  cFeatureLocation::cFeatureLocation(cSequenceFeature* feature, const cLocation& loc)
    : cLocation(loc)
    , m_feature(feature)
  {
    m_index = feature->m_locations.size()+1;
    
    if (m_index == 1) {
      m_offset = 1;
    } else {
      m_offset = feature->m_locations.back().get_end_1() - feature->m_locations.back().get_start_1();
    }
  }

  
  // This constructor takes into account
  // any previously assigned locations in feature
  // to automatically fill in m_index and m_offset
  cFeatureLocation::cFeatureLocation(
                                     cSequenceFeature* feature,
                                     int32_t start_1,
                                     int32_t end_1,
                                     int8_t strand,
                                     bool start_is_indeterminate,
                                     bool end_is_indeterminate
                                     )
  {
    cFeatureLocation(feature, cLocation(start_1, end_1, strand, start_is_indeterminate, end_is_indeterminate));
  }
  
  string cSequenceFeature::get_nucleotide_sequence(const cAnnotatedSequence& seq) const
  {
    string s;
    for(cFeatureLocationList::const_iterator it = m_locations.begin(); it != m_locations.end(); it++ ) {
      s += seq.get_stranded_sequence_1( it->get_strand(), it->get_start_1(), it->get_end_1() );
    }
    return s;
  }
  
  
  //This function returns the local position within the gene and the strand of the gene
  void cSequenceFeature::genomic_position_to_index_strand_1(int32_t pos_1, int32_t& index_1, int8_t& strand) const
  {
    index_1 = 0;
    strand = 0;
    for(cFeatureLocationList::const_iterator it = m_locations.begin(); it != m_locations.end(); it++ ) {

      if ( (pos_1 >= it->get_start_1()) && (pos_1 <= it->get_end_1()) ) {
        
        strand = it->get_strand();
        if (strand == +1) {
          index_1 += pos_1 - it->get_start_1() + 1;
        } else {
          index_1 += it->get_end_1() - pos_1 + 1;
        }
        return;
      }
          
      // Add the entire length of this region
      index_1 += it->get_end_1() - it->get_start_1() + 1;
    }

    // Not within the gene: index 0, which callers test for. Falling through with the
    // accumulated length instead reported the gene's last base for a position outside it.
    index_1 = 0;
  }

  // A join() may list one genomic base in two pieces: a ribosomal slippage such as dnaX
  // join(492092..493375,493375..493386) reads base 493375 twice, as the last base of one
  // codon and the first of the next. The function above returns only the first copy.

  // Number of bases of this feature's spliced sequence that come before the piece numbered
  // location_index (cFeatureLocation::get_index(), 1 for the first piece).
  int32_t cSequenceFeature::location_offset_0(uint32_t location_index) const
  {
    int32_t offset_0 = 0;
    for(cFeatureLocationList::const_iterator it = m_locations.begin(); it != m_locations.end(); it++ ) {
      if (static_cast<uint32_t>(it->get_index()) == location_index)
        return offset_0;
      offset_0 += it->get_end_1() - it->get_start_1() + 1;
    }
    // A location not numbered by add_location() (index 0): count from the gene start, as before.
    return 0;
  }

  // Index of pos_1 in the spliced sequence when it is read as part of the piece numbered
  // location_index; index 0 (and strand 0) if that piece does not contain it.
  void cSequenceFeature::genomic_position_to_index_strand_in_location_1(int32_t pos_1, uint32_t location_index, int32_t& index_1, int8_t& strand) const
  {
    index_1 = 0;
    strand = 0;
    int32_t offset_0 = 0;
    for(cFeatureLocationList::const_iterator it = m_locations.begin(); it != m_locations.end(); it++ ) {
      if (static_cast<uint32_t>(it->get_index()) == location_index) {
        if ( (pos_1 >= it->get_start_1()) && (pos_1 <= it->get_end_1()) ) {
          strand = it->get_strand();
          index_1 = offset_0 + ( (strand == +1) ? (pos_1 - it->get_start_1() + 1) : (it->get_end_1() - pos_1 + 1) );
        }
        return;
      }
      offset_0 += it->get_end_1() - it->get_start_1() + 1;
    }
  }

  // Every (index, strand) at which pos_1 occurs in the spliced sequence, one per piece containing it.
  vector<pair<int32_t,int8_t> > cSequenceFeature::genomic_position_to_all_indices_strands_1(int32_t pos_1) const
  {
    vector<pair<int32_t,int8_t> > indices;
    int32_t offset_0 = 0;
    for(cFeatureLocationList::const_iterator it = m_locations.begin(); it != m_locations.end(); it++ ) {
      if ( (pos_1 >= it->get_start_1()) && (pos_1 <= it->get_end_1()) ) {
        int8_t strand = it->get_strand();
        indices.push_back(make_pair(offset_0 + ( (strand == +1) ? (pos_1 - it->get_start_1() + 1) : (it->get_end_1() - pos_1 + 1) ), strand));
      }
      offset_0 += it->get_end_1() - it->get_start_1() + 1;
    }
    return indices;
  }

  // Clean up some strings to not use our separator characters
  void cSequenceFeature::make_feature_strings_safe()
  {
  
    if (this->count("name")) {
      (*this)["name"] = substitute((*this)["name"], cReferenceSequences::intergenic_separator, "_");
      (*this)["name"] = substitute((*this)["name"], cReferenceSequences::multiple_separator, "_");
      (*this)["name"] = substitute((*this)["name"], cReferenceSequences::gene_list_separator, "_");
    }
    
    if (this->count("locus_tag")) {
      (*this)["locus_tag"] = substitute((*this)["locus_tag"], cReferenceSequences::intergenic_separator, "_");
      (*this)["locus_tag"] = substitute((*this)["locus_tag"], cReferenceSequences::multiple_separator, "_");
      (*this)["locus_tag"] = substitute((*this)["locus_tag"], cReferenceSequences::gene_list_separator, "_");
    }
    
    // We don't have to worry about intergenic or gene list separators in the products
    if (this->count("product")) {
      //(*this)["product"] = substitute((*this)["product"], cReferenceSequences::intergenic_separator, "_");
      (*this)["product"] = substitute((*this)["product"], cReferenceSequences::multiple_separator, ";");
      //(*this)["product"] = substitute((*this)["product"], cReferenceSequences::gene_list_separator, "_");
    }
  }
  
  string cAnnotatedSequence::get_stranded_sequence_1(int32_t strand, int32_t start_1, int32_t end_1) const
  {
    ASSERT( (strand==-1) || (strand ==+1), "Expected strand +/-1. Provided: " + to_string(strand));
    
    return ((strand==1)
            ? get_sequence_1(start_1, end_1)
            : reverse_complement(get_sequence_1(start_1, end_1))
            );
  }
  
  char cAnnotatedSequence::get_stranded_sequence_1(int32_t strand, int32_t pos_1) const
  {
    ASSERT( (strand==-1) || (strand ==+1), "Expected strand +/-1. Provided: " + to_string(strand));
    
    return ((strand==1)
            ? get_sequence_1(pos_1)
            : reverse_complement(get_sequence_1(pos_1))
            );
  }
  
  string cAnnotatedSequence::get_sequence_1_start_size(int32_t start_1, uint32_t size) const
  {
    
    if ( !is_circular() ) {
      return get_sequence_1(start_1, start_1 + size - 1);
    }
    
    // This is meant to be robust to
    // (1) Choosing negative start_1 or values 
    //     greater than the sequence length
    // (2) Sizes that are bigger than the genome
    
    //-- First, put the start position in bounds.

    // If start_1 is negative, move forward by genome-sized
    // chunks until it is within bounds
    while (start_1 < 1) {
      start_1 = this->get_sequence_length() + start_1;
    }
    
    //If start_1 is too large, set to where it lines up if you go round and round the genome.
    start_1 = start_1 % this->get_sequence_length();
    if (start_1 == 0) start_1 = this->get_sequence_length();
    //-- After all that, start1 should be in the range [1,sequence_size]
    
    // Build the return sequence, which may wrap around from the end to beginning of genome
    string ret_val = "";
    
    while (size > 0) {
      
      uint32_t leftover_genome_size = this->get_sequence_length() - (start_1 - 1);
      int32_t chunk_size = leftover_genome_size < size ? leftover_genome_size : size;
    
      ret_val += this->get_sequence_1(start_1, start_1 + chunk_size - 1);
      size -= chunk_size;
      start_1 = 1;
    }
    
    return ret_val;
  }
  
  // Closest distance, savvy to circular chromosomes
  int32_t cAnnotatedSequence::get_circular_distance_1(int32_t pos_1, int32_t pos_2) const
  {
    int32_t dist = abs(pos_1 - pos_2);
    if (m_is_circular) {
      dist = min(dist, m_length - dist);
    }
    return dist;
  }

  
  // Replace Sequence with Input
  // Every position between and including start_1 and end_1 will be replaced with replacement_seq.
  // This function will shift everything else.
  // mut_type is used to append the type of mutation to the feature notes.
  // verbose outputs messages to console.
  // 
  // Successfully checks all three feature lists.  m_features, m_genes, and m_repeats.
  void cAnnotatedSequence::replace_sequence_1(int32_t start_1, int32_t end_1, const string &replacement_seq, string mut_type, bool verbose)
  {
    // verbose = true;
    ASSERT(start_1 <= end_1, "start (" + to_string(start_1) + ") not less than or equal to end (" + to_string(end_1) + ")");
    m_original_coordinates.replace(start_1, end_1, replacement_seq.length());
    m_fasta_sequence.replace_sequence_1(start_1, end_1, replacement_seq);
    
    // Temporary variable for the amount to shift the start and end positions
    // The value of 'shift' gets *subtracted* from all positions
    // so a negative shift occurs if the replacement is bigger than the replaced region
    //
    // Example:
    //   If we're replacing positions 5 and 6, we need to potentially shift  
    //   position 7 down by 2 even though the difference between 5 and 6 is 1.
    //   This is why we add 1.  We also need to take the new replacement
    //   length into account.
    int32_t shift = (end_1-start_1 + 1) - replacement_seq.length();
    
    //Modify the length of the sequence
    m_length -= shift;
    
    //Notify what mutation is being worked on
    if(verbose)cout << "** " << mut_type << " **" << endl;
    
    // We will be erasing inside the it loop.  This is to keep
    // track of whether or not we should iterate to the next element.
    bool it_feature_iterate = true;
    
    // Most replacements are of one base by another, which changes no feature
    bool features_changed = false;
    
    //Iterate through all the features
    for (list<cSequenceFeaturePtr>::iterator it_feature = m_features.begin(); it_feature != m_features.end(); )
    {
      it_feature_iterate = true;
      //The current feature we're looking at
      cSequenceFeature& feat = **it_feature;
      
      // Iterate through all regions of the feature
      bool it_region_iterate = true;
      
      for (cFeatureLocationList::iterator it_region = feat.m_locations.begin(); it_region != feat.m_locations.end(); )
      {
        it_region_iterate = true;
        cFeatureLocation& region = *it_region;

      
        //Does the region start and end inside of the replacement?
        if(region.get_start_1() >= start_1 && region.get_end_1() <= end_1)
        {
          it_region = feat.m_locations.erase(it_region);
          features_changed = true;
          it_region_iterate = false;
        }
        
        //Does the feature end after the replacement starts?
        else if(region.get_end_1() > start_1 && region.get_end_1() < end_1)
        {
          //Temporary variable for the new end position
          uint32_t end_temp = start_1 - 1;
          features_changed = true;
          
          //Notify the user of the action
          if(verbose){cout << "MODIFY\t" << feat["type"]<< "\t" << feat.m_gff_attributes["ID"] << " " << feat.m_gff_attributes["Name"] << endl;}
          
          //Modify the end of the feature
          region.set_end_1(end_temp);
          
          //Mark it as pseudo
          feat.flag_pseudo(verbose);
        }
        
        //Everything that starts after the replacement starts needs to be shifted          
        else if(region.get_start_1() > start_1)
        {
          //Does the feature start before the replacement ends?
          if(region.get_start_1() < end_1)
          {
            //Temporary variable for the new start postion
            uint32_t start_temp = end_1 + 1;
            features_changed = true;
            
            //Notify the user of the action
            if(verbose){cout << "MODIFY\t" << feat["type"] << "\t" << feat.m_gff_attributes["ID"] << " " << feat.m_gff_attributes["Name"] << endl;}
            
            //Modify the start of the feature
            region.set_start_1(start_temp);
            
            //Mark it as pseudo
            feat.flag_pseudo(verbose);
          }             
          
          //Is there any reason to shift?
          if(shift)
          {          
            features_changed = true;
            //Modify  both the start and end of the region
            region.set_start_end_1(region.get_start_1() - shift, region.get_end_1() - shift);
            
            //Notify the user of the action
            if(verbose){cout << "SHIFT\t" << feat["type"] << "\t" << feat.m_gff_attributes["ID"] << " " << feat.m_gff_attributes["Name"] << endl;}
          }
          
        }
        
        //Any feature the encompasses the replaced sequence needs to be resized
        else if(region.get_start_1() <= start_1 && region.get_end_1() >= end_1)
        {                          
          //Is there anything to modify?
          if(shift)
          {
            //Temporary variable for the new end position
            uint32_t end_temp = region.get_end_1() - shift;
            features_changed = true;
            
            //Notify the user of the action
            if(verbose){cout << "MODIFY\t" << feat["type"] << "\t" << feat.m_gff_attributes["ID"] << " " << feat.m_gff_attributes["Name"] << endl;}
            
            //Modify the just the end of the feature
            region.set_end_1(end_temp);
            
            //Mark it as pseudo
            feat.flag_pseudo(verbose);
          }
        }
        
        // Iterate it ONLY if we haven't erased region.
        if (it_region_iterate) it_region++;

      }
      
      // Now DELETE features that no longer have any regions!
      if (feat.m_locations.size() == 0) {
        features_changed = true;
        
        //Notify the user of the action
        if(verbose){cout << "REMOVED\t" << feat["type"] << "\t" << feat.m_gff_attributes["ID"] << " " << feat.m_gff_attributes["Name"] << endl;}
        
        //Remove the current feature
        it_feature = m_features.erase(it_feature);
        
        //We just removed the current feature, do not iterate.
        it_feature_iterate = false;
        
      }
      
      // Iterate it ONLY if we haven't erased something.
      if (it_feature_iterate) it_feature++;
    }
    
    // Sorts and rebuilds every list, so it is by far the slowest step here
    if (features_changed) this->update_feature_lists();
  }
  
  // Inserts AFTER the input position
  // Place insertion_seq at first position after pos_1.
  // This function will shift everything else.
  // mut_type is used to append the type of mutation to the feature notes.
  // verbose outputs messages to console.
  // 
  // Successfully checks all three feature lists.  m_features, m_genes, and m_repeats.
  void cAnnotatedSequence::insert_sequence_1(int32_t pos_1, const string &insertion_seq, string mut_type, bool verbose)
  {
    (void) verbose;
    (void) mut_type;
    m_original_coordinates.insert(pos_1, insertion_seq.length());
    m_fasta_sequence.insert_sequence_1(pos_1, insertion_seq);
    
    //Variable for insertion length, only want to call the
    //function once
    uint32_t insert_length = insertion_seq.length();
    
    //Modify the length of the sequence
    const int32_t old_length = static_cast<int32_t>(m_length);
    m_length += insert_length;
    
    //Notify what mutation is being worked on
    //if(verbose)cout << "** " << mut_type << " **" << endl;
    
    //Iterate through all the features
    for (list<cSequenceFeaturePtr>::iterator it_feature = m_features.begin(); it_feature != m_features.end(); it_feature++)
    {
      //The current feature we're looking at
      cSequenceFeature& feat = **it_feature;
      
      // Iterature through all regions of the feature
      for (cFeatureLocationList::iterator it_region = feat.m_locations.begin(); it_region != feat.m_locations.end(); it_region++)
      {
        cFeatureLocation& region = *it_region;
         
        //Does the region end after the insertion?
        //If it ends on the same postion, do nothing
        //because we're adding it AFTER.
        //
        //Except for a 'region' or 'source' feature that spans the whole sequence: an insertion
        //after the last base (pos_1 == old length) is still inside the sequence it describes, so
        //it is extended. Left behind, a GFF3 'region' that no longer ends at the sequence's end
        //is not recognized as the landmark when read back, and the sequence comes back linear.
        const bool whole_sequence_feature = feat.is_source() && (region.get_start_1() == 1) && (region.get_end_1() == old_length);
        if( (region.get_end_1() > pos_1) || (whole_sequence_feature && (pos_1 == old_length)) )
        {
          //Does the feature start after the insertion?
          //Starting on the same postion will mean we
          //do NOT alter the start postion.
          //
          //A 'region' or 'source' feature starting at base 1 describes the whole sequence, so
          //an insertion before base 1 (pos_1 == 0, e.g. an AMP or MOB starting at base 1)
          //extends it instead of shifting it off the bases in front of the insertion.
          if( (region.get_start_1() > pos_1) && !(feat.is_source() && (region.get_start_1() == 1)) )
          {                
            //Notify the user of the upcomming action
            //if(verbose){cout << "SHIFT\t" << feat["type"] << "\t" << feat.m_gff_attributes["ID"] << " " << feat.m_gff_attributes["Name"] << endl;}
            
            //Shift the entire feature down the line
            region.set_start_end_1(region.get_start_1() + insert_length, region.get_end_1() + insert_length);
          }
          else //If we can't move the start, only move the end.  This is a modification of the feature
          {
            //Temporary variable for the new end position
            uint32_t end_temp = region.get_end_1() + insert_length;
            
            //Notify the user of the action
            //if(verbose){cout << "MODIFY\t" << feat["type"] << "\t" << feat.m_gff_attributes["ID"] << " " << feat.m_gff_attributes["Name"] << endl;}
            
            //Modify the end position
            region.set_end_1(region.get_end_1() + insert_length);
            
            //Mark it as pseudo
            feat.flag_pseudo(verbose);
          }            
        }
      }
    }
    
    this->update_feature_lists();

  }
  
  
  typedef enum{OUTSIDE=0, INSIDE, OVERLAP_START, OVERLAP_END, OVERLAP_BOTH} overlap_region_type;
  
  // Inverts the sequence from start_1 to end_1
  // Any features overlapping the ends are split into two and pseudo'ed
  void cAnnotatedSequence::invert_sequence_1(int32_t start_1, int32_t end_1, string mut_type, bool verbose)
  {
    (void) verbose;
    (void) mut_type;
    
    string inv_seq = reverse_complement(get_sequence_1(start_1, end_1));
    m_original_coordinates.invert(start_1, end_1);
    m_fasta_sequence.replace_sequence_1(start_1, end_1, inv_seq);
    
    //Iterate through all the features
    for (list<cSequenceFeaturePtr>::iterator it_feature = m_features.begin(); it_feature != m_features.end(); )
    {
      //The current feature we're looking at
      cSequenceFeature& feat = **it_feature;
      bool advance_it_feature = true;
      
      if (!feat.is_source()) {
      
        // Iterature through all regions of the feature
        // classify them as (outside, overlapping endpoints, or inside of the inversion)
        list<overlap_region_type> region_type_list;
        overlap_region_type consensus_region_type(OUTSIDE);
      
        for (cFeatureLocationList::iterator it_region = feat.m_locations.begin(); it_region != feat.m_locations.end(); it_region++)
        {
          bool overlap_start(false);
          bool overlap_end(false);
          
          cFeatureLocation& region = *it_region;
          overlap_region_type this_region_type(OUTSIDE);
          
          if ((region.get_start_1() >= start_1) && (region.get_end_1() <= end_1))
            this_region_type = INSIDE;
          else if (((region.get_end_1() >= start_1) && (region.get_end_1() <= end_1)) && ((region.get_start_1() >= start_1) && (region.get_start_1() <= end_1)))
            this_region_type = OVERLAP_BOTH;
          else if ((region.get_end_1() >= start_1) && (region.get_end_1() <= end_1))
            this_region_type = OVERLAP_END;
          else if ((region.get_start_1() >= start_1) && (region.get_start_1() <= end_1))
            this_region_type = OVERLAP_START;
          
          region_type_list.push_back(this_region_type);
          consensus_region_type = max(consensus_region_type, this_region_type);
        }
        
        // Now decide what to do as far as making a new feature
        // --> if it was all outside, then we don't do anything
        if (consensus_region_type != OUTSIDE) {
        
          // We make a pseudogene and connect the regions in the correct order and
          // orientation that the old reading frame would still be in this order
          cFeatureLocationList old_locations = feat.m_locations;
          feat.m_locations.clear();
          
          overlap_region_type last_region_type = region_type_list.front();
          
          list<overlap_region_type>::iterator region_type_list_it = region_type_list.begin();
          for (cFeatureLocationList::iterator it_region = old_locations.begin(); it_region != old_locations.end(); it_region++) {
            
            if (*region_type_list_it == OUTSIDE) {
              feat.add_location(static_cast<cLocation>(*it_region));
            } else if (*region_type_list_it == INSIDE) {
              
              // Add a new inverted location
              feat.add_location(static_cast<cLocation>(*it_region));
              feat.m_locations.back().invert_within_region(start_1, end_1);
              
            } else if (*region_type_list_it == OVERLAP_END) {
              
              // We can't add split repeat regions
              if (feat.is_repeat()) {
                it_feature = this->m_features.erase(it_feature);
                advance_it_feature = false;
              } else {
                feat.add_location(static_cast<cLocation>(*it_region));
                feat.m_locations.back().set_end_1(start_1-1);
                
                feat.add_location(static_cast<cLocation>(*it_region));
                feat.m_locations.back().set_start_1(start_1);
                feat.m_locations.back().invert_within_region(start_1, end_1);
              }
              
            } if (*region_type_list_it == OVERLAP_START) {
              
              // We can't add split repeat regions
              if (feat.is_repeat()) {
                it_feature = this->m_features.erase(it_feature);
                advance_it_feature = false;
              } else {
                feat.add_location(static_cast<cLocation>(*it_region));
                feat.m_locations.back().set_end_1(end_1);
                feat.m_locations.back().invert_within_region(start_1, end_1);
                
                feat.add_location(static_cast<cLocation>(*it_region));
                feat.m_locations.back().set_start_1(end_1+1);
              }

            } if (*region_type_list_it == OVERLAP_BOTH) {
              
              if (feat.is_repeat()) {
                this->m_features.erase(it_feature);
                advance_it_feature = false;
              } else {
                // Add three locations
                feat.add_location(static_cast<cLocation>(*it_region));
                feat.m_locations.back().set_end_1(start_1-1);

                feat.add_location(cLocation(start_1, end_1, -it_region->get_strand() ));
                feat.m_locations.back().set_start_end_1(start_1, end_1);
                
                feat.add_location(static_cast<cLocation>(*it_region));
                feat.m_locations.back().set_end_1(end_1+1);
                
                feat.flag_pseudo();
              }
            }
          }
          
          region_type_list_it++;
        }
      }
      if (advance_it_feature) it_feature++;
    }
    
    this->update_feature_lists();
  }

  // Original coordinate map of every sequence, one block per line (see cOriginalCoordinateMap::write)
  void cReferenceSequences::write_original_coordinates(const string& file_name) const
  {
    ofstream out(file_name.c_str());
    ASSERT(out.good(), "Could not open file for writing: " + file_name);
    cOriginalCoordinateMap::write_header(out);
    for (const_iterator it = begin(); it != end(); it++) {
      ASSERT(it->has_original_coordinates(), "Sequence " + it->m_seq_id + " is not tracking original coordinates.");
      it->m_original_coordinates.write(out, it->m_seq_id);
    }
  }

  void cReferenceSequences::read_original_coordinates(const string& file_name)
  {
    ifstream in(file_name.c_str());
    ASSERT(in.good(), "Could not open file for reading: " + file_name);
    for (iterator it = begin(); it != end(); it++) it->m_original_coordinates.clear();

    string line;
    while (getline(in, line)) {
      if (line.empty() || (line[0] == '#')) continue;
      vector<string> f = split(line, "\t");
      ASSERT(f.size() == 6, "Malformed line in original coordinate file " + file_name + ":\n" + line);
      ASSERT(seq_id_exists(f[0]), "Unknown sequence '" + f[0] + "' in original coordinate file " + file_name);
      int32_t applied_start = from_string<int32_t>(f[1]);
      int32_t applied_end = from_string<int32_t>(f[2]);
      cOriginalCoordinateMap::cBlock block(applied_start, applied_end - applied_start + 1, 0, +1);
      if (f[3] != ".") {
        block.original_start = from_string<int32_t>(f[3]);
        block.strand = (f[5] == "-") ? -1 : +1;
      }
      (*this)[f[0]].m_original_coordinates.add_block(block);
    }

    for (iterator it = begin(); it != end(); it++) {
      ASSERT(it->m_original_coordinates.applied_length() == static_cast<int32_t>(it->get_sequence_length()),
             "Original coordinate map for sequence " + it->m_seq_id + " in " + file_name + " does not cover the whole sequence.");
    }
  }

  // Repeat features within the given interval, on the given strand,
  // starting at the specified position (not after it). The sequence
  // for these features must already have been inserted.
  //
  // `strand` and the strand of `repeated_region` together say how the inserted sequence is
  // oriented: the copy is the reverse complement of the region exactly when they differ (a MOB
  // inserted against its source IS element's orientation, an INT from a reverse-strand donor).
  // An AMP copies its unit forward (+1 against a +1 region), so nothing in it is mirrored.

  void cAnnotatedSequence::repeat_feature_1(int32_t pos, int32_t start_del, int32_t end_del, cReferenceSequences& repeated_ref_seq_info, string& repeated_seq_id, int8_t strand, const cLocation &repeated_region, bool verbose)
  {
    (void) verbose;
    // verbose = true;
    
    int32_t new_start = pos;
    int32_t new_end = pos + repeated_region.get_end_1() - repeated_region.get_start_1();
    int32_t adjusted_for_del_start = new_start;
    int32_t adjusted_for_del_end   = new_end - end_del - start_del;

    if (verbose) {
      cout << endl << ">> repeat_feature_1" << endl;  
      cout << "Moving interval: start " << repeated_region.get_start_1() << "-" << repeated_region.get_end_1() << endl; 
      cout << "To     interval: start " << new_start << "-" << new_end << endl;
      cout << "To     adjusted: start " << adjusted_for_del_start << "-" << adjusted_for_del_end << endl;
    }
        
    cSequenceFeatureList& features = repeated_ref_seq_info[repeated_seq_id].m_features;
    cSequenceFeatureList feat_list_new;        
           
    //Iterate through ALL the features in the ORIGINAL reference sequence info (not the updated one)
    for (list<cSequenceFeaturePtr>::iterator it_feature = features.begin(); it_feature != features.end(); it_feature++)
    {
      //The current feature we're looking at
      cSequenceFeature& feat = **it_feature;
      
      list<cLocation> overlapping_regions;
      bool overlapping_is_pseudogene = false;
      
      // Iterature through all regions of the feature
      for (cFeatureLocationList::iterator it_region = feat.m_locations.begin(); it_region != feat.m_locations.end(); it_region++)
      {
        cFeatureLocation& region = *it_region;

        // Which regions of the feature start and end inside of the repeat?
        
        if(  (region.get_start_1() >= repeated_region.get_start_1())
          && (region.get_end_1() <= repeated_region.get_end_1())
          && (!feat.is_source()) )
        {
          // Bona fide copy
          cLocation region_new = *it_region;

          // Depending on the strand of the mutation, relative to the
          // copy that we pulled, juggle the starts and ends here.
          // Note: start_del and end_del do not depend on the strand!!
          //   (they are always in lowest coords, the highest coords)
          //
          // Whether the copy is inverted is a property of the COPY -- the requested strand against
          // the strand of the region it was pulled from -- and is the same for every feature inside
          // it. It is not the feature's own strand: testing that mirrored every minus-strand feature
          // of a forward AMP unit (strand +1, region +1) end over end within the unit, and every
          // nested feature of a MOB whose strand differs from its IS element's.
          const bool copy_is_inverted = (strand * repeated_region.get_strand() < 0);

          if (copy_is_inverted) {
            //Set start to position plus the difference between the repeat feature's start, and this feature's start
            //Set end to start plus feature length
            int32_t start_1 = pos + (repeated_region.get_end_1() - region.get_end_1()) - start_del;
            int32_t end_1 = start_1 + (region.get_end_1() - region.get_start_1());
            region_new.set_start_end_1(start_1, end_1);
            // We are on the opposite strand
            region_new.set_strand( -region.get_strand());
          } else {
            //Set start to position plus the difference between the repeat feature's start, and this feature's start
            //Set end to start plus feature length
            int32_t start_1 = pos + (region.get_start_1() - repeated_region.get_start_1()) - start_del;
            int32_t end_1 = start_1 + (region.get_end_1() - region.get_start_1());
            region_new.set_start_end_1(start_1, end_1);
            //This is actually already true from the clone, but put here to make it obvious
            region_new.set_strand( region.get_strand() );
          }
          
          //If the feature start got shifted below the repeat start, set the start to the pos and flag it as pseudo
          if( region_new.get_start_1() < adjusted_for_del_start)  {
            region_new.set_start_1( adjusted_for_del_start );
            overlapping_is_pseudogene = true;
          }
          //Do we have an end_del? Does this feature end in an area that got deleted?
          if( region_new.get_end_1() > adjusted_for_del_end)  {
            region_new.set_end_1( adjusted_for_del_end );
            overlapping_is_pseudogene = true;
          }
          overlapping_regions.push_back(region_new);
        }
      }
        
      // If any of the regions overlapped, we are adding
      if (overlapping_regions.size() > 0) {
        
        // It's a pseudogene unless it is complete
        overlapping_is_pseudogene = overlapping_is_pseudogene || (overlapping_regions.size() != feat.m_locations.size());
        
        // Create a brand new feature, that we can love and cuddle.
        // This is where we copy the feature and all the attributes.
        cSequenceFeaturePtr fp(new cSequenceFeature(feat));
        
        // NOTE: You must FIX the gene names so that they are not identical after this call, this happens after APPLY is complete
        
        if (overlapping_is_pseudogene)
          fp->flag_pseudo();
        fp->m_locations.clear();
        
        if (verbose) cout << "  New Feature: " << (*fp)["type"] << (fp->m_pseudo ? " pseudo" : "") << endl;
        
        for (list<cLocation>::iterator it_loc=overlapping_regions.begin(); it_loc !=overlapping_regions.end(); it_loc++) {
          fp->add_location(static_cast<cLocation>(*it_loc));
          if (verbose) cout << " " << it_loc->get_start_1() << "-" << it_loc->get_end_1() << " strand " << it_loc->get_strand() << endl;
        }
        feat_list_new.push_back(fp);
      }
    }
    
    //cout << "Number of features before: " << m_features.size() << " " << m_genes.size() << " " << m_repeats.size() << endl;
    
    // Add these to all the feature list only now, at the end, so that we don't duplicate duplicate them
    for (cSequenceFeatureList::reverse_iterator itr_feat = feat_list_new.rbegin(); itr_feat != feat_list_new.rend(); itr_feat++) {
      cSequenceFeature& feat = **itr_feat;
      this->m_features.push_back(*itr_feat);
    }
    
    //cout << "Number of features after: " << m_features.size() << " " << m_genes.size() << " " << m_repeats.size() << endl;
   
    this->update_feature_lists();
  }
  
  //>! This function should be called after rearranging or changing the feature lists
  //   such as on first loading or after an APPLY
  void cAnnotatedSequence::update_feature_lists() {
    
    // The assumption here is that the feature list is correct,
    // but all other lists need to be regenerated from it.
      
    // Sort the list
    this->m_features.sort();
    
    // Regenerate repeat and gene lists
    this->m_genes.clear();
    this->m_repeats.clear();
    
    this->m_gene_locations.clear();
    this->m_repeat_locations.clear();
    
    for (cSequenceFeatureList::iterator itf = this->m_features.begin(); itf != this->m_features.end();  ) {
      cSequenceFeaturePtr& feat_p = *itf;
      
      // This is a double-check that features with indeterminate starts and ends are marked
      // pseudo so that we never have to worry about dealing with accidentally translating them
      if (feat_p->start_is_indeterminate() && feat_p->end_is_indeterminate())
        feat_p->flag_pseudo();
      
      if (feat_p->m_locations.size() == 0) {
        
        WARN("Error in reference file. Feature of type [" + feat_p->SafeGet("type") + "] with name [" + feat_p->SafeGet("name") + "] on sequence [" + this->m_seq_id + "] has no valid locations and will be ignored.");
        itf = this->m_features.erase(itf);
        continue;
      }
      
      for (cFeatureLocationList::iterator itl = feat_p->m_locations.begin(); itl != feat_p->m_locations.end(); itl++ ) {
          // SafeGet: ASSERT builds its message even when the check passes, and operator[] would add
          // an empty "accession" to every feature (which the GenBank writer then printed as /accession=0)
          ASSERT(itl->is_valid(), "Feature has invalid location: " + feat_p->SafeGet("accession") + "\n" + itl->as_string())
      }
      
      if ( feat_p->is_repeat() )
      {
        if (feat_p->m_locations.size() == 1) {
          this->m_repeats.push_back(feat_p);
          this->m_repeat_locations.insert(this->m_repeat_locations.end(), feat_p->m_locations.begin(), feat_p->m_locations.end());
        } else {
          WARN(
               "Ignoring repeat feature that has complex/multiple locations.\nName: " +
               ( ((*feat_p)["name"] == "repeat_region") ? "<Blank>" : (*feat_p)["name"] ) +
               "\nPositions:\n" + feat_p->m_locations.as_string("\n")
               );
        }
      }
      else if ( feat_p->is_gene() )
      {
        this->m_genes.push_back(feat_p);
        this->m_gene_locations.insert(this->m_gene_locations.end(), feat_p->m_locations.begin(), feat_p->m_locations.end());
      }
      
      itf++;
    }
    
    // Sort everything
    
    this->m_genes.sort();
    this->m_repeats.sort();
    
    this->m_gene_locations.sort();
    this->m_repeat_locations.sort();
  }
  

  // Load a complete collection of files and verify that sufficient information was loaded
  void cReferenceSequences::LoadFiles(const vector<string>& file_names, const string& genbank_field_for_seq_id)
  {
    list<string> sorted_unique_file_names(file_names.begin(), file_names.end());

    sorted_unique_file_names.unique();//Removes non-unique file names
    m_seq_id_to_original_file_name.clear(); // Clear old file names
    
    for(list<string>::const_iterator it = sorted_unique_file_names.begin(); it != sorted_unique_file_names.end(); it++)
    {
      this->PrivateLoadFile(*it, genbank_field_for_seq_id);
    }
    
    this->VerifySequenceFeatureMatch();
    this->VerifyFeatureLocations();
    this->m_initialized = true;
    
    // To uppercase and change nonstandard chars to 'N' in all sequences.
    for (size_t i=0; i<this->size(); i++) {
      
      // Uppercase
      string this_sequence = to_upper((*this)[i].m_fasta_sequence.get_sequence());
      
      // Remedy nonstandard characters to 'N'
      map<char,uint32_t> bad_char;
      for (size_t j=0; j<this_sequence.size(); j++) {
        if ( !strchr( "ATCGN",  this_sequence[j] )) {
          if (bad_char.count(this_sequence[j])) {
            bad_char[this_sequence[j]]++;
          } else {
            bad_char[this_sequence[j]] = 1;
          }
          this_sequence[j] = 'N';
        }
      }
      
      (*this)[i].m_fasta_sequence.set_sequence(this_sequence);
      
      // Found some bad characters...
      if (bad_char.size()) {
        string warning_string("Non-standard base characters found in sequence: " + (*this)[i].m_seq_id + "\n");
        for(map<char,uint32_t>::iterator it = bad_char.begin(); it != bad_char.end(); it++) {
          warning_string += "  character: '" + to_string<char>(it->first) + "'  (occurrences: " + to_string(it->second) + ")\n";
        }
        warning_string +="Characters that are not in the set 'ATCGN' will be changed to 'N'.";
        WARN(warning_string);
      }
    }
    
    // Make certain feature items safe for GenomeDiff and HTML output operations
    // that divide them into lists, add intergenic, or multiple-item separators etc.
    this->make_feature_strings_safe();
    
    // Finally, update feature lists
    this->update_feature_lists();
    
    // Check CDS lengths. Must be done after feature lists are updated
    this->VerifyCDSLengthsAreValid();
  }
  
  
  void cReferenceSequences::PrivateLoadFile(const string& file_name, const string& genbank_field_for_seq_id)
  {
    // flexgzfstream so that a gzipped reference is sniffed correctly here: the
    // format is determined from the first line below, which would otherwise be
    // binary garbage for a '.gbff.gz' / '.fna.gz' downloaded from NCBI.
    flexgzfstream in(file_name.c_str(), ios_base::in);
    ASSERT(in.good(), "Could not open reference file: " +file_name);
    
    str_uint old_load = m_seq_id_loaded;
    map<string,pair<uint32_t,uint32_t> > old_seq_info;
    for(vector<cAnnotatedSequence>::iterator its = this->begin(); its != this->end(); its++)
    {      
      old_seq_info[(*its).m_seq_id].first = (*its).m_features.size();
      old_seq_info[(*its).m_seq_id].second = get_sequence_length((*its).m_seq_id);
    }

    //! Step 1: Determine what file format it is from first line
    string first_line;
    getline(in, first_line);
    in.close();

    vector<string> split_first_line = split_on_whitespace(first_line);
    FileType file_type = UNKNOWN;
    // Fasta?
    if (first_line[0] == '>') {
      file_type = FASTA;
    }
    // GenBank?
    else if (first_line.find("LOCUS") != string::npos) {
      file_type = GENBANK;
    }
    // GFF?
    else if (first_line.find("##gff-version 3") != string::npos) {
      file_type = GFF3;
    }
    // BULL? Lines have three "words"
    else if (split_first_line.size() == 3) {
      file_type = BULL;
    }
    // The file was not identified and will most likely cause Breseq to fail.
    else if(file_type == UNKNOWN) {
      ERROR("Could not determine format of reference file: " + file_name);
    }
    //! Step 2: Load appropriate file
    
    switch (file_type) {
      case GENBANK:
      {
        flexgzfstream gbk_in(file_name.c_str(), ios_base::in);
        ASSERT(in.good(), "Could not open GenBank file: " +file_name);
        string line;
        bool eof_found = false;
        while (!gbk_in.eof() && getline(gbk_in,line))
        {
          if(GetWord(line) == "//")  {
            eof_found = true;  }
        }
        
        ASSERT(eof_found, file_name + "\nTHIS GENBANK FILE APPEARS TO BE INCOMPLETE.\nMAKE SURE YOU DOWNLOADED THE ENTIRE FILE.\nFILE NEEDS TO END WITH '//'.");
        
        ReadGenBank(file_name, genbank_field_for_seq_id);
      }break;
        
      case FASTA:
      {
        ReadFASTA(file_name);
      }break;
        
      case BULL:
      {
        ReadBull(file_name);
      }break;
        
      case GFF3:
      {
        ReadGFF(file_name);
      }break;
        
      default:
        WARN("Could not load the reference file: " +file_name);
    }
  }
  
  void cReferenceSequences::VerifySequenceFeatureMatch()
  {
    bool Error = false;
    stringstream ss;    
    for (vector<cAnnotatedSequence>::iterator itr= this->begin(); itr != this->end(); itr++) {
      cAnnotatedSequence& as = *itr;
      if (!as.get_sequence_length() || !as.m_sequence_loaded_from_file.size()) {
        ss << "No sequence found for reference: " << as.m_seq_id << endl;
        ss << endl;
        ss << "Make sure that there is a sequence present in each file you are loading" << endl;
        ss << "or load the sequence for this reference from a separate FASTA file." << endl;
        ss << "This error is commonly caused by using a GenBank file which only has features." << endl;
        Error = true;
      }
      else if ((uint32_t)as.m_length != as.get_sequence_length())  {
        ss << "Contradictory lengths given in feature file and sequence file for reference: " << as.m_seq_id << endl;
        ss << (uint32_t)as.m_length << "  VS  " << as.get_sequence_length() << " (Sequence Length)" << endl;
        Error = true;
      }
      
    }
    if (Error) ERROR(ss.str());
    if (this->empty()) ERROR("Reference files were not loaded");
  }

  // Warns about CDS features with out-of-frame lengths, consolidated into one message
  void cReferenceSequences::VerifyCDSLengthsAreValid()
  {
    vector<string> invalid_CDS_names;
    for (vector<cAnnotatedSequence>::iterator itr= this->begin(); itr != this->end(); itr++) {
      cAnnotatedSequence& as = *itr;
      
      for (cSequenceFeatureList::iterator itg = as.m_genes.begin(); itg != as.m_genes.end(); itg++ ) {
        cGeneFeature gf =  cGeneFeature(*(itg->get()));
        
        // Only check CDS features that do not have indeterminate ends
        if ((gf.type == "CDS") && (!gf.pseudogene) && (!gf.m_start_is_indeterminate) && (!gf.m_end_is_indeterminate) ) {
          string nt_seq = gf.get_nucleotide_sequence(as);
          if (nt_seq.size() % 3 != 0) {
            invalid_CDS_names.push_back(gf.get_locus_tag() + " (" + gf.name + ")");
          }
        }
      }
    }
    
    if (invalid_CDS_names.size()>0) {
      WARN("CDS feature(s) found with nucleotide length(s) that are not a multiple of 3:\n" + join(invalid_CDS_names, ", ") + "\n\nTranslations of mutations in these genes may be incorrect.\nIt is recommended that you fix these feature annotations in your reference file!\nAnother solution is to mark them as pseudogenes:\n  GenBank: add '/pseudo' as a new line within the CDS feature\n  GFF3: add 'Pseudo=true' to the semicolon-separated list at the end of the CDS line.");
    }
  }


// Fixes features that wrap around a circular genome and removes features that have invalid coords with a warning
// By "safe" we mean for circular genomes with problem features that need to be split
// 1) Considers locations that wrap around origin (when start > end)
// 2) Considers locations that extend past the end of the numbering wrapping around

void cReferenceSequences::VerifyFeatureLocations()
{
  // For every sequence
  for (vector<cAnnotatedSequence>::iterator its= this->begin(); its != this->end(); its++) {
    cAnnotatedSequence& as = *its;
    int32_t sequence_length = static_cast<int32_t>(as.get_sequence_length());
    
    // For every feature
    for (cSequenceFeatureList::iterator itf = as.m_features.begin(); itf != as.m_features.end(); ) {
      cSequenceFeature &gf =  *itf->get();
      
      // For every location
      list<cLocation> new_locations;
      bool only_valid_locations_found = true;
      bool locations_changed = false;
      
      for (cFeatureLocationList::iterator itl = gf.m_locations.begin(); itl != gf.m_locations.end(); itl++ ) {
        cFeatureLocation &gl =  *itl;
        
        // We need to check that the feature is not outside of the reference
        if (as.m_is_circular) {
          if ((gl.get_start_1() > sequence_length) && (gl.get_end_1() > sequence_length) ) {
            WARN("Invalid sequence feature ignored. Feature of type [" + gf.SafeGet("type") + "] with name [" + gf.SafeGet("name") + "] on sequence [" + as.m_seq_id + "] has coordinates (" + to_string(gl.get_start_1()) + "-" + to_string(gl.get_end_1()) + ") that are both outside of the circular sequence bounds (1-" + to_string(as.m_length) + ").");
            only_valid_locations_found = false;
            break;
          }
        } else {
          if ((gl.get_start_1() > sequence_length) || (gl.get_end_1() > sequence_length) ) {
            WARN("Invalid sequence feature ignored. Feature of type [" + gf.SafeGet("type") + "] with name [" + gf.SafeGet("name") + "] on sequence [" + as.m_seq_id + "] has coordinates (" + to_string(gl.get_start_1()) + "-" + to_string(gl.get_end_1()) + ") that extend outside of the sequence bounds on a reference that is not marked as circular (1-" + to_string(sequence_length) + ").");
            only_valid_locations_found = false;
            break;
          }
        }
        
        // This wraps around coords that are outside (past the end of) the sequence.
        // It will make the start greater than the end, so it gets handled in the next part.
        if (as.m_is_circular) {
          gl.set_end_1(gl.get_end_1() % as.get_sequence_length());
          gl.set_start_1(gl.get_start_1() % as.get_sequence_length());

          // Zero really means the end of the sequence
          if (gl.get_end_1() == 0) gl.set_end_1(as.get_sequence_length());
          if (gl.get_start_1() == 0) gl.set_start_1(as.get_sequence_length());
         }
        
        // Split locations that extend through the end of a circular chromosome
        // Also - if the topology of the reference is unknown, infer that it is circular if these features exist?
        if (gl.get_start_1() > gl.get_end_1()) {
          
          if (as.m_is_circular) {
            // extends around origin, add as two features
            // recall that end_1 < start_1
            
            list<cLocation> new_sub_locs;
            
            new_sub_locs.push_back(
                                   cLocation(
                                             1,
                                             gl.get_end_1(),
                                             gl.get_strand(),
                                             false,
                                             gl.end_is_indeterminate()
                                             )
                                   );
            
            
            new_sub_locs.push_back(
                                   cLocation(
                                             gl.get_start_1(),
                                             as.m_length,
                                             gl.get_strand(),
                                             gl.start_is_indeterminate(),
                                             false
                                             )
                                   );
            
            // reverse order if on the top strand!
            if (gl.get_strand() == 1) new_sub_locs.reverse();
            
            new_locations.insert( new_locations.end(), new_sub_locs.begin(), new_sub_locs.end() );
            locations_changed = true;
            continue;
            
          } else {
            // Not circular
            WARN("Invalid sequence feature ignored. Feature of type [" + gf.SafeGet("type") + "] with name [" + gf.SafeGet("name") + "] on sequence [" + as.m_seq_id + "]: Start coordinate (" + to_string<int32_t>(gl.get_start_1()) + ") must be less than or equal to end coordinate (" + to_string<int32_t>(gl.get_end_1()) + ") for feature that is not on a circular sequence.")
            only_valid_locations_found = false;
            break;
          }
          
        }
        
        
        // If we get here, we are just keeping the current location
        new_locations.push_back(gl);
      }
      
      // Deal with corrections/validating this feature's locations
      
      // Invalid locations found
      //   Erase feature and skip iterating to next feature
      if (!only_valid_locations_found) {
        itf = as.m_features.erase(itf);
        continue;
      }
      
      // Locations changed....
      if (locations_changed) {
        // Add back all locations so they get proper numbering and pointers back to the feature
        gf.m_locations.clear();
        for (list<cLocation>::iterator itl=new_locations.begin(); itl!=new_locations.end(); itl++) {
          gf.add_location(*itl);
        }
      }
      
      // Only increment if we get to here to allow for erasing the one we are on
      itf++;
      
    }
  }
}

  // Loads ISEScan CSV results file and adds mobile_element features named by family
  // existing IS elements are removed
  void cReferenceSequences::ReadISEScan(const string& isescan_csv_file_name)
  {
    // Remove existing repeat sequences
    // We may want to differentiate mobile_element versus repeat_region copies in a future breseq version
    size_t original_num_repeats = this->get_total_num_repeats();
    for (vector<cAnnotatedSequence>::iterator it_seq = this->begin(); it_seq != this->end(); it_seq++) {
    
      bool it_feature_iterate;
      
      for (list<cSequenceFeaturePtr>::iterator it_feature = it_seq->m_features.begin(); it_feature != it_seq->m_features.end(); )
      {
        it_feature_iterate = true;
        
        //The current feature we're looking at
        cSequenceFeature& feat = **it_feature;
      
        if (feat.is_repeat()) {
          it_feature = it_seq->m_features.erase(it_feature);
          it_feature_iterate = false;
        }
      
      //We just removed the current feature, do not iterate.
      if (it_feature_iterate) it_feature++;
      }
    }
    
    // We have to update feature lists for counting to work
    this->update_feature_lists();
    size_t removed_num_repeats = original_num_repeats - this->get_total_num_repeats();

    
    // Load and add new ones
    ifstream infile(isescan_csv_file_name.c_str());
    ASSERT(infile.good(), "Trouble opening file: " + isescan_csv_file_name);
    
    string header;
    getline(infile, header);
    ASSERT(header.size()>0, "Could not load CSV header line from: " + isescan_csv_file_name);
    vector<string> header_list = split(chomp(header), ",");
    
    size_t seq_id_column_index(string::npos);
    size_t family_column_index(string::npos);
    size_t cluster_column_index(string::npos);
    size_t start_1_column_index(string::npos);
    size_t end_1_column_index(string::npos);
    size_t strand_column_index(string::npos);
    size_t type_column_index(string::npos);

    for(size_t i=0; i<header_list.size(); i++) {
      string header_item = header_list[i];
      if (header_item == "seqID") {
        seq_id_column_index = i;
      } else if (header_item == "family") {
        family_column_index = i;
      } else if (header_item == "cluster") {
        cluster_column_index = i;
      } else if (header_item == "isBegin") {
        start_1_column_index = i;
      } else if (header_item == "isEnd") {
        end_1_column_index = i;
      } else if (header_item == "strand") {
        strand_column_index = i;
      } else if (header_item == "type") {
        type_column_index = i;
      }
    }
    
    ASSERT(seq_id_column_index != string::npos, "Could not find column \"seqID\".");
    ASSERT(family_column_index != string::npos, "Could not find column \"family\".");
    ASSERT(cluster_column_index != string::npos, "Could not find column \"cluster\".");
    ASSERT(start_1_column_index != string::npos, "Could not find column \"isBegin\".");
    ASSERT(end_1_column_index != string::npos, "Could not find column \"seqID\".");
    ASSERT(strand_column_index != string::npos, "Could not find column \"strand\".");
    ASSERT(type_column_index != string::npos, "Could not find column \"type\".");
    
    string line;
    while (getline(infile, line)) {
      vector<string> line_list = split(chomp(line), ",");
      
      string seq_id = line_list[seq_id_column_index];

      cSequenceFeaturePtr new_mobile_element(new cSequenceFeature);
      
      (*new_mobile_element)["type"] = "mobile_element";
      (*new_mobile_element)["name"] = line_list[cluster_column_index];

      // Mark partial as pseudo
      if (line_list[type_column_index] == "c") {
        (*new_mobile_element)["product"] = "Complete " + line_list[family_column_index] + " family IS element";
      } else {
        (*new_mobile_element)["product"] = "Partial " + line_list[family_column_index] + " family IS element";
        (*new_mobile_element).flag_pseudo();
      }
      

      int32_t start_1 = from_string<int32_t>(line_list[start_1_column_index]);
      int32_t end_1 = from_string<int32_t>(line_list[end_1_column_index]);
      int32_t strand = 0;
      
      // Added 2024-03-31
      // Sometimes the strand is not given, but we should be able to figure it out
      // from any transposase genes contained in the IS element
      if ( line_list[strand_column_index] == "") {
        
        // Iterate through features and look for those entirely within the IS element.
        int32_t feature_in_IS_strand = 0; // We set this to -1 or +1 when we find one
        cAnnotatedSequence& this_seq = (*this)[seq_id];
        for (list<cSequenceFeaturePtr>::iterator it_feature = this_seq.m_features.begin(); it_feature != this_seq.m_features.end(); it_feature++) {
          cSequenceFeature& feat = **it_feature;
          
          // Is this a hypothetical gene. Ignore!
          if (to_lower(feat.SafeGet("product")).find("hypothetical") != std::string::npos) {
            continue;
          }
          
          // Is the feature completely contained in the IS element?
          bool completely_contained = true;
          int8_t this_feature_strand = 0;
          for (cFeatureLocationList::iterator it_loc = feat.m_locations.begin(); it_loc != feat.m_locations.end(); it_loc++) {
            cFeatureLocation& loc = *it_loc;
            
            // Coords are within? We also add 50 bp on each side b/c sometimes it can extend outside a bit...
            if (! ((loc.get_start_1() >= start_1-50) && (loc.get_end_1() <= end_1+50)) ) {
              completely_contained = false;
              break;
            }
            
            // Grab strand
            if (this_feature_strand == 0) {
              this_feature_strand = loc.get_strand();
            } else if (this_feature_strand != loc.get_strand()) {
              // Feature has multiple strands... ignore it!
              completely_contained = false;
              break;
            }
            
          }
          
          // OK, save this strand after comparing it to any other features
          if (completely_contained) {
            
            if (feature_in_IS_strand == 0) {
              feature_in_IS_strand = this_feature_strand;
            } else if (feature_in_IS_strand != this_feature_strand) {
              // We found conflicting strands!!
              feature_in_IS_strand = 0;
              break;
            }
            
          }
        }
        
        // Did we find a strand from a feature? Use it.
        if (feature_in_IS_strand != 0) {
          strand = feature_in_IS_strand;
        }
        
      } else if (line_list[strand_column_index] == "-") {
        strand = -1;
      } else if (line_list[strand_column_index] == "+") {
        strand = +1;
      } else { // default to plus strand
        strand = +1;
      }
      
      cLocation is_location(start_1, end_1, strand);
      (*new_mobile_element).add_location(is_location);
      
      // We have a problem, no strand could be predicted.
      //if (strand == 0) {
      //  WARN("Could not determine strand of ISEScan result line:\n" + line + "\nIt will not be added to the reference sequence.");
      //  continue;
      //}
      
      // transfer to GFF
      (*new_mobile_element)["phase"] = "0";
      (*new_mobile_element)["source"] = "isescan";
      if ((*new_mobile_element).SafeGet("locus_tag") != "") {
        (*new_mobile_element).m_gff_attributes["ID"] = make_vector<string>((*new_mobile_element)["locus_tag"]);
        (*new_mobile_element).m_gff_attributes["locus_tag"] = make_vector<string>((*new_mobile_element)["locus_tag"]);
      }
      if ((*new_mobile_element).SafeGet("product") != "")
        (*new_mobile_element).m_gff_attributes["Note"] = make_vector<string>((*new_mobile_element)["product"]);
      if ((*new_mobile_element).SafeGet("accession") != "")
        (*new_mobile_element).m_gff_attributes["Alias"] = make_vector<string>((*new_mobile_element)["accession"]);
      if ((*new_mobile_element).SafeGet("name") != "")
        (*new_mobile_element).m_gff_attributes["Name"] = make_vector<string>((*new_mobile_element)["name"]);
      
      (*this)[seq_id].m_features.push_back(new_mobile_element);
    }
    
    // Do some post-processing for safety's sake
    
    // Make certain feature items safe for GenomeDiff and HTML output operations
    // that divide them into lists, add intergenic, or multiple-item separators etc.
    this->make_feature_strings_safe();
    
    // Finally, update feature lists
    this->update_feature_lists();
    
    uint32_t added_num_repeats = this->get_total_num_repeats() - (original_num_repeats - removed_num_repeats);

    cout << "Number of repeat_region and mobile_element features removed: " << to_string(removed_num_repeats) << endl;
    cout << "Number of mobile_element features added:                     " << to_string(added_num_repeats) << endl;
  }


  void cReferenceSequences::ReadFASTA(const string &file_name) {
    
    cFastaFile ff(file_name, ios_base::in);
    cFastaSequence on_seq;

    uint32_t on_seq_id = this->size();

    while ( ff.read_sequence(on_seq) ) {
      
      on_seq.set_name(safe_seq_id_name(on_seq.get_name()));
      
      // @JEB sorting the input files by type seems like a better way of doing this,
      //    but we can't do it just by looking at file name endings...
      //
      // If we have a dummy sequence id from loading a BULL feature file before a FASTA,
      // then fill it in and update the index
      if (m_seq_id_to_index.count(BULL_DUMMY_SEQ_ID)) {
        uint32_t seq_index = this->m_seq_id_to_index[BULL_DUMMY_SEQ_ID];
        this->m_seq_id_to_index.erase(BULL_DUMMY_SEQ_ID);
        (*this)[seq_index].m_seq_id = on_seq.get_name();
        m_seq_id_to_index[(*this)[seq_index].m_seq_id] = seq_index;       
      }
      else {
        this->add_seq(on_seq.get_name(), file_name);
      }
            
      // copy the info over (could define an assignment operator...)
      cAnnotatedSequence& this_seq = (*this)[on_seq.get_name()];
      this_seq.m_fasta_sequence = on_seq;
      this_seq.m_seq_id = on_seq.get_name();
      this_seq.m_description = on_seq.get_description();
      this_seq.m_length = on_seq.get_sequence_length();
      this_seq.set_file_format("FASTA");
      this_seq.set_sequence_loaded_from_file(file_name);
    }
  }
    
  void cReferenceSequences::ReadFASTA(cFastaFile& ff) 
  {
    cFastaSequence on_seq;

    while ( ff.read_sequence(on_seq) ) {
      
      on_seq.set_name(safe_seq_id_name(on_seq.get_name()));

      this->add_seq(on_seq.get_name(), ff.m_file_name);
      cAnnotatedSequence& this_seq = (*this)[on_seq.get_name()];
      this_seq.m_fasta_sequence = on_seq;
      this_seq.m_seq_id = on_seq.get_name();
      this_seq.m_length = on_seq.get_sequence_length();
      this_seq.set_file_format("FASTA");
      this_seq.set_sequence_loaded_from_file(ff.m_file_name);
    }

  }

  void cReferenceSequences::WriteFASTA(const std::string &file_name) {
        
    cFastaFile ff(file_name, ios_base::out);
    for(vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {
      if(it_as->m_length)ff.write_sequence(it_as->m_fasta_sequence);
    }
  }

  void cReferenceSequences::WriteFASTA(cFastaFile& ff) {
    
    for(vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {
      if(it_as->m_length)ff.write_sequence(it_as->m_fasta_sequence);
    }
  }

  /*! ReadGFF abides by the following format:
   *  http://www.sequenceontology.org/gff3.shtml 
   */
  void cReferenceSequences::ReadGFF(const string& file_name)
  {
    cFastaFile in(file_name.c_str(), ios_base::in);
    ASSERT(!in.fail(), "Could not open GFF file: " + file_name);
    //! Step 1: Header //! cFastaFile removes first line, so no header...
    string line;
    map<string, vector<cSequenceFeature*> > id_features_table; 
    // 'region' features starting at base 1, per sequence, in file order (see the end of this function)
    map<string, vector<cSequenceFeaturePtr> > regions_starting_at_1;
    while (!in.eof() && getline(in,line)) {
      cSequenceFeaturePtr fp(new cSequenceFeature);
      cSequenceFeature& feature = *fp;
      
      RemoveLeadingTrailingWhitespace(line);

  //! Step 2: Check for GFF Tags, reads FASTA from here.
      // We are concerned about a couple of ## GFF tags
      if (line[0] == '#') {
        if (line.find("##species") != string::npos) {
          //TODO @GRC
          continue;
        }
        else if (line.find("##sequence-region") == 0) {
          // Line of form ##sequence-region seqid start end
          stringstream ls(line);
          string x, seq_id, start, end;
          ls >> x >> seq_id >> start >> end;
          
          // @JEB 2021-04-28 #262
          // PGP files are apparently sometimes missing seqid
          // Solution: bail if we did not find all three items
          // (In this case 'end' will be empty)
          // This is OK b/c sequence is created when features are encountered
          // as long as the first feature is a
          
          if (end == "") continue;
      
          seq_id = safe_seq_id_name(seq_id);
          this->add_seq(seq_id, file_name);
          (*this)[seq_id].m_length = from_string<uint32_t>(end);
          continue;
        }
        else if (line.find("##original-file-name") == 0) {
          // Line of form ##original-file-name seq_id file_name
          stringstream ls(line);
          string x, seq_id, original_file_name;
          ls >> x >> seq_id >> original_file_name;
          seq_id = safe_seq_id_name(seq_id);
          this->add_seq(seq_id, file_name);
          this->m_seq_id_to_original_file_name[seq_id] = original_file_name;
          continue;
        }
        // Find embedded fasta file
        else if (line.find("##FASTA") == 0) {
          /* Things admittedly get a bit hairy right here, you have to
            take the next line (The one with ">XXXXXX") and set it as the
            current line for cFastaFile, after you've read the fasta you
            can exit the function since nothing should exist after.
            */
          getline(in,line);
          in.set_current_line(line);
          this->ReadFASTA(in);
          continue;
        } 
        else if (line.find("##DNA") == 0) {
          
          /* Alternative way of specifying DNA sequence
           used by Geneious exporter, for example
           
           ##DNA seq_id
           ##AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTG
           ##TGGATTAAAAAAAGAGTGTCTGATAGCAGCTTCTGAACTG
           ...
           ##end-DNA
           
           */
          string seq_id = line.substr(5);
          RemoveLeadingTrailingWhitespace(seq_id);
          if (!m_seq_id_to_index.count(seq_id))
            this->add_seq(seq_id, file_name);
                 
          cAnnotatedSequence& this_seq = (*this)[seq_id];
          this_seq.m_fasta_sequence.set_sequence("");
          this_seq.m_fasta_sequence.set_name(seq_id);
          
          getline(in,line);
          RemoveLeadingTrailingWhitespace(line);
          
          string nucleotide_sequence;
          
          while (!in.eof() && (line.find("##end-DNA") != 0)) {

            ASSERT(line.find("##") == 0, "Expected beginning ## and sequence line, but found:\n" + line); 
            string add_seq = line.substr(2);
            RemoveLeadingWhitespace(add_seq);
            nucleotide_sequence += add_seq;
            getline(in,line);
            RemoveLeadingTrailingWhitespace(line);
          }
          this_seq.m_fasta_sequence.set_sequence(nucleotide_sequence);
          this_seq.m_length = this_seq.m_fasta_sequence.get_sequence_length();
          this_seq.set_file_format("GFF");
          this_seq.set_sequence_loaded_from_file(file_name);

          continue;
        } else {
          continue;
        }
      }
  /*! Step 3: Split line on tabs("\t") until last column, grab last column until endl("\n"),
      the default for getline(). !*/
      
      string seq_id;      
      vector<string> split_line = split(line, "\t");
      ASSERT( (split_line.size() == 8) || (split_line.size() == 9), "Expected 8 or 9 tab-delimited columns for line:\n"+line );
      
      // Handle columns up to the last one, "attributes"
      // Column 1: "seqid"
      // Made safe like the ##sequence-region and FASTA names, or a feature row naming a
      // contig the file spells unsafely registers a second contig with no sequence.
      seq_id = safe_seq_id_name(split_line[0]);
      // Column 2: "source"
      feature["source"] = split_line[1];
      // Column 3: "type"
      feature["type"] = split_line[2];
      // Column 4: "start"
      int32_t start = from_string<int32_t>(split_line[3]);
      // Column 5: "end"
      int32_t end = from_string<int32_t>(split_line[4]);
      // Column 6: "score"
      feature["score"] = split_line[5];
      // Column 7: "strand"
      string strand_s = split_line[6];
      int8_t strand(0);
      if (strand_s == "+")
        strand = 1;
      else if (strand_s == "-")
        strand = -1;
      
      // Column 8: "phase"
      feature["phase"] = split_line[7];
      // Column 9: "attributes"
      // Handle parsing the attributes
      
      // Be robust to this column not exising
      if (split_line.size()>=9) {
        vector<string> attributes = split(split_line[8], ";");

        //Split attribute's key and value by "="
        for (vector<string>::iterator itr = attributes.begin(); itr != attributes.end(); itr++) {
          string& attribute = *itr;
          // Remove whitespace that can exist after/before semicolon!
          attribute = cString(attribute).trim_ends_of(' ');
          vector<string> key_value = split(attribute,"=");
          string& key = key_value.front();
          string& value = key_value.back();
        //! Case 2: Multiple values for given key, split by ","
          feature.m_gff_attributes[key] = split(value, ",");
          // unescape special characters after splitting
          for (uint32_t i=0; i<feature.m_gff_attributes[key].size(); i++)  {
            feature.m_gff_attributes[key][i] = GFF3UnescapeString(feature.m_gff_attributes[key][i]);
          }
        }
      }
      
      
      // Load certain information into the main hash, so breseq knows to use it
      

      // "accession" loaded from fields with preference: (accession > locus_tag > ID > Alias)
      if (feature.m_gff_attributes.count("accession"))
        feature["accession"] = join(feature.m_gff_attributes["accession"], ",");
      else if (feature.m_gff_attributes.count("locus_tag"))
        feature["accession"] = join(feature.m_gff_attributes["locus_tag"], ",");
      else if (feature.m_gff_attributes.count("ID"))
        feature["accession"] = join(feature.m_gff_attributes["ID"], ",");
      else if (feature.m_gff_attributes.count("Alias"))
        feature["accession"] = join(feature.m_gff_attributes["Alias"], ",");
  
      // "name" loaded from fields with preference Set the name using fields: (Name > gene > feature["accession"])
      if (feature.m_gff_attributes.count("Name"))
        feature["name"] = join(feature.m_gff_attributes["Name"], ",");
      else if (feature.m_gff_attributes.count("gene"))
        feature["name"] = join(feature.m_gff_attributes["gene"], ",");
      else
        feature["name"] = feature["accession"];

      
      // "product" loaded from fields with preference: (product > Note > name)
      if (feature.m_gff_attributes.count("product"))
        feature["product"] = join(feature.m_gff_attributes["product"], ",");
      else if (feature.m_gff_attributes.count("Note"))
        feature["product"] = join(feature.m_gff_attributes["Note"], ",");
      else
        feature["product"] = feature["name"];
      
      // fCDS type indicates CDS that is pseudo => internally store as CDS with pseudo flag set
      if (feature["type"] == "fCDS") {
        //feature.m_pseudo = true; set by following code...
        feature.m_gff_attributes["Pseudo"] = make_vector<string>("true");
        feature["type"] = "CDS";
      }
      if (feature.m_gff_attributes.count("Pseudo")) {
         feature.m_pseudo = from_string<bool>(feature.m_gff_attributes["Pseudo"][0]);
       } else if (feature.m_gff_attributes.count("pseudo")) {
         feature.m_pseudo = from_string<bool>(feature.m_gff_attributes["pseudo"][0]);
       }
      
      // Load translation table over to the gene
      if (feature.m_gff_attributes.count("transl_table"))
        feature["transl_table"] = feature.m_gff_attributes["transl_table"][0];

      // Load indeterminate start/end coordinates according to out custom fields.
      bool start_is_indeterminate = false;
      bool end_is_indeterminate = false;
      if (feature.m_gff_attributes.count("indeterminate_coordinate")) {
        for (vector<string>::iterator it=feature.m_gff_attributes["indeterminate_coordinate"].begin(); it!=feature.m_gff_attributes["indeterminate_coordinate"].end(); it++) {
          if (*it == "start")
            start_is_indeterminate = true;
          else if (*it == "end")
            end_is_indeterminate = true;
        }
        // Erase this property because it will be added back
        feature.m_gff_attributes.erase("indeterminate_coordinate");
      }
      
      //! Step 4: Determine if sequence already exists (find or create if not found)
      this->add_seq(seq_id, file_name);
      
      // It's possible we created an empty sequence, we need to update its length here based on features that have this info.
      // Otherwise these features will be out of range in the next check...
      // Use m_length here instead of get_sequence_length b/c the latter looks at the nucleotide sequence and we don't have it yet
      if ((*this)[seq_id].m_length == 0) {
        if ( (feature["type"] == "region") || (feature["type"] == "source") ) {
          (*this)[seq_id].m_length = end;
        }
      }
      
      feature.add_location(cLocation(start, end, strand, start_is_indeterminate, end_is_indeterminate));
      
      
      // If this is a landmark "region" corresponding to the entire chromosome grab extra information
      if ((feature["type"] == "region") && (feature.m_locations.front().get_start_1() == 1) && (feature.m_locations.front().get_end_1() == (*this)[seq_id].m_length)) {
        if (feature.m_gff_attributes.count("Is_circular"))
          (*this)[seq_id].m_is_circular = (feature.m_gff_attributes["Is_circular"][0] == "true");

        if (feature.m_gff_attributes.count("Note"))
          (*this)[seq_id].m_description = feature.m_gff_attributes["Note"][0];
      }

      // Add feature / determine if it needs to be added as an additional region of a previous feature.
      // In this case, look for a sort_index field to properly add it
      if (feature.m_gff_attributes.count("ID")) {
        string id = feature.m_gff_attributes["ID"][0];
        
        bool is_sub_location = false;
        
        if (id_features_table.count(id))  {
          vector<cSequenceFeature*> features = id_features_table[id];
          
          //Search to see if 'type' matches also.
          for (uint32_t i = 0; i < features.size();  ++i) {
            if ((*features[i])["type"] == feature["type"]) {
              
              //Update cLocation to include this sublocation (or all sublocaitons for split across origin case)
              for(cFeatureLocationList::iterator it_add_r=feature.m_locations.begin(); it_add_r!=feature.m_locations.end(); it_add_r++) {
                features[i]->add_location(*it_add_r);
              }
              is_sub_location = true;
              break;
            }
          }
        }
        
        if (is_sub_location) {
          continue; //Don't add to feature lists.
        } else {
          id_features_table[id].push_back(&feature);
        }

      }

      (*this)[seq_id].m_features.push_back(fp);
      (*this)[seq_id].set_features_loaded_from_file(file_name, true); // features may be spread across multiple files

      if ((feature["type"] == "region") && (feature.m_locations.front().get_start_1() == 1))
        regions_starting_at_1[seq_id].push_back(fp);
    }

    // A landmark 'region' that does not end at the sequence's end.
    //
    // The topology of a GFF3 sequence is read from the Is_circular attribute of its landmark
    // 'region', which is recognized above only when it spans exactly 1..length. A region that
    // ends short of (or past) the sequence -- e.g. one left behind when bases were appended to the
    // end of the sequence by an editing tool -- was silently not the landmark, so a circular
    // chromosome was read as linear and the junction across its origin was reported as new.
    // The length is checked here, after any embedded FASTA has set it, and such a region is taken
    // as the landmark anyway, with a warning, and stretched (with a 'source' feature that matches
    // it) to the sequence's end, so that everything written from it is consistent.
    for (map<string, vector<cSequenceFeaturePtr> >::iterator it = regions_starting_at_1.begin(); it != regions_starting_at_1.end(); it++) {
      cAnnotatedSequence& this_seq = (*this)[it->first];
      const int32_t seq_length = static_cast<int32_t>(this_seq.m_length);
      if (seq_length == 0) continue;

      bool has_exact_landmark = false;
      for (vector<cSequenceFeaturePtr>::iterator r = it->second.begin(); r != it->second.end(); r++) {
        if ((*r)->m_locations.front().get_end_1() == seq_length) { has_exact_landmark = true; break; }
      }
      if (has_exact_landmark) continue;

      cSequenceFeature& landmark = *(it->second.front());
      const int32_t stale_end = landmark.m_locations.front().get_end_1();

      WARN("In GFF3 file: " + file_name + "\nThe 'region' feature for sequence [" + it->first + "] ends at position " + to_string<int32_t>(stale_end)
           + ", but the sequence is " + to_string<int32_t>(seq_length) + " bases long.\nIt is used as the region describing the whole sequence"
           + (landmark.m_gff_attributes.count("Is_circular") ? " (Is_circular=" + landmark.m_gff_attributes["Is_circular"][0] + ")" : "")
           + " and extended to end at position " + to_string<int32_t>(seq_length) + ".");

      for (cSequenceFeatureList::iterator f = this_seq.m_features.begin(); f != this_seq.m_features.end(); f++) {
        if (!(*f)->is_source()) continue;
        cFeatureLocation& loc = (*f)->m_locations.front();
        if ((loc.get_start_1() == 1) && (loc.get_end_1() == stale_end))
          loc.set_end_1(seq_length);
      }

      if (landmark.m_gff_attributes.count("Is_circular"))
        this_seq.m_is_circular = (landmark.m_gff_attributes["Is_circular"][0] == "true");
    }
  }
  
  
/*! WriteGFF abides by the following format:
  http://www.sequenceontology.org/gff3.shtml 
    Parent-child relationships are not encoded,
    Instead the "discontinuous feature" rules are used.
    Note: This puts pieces of CDS for a spliced gene out of position order
!*/
void cReferenceSequences::WriteGFF( const string &file_name, bool no_sequence) {

  cFastaFile out(file_name.c_str(), ios_base::out);

  ASSERT(!out.fail(), "Failed to open file " + file_name);
    
  //! Step 1: Header
  out << "##gff-version 3" << endl;

  for (vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {
    if(it_as->m_length)out << "##sequence-region" << "\t" << it_as->m_seq_id << "\t" << "1" << "\t" << it_as->m_length << endl;
  }
  
  for (vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {
    if(it_as->m_length)out << "##original-file-name" << "\t" << it_as->m_seq_id << "\t" << it_as->m_file_name << endl;
  }

  // Distinct features must be written with distinct IDs. ReadGFF() joins every line with the same
  // ID and type, in any sequence of the file, into ONE feature with several pieces: that is how
  // the pieces of a join() (or of a gene across a circular origin) come back together. But a
  // GenBank feature's ID is its locus_tag, and GenBank gives one locus_tag to records that are
  // separate features: dnaX's tau CDS and its ribosomal-slippage gamma CDS, or a pseudogene's
  // full-length CDS and its fragments. A round trip through reference.gff3 merged those into one
  // "gene" whose pieces overlap, and annotated a SNP in gamma as codon 1072 of tau.
  //
  // So a later feature whose (ID, type) is already taken is written as ID_2, ID_3, ... (a name
  // nothing else uses). Its locus tag reads back unchanged from its locus_tag attribute, which
  // ReadGFF() prefers over the ID; a feature from GenBank always has one, and one is added here
  // for any other renamed feature. The first such feature, and every feature with an ID of its
  // own, keeps its ID.
  map<const cSequenceFeature*, string> renamed_ids;
  {
    set<string> used_ids;
    for (vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {
      for (cSequenceFeatureList::iterator it = it_as->m_features.begin(); it != it_as->m_features.end(); it++) {
        if ((**it).m_gff_attributes.count("ID") && (**it).m_gff_attributes["ID"].size())
          used_ids.insert((**it).m_gff_attributes["ID"][0]);
      }
    }
    set<pair<string,string> > taken_id_types;
    for (vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {
      for (cSequenceFeatureList::iterator it = it_as->m_features.begin(); it != it_as->m_features.end(); it++) {
        cSequenceFeature& feat = **it;
        if (!feat.m_gff_attributes.count("ID") || !feat.m_gff_attributes["ID"].size())
          continue;
        const string& id = feat.m_gff_attributes["ID"][0];
        if (taken_id_types.insert(make_pair(id, feat["type"])).second)
          continue;
        uint32_t n = 2;
        while (used_ids.count(id + "_" + to_string(n))) n++;
        string new_id = id + "_" + to_string(n);
        used_ids.insert(new_id);
        taken_id_types.insert(make_pair(new_id, feat["type"]));
        renamed_ids[&feat] = new_id;
      }
    }
  }

  //! Step 2: Features
  for (vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {

    // A sequence read from FASTA has no 'region' feature, and that feature is the only place GFF3
    // records topology. A circular one (it can only have become circular after it was read, by a
    // #=TOPOLOGY line) needs the landmark region written for it, or the file reads back linear.
    if (it_as->m_is_circular && it_as->m_length) {
      bool has_region = false;
      for (cSequenceFeatureList::iterator it = it_as->m_features.begin(); it != it_as->m_features.end(); it++) {
        if ((**it)["type"] == "region") { has_region = true; break; }
      }
      if (!has_region) {
        out << it_as->m_seq_id << "\t.\tregion\t1\t" << it_as->m_length << "\t.\t+\t.\tIs_circular=true" << endl;
      }
    }

    for (cSequenceFeatureList::iterator it = it_as->m_features.begin(); it != it_as->m_features.end(); it++) {
      cSequenceFeature& feat = **it;

      // The 'region' feature's Is_circular attribute is filled in when the sequence is read, but
      // m_is_circular is what the rest of the code uses and it can change afterwards (a
      // #=TOPOLOGY line applied by gdtools APPLY). Write what is true now, or the GFF3 says linear
      // for a sequence the GenBank output of the same object calls circular.
      if (feat["type"] == "region") {
        if (feat.m_gff_attributes.count("Is_circular") || it_as->m_is_circular) {
          feat.m_gff_attributes["Is_circular"] = make_vector<string>(it_as->m_is_circular ? "true" : "false");
        }
      }

      enum {SEQID = 0, SOURCE, TYPE, START_1, END_1, SCORE, STRAND, PHASE, ATTRIBUTES};
      vector<string> columns(9, ".");

      columns[SEQID] = it_as->m_seq_id;
      if (feat.count("source")) columns[SOURCE] = feat["source"];
      if (feat.count("type"))   columns[TYPE] = feat["type"];
      
      //pseudogene written as fCDS = fragment CDS
      if ((feat["type"] == "CDS") && (feat.m_pseudo)) {
        columns[TYPE] = "fCDS";
      }
      
      //Note: Will add start_1 and end_1 and strand  below.
      if (feat.count("score"))  columns[SCORE] = feat["score"];
      if (feat.count("phase"))  columns[PHASE] = feat["phase"];

      //Attributes
      map<string,vector<string> > gff_attributes = feat.m_gff_attributes;
      if (renamed_ids.count(&feat)) {
        // A distinct feature whose ID was already taken (see above): keep its locus tag explicitly
        if (!gff_attributes.count("locus_tag") && (feat.SafeGet("accession") != ""))
          gff_attributes["locus_tag"] = make_vector<string>(feat["accession"]);
        gff_attributes["ID"] = make_vector<string>(renamed_ids[&feat]);
      }
      vector<string> attributes;
      map<string,vector<string> >::const_iterator itr;
      for (itr = gff_attributes.begin(); itr != gff_attributes.end(); itr++) {
        const string& key = itr->first;
        const vector<string>& values = itr->second;
        
        vector<string> s;
        for (vector<string>::const_iterator it = values.begin(); it != values.end(); it++) {
          s.push_back(GFF3EscapeString(*it));
        }
        
        if(s.size())attributes.push_back(key + "=" + join(s, ","));
      }
      string attributes_column = join(attributes, ";");

      for (cFeatureLocationList::const_iterator it = feat.m_locations.begin(); it != feat.m_locations.end(); it++ ) {
        
        const cFeatureLocation& region = *it;
        columns[START_1] = to_string(region.get_start_1());
        columns[END_1]   = to_string(region.get_end_1());
        columns[STRAND]  = (region.get_strand() == 1) ? "+" : "-";

        // Overly complicated way of writing out indeterminacy
        columns[ATTRIBUTES] = attributes_column;
        if (region.start_is_indeterminate() || region.end_is_indeterminate()) {
          columns[ATTRIBUTES] += (!attributes_column.empty() ? ";" : "");
          columns[ATTRIBUTES] += "indeterminate_coordinate=";
        }                          
        if (region.start_is_indeterminate())
          columns[ATTRIBUTES] += "start";  
        if (region.start_is_indeterminate() && region.end_is_indeterminate())
          columns[ATTRIBUTES] += ","; 
        if (region.end_is_indeterminate())
          columns[ATTRIBUTES] += "end";
        
        out << join(columns, "\t") << '\n';
      }


    }
  }
  
  if (!no_sequence) {
    //! Step 3: Fasta, one command writes out all sequences
    out << "##FASTA" << endl;
    this->WriteFASTA(out);
  }
  
  out.close();
}

  
  
// This only outputs the features. No sequence!
void cReferenceSequences::WriteCSV(const string &file_name) {
  ofstream out(file_name.c_str());
  out << join(make_vector<string>("seq_id")("start")("end")("strand")("feat_id")("feat_type")("gene")("desc"), ",") << endl;
  enum {SEQ_ID = 0, START_1, END_1, STRAND, FEAT_ID, FEAT_TYPE, GENE, DESCRIPTION, NUM_COLS};

  // iterate through sequences
  for (vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as < this->end(); it_as++) {
    
    // iterate through features
    for (cSequenceFeatureList::iterator it = it_as->m_features.begin(); it != it_as->m_features.end(); it++) {
      cSequenceFeature& feat = **it;
      
      vector<string> columns(NUM_COLS, "");
      
      columns[SEQ_ID] = double_quote(it_as->m_seq_id);
      if (feat.count("accession"))   columns[FEAT_ID] = double_quote(feat["accession"]);
      if (feat.count("type"))   columns[FEAT_TYPE] = double_quote(feat["type"]);
      if (feat.m_pseudo && (columns[FEAT_TYPE] == "CDS")) {
        columns[FEAT_TYPE] = "fCDS";
      }
      if (feat.count("name"))   columns[GENE] = double_quote(feat["name"]);
      if (feat.count("product"))   columns[DESCRIPTION] =  double_quote(feat["product"]);
      
      //Note: Adds start_1 and end_1 below.
      
      //Attributes
      for (cFeatureLocationList::const_iterator it = feat.m_locations.begin(); it != feat.m_locations.end(); it++ ) {
        
        const cFeatureLocation& region = *it;

        columns[START_1] = to_string(region.get_start_1());
        columns[END_1]   = to_string(region.get_end_1());
        columns[STRAND] = (region.get_strand() == 1) ? "1" : "-1";

        out << join(columns, ",") << endl;
      }
    }
  }
}

// Consume the lines following a GenBank CONTIG (assembly join) line, stopping at
// either an ORIGIN block or the "//" record terminator.
//
// A CONTIG line does NOT by itself mean the record carries no sequence. NCBI's
// RefSeq "CON" division records for complete genomes -- which is what you get from
// the assembly FTP site as <assembly>_genomic.gbff.gz -- contain a CONTIG join
// AND a full ORIGIN nucleotide sequence. Treating CONTIG as "no sequence" and
// skipping to the end of the record silently discarded the sequence of every such
// reference, which then failed later with a confusing "No sequence found for
// reference" error.
//
// Returns true if an ORIGIN line was found, leaving the stream positioned on the
// first sequence line so ReadGenBankFileSequence() can take over; returns false
// if the record ended first (a genuine sequence-less CONTIG record), having
// consumed the terminator so any following records stay aligned.
static bool skip_contig_to_origin_or_record_end(istream& in) {
  string line;
  while (!in.eof()) {
    breseq::getline(in, line);
    string first_word = GetWord(line);
    if (first_word == "ORIGIN") return true;
    if (first_word == "//") return false;
  }
  return false;
}

void cReferenceSequences::ReadGenBank(const string& in_file_name, const string& genbank_field_for_seq_id) {

  flexgzfstream in(in_file_name.c_str(), ios_base::in);
  ASSERT(!in.fail(), "Could not open GenBank file: " + in_file_name);

  string header_terminator;
  while (ReadGenBankFileHeader(in, in_file_name, genbank_field_for_seq_id, header_terminator)) {

    cAnnotatedSequence& this_seq = this->back();

    // Add a 'region' feature for GFF3 output. Only add it once per sequence:
    // when a sequence-donor GenBank is merged into a seq_id already annotated
    // from a separate features file, we must not append a duplicate 'region'.
    cSequenceFeaturePtr f;
    for(cSequenceFeatureList::iterator it = this_seq.m_features.begin(); it != this_seq.m_features.end(); it++) {
      if ((**it)["type"] == "region") { f = *it; break; }
    }
    if (f.get() == NULL) {
      f = cSequenceFeaturePtr(new cSequenceFeature);
      (*f)["type"] = "region";

      //f->add_location(cLocation(1, this_seq.m_length, 1));

      if (this_seq.m_is_circular)
        f->m_gff_attributes["Is_circular"].push_back("true");
      else
        f->m_gff_attributes["Is_circular"].push_back("false");

      f->m_gff_attributes["Note"].push_back(this_seq.m_description);
      this_seq.m_features.push_back(f);
    }

    // FEATURES and ORIGIN are both optional in the GenBank flat-file grammar.
    // Route the section readers based on which top-level keyword ended the header,
    // then on which keyword ended the FEATURES table (if present). Each reader
    // consumes its own terminator line, so the stream is left positioned just after it.
    string section_terminator = header_terminator;
    if (header_terminator == "FEATURES") {
      string features_terminator;
      ReadGenBankFileSequenceFeatures(in, this_seq, features_terminator);
      // Only this file supplied features -> mark the features flag for it.
      this_seq.set_features_loaded_from_file(in_file_name);
      section_terminator = features_terminator;
    }

    if (section_terminator == "ORIGIN") {
      ReadGenBankFileSequence(in, this_seq);
    } else if (section_terminator == "CONTIG") {
      // A CONTIG join may still be followed by an ORIGIN block holding the actual
      // sequence (NCBI RefSeq "CON" records for complete genomes are like this).
      if (skip_contig_to_origin_or_record_end(in)) {
        ReadGenBankFileSequence(in, this_seq);
      }
    }
    // section_terminator == "//" or "" (EOF): no sequence; terminator already consumed.

    this_seq.set_file_format("GenBank");

    uint32_t sequence_length_SEQUENCE = this_seq.m_fasta_sequence.get_sequence_length();

    // Only mark the sequence as loaded from this file if this record actually
    // supplied it. This lets a features-only GenBank and a sequence-only GenBank
    // (matching seq_id) be merged, matching the GenBank-features + FASTA-sequence mode.
    if (sequence_length_SEQUENCE > 0) {
      this_seq.set_sequence_loaded_from_file(in_file_name);
    }

    // Re-add possibly corrected 'region' feature location
    if (sequence_length_SEQUENCE > 0) {
      f->m_locations.clear();
      f->add_location(cLocation(1, sequence_length_SEQUENCE, 1));
    }
  }
}


bool cReferenceSequences::ReadGenBankFileHeader(istream& in, const string& file_name, const string& genbank_field_for_seq_id, string& out_header_terminator) {

  // All files have a LOCUS line
  // The sequence ID is assigned with this order of preference LOCUS > ACCESSION > VERSION
  // Some files may not have a VERSION or ACCESSION line.
  // The length may not correctly parse from the LOCUS line => allow fallback to 'source' annotation

  // Which top-level keyword ended the header. FEATURES and ORIGIN are both optional,
  // so the header ends at whichever of FEATURES/ORIGIN/CONTIG/"//" appears first.
  // An empty string means the loop reached EOF without any of these.
  out_header_terminator = "";

  //std::cout << "header" << std::endl;
  string line;
  string first_locus_line;
  
  bool found_LOCUS_line = false;
  bool found_ACCESSION_line = false;
  bool found_VERSION_line = false;
  
  // We'll decide between using these three as the seq_id depending on option
  string locus_seq_id;
  string accession_seq_id;
  string version_seq_id;
  
  uint32_t sequence_length = 0;
  bool sequence_is_circular = false;
  string sequence_description("No description provided");
  
  vector<string> genbank_raw_header_lines;
  while (!in.eof()) {
    breseq::getline(in, line);
    
    string saved_line = line;
    string first_word = GetWord(line);
    RemoveLeadingTrailingWhitespace(line);
    
    // This is the first line
    if (first_word == "LOCUS") {

      // Should only be one line like this per record!
      ASSERT_NO_BACKTRACE(!found_LOCUS_line, "Multiple LOCUS lines found in a single GenBank record.\nFirst LOCUS line:" + first_locus_line + "\nSecond LOCUS line:\n" + saved_line + "\nReference File: " + file_name);
      found_LOCUS_line = true;
      first_locus_line = saved_line;
      
      // Example lines
      //
      // From Genbank download:
      // LOCUS       EB03                 4629813 bp    DNA     circular BCT 13-APR-2007
      //
      // From prokka:
      // LOCUS gi_99999999_gb_AE000000.1_2150000 bp DNA linear 15-JUN-2020
      
      string w;
      w = GetWord(line);
      locus_seq_id = safe_seq_id_name(w);
      
      // Allow the circular/linear and "[length] bp" to be any of the remaining words
      
      vector<string> word_list;
      word_list.push_back(w);
      w = GetWord(line);
      while (w.length()>0) {
        word_list.push_back(w);
        w = GetWord(line);
      }
      
      for(size_t i=0; i<word_list.size(); i++) {
        if (to_lower(word_list[i]) == "circular") {
          sequence_is_circular = true;
        } else if (word_list[i] == "bp") {
          int32_t temp_sequence_length(0);
          if (is_integer(word_list[i-1], temp_sequence_length)) {
            sequence_length = static_cast<uint32_t>(temp_sequence_length);
          }
        }
      }

      if (sequence_length==0) {
        WARN("Nonnumeric or missing sequence length in GenBank record LOCUS line:\n" + saved_line + "\nReference File: " + file_name + "\nLength from 'source' annotation will be used.");
      }
    }
    
    // This is a later line
    if (first_word == "VERSION") {

      // Example line
      // VERSION     pDCAF3mut  GI:500229631
      
      string w;
      w = GetWord(line);
      
      // Prokka outputs empty VERSION lines, we don't want to use those!
      if (w.length()==0) continue;
      
      version_seq_id = safe_seq_id_name(w);

      // Should only be one line like this per record!
      if (found_VERSION_line) {
        WARN("Multiple VERSION lines found in a single GenBank record.\nVERSION sequence ID: " + version_seq_id + "\nReference File: " + file_name);
      }
      found_VERSION_line = true;
    }
    
    // This is a later line
    if (first_word == "ACCESSION") {

      // Example line
      // VERSION     pDCAF3mut  GI:500229631
      
      string w;
      w = GetWord(line);
      
      // Prokka outputs empty ACCESSION lines, we don't want to use those!
      if (w.length()==0) continue;
      
      accession_seq_id = safe_seq_id_name(w);

      // Should only be one line like this per record!
      if (found_ACCESSION_line) {
        WARN("Multiple ACCESSION lines found in a single GenBank record.\nACCESSION sequence ID: " + accession_seq_id + "\nReference File: " + file_name);
      }
      found_ACCESSION_line = true;
    }


    if (first_word == "DEFINITION") {
      ASSERT_NO_BACKTRACE(found_LOCUS_line, "Missing LOCUS line before DEFINITION line in GenBank record.\nReference File: " + file_name);
      sequence_description = line;
    }

    // End of the header: the next section is the FEATURES table, the ORIGIN
    // nucleotide sequence, a CONTIG join, or the "//" record terminator. All but
    // FEATURES are handled by the caller; FEATURES and ORIGIN are both optional.
    if ( (first_word == "FEATURES") || (first_word == "ORIGIN") || (first_word == "CONTIG") || (first_word == "//") ) {
      out_header_terminator = first_word;
      break;
    }

    // Save all lines as they appear verbatim to print back out...
    if ( (first_word != "LOCUS")) {
      genbank_raw_header_lines.push_back(saved_line);
    }
  }

  // Set up the new sequence here
  if (found_LOCUS_line) {
    cAnnotatedSequence* s = NULL;
    string seq_id;
    
    // Logic for deciding on the sequence ID:
    if (genbank_field_for_seq_id == "AUTOMATIC") {
      if ( found_LOCUS_line && (locus_seq_id.length() > 0) ) {
        seq_id = locus_seq_id;
      } else if (found_ACCESSION_line && (accession_seq_id.length() > 0)) {
        seq_id = accession_seq_id;
      } else if (found_VERSION_line && (version_seq_id.length() > 0)) {
        seq_id = version_seq_id;
      } else {
        ERROR_NO_BACKTRACE("Could not find valid sequence ID after checking LOCUS, ACCESSION, and VERSION in GenBank record\nReference File:" + file_name);
      }
      
    } else if (genbank_field_for_seq_id == "LOCUS") {
      if ( found_LOCUS_line && (locus_seq_id.length() > 0) ) {
        seq_id = locus_seq_id;
      } else {
        ERROR_NO_BACKTRACE("Could not find valid sequence ID in requested LOCUS field in GenBank record\nReference File:" + file_name);
      }
    } else if (genbank_field_for_seq_id == "ACCESSION") {
      if ( found_ACCESSION_line && (accession_seq_id.length() > 0) ) {
        seq_id = accession_seq_id;
      } else {
        ERROR_NO_BACKTRACE("Could not find valid sequence ID in requested ACCESSION field in GenBank record\nReference File:" + file_name);
      }
    } else if (genbank_field_for_seq_id == "VERSION") {
      if ( found_VERSION_line && (version_seq_id.length() > 0) ) {
        seq_id = version_seq_id;
      } else {
        ERROR_NO_BACKTRACE("Could not find valid sequence ID in requested VERSION field in GenBank record\nReference File:" + file_name);
      }
    }

    this->add_seq(seq_id, file_name);
    s = &((*this)[seq_id]);
    s->m_length = sequence_length;
    s->m_is_circular = sequence_is_circular;
    s->m_description = sequence_description;
    s->m_genbank_raw_header_lines = genbank_raw_header_lines;
  }
  
  return (found_LOCUS_line);
}

/*! Load start, end, strand for feature from a GenBank coordinate string.
 *
 *  The string may cover multiple lines. Currently we do not handle discontinuous features,
 *  and features that cross the origin of a circular chromosome are returned with end < start. 
 */
list<cLocation> cAnnotatedSequence::ReadGenBankCoords(const cSequenceFeature& in_feature, string& s, istream& in, bool safe_create_feature_locations) {

// Typical coordinate strings:
//   1485..1928
//   complement(2644..3159)
//  
// Example from a circular genome:
//   complement(join(7504..7835,1..163))
//
  
  // Read through all parentheses and across multiple lines if necessary
  int32_t parentheses_level = 0;
  size_t parenthesis_pos = s.find_first_of("()");
  
  while(parenthesis_pos != string::npos) {
  if (s.at(parenthesis_pos) == '(') {
      parentheses_level++;
    } else {
      parentheses_level--;
    }
    parenthesis_pos = s.find_first_of("()", parenthesis_pos+1);
  }
    
  // Add in remaining lines
  string s2;
  while ((parentheses_level > 0) && !in.eof()) {
    breseq::getline(in, s2);
    RemoveLeadingTrailingWhitespace(s2);
  
    size_t on_pos = s2.find_first_of("()");
    while(on_pos != string::npos) {
  
      if (s2.at(on_pos) == '(') {
        parentheses_level++;
      } else {
        parentheses_level--;
      }
      on_pos = s2.find_first_of("()", on_pos+1);
    }
    s += s2;
  }
  ASSERT(parentheses_level == 0, "Unmatched parenthesis in feature location.");
  
  // Clean tab and space characters.
  s = substitute(s, " ", "");
  s = substitute(s, "\t", "");
  
  // Parse and add locations
  return ParseGenBankCoords(in_feature, s, safe_create_feature_locations);
}
  
// Parses a sub-part of the full location string
list<cLocation> cAnnotatedSequence::ParseGenBankCoords(const cSequenceFeature& in_feature, string& s, bool safe_create_feature_locations, int8_t in_strand)
{
  list<cLocation> locs;
  
  //Look for an operation.
  //complement().
  if (s.find("complement(") == 0) {
    uint32_t n = string("complement(").size();
    string value = s.substr(n, s.size() - n - 1);
    list<cLocation> sub_locs = ParseGenBankCoords(in_feature, value, safe_create_feature_locations, in_strand);
    // Set all strands to opposite and reverse order
    for(list<cLocation>::iterator it = sub_locs.begin(); it != sub_locs.end(); it++) {
      it->set_strand(-it->get_strand());
    }
    sub_locs.reverse();
    locs.insert(locs.end(), sub_locs.begin(), sub_locs.end());
  }
  //join()
  else if (s.find("join(") == 0) {
    uint32_t n = string("join(").size();
    vector<string> tokens = split(s.substr(n, s.size() - n - 1), ",");
    
    int8_t consensus_strand = 0;
    for (uint32_t i = 0; i < tokens.size(); ++i) {
      list<cLocation> sub_locs = ParseGenBankCoords(in_feature, tokens[i], safe_create_feature_locations, in_strand);
      locs.insert(locs.end(), sub_locs.begin(), sub_locs.end());
    }
    
    // Example of difficult lines:
    //
    // gene            complement(join(205502..452528,1..182513))
    // CDS             complement(join(205502..205689,207093..207665,
    //                 210083..210243,181155..181546,182361..182513))
    
  }
  else {
    //Split on .. (usually 2)
    vector<string> tokens = split(s, "..");
    
    // Handle < and > for indeterminate coords (and remove so atoi works)
    bool start_is_indeterminate = false;
    if (tokens.front()[0] == '<') {
      start_is_indeterminate = true;
      tokens.front().replace(0,1,"");
    }
    
    bool end_is_indeterminate = false;
    if (tokens.back()[0] == '>') {
      end_is_indeterminate = true;
      tokens.back().replace(0,1,"");
    }
    
    cLocation new_loc(
                      atoi(tokens.front().c_str()),
                      atoi(tokens.back().c_str()),
                      in_strand,
                      start_is_indeterminate,
                      end_is_indeterminate
                      );
    locs.push_back(new_loc);
  }
  
  //ASSERT(loc.get_start_1() <= loc.get_end_1(), "Start coordinate is greater than end coordinate. Error parsing corrdinates:\n" + s);
  
  return locs;
}
  
// Examples of lines
//
// One-liner
//  /inference="ab initio prediction:tRNAscaN-SE:1.21"
//
// Example of nested parenthesis  
//  /anticodon=(pos:complement(1144371..1144373),aa:Arg,
//            seq:cct)
//
// Example of escaped quotation marks (two in a row stand for one, on any line)
//  /note="This is an example of ""escaped"" quotation marks"

// Appends the text of one line of a quoted value, up to its closing quote, to value,
// replacing each pair of quotes with one. Returns whether the closing quote was found.
bool AppendGenBankQuotedLine(string s, string& value)
{
  size_t quote_pos;
  while ((quote_pos = s.find('"')) != string::npos) {
    if ((quote_pos + 1 < s.length()) && (s[quote_pos + 1] == '"')) {
      value += s.substr(0, quote_pos + 1);
      s.erase(0, quote_pos + 2); // this erases second quote copy
      continue;
    }
    value += s.substr(0, quote_pos);
    return true;
  }
  value += s;
  return false;
}

void cSequenceFeature::ReadGenBankTag(std::string& tag, std::string& s, std::istream& in)
{
  // delete leading slash
  tag.erase(0,1);
  
  // Keep track of original GenBank tags for printing
  this->m_original_genbank_tags.push_back(tag);

  // erase through the equals on this line
  int pos = s.find("=");
  s.erase(0,pos+1);
  
  
  // Two cases, we encounter a quote or open parenthesis first (there should be no space before either).
  if (s[0] == '"') {
    string value;
    s.erase(0,1);

    // One liner
    bool found_last_quote = AppendGenBankQuotedLine(s, value);

    // If the value is still quoted, we have to read additional lines until end quote
    while (!found_last_quote && !in.eof()) {
      breseq::getline(in, s);
      RemoveLeadingTrailingWhitespace(s);

      if (tag != "translation") value += " ";
      found_last_quote = AppendGenBankQuotedLine(s, value);
    }
    assert(found_last_quote);
    
    (*this)[tag] = value;
  }
  
  else if (s[0] == '(') {
    s.erase(0,1);
    uint32_t parenthesis_level = 1;
    parenthesis_level += std::count(s.begin(), s.end(), '('); 
    parenthesis_level -= std::count(s.begin(), s.end(), ')');
    string value = s;
    
    while (parenthesis_level && !in.eof()) {
      breseq::getline(in, s);
      RemoveLeadingTrailingWhitespace(s);
      parenthesis_level += std::count(s.begin(), s.end(), '('); 
      parenthesis_level -= std::count(s.begin(), s.end(), ')');
      value += s;
    }
    assert(parenthesis_level==0);
        
    // erase last closing parenthesis
    value.erase(value.length()-1,value.length());    
    (*this)[tag] = value;    
  } else {
    // No quotes, assume one liner
    (*this)[tag] = s;
    return;
  }
  
}

void cReferenceSequences::ReadGenBankFileSequenceFeatures(std::istream& in, cAnnotatedSequence& s, string& out_terminator) {
  //std::cout << "features" << std::endl;

  // Which top-level keyword ended the FEATURES table. Normally ORIGIN (the
  // nucleotide sequence follows), but a record may instead have a CONTIG join
  // or go straight to the "//" record terminator when it carries no sequence.
  // An empty string means the loop reached EOF.
  out_terminator = "";

  cSequenceFeature* current_feature(NULL);
  cSequenceFeatureList all_features; // make preliminary list then add once entries are complete
  string line;
  while (!in.eof()) {
    getline(in, line);

    //cout << line << endl;
    string first_word = GetWord(line);

    // Line was all whitespace. Code below requires skipping now.
    if (first_word.size() == 0) continue;

    //std::cout << first_word << "::" << line << std::endl;

    // Done with this section. The FEATURES table ends at ORIGIN (sequence follows),
    // CONTIG (assembly join, no sequence), or the "//" record terminator.
    if ( (first_word == "ORIGIN") || (first_word == "CONTIG") || (first_word == "//") ) {
      out_terminator = first_word;
      break;
    }

    // Major tag = new feature or information block
    if (first_word[0] != '/') {

      if (first_word != "BASE") {
        cSequenceFeaturePtr new_feature(new cSequenceFeature);
        all_features.push_back( new_feature );
        current_feature = new_feature.get();
        (*current_feature)["type"] = first_word;
        // parse the rest of the line
        std::string coord_s = GetWord(line);
        if (coord_s.size() == 0) {
          WARN("Error reading GenBank entry: coordinates expected at end of line. This line will be skipped:\n" + first_word + " " + coord_s);
          continue;
        }
        
        list<cLocation> locs;
        if (to_upper((*current_feature)["type"]) == "SOURCE") {
          locs = s.ReadGenBankCoords(*current_feature, coord_s, in, false);
        } else {
          locs = s.ReadGenBankCoords(*current_feature, coord_s, in, true);
        }
        
        for(list<cLocation>::iterator it=locs.begin(); it!=locs.end(); it++) {
          current_feature->add_location(*it);
        }
        
        // Special checks to use length from source feature!
        // Use it with no further message if LOCUS is missing a length
        // Report a discrepancy if they both have lengths and use the LOCUS length
        // Why? This is the one that is correct .
        if (to_upper((*current_feature)["type"]) == "SOURCE") {
          int32_t source_end_position = current_feature->m_locations.front().get_end_1();
          if (s.m_length==0) {
            s.m_length = source_end_position;
          } else if (source_end_position != s.m_length) {
            WARN("Length assigned to sequence '" + s.m_seq_id + "' from LOCUS line (" + to_string(s.m_length) + ") does not match length previously assigned from source feature (" + to_string(source_end_position) + "). The larger of the two lengths will be used. If you encounter further errors, make sure LOCUS lengths match the true lengths of your DNA sequences.")
            
            s.m_length = max(s.m_length,source_end_position);
            //s.m_length = source_end_position; <= old code that assigns source feature length
          }
        }
      }
    }
    // Minor tag = information about current feature
    else {
      ASSERT(current_feature, "No current feature.");
      current_feature->ReadGenBankTag(first_word, line, in); // reads multi-line entries
    }
  }
  
  for (cSequenceFeatureList::iterator it = all_features.begin(); it != all_features.end(); it++) {
    cSequenceFeature& feature = **it;

    // common changes for any type
    // use /note as the product if there is not product
    if (feature.SafeGet("product") == "") {
      feature["product"] = feature.SafeGet("note");
    }

    if (feature.is_repeat()) {
    // if (feature["type"] == "repeat_region" || feature["type"] == "mobile_element") {

      // Give the repeat region a default name if NOTHING else can be found
      if (feature.count("name")==0) {
        feature["name"] = "repeat_region";
      }
          
      // Then look for various tags with an order of precedence...
      
      // E. coli case:
      if ( (feature["name"] == "repeat_region") &&
             ( feature.count("mobile_element") ||
               feature.count("mobile_element_type")
         ) )
      {
        if (feature.count("mobile_element"))
          feature["name"] = feature["mobile_element"];
        if (feature.count("mobile_element_type"))
          feature["name"] = feature["mobile_element_type"];

        string& name = feature["name"];

        // remove prefix
        int pos = name.find("insertion sequence:");
        if (pos != -1)
          name.erase(pos,pos+19);

        // remove suffix if "IS(\d)}
        pos = name.find_first_of("0123456789");
        if (pos != -1) {
          int found = name.find_first_not_of("0123456789", pos);
          if (found != -1) {
            name.erase(found, name.length());
          }
        }
      }      

      // S. cerevisiae case
      if ( (feature["name"] == "repeat_region") && (feature.SafeGet("rpt_family") != "") )
        feature["name"] = feature["rpt_family"];

      // S. pombe case
      if ( (feature["name"] == "repeat_region") && (feature.SafeGet("rpt_type") != "") )
        feature["name"] = feature["rpt_type"];
      
      // Benchling export only has label
      if ( (feature["name"] == "repeat_region") && (feature.SafeGet("label") != "") )
        feature["name"] = feature.SafeGet("label");
      
      else if ( (feature["name"] == "repeat_region") && feature.SafeGet("note") != "")
        feature["name"] = feature.SafeGet("note");
      
      //std::cerr << (*it).SafeGet("mobile_element") << " " << (*it).SafeGet("name") << std::endl;

      if (feature.SafeGet("product") == "")
        feature["product"] = "repeat region";
    }
    else // genes (anything not a repeat region)
    {
      // Add name from these fields in order of preference
      // name > gene > locus_tag > label > note
      if (feature.SafeGet("name") == "") {
        if (feature.SafeGet("gene") != "")
          feature["name"] = feature["gene"];
        else if (feature.SafeGet("locus_tag") != "")
          feature["name"] = feature["locus_tag"];
        else if (feature.SafeGet("label") != "")  // Benchling exports "label"
          feature["name"] = feature.SafeGet("label");
        else if (feature.SafeGet("note") != "")
          feature["name"] = feature["note"];
        else
          feature["name"] = "unknown";
      }
      
      if (feature.SafeGet("transl_table") != "")
        feature["transl_table"] = feature["transl_table"];
      
      // Need backups to deal with cases of unnamed genes

      //std::cerr << (*it).SafeGet("name") << " " << (*it).SafeGet("gene") << " " << (*it).SafeGet("locus_tag") << std::endl;

      feature["accession"] = feature.SafeGet("locus_tag");

      // Is this feature marked as pseudo?
      feature.m_pseudo = (feature.count("pseudo") != 0);
    }
        
    // transfer to GFF
    // The locus tag is written as its own attribute, which ReadGFF() reads it from, so that the
    // ID only has to join the pieces of one feature: WriteGFF() gives distinct records that share
    // a locus_tag distinct IDs.
    feature["phase"] = "0";
    if (feature.SafeGet("locus_tag") != "") {
      feature.m_gff_attributes["ID"] = make_vector<string>(feature["locus_tag"]);
      feature.m_gff_attributes["locus_tag"] = make_vector<string>(feature["locus_tag"]);
    }
    if (feature.SafeGet("product") != "")
      feature.m_gff_attributes["Note"] = make_vector<string>(feature["product"]);
    if (feature.m_pseudo)
      feature.m_gff_attributes["Pseudo"].push_back("true");
    if (feature.SafeGet("accession") != "")
      feature.m_gff_attributes["Alias"] = make_vector<string>(feature["accession"]);
    if (feature.SafeGet("name") != "")
      feature.m_gff_attributes["Name"] = make_vector<string>(feature["name"]);

    if (feature.SafeGet("transl_table") != "")
      feature.m_gff_attributes["transl_table"] = make_vector<string>(feature["transl_table"]);
    
    s.m_features.push_back(*it);
  }
}

void cReferenceSequences::ReadGenBankFileSequence(std::istream& in, cAnnotatedSequence& s) {

  s.m_fasta_sequence.set_name(s.m_seq_id);

  string line;
  string nucleotide_sequence;
  while (!in.eof()) {
    getline(in, line);
    string first_word = GetWord(line);
    RemoveLeadingTrailingWhitespace(line);

    //cerr << first_word << "::" << line << std::endl;

    if (first_word == "//") break;
    
    // Load, but skip spaces

    for(string::iterator i=line.begin(); i!=line.end(); ++i) {
      if (*i == ' ') continue;
      nucleotide_sequence += *i;
    }
  }
  s.m_fasta_sequence.set_sequence(nucleotide_sequence);
  
  //cout << s.m_sequence << std::endl;
}

void cReferenceSequences::WriteGenBank(const string &file_name, bool no_sequence)
{
  ofstream out(file_name.c_str(), ios_base::out);

  ASSERT(!out.fail(), "Failed to open file " + file_name);

  for (vector<cAnnotatedSequence>::const_iterator it_as = this->begin(); it_as < this->end(); it_as++) {
    WriteGenBankFileHeader(out, *it_as);
    WriteGenBankFileSequenceFeatures(out, *it_as);
    if (!no_sequence) {
      WriteGenBankFileSequence(out, *it_as);
    }
    out << "//" << endl;
  }
}


string GenBankMonthToAbbreviation(int32_t month_index) {
  switch(month_index) {
    case 1:  return "JAN";
    case 2:  return "FEB";
    case 3:  return "MAR";
    case 4:  return "APR";
    case 5:  return "MAY";
    case 6:  return "JUN";
    case 7:  return "JUL";
    case 8:  return "AUG";
    case 9:  return "SEP";
    case 10: return "OCT";
    case 11: return "NOV";
    case 12: return "DEC";
  }
  
  return "UNK";
}

void cReferenceSequences::WriteGenBankFileHeader(std::ofstream& out, const cAnnotatedSequence& s)
{
  time_t now = time(0);
  tm *ltm = localtime(&now);
  
// LOCUS       KC619530                7721 bp    DNA     circular SYN 21-MAY-2013
  out << "LOCUS       " << std::left << std::setw(18) << s.m_seq_id << " " << std::right << std::setw(9) << s.m_length << " bp    DNA     ";
  out << (s.is_circular() ? "circular BSQ" : "linear   BSQ") << " " << std::setw(2) << std::setfill('0') << ltm->tm_mday << std::setfill(' ') << "-";
  out << GenBankMonthToAbbreviation(ltm->tm_mon+1) << "-" << (ltm->tm_year+1900) << endl;
  
  for (vector<string>::const_iterator it = s.m_genbank_raw_header_lines.begin(); it != s.m_genbank_raw_header_lines.end(); it++) {
    out << *it << endl;
  }
}

// Indents all lines after reaching a given char_per_line
//
// Readers (breseq's ReadGenBankTag, Biopython) join the continuation lines of a
// qualifier with a space, except for /translation. So free text must only be
// broken at a space (break_at_spaces=true), which is consumed by the line break.
// A single word longer than a line is written whole, overlong, rather than cut.
// With break_at_spaces=false, lines are chopped at exactly char_per_line.
void GenBankPrintAligned(std::ofstream& out, const string& s, const size_t num_left_padding_spaces, const size_t char_per_line, const bool break_at_spaces, const size_t first_line_chars=0) {

  size_t i=0;
  size_t padding = static_cast<size_t>(max<int32_t>(num_left_padding_spaces-first_line_chars, 0));
  while (i < s.length()) {
    size_t width = char_per_line - padding;
    size_t line_end = s.length(); // one past the last char printed on this line
    size_t next_i = s.length();   // where the next line starts

    if (i + width < s.length()) {
      if (!break_at_spaces) {
        line_end = next_i = i + width;
      } else {
        // Last space that still fits (a space just past the line can be consumed too)
        size_t space_pos = s.rfind(' ', i + width);
        if ( (space_pos == string::npos) || (space_pos <= i) ) {
          // No space in this line: write the whole overlong word
          space_pos = s.find(' ', i + width);
        }
        if (space_pos != string::npos) {
          line_end = space_pos;
          next_i = space_pos + 1;
        }
      }
    }

    out << repeat_char(' ', padding) << s.substr(i, line_end - i) << endl;
    i = next_i;
    padding = num_left_padding_spaces;
  }
}

// Quotes a free-text qualifier value, escaping each quotation mark inside it by doubling it
string GenBankQuotedValue(const string& value)
{
  return "\"" + substitute(value, "\"", "\"\"") + "\"";
}

string GenBankCoordsString(const cFeatureLocationList& locs)
{
  vector<string> sl;
  for(cFeatureLocationList::const_iterator it=locs.begin(); it != locs.end(); it++) {
    const cFeatureLocation& loc = *it;
    string s;
    if (loc.get_strand() == 1) {
      if (loc.get_start_1() == loc.get_end_1()) {
        s = to_string(loc.get_start_1());
      } else {
        s = to_string(loc.get_start_1()) + ".." + to_string(loc.get_end_1());
      }
    } else {
      if (loc.get_start_1() == loc.get_end_1()) {
        s = "complement(" + to_string(loc.get_start_1()) + ")";
      } else {
        s = "complement(" + to_string(loc.get_start_1()) + ".." + to_string(loc.get_end_1()) + ")";
      }
    }
    sl.push_back(s);
  }
  if (sl.size() == 1) {
    return sl[0];
  } else {
    return "join(" + join(sl, ",") + ")";
  }
}


// Writes one qualifier line. An empty value is a flag qualifier such as /pseudo and is
// written bare: is_integer() used to take "" for 0, which wrote /pseudo=0.
static void WriteGenBankQualifier(std::ofstream& out, const string& tag, const string& value, const set<string>& always_quote)
{
  int32_t value_int;
  if (value.empty()) {
    GenBankPrintAligned(out, "/" + tag, 21, 79, true);
  } else if (is_integer(value, value_int) && (always_quote.find(tag) == always_quote.end()) ) {
    GenBankPrintAligned(out, "/" + tag + "=" + to_string(value_int), 21, 79, true);
  } else {
    // Only /translation is continued without a space by readers, so it alone is chopped mid-word
    GenBankPrintAligned(out, "/" + tag + "=" + GenBankQuotedValue(value), 21, 79, tag != "translation");
  }
}

void cReferenceSequences::WriteGenBankFileSequenceFeatures(std::ofstream& out, const cAnnotatedSequence& s)
{
  // Always quote certain tags, like genes, even if they are integers
  set<string> always_quote;
  always_quote.insert("gene");
  always_quote.insert("locus_tag");
  always_quote.insert("function");
  always_quote.insert("translation");
  always_quote.insert("db_xref");
  always_quote.insert("note");

  // breseq's own bookkeeping keys, which are not GenBank qualifiers. "type" is the feature key,
  // "phase" a GFF3 column, and "accession" is derived again when the file is read (from
  // /locus_tag for genes) and renumbered by gdtools APPLY to keep it unique ("0_1", "0_2"...).
  // Files written before they were left out carry them as qualifiers, so they are skipped from
  // the original tags as well. /name is kept: it is the only place a mobile_element added from
  // ISEScan keeps its family name. /source="isescan" is kept too: it marks the features that
  // came from ISEScan, and a GFF3 written from the file carries it in its source column.
  set<string> internal_keys;
  internal_keys.insert("accession");
  internal_keys.insert("type");
  internal_keys.insert("phase");

  out << "FEATURES             Location/Qualifiers" << endl;
  for (cSequenceFeatureList::const_iterator it = s.m_features.begin(); it != s.m_features.end(); it++) {
    cSequenceFeature& feat = **it;

    // The 'region' feature spanning the sequence is made internally for GFF3 output (a GFF3
    // landmark), so it is never written. It used to be skipped only when it was the first
    // feature, which it is not once a mutation has moved it. Every 'region' is skipped, so
    // that one written into a file by that bug is dropped when the file is written again
    // ('region' is not an INSDC feature key).
    if (feat.SafeGet("type") == "region") {
      continue;
    }
    
    // We have our own handling of /pseudo
    if ( (feat["type"] == "pseudo")) {
      continue;
    }
    
    out << "     " << left << setw(15) << feat["type"] << " " << GenBankCoordsString(feat.m_locations) << endl;

    // A feature read from GenBank prints its original tags, so the file is as little changed as
    // possible. This no longer depends on the sequence's m_file_format: gdtools APPLY writes a
    // deep copy, which leaves the file format behind, and then printed every internal key.
    //   If you DON'T want this to happen, clear the m_original_genbank_tags of the feature
    if (feat.m_original_genbank_tags.size() > 0) {
      // A qualifier that appeared more than once (two /inference lines) keeps only its last
      // value when read, so print it once rather than repeat that value
      set<string> printed_tags;
      for (vector<string>::const_iterator tag_it = feat.m_original_genbank_tags.begin(); tag_it != feat.m_original_genbank_tags.end(); tag_it++) {
        
        if (feat.count(*tag_it) == 0) continue;
        if (!printed_tags.insert(*tag_it).second) continue;
        if (internal_keys.count(*tag_it)) continue;
        // Written below from m_pseudo, once
        if ((*tag_it == "pseudo") && feat.m_pseudo) continue;

        WriteGenBankQualifier(out, *tag_it, feat[*tag_it], always_quote);
      }
    } else {
      // Alternative version that prints all tags (will also print GFF generated ones)
      for(sequence_feature_map_t::const_iterator tag_it = feat.cbegin(); tag_it != feat.cend(); tag_it++) {
        
        if (internal_keys.count(tag_it->first)) continue;
        // An empty value here is an unset internal field (e.g. a product taken from an absent
        // /note), not a GenBank flag, so it is left out rather than written bare.
        if (tag_it->second.empty()) continue;
        if ((tag_it->first == "pseudo") && feat.m_pseudo) continue;

        WriteGenBankQualifier(out, tag_it->first, tag_it->second, always_quote);
      }
    }
    
    // Handle pseudo separately, so it is always printed
    if (feat.m_pseudo) {
      GenBankPrintAligned(out, "/pseudo", 21, 79, true);
    }

  }
}

void cReferenceSequences::WriteGenBankFileSequence(std::ofstream& out, const cAnnotatedSequence& s)
{
  uint64_t bp_counter = 1;
  uint32_t chunk_counter = 0;
  
  out << "ORIGIN" << endl;
  while (bp_counter <= s.get_sequence_length()) {
    out << setw(9) << std::right << bp_counter << std::left << " ";
    chunk_counter = 0;
    vector<string> sl;
    while ( (chunk_counter < 6) && (bp_counter <= s.m_fasta_sequence.get_sequence_length()) ) {
      uint32_t sequence_chunk_size = std::min<uint32_t>(s.get_sequence_length() - bp_counter + 1, 10);
      sl.push_back(to_lower(s.get_sequence_1_start_size(bp_counter, sequence_chunk_size)));
      bp_counter += 10;
      chunk_counter++;
    }
    out << join (sl," ") << endl;
  }
}

void cReferenceSequences::ReadBull(const string& file_name) {

  // This should only work if we have zero or one reference sequence, because it does not
  // give a seq_id, we assume the FASTA before or the FASTA after is paired with it.
  ASSERT(this->size() <= 1, "Bull format currently only works with one reference sequence");

  // if we encounter the BULL file first, create an empty sequence
  if (this->size() == 0)
  {
    // if one already exists, throw an error
    ASSERT(!this->m_seq_id_to_index.count(BULL_DUMMY_SEQ_ID), 
           "Two BULL formatted feature files loaded in a row. Ambiguous assignment to FASTA files.");
    this->add_seq(BULL_DUMMY_SEQ_ID, file_name);
  }
    
  flexgzfstream in(file_name.c_str(), ios_base::in);
  if(!in.good()) WARN("Could not open file:" + file_name);

  char line[10];

  cSequenceFeatureList all_features;

  while ( !in.eof() ) {

    string line;
    getline(in, line);
    vector<string> s = split_on_whitespace(line);

    if (s.size() == 0) continue;
    ASSERT(s.size() == 3, "Expected 3 words in line, found " + to_string(s.size()) + " in line:\n" + line);
    
    cSequenceFeaturePtr current_feature(new cSequenceFeature);
    
    int32_t start_1 = from_string<uint32_t>(s[0]);
    int32_t end_1 = from_string<uint32_t>(s[1]);
    int8_t strand = 1;
    
    if (start_1 > end_1) {
      ::swap(start_1, end_1);
      strand = -1;
    }

    
    current_feature->add_location(
                                  cLocation(
                                            start_1,
                                            end_1,
                                            strand
                                            )
                                  );
    
    // transfer to GenBank
    (*current_feature)["name"] = s[2];
    (*current_feature)["type"] = "CDS";
    (*current_feature)["product"] = "";
    (*current_feature)["accession"] = s[2];
    
    // transfer to GFF3
    (*current_feature)["ID"] = s[2];
    (*current_feature)["Note"] = "";
    (*current_feature)["Alias"] = s[2];
    (*current_feature)["Name"] = s[2];
    
    all_features.push_back(current_feature);
  }
  in.close();
  
  cAnnotatedSequence& s = this->back();
  for (cSequenceFeatureList::iterator it = all_features.begin(); it != all_features.end(); it++) {
    cSequenceFeature& feat = **it;
    s.m_features.push_back(*it);
  }
  s.set_features_loaded_from_file(file_name, true);
}

/*! 
 *  If repeat_region is provided, return a specific copy of the repeat.
 *  Otherwise, return a "typical" copy (the most common sequence and/or size for the element)
 *
 * If fatal_error is TRUE, then we die if we are unable to find the sequence
 * If fatal_error is FALSE, we return an empty string if we are unable to find the sequence
 */  
string cReferenceSequences::repeat_family_sequence(
                                                   const string &repeat_name, 
                                                   int8_t strand, 
                                                   string* repeat_region, 
                                                   string* picked_seq_id, 
                                                   cFeatureLocation* picked_sequence_feature,
                                                   bool fatal_error
                                                   )
{  
  bool verbose = false;
  
  if (verbose) {
    cout << "Finding repeat family sequence for: " << repeat_name << " on strand " << static_cast<int32_t>(strand) << endl;
    if (repeat_region) cout << "Specific repeat region requested: " << *repeat_region << endl;
  }
  
  cFeatureLocation* picked_rep(NULL);
  cAnnotatedSequence* picked_seq(NULL);
  
  map<string, uint32_t> repeat_sequence_count;
  map<string, uint32_t> repeat_sequence_pos;  
  map<uint32_t, uint32_t> repeat_size_count;  
  map<uint32_t, uint32_t> repeat_size_pos;
  
  // OPTION 1: REQUESTED REPEAT
  if (repeat_region) {
    
    uint32_t target_id;
    uint32_t start_pos_1, end_pos_1;
    parse_region(*repeat_region, target_id, start_pos_1, end_pos_1);
        
    cAnnotatedSequence& this_seq = (*this)[target_id];
    cFeatureLocationList& repeat_locations = this_seq.m_repeat_locations;
    
    for (cFeatureLocationList::iterator itr_rep = repeat_locations.begin(); itr_rep != repeat_locations.end(); itr_rep++) {
      cFeatureLocation& rep = *itr_rep;
      
      // Not the right family...
      if(rep.get_feature()->SafeGet("name") != repeat_name)
        continue;
      
      // We accept either seq_id:start-end or seq_id:end-start (for complement features),
      // but ignore which strand was provided and use the correct strand.
      if ((rep.get_start_1() == static_cast<int32_t>(start_pos_1)) && (rep.get_end_1() == static_cast<int32_t>(end_pos_1))) {
        picked_seq = &this_seq;
        picked_rep = &rep;
      }
      else if ((rep.get_end_1() == static_cast<int32_t>(start_pos_1)) && (rep.get_start_1() == static_cast<int32_t>(end_pos_1))) {
        picked_seq = &this_seq;
        picked_rep = &rep;
      }
    }
    
    ASSERT(picked_rep, "Could not find repeat of type [" + repeat_name + "] matching requested reference sequence region: " + *repeat_region);
  }
  
  // OPTION 2: TYPICAL REPEAT
  else {  
    // Loop through all reference sequences
    for (vector<cAnnotatedSequence>::iterator itr_seq = this->begin(); itr_seq != this->end(); itr_seq++) {
      cAnnotatedSequence& this_seq = *itr_seq;
      cFeatureLocationList& repeat_locations = this_seq.m_repeat_locations;
      
      for (cFeatureLocationList::iterator itr_rep = repeat_locations.begin(); itr_rep != repeat_locations.end(); itr_rep++) {
        cFeatureLocation& rep = *itr_rep;
        
        // Not the right family...
        if(rep.get_feature()->SafeGet("name") != repeat_name)
          continue;
        
        // We probably don't want pseudoelements...
        if (rep.get_feature()->m_pseudo)
          continue;
        
        // Stores all the sequences of this family so we can compare them and pick the most "typical".
        string adjSeq = this_seq.get_sequence_1(rep.get_start_1(), rep.get_end_1());
        if (rep.get_strand() == -1)
          adjSeq = reverse_complement(adjSeq);
        
        int32_t this_size = rep.get_end_1() - rep.get_start_1() + 1;
        repeat_size_count[this_size]++;   
        if (repeat_size_pos.count(this_size) == 0) {
          repeat_size_pos[this_size] = rep.get_start_1();
        }
        repeat_sequence_count[adjSeq]++;
        // We want to use the first one we encountered
        if (repeat_sequence_pos.count(adjSeq) == 0) {
          repeat_sequence_pos[adjSeq] = rep.get_start_1();
        }
      }
    }
    
    // This will set the region_pos to whichever sequence has the most copies.
    // If number of copies is not greater than 1, we will use the most common size instead.
    int32_t region_pos;
    if(repeat_sequence_count.size())
    {    
      if (max_element(repeat_sequence_count.begin(), repeat_sequence_count.end(), map_comp_second<string, uint32_t>)->second > 1) {
        region_pos = repeat_sequence_pos[max_element(repeat_sequence_count.begin(), repeat_sequence_count.end(), map_comp_second<string, uint32_t>)->first];  }
      else  {
        region_pos = repeat_size_pos[max_element(repeat_size_count.begin(), repeat_size_count.end(), map_comp_second<uint32_t, uint32_t>)->first];  }
    }
    if (verbose) {
      cout << "Maximum counts for element beginning at position: " + to_string(region_pos) << endl;
    }
    
    // Loop through all reference sequences
    for (vector<cAnnotatedSequence>::iterator itr_seq = this->begin(); itr_seq != this->end(); itr_seq++) {
      cAnnotatedSequence& this_seq = *itr_seq;
      cFeatureLocationList& repeat_locations = this_seq.m_repeat_locations;
      
      for (cFeatureLocationList::iterator itr_rep = repeat_locations.begin(); itr_rep != repeat_locations.end(); itr_rep++) {
        cFeatureLocation& rep = *itr_rep;
        
        if(rep.get_feature()->SafeGet("name") != repeat_name)
          continue;
        
        if (region_pos == rep.get_start_1()) {
          picked_seq = &this_seq;
          picked_rep = &rep;
          break;
        }
      }
    }
    
    if (fatal_error) {
      ASSERT(picked_rep, "Could not find repeat of type [" + repeat_name + "] in reference sequences.\n");
    }
    else if (!picked_rep) {
      return "";
    }
  }
  

  string repeat_seq = picked_seq->get_sequence_1(picked_rep->get_start_1(), picked_rep->get_end_1());
  if (strand != picked_rep->get_strand())
    repeat_seq = reverse_complement(repeat_seq);
  
  // return values
  if (picked_seq_id)
    *picked_seq_id = picked_seq->m_seq_id;
  if (picked_sequence_feature)
    *picked_sequence_feature = *picked_rep;
  
  if (verbose) {
    if (picked_sequence_feature) {
      cout << "Picked repeat region: " << *picked_seq_id << ":" << picked_sequence_feature->get_start_1() << "-" << picked_sequence_feature->get_end_1() << endl;
    }
    cout << "Sequence: " << repeat_seq << endl;
  }
  
  return repeat_seq;  
}

/*! Find the closest edge of a repeat in the specified direction within the specified distance
    "Edge" is defined as within 'max_distance' of the start or end coordinate,
    unless include_interior_matches (off by default) is set, in which case matches
    in the interior count as being zero distance from the boundary
 */
cFeatureLocation* cReferenceSequences::find_closest_repeat_region_boundary(int32_t position,
                                                                             const cSequenceFeatureList& repeat_list,
                                                                             int32_t& max_distance,
                                                                             int32_t direction,
                                                                             bool include_interior_matches)
{
  cFeatureLocation* repeat_ptr(NULL);
  
  for (cSequenceFeatureList::const_iterator it = repeat_list.begin(); it != repeat_list.end(); ++it) {
    ASSERT((*it)->m_locations.size()!=0, "Repeat region with no locations found: " + (*it)->SafeGet("name"));
    ASSERT((*it)->m_locations.size()==1, "Repeat regions cannot have multiple sublocations:");

    cFeatureLocation* test_repeat_ptr = &(*it)->m_locations.front();
    
    // Distance from the closest end of the repeat, given the direction we are moving
    int32_t test_distance = ((direction == -1) ? position - static_cast<int32_t>(test_repeat_ptr->get_end_1()) : static_cast<int32_t>(test_repeat_ptr->get_start_1()) - position);
  
    // If include_interior_matches, change negative distances less than size to zero distance
    if (include_interior_matches) {
      if ((test_distance < 0) && (-test_distance <= test_repeat_ptr->get_end_1() - test_repeat_ptr->get_start_1() + 1)) {
        test_distance = 0;
      }
    } else {
      test_distance = abs(test_distance);
    }
    
    // We want the closest one without going over that is within max_distance
    if ( (test_distance >= 0) && (test_distance <= max_distance) ) {
      
      // Same distance, then choose the LONGEST repeat region
      // Important for transposons where each end may be annotated with a contained repeat region
      if (repeat_ptr && (test_distance == max_distance)) {
        if (test_repeat_ptr->get_end_1() - test_repeat_ptr->get_start_1() + 1 < repeat_ptr->get_end_1() - repeat_ptr->get_start_1() + 1)
          continue;
      }
      repeat_ptr = test_repeat_ptr;
      max_distance = test_distance;
    }
  }
  return repeat_ptr;
}

bool cReferenceSequences::canonicalize_redundant_side_to_consensus_copy(string& seq_id, int32_t& position, int32_t& side_strand)
{
  // 1. Identify the repeat element the side sits on (interior, or within a short distance of a
  //    boundary once overlap resolution has nudged it there).
  cAnnotatedSequence& orig_seq = (*this)[seq_id];
  int32_t max_distance = 50;
  cFeatureLocation* C = find_closest_repeat_region_boundary(position, orig_seq.m_repeats, max_distance, side_strand, true);
  if (C == NULL) return false;

  string family = C->get_feature()->SafeGet("name");
  if (family.empty()) return false;

  int32_t C_start = C->get_start_1(), C_end = C->get_end_1();
  int8_t  C_strand = C->get_strand();

  // 2. The consensus (most common) sequence of this family, normalized to the element's own 5'->3'
  //    orientation -- exactly the normalization repeat_family_sequence uses internally (rev-comp of a
  //    '-' strand copy), so a copy's normalized sequence can be compared to this directly.
  string consensus_seq = repeat_family_sequence(family, +1, NULL, NULL, NULL, false);
  if (consensus_seq.empty()) return false;

  // 3. Collect every copy of this family across all reference sequences, ordered by
  //    (reference order, start_1), and pick the LOWEST-coordinate copy whose element sequence IS the
  //    consensus. JC always normalizes onto the consensus copy (DP carries the specific variant copy).
  struct RepCopy { size_t seq_index; int32_t start_1; int32_t end_1; int8_t strand; cAnnotatedSequence* seq; };
  vector<RepCopy> copies;
  size_t si = 0;
  for (vector<cAnnotatedSequence>::iterator itr = this->begin(); itr != this->end(); itr++, si++) {
    for (cFeatureLocationList::iterator it = itr->m_repeat_locations.begin(); it != itr->m_repeat_locations.end(); it++) {
      cFeatureLocation& rep = *it;
      if (rep.get_feature()->SafeGet("name") != family) continue;
      if (rep.get_feature()->m_pseudo) continue;
      RepCopy rc; rc.seq_index = si; rc.start_1 = rep.get_start_1(); rc.end_1 = rep.get_end_1();
      rc.strand = rep.get_strand(); rc.seq = &(*itr);
      copies.push_back(rc);
    }
  }
  sort(copies.begin(), copies.end(), [](const RepCopy& a, const RepCopy& b){
    if (a.seq_index != b.seq_index) return a.seq_index < b.seq_index;
    return a.start_1 < b.start_1;
  });

  const RepCopy* L = NULL;
  for (size_t k = 0; k < copies.size(); k++) {
    const RepCopy& rc = copies[k];
    string seqL = rc.seq->get_sequence_1(rc.start_1, rc.end_1);
    if (rc.strand == -1) seqL = reverse_complement(seqL);
    if (seqL == consensus_seq) { L = &rc; break; }
  }
  if (L == NULL) return false;  // no annotated consensus copy found (shouldn't happen)

  // Already on the lowest consensus copy -> nothing to do.
  if ((L->seq == &orig_seq) && (L->start_1 == C_start) && (L->end_1 == C_end)) return false;

  // 4. Map the side onto the consensus copy L from the NEARER element end (5' or 3', in element
  //    orientation), so length differences between a divergent variant copy and the consensus copy
  //    don't misplace it. ep = element-relative offset from the element 5' end.
  int32_t C_len = C_end - C_start + 1;
  int32_t L_len = L->end_1 - L->start_1 + 1;
  int32_t ep = (C_strand == +1) ? (position - C_start) : (C_end - position);
  int32_t ep_L;
  if (ep <= C_len / 2) {
    ep_L = ep;                               // nearer the element 5' end: preserve 5' offset
  } else {
    int32_t off3 = (C_len - 1) - ep;         // nearer the element 3' end: preserve 3' offset
    ep_L = (L_len - 1) - off3;
  }
  int32_t new_pos = (L->strand == +1) ? (L->start_1 + ep_L) : (L->end_1 - ep_L);
  int32_t L_seq_len = static_cast<int32_t>(L->seq->get_sequence_length());
  if (new_pos < 1) new_pos = 1;
  if (new_pos > L_seq_len) new_pos = L_seq_len;

  // When the consensus copy is on the opposite genomic strand from the original copy, the flank's
  // genomic direction reverses, so flip the side strand to keep position+strand consistent on the new
  // copy (otherwise find_closest_repeat_region_boundary would look the wrong way and miss the copy,
  // and the MOB-strand product side_strand*is_copy_strand would change). This keeps that product
  // invariant, so downstream MOB prediction is unchanged in strand.
  if (C_strand != L->strand) side_strand = -side_strand;

  seq_id = L->seq->m_seq_id;
  position = new_pos;
  return true;
}

/*! Returns the last feature encountered that overlaps a position
 */
cFeatureLocation* cReferenceSequences::get_overlapping_feature(cFeatureLocationList& feature_list, int32_t pos)
{
  cFeatureLocation* feature_ptr(NULL);
  for (cFeatureLocationList::iterator it = feature_list.begin(); it != feature_list.end(); ++it) {
    if ( it->distance_to_position(pos) == 0 ) {
      feature_ptr = &(*it);
    }
    
  }
  return feature_ptr;
}

  
vector<cReferenceSequences::cGeneInterval> cReferenceSequences::gene_intervals(cFeatureLocationList& gene_list)
{
  vector<cGeneInterval> intervals;
  intervals.reserve(gene_list.size());
  for (cFeatureLocationList::iterator it = gene_list.begin(); it != gene_list.end(); ++it)
    intervals.push_back(cGeneInterval(&(*it)));
  return intervals;
}

/* This function is much less efficient than ideal
   but we need to set up a sorted list of regions
   or a binary tree based on regions to be more efficient
*/
 
void cReferenceSequences::find_nearby_genes(
                                            const vector<cGeneInterval>& gene_list,
                                            int32_t pos_1,
                                            int32_t pos_2,
                                            vector<cFeatureLocation*>& within_genes,
                                            vector<cFeatureLocation*>& between_genes,
                                            vector<cFeatureLocation*>& inside_left_genes,
                                            vector<cFeatureLocation*>& inside_right_genes,
                                            cFeatureLocation*& prev_gene,
                                            cFeatureLocation*& next_gene
                                            )
{
  int32_t min_distance_to_prev = numeric_limits<int32_t>::max();
  int32_t min_distance_to_next = numeric_limits<int32_t>::max();
  
  for (vector<cGeneInterval>::const_iterator it = gene_list.begin(); it != gene_list.end(); ++it)
  {
    const cGeneInterval& region = *it;
    const bool overlaps_pos_1 = (pos_1 >= region.start_1) && (pos_1 <= region.end_1);
    const bool overlaps_pos_2 = (pos_2 >= region.start_1) && (pos_2 <= region.end_1);
    
    if (region.end_1 < pos_1) {
      if (pos_1 - region.end_1 < min_distance_to_prev) {
        min_distance_to_prev = pos_1 - region.end_1;
        prev_gene = region.location;
      }
    }
    
    if ( overlaps_pos_1 && overlaps_pos_2 )
    {
      within_genes.push_back(region.location);
    }
    else if ( overlaps_pos_1 )
    {
      inside_left_genes.push_back(region.location);
    }
    else if ( overlaps_pos_2 )
    {
      inside_right_genes.push_back(region.location);
    }
    else if ( (region.start_1 >= pos_1) && (region.end_1 <= pos_2) )
    {
      between_genes.push_back(region.location);
    }
    
    if (region.start_1 > pos_2) {
      if (region.start_1 - pos_2 < min_distance_to_next) {
        min_distance_to_next = region.start_1 - pos_2;
        next_gene = region.location;
      }
    }
  }
}

// Retrieved from http://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi on 04-21-2012
vector<string> cReferenceSequences::translation_tables = make_vector<string>
  ("") // 0 placeholder to make vector 1-indexed
  ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 1
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG") // 2
  ("FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 3
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 4
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG") // 5
  ("FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 6
  ("") // 7 deleted
  ("") // 8 deleted
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG") // 9
  ("FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 10
  ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 11
  ("FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 12
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG") // 13
  ("FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG") // 14
  ("FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 15
  ("FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 16
  ("") // 17 deleted
  ("") // 18 deleted
  ("") // 19 deleted
  ("") // 20 deleted
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG") // 21
  ("FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 22
  ("FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 23
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG") // 24
;
  
  vector<string> cReferenceSequences::initiation_codon_translation_tables = make_vector<string>
  ("") // 0 placeholder to make vector 1-indexed
  ("FFLMSSSSYY**CC*WLLLMPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 1
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRMMMMTTTTNNKKSS**VVVMAAAADDEEGGGG") // 2
  ("FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 3
  ("FFMMSSSSYY**CCWWLLLMPPPPHHQQRRRRMMMMTTTTNNKKSSRRVVVMAAAADDEEGGGG") // 4
  ("FFLMSSSSYY**CCWWLLLLPPPPHHQQRRRRMMMMTTTTNNKKSSSSVVVMAAAADDEEGGGG") // 5
  ("FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 6
  ("") // 7 deleted
  ("") // 8 deleted
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVMAAAADDEEGGGG") // 9
  ("FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 10
  ("FFLMSSSSYY**CC*WLLLMPPPPHHQQRRRRMMMMTTTTNNKKSSRRVVVMAAAADDEEGGGG") // 11
  ("FFLLSSSSYY**CC*WLLLMPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 12
  ("FFLMSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVMAAAADDEEGGGG") // 13
  ("FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG") // 14
  ("FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 15
  ("FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 16
  ("") // 17 deleted
  ("") // 18 deleted
  ("") // 19 deleted
  ("") // 20 deleted
  ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVMAAAADDEEGGGG") // 21
  ("FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG") // 22
  ("FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRMIIMTTTTNNKKSSRRVVVMAAAADDEEGGGG") // 23
  ("FFLMSSSSYY**CCWWLLLMPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVMAAAADDEEGGGG") // 24
  ;
  
map<string,uint16_t> cReferenceSequences::codon_to_aa_index = make_map<string,uint16_t>
  ("TTT",  0)("TTC",  1)("TTA",  2)("TTG",  3)
  ("TCT",  4)("TCC",  5)("TCA",  6)("TCG",  7)
  ("TAT",  8)("TAC",  9)("TAA", 10)("TAG", 11)
  ("TGT", 12)("TGC", 13)("TGA", 14)("TGG", 15)
  ("CTT", 16)("CTC", 17)("CTA", 18)("CTG", 19)
  ("CCT", 20)("CCC", 21)("CCA", 22)("CCG", 23)
  ("CAT", 24)("CAC", 25)("CAA", 26)("CAG", 27)
  ("CGT", 28)("CGC", 29)("CGA", 30)("CGG", 31)
  ("ATT", 32)("ATC", 33)("ATA", 34)("ATG", 35)
  ("ACT", 36)("ACC", 37)("ACA", 38)("ACG", 39)
  ("AAT", 40)("AAC", 41)("AAA", 42)("AAG", 43)
  ("AGT", 44)("AGC", 45)("AGA", 46)("AGG", 47)
  ("GTT", 48)("GTC", 49)("GTA", 50)("GTG", 51)
  ("GCT", 52)("GCC", 53)("GCA", 54)("GCG", 55)
  ("GAT", 56)("GAC", 57)("GAA", 58)("GAG", 59)
  ("GGT", 60)("GGC", 61)("GGA", 62)("GGG", 63)
;

char cReferenceSequences::translate_codon(string seq, uint32_t translation_table, uint32_t codon_number_1, const string& gene)
{  
  // Not ASSERT: it puts together its message even when the check passes, and this is called for every codon
  if (!(seq.size()==3)) ERROR("Attempt to translate codon without three bases" + (gene.size()>0 ? " in gene " + gene :"") + ".");
  if (!(translation_table <= cReferenceSequences::translation_tables.size())) ERROR("Unknown translation table #" + to_string(translation_table) + " requested." + (gene.size()>0 ? " for gene " + gene :"") + ".");
  const string& tt = (codon_number_1 == 1) 
    ? cReferenceSequences::initiation_codon_translation_tables[translation_table]
    : cReferenceSequences::translation_tables[translation_table]
  ;
  if (!(tt.size() == 64)) ERROR("Provided translation table #" + to_string(translation_table) + " does not have 64 codons" + (gene.size()>0 ? " for gene " + gene :"") + ".");
  
  return (cReferenceSequences::codon_to_aa_index.count(seq) == 0) 
    ? '?' 
    : tt[cReferenceSequences::codon_to_aa_index[seq]];
}
  
char cReferenceSequences::translate_codon(string seq, string translation_table, string translation_table_1, uint32_t codon_number_1, const string& gene)
{  
  if (!(seq.size()==3)) ERROR("Attempt to translate codon without three bases" + (gene.size()>0 ? " in gene " + gene :"") + ".");
  if (!(translation_table.size()==64)) ERROR("Provided translation table #" + to_string(translation_table) + " does not have 64 codons" + (gene.size()>0 ? " for gene " + gene :"") + ".");
  const string& tt = (codon_number_1 == 1) ? translation_table_1 : translation_table;
  
  return (cReferenceSequences::codon_to_aa_index.count(seq) == 0) 
  ? '?' 
  : tt[cReferenceSequences::codon_to_aa_index[seq]];
}
  
string cReferenceSequences::translate_protein(cAnnotatedSequence& seq, cSequenceFeature& gene, string translation_table, string translation_table_1)
{
  // We don't translate a feature with an indeterminate start or end
  if (gene.start_is_indeterminate() || gene.end_is_indeterminate()) return "";
  
  // Go one codon at a time...    
  string on_codon;
  uint32_t on_codon_number_1 = 0;
  char on_aa = ' ';
  string nt_sequence = gene.get_nucleotide_sequence(seq);
  uint32_t on_nt_pos = 0;
  string protein_sequence;
  
  // This block protects against CDS that are not multiples of three (due to indeterminate ends)
  uint32_t dangling_nts = nt_sequence.length() % 3;
  if (dangling_nts != 0) {
    WARN("Attempt to translate a gene with a length that is not multiple of 3 nucleotides." + gene.get_locus_tag());
  }
  uint32_t max_nt_pos = nt_sequence.length();
  
  while (on_nt_pos < max_nt_pos) {
    
    on_codon = "";
    on_codon_number_1++;
    
    while (on_codon.size() < 3) {
      on_codon += nt_sequence[on_nt_pos];
      on_nt_pos++;
    }
    protein_sequence += translate_codon(on_codon, translation_table, translation_table_1, on_codon_number_1, gene.get_locus_tag());
    
  }
  
  return protein_sequence;
}
  
  

// This only tests mutations that partially overlap a gene or are contained within it!
// completely deleted genes are annotated outside of this function
bool cReferenceSequences::mutation_overlapping_gene_is_inactivating(const cDiffEntry& mut, const string& snp_type, const uint32_t start, const uint32_t end, const cGeneFeature& gene, const double inactivating_overlap_fraction, const int32_t inactivating_size_cutoff)
{
  
  bool is_inactivating = false;
  
  // These coords are internal to the gene that was mutated (accounts for multiple sublocations)
  // An index of 0 means that end of the mutation lies outside the gene.
  int32_t mutated_gene_index_start_1, mutated_gene_index_end_1;
  int8_t mutated_gene_start_strand, mutated_gene_end_strand;
  gene.genomic_position_to_index_strand_1(start, mutated_gene_index_start_1, mutated_gene_start_strand);
  gene.genomic_position_to_index_strand_1(end, mutated_gene_index_end_1, mutated_gene_end_strand);
  int32_t gene_inactivating_overlap_length = floor(inactivating_overlap_fraction * static_cast<double>(gene.get_length()));
  
  // Does the start or the end overlap the beginning portion of the gene that we consider at risk for inactivation?
  if (   ((mutated_gene_index_start_1 != 0) && (mutated_gene_index_start_1 <= gene_inactivating_overlap_length))
      || ((mutated_gene_index_end_1 != 0) && (mutated_gene_index_end_1 <= gene_inactivating_overlap_length)) ) {
    
    // Types of mutations that are always inactivating if they overlap this portion of the gene
    if ( (mut._type == MOB) || (mut._type == INV) || (mut._type == INT) ) {
      is_inactivating = true;
    }
    // Stop codons
    else if ((gene.type == "CDS") && (mut._type == SNP)) {
      is_inactivating = (snp_type == "nonsense");
    }
    // Indels
    else if ( ((mut._type == INS) || (mut._type == DEL) || (mut._type == SUB)) ) {
      int32_t size_change = mut.mutation_size_change(*this);
      
      // We allow small indels in protein-coding genes, to not be inactivating
      // if they are in-frame and don't create stop codons
      
      // It is too big or not in a protein-coding gene. We are done.
      if ( (abs(size_change) > inactivating_size_cutoff) || (gene.type != "CDS") ) {
        is_inactivating = true;
      }
      // Figure out if it is in-frame or introduces a stop codon
      else {
        
        // If it changes the frame, then we are done
        is_inactivating = size_change % 3 != 0;
        
        // If not, then we need to also check that there is not a stop codon created
        // in the in-frame inserted/substituted bit for non-deletions  including in
        // any codons overlapping the mutation. This gets a bit complicated...
        if ( !is_inactivating && (mut._type != DEL) ) {

          // Get the full gene sequence (in gene orientation)
          const cAnnotatedSequence& in_seq = (*this)[mut.get(SEQ_ID)];
          cString gene_seq = gene.get_nucleotide_sequence(in_seq);
          const int32_t gene_length = static_cast<int32_t>(gene_seq.size());

          // Everything below is in gene orientation: on the bottom strand the genomic start maps
          // to the LARGER gene index, and the new bases must be reverse-complemented.
          const int8_t gene_strand = (mutated_gene_start_strand != 0) ? mutated_gene_start_strand : mutated_gene_end_strand;
          string new_seq = mut.get(NEW_SEQ);
          if (gene_strand == -1) new_seq = reverse_complement(new_seq);

          // The gene indices [first_1, last_1] of the reference bases that are replaced.
          // An insertion replaces none (last_1 = first_1 - 1).
          int32_t first_1 = 0, last_1 = -1;
          bool can_check = true;

          if (mut._type == INS) {
            // Inserted after this gene index (the insertion follows the genomic position, which
            // on the bottom strand is the base BEFORE it in gene orientation)
            int32_t after_index_1 = (gene_strand == -1) ? mutated_gene_index_start_1 - 1 : mutated_gene_index_start_1;
            // Inserted before the first or after the last base of the gene: no codon is changed
            can_check = (mutated_gene_index_start_1 != 0) && (after_index_1 > 0) && (after_index_1 < gene_length);
            first_1 = after_index_1 + 1;
            last_1 = after_index_1;
          }
          else { // SUB
            int32_t ref_size = static_cast<int32_t>(end - start + 1);
            if ((mutated_gene_index_start_1 != 0) && (mutated_gene_index_end_1 != 0)) {
              first_1 = min(mutated_gene_index_start_1, mutated_gene_index_end_1);
              last_1 = max(mutated_gene_index_start_1, mutated_gene_index_end_1);
            }
            else {
              // The SUB extends past one end of the gene. Only the new bases that replace bases
              // inside the gene can change its codons, and they can be identified only when the
              // SUB does not change the length; otherwise we can't say which ones land in frame.
              int32_t inside_index_1 = (mutated_gene_index_start_1 != 0) ? mutated_gene_index_start_1 : mutated_gene_index_end_1;
              bool extends_upstream = (gene_strand == -1) ? (mutated_gene_index_end_1 == 0) : (mutated_gene_index_start_1 == 0);
              int32_t inside_bases = extends_upstream ? inside_index_1 : gene_length - inside_index_1 + 1;

              can_check = (inside_index_1 != 0) && (static_cast<int32_t>(new_seq.size()) == ref_size)
                && (inside_bases > 0) && (inside_bases < ref_size);
              if (can_check) {
                if (extends_upstream) {
                  new_seq = new_seq.substr(new_seq.size() - inside_bases);
                  first_1 = 1;
                  last_1 = inside_index_1;
                } else {
                  new_seq = new_seq.substr(0, inside_bases);
                  first_1 = inside_index_1;
                  last_1 = gene_length;
                }
              }
            }
          }

          if (can_check) {

            // Build new sequence for all affected codons
            cString mutant_region_seq;

            // Part of the first affected codon before the mutation
            int32_t codon_seq_start_1 = first_1 - (first_1 - 1) % 3;
            mutant_region_seq += gene_seq.substr(codon_seq_start_1 - 1, first_1 - codon_seq_start_1);

            // Substituted or inserted bases
            mutant_region_seq += new_seq;

            // Part after mutation to complete the last affected codon
            int32_t needed_bases_to_complete_codon = (3 - mutant_region_seq.size() % 3) % 3;
            mutant_region_seq += gene_seq.substr(last_1, needed_bases_to_complete_codon);

            // Only possible if the CDS length is not a multiple of three
            if (mutant_region_seq.size() % 3 != 0) {
              WARN("Affected codon string does not have a length divisible by three:" + mutant_region_seq + "\n" + mut.as_string());
            }

            // Iterate through complete codons checking for stop codons
            for (size_t codon_start_pos_0 = 0; codon_start_pos_0 + 3 <= mutant_region_seq.size(); codon_start_pos_0 += 3) {
              // We pick a codon number of 2 since no codon table has special stop codons...
              char aa = this->translate_codon(mutant_region_seq.substr(codon_start_pos_0, 3), gene.translation_table, 2);
              if (aa == '*') {
                is_inactivating = true;
              }
            }
          }

        }
      }
    }
  }
  
  return is_inactivating;
}
  
// Helper function
string cReferenceSequences::list_to_entry(const vector<string>& _list, const string& _ignore) {
  
  bool has_non_ignore = false;
  for(vector<string>::const_iterator it=_list.begin(); it!= _list.end(); it++) {
    if (*it != _ignore) {
      has_non_ignore = true;
      break;
    }
  }
  // Decide whether it has all ignore values or not
  
  if (!has_non_ignore) return "";
  return join(_list, multiple_separator);
}
  
  
void cReferenceSequences::annotate_1_mutation_in_genes(cDiffEntry& mut, vector<cFeatureLocation*>& within_gene_locs, uint32_t start, uint32_t end, bool ignore_pseudogenes, double inactivating_overlap_fraction, int32_t inactivating_size_cutoff, int32_t promoter_distance)
{
  // Separated by semicolons (separate for each gene)
  vector<string> gene_name_list;
  vector<string> gene_product_list;
  vector<string> locus_tag_list;
  vector<string> gene_position_list;
  vector<string> gene_strand_list;
  vector<string> snp_type_list;
  vector<string> codon_position_is_indeterminate_list;
  vector<string> codon_position_list;
  vector<string> codon_number_list;
  vector<string> aa_position_list;
  vector<string> codon_ref_seq_list;
  vector<string> aa_ref_seq_list;
  vector<string> codon_new_seq_list;
  vector<string> aa_new_seq_list;
  vector<string> transl_table_list;
  // Separated by commas (put together for all genes)
  vector<string> genes_inactivated_list;
  vector<string> locus_tags_inactivated_list;
  vector<string> genes_overlapping_list;
  vector<string> locus_tags_overlapping_list;
  bool codon_position_is_indeterminate_in_at_least_one = false;
  
  for (vector<cFeatureLocation*>::iterator flit = within_gene_locs.begin(); flit != within_gene_locs.end(); flit++) {
    
    // Per gene values
    string gene_name;
    string gene_product;
    string locus_tag;
    string gene_position;
    string gene_strand;
    string snp_type;
    

    cFeatureLocation* gene_loc = *flit;
    cGeneFeature gene = (cGeneFeature)(*(gene_loc->get_feature()));
    
    gene_name = gene.name;
    gene_product = gene.product;
    locus_tag = gene.get_locus_tag();
    
    int32_t within_gene_start = gene_loc->is_top_strand() ? gene_loc->get_start_1() : gene_loc->get_end_1();

    // There is one entry per piece of a join() that the mutation overlaps (gene_loc), and positions
    // count from the start of the whole spliced gene, so a later piece adds the pieces before it.
    // Counting from the piece's own start put base 493375 of dnaX gamma
    // join(492092..493375,493375..493386) at gene position 1 of a 12-nt gene.
    int32_t within_gene_offset_0 = gene.location_offset_0(gene_loc->get_index());

    if (start == end)
    {
      gene_position = to_string(within_gene_offset_0 + abs(static_cast<int32_t>(start) - within_gene_start) + 1);
    }
    else
    {
      uint32_t gene_start = within_gene_offset_0 + abs(static_cast<int32_t>(start) - within_gene_start) + 1;
      uint32_t gene_end = within_gene_offset_0 + abs(static_cast<int32_t>(end) - within_gene_start) + 1;
      gene_position = (gene_start < gene_end)
      ? to_string(gene_start) + "-" + to_string(gene_end)  //hyphen
      : to_string(gene_end) + "-" + to_string(gene_start); //hyphen
    }

    string gene_nt_size = to_string(gene.get_length());
    gene_strand = gene_strand_to_string(gene_loc->is_top_strand());
    
    // Set defaults
    string codon_position_is_indeterminate("0");
    string codon_position("NA");
    string codon_number("NA");
    string aa_position("NA");
    string codon_ref_seq("NA");
    string codon_new_seq("NA");
    string aa_ref_seq("NA");
    string aa_new_seq("NA");
    string transl_table("NA");
    
    // ...but the gene is a pseudogene or not a protein coding gene
    if (!ignore_pseudogenes && gene.pseudogene)
    {
      if ((mut._type == SNP) || (mut._type == RA)) {
        snp_type = "pseudogene";
      }
      gene_position = "pseudogene (" + gene_position + "/" + gene_nt_size + " nt)";
    }
    else if (gene.type != "CDS")
    {
      if ((mut._type == SNP) || (mut._type == RA)) {
        snp_type = "noncoding";
      }
      gene_position = "noncoding (" + gene_position + "/" + gene_nt_size + " nt)";
    }
    
    // only add gene information to SNPs and RA mutations that don't include indels
    else if ((mut._type != SNP) && !((mut._type == RA) && ((mut[MAJOR_BASE] != ".") && (mut[MINOR_BASE] != ".")))) {
      
      gene_position = "coding (" + gene_position + "/" + gene_nt_size + " nt)";
      
    } else {
      
      // These genes should be marked pseudo, so this should never be triggered
      ASSERT(!(gene.start_is_indeterminate() && gene.end_is_indeterminate()), "Attempt to translate CDS with indeterminate start and end coordinates: " + gene["locus_tag"]);
      
      // Special additions for RA so that they can use the common code...
      if (mut._type == RA)  {
        string ra_seq_id = mut[SEQ_ID];
        int32_t ra_position = from_string<int32_t>(mut[POSITION]);
        mut["ref_seq"] = this->get_sequence_1(ra_seq_id, ra_position, ra_position);
        mut[NEW_SEQ] = ( (mut[MAJOR_BASE] == mut["ref_seq"]) ? mut[MINOR_BASE] : mut[MAJOR_BASE]);
      }
      
      // SNP and RA entries make it here
      
      // Get full gene nucleotide sequence. Pad with N's so that we can use a first or last
      // indeterminate codon if necessary
      
      // The position within a codon... indexed to start at 0.
      string gene_nt_sequence = gene.get_nucleotide_sequence((*this)[mut["seq_id"]]);
      
      // The position within a codon... indexed to start at 0.
      size_t indeterminate_codon_pos_offset_0 = 0;
      
      // Add padding to put us in-frame if we have an indeterminate start
      codon_position_is_indeterminate = "0";
      if (gene.start_is_indeterminate()) {
        indeterminate_codon_pos_offset_0 =  (3 - gene_nt_sequence.length() % 3) % 3;
        gene_nt_sequence = repeat_char('N', indeterminate_codon_pos_offset_0) + gene_nt_sequence;
        // flag so that we know the codon position is not to be trusted
        codon_position_is_indeterminate = "1";
        codon_position_is_indeterminate_in_at_least_one = true;
      }
      if (gene.end_is_indeterminate()) {
        gene_nt_sequence += repeat_char('N', gene_nt_sequence.length() % 3);
      }
      
      // The genomic position we are looking for
      int32_t mutated_genomic_position_1 = from_string<int32_t>(mut[POSITION]);
      
      // Translate to nucleotide index within the gene, as read in THIS entry's piece. A base that a
      // join() lists twice (ribosomal slippage) is at two indexes, usually in two codons, and each
      // piece's entry reports its own: dnaX gamma reads 493375 as codon 428 position 3 in its first
      // piece and as codon 429 position 1 in its second.
      int32_t mutated_index_1(0);
      int8_t mutated_strand(0);
      gene.genomic_position_to_index_strand_in_location_1(mutated_genomic_position_1, gene_loc->get_index(), mutated_index_1, mutated_strand);
      if (mutated_index_1 == 0) // piece not identified: first copy, as before
        gene.genomic_position_to_index_strand_1(mutated_genomic_position_1, mutated_index_1, mutated_strand);

      // The mutated gene carries the new base at EVERY copy of the position, so a codon that holds
      // both copies changes at both.
      string mutated_gene_nt_sequence = gene_nt_sequence;
      vector<pair<int32_t,int8_t> > mutated_copies = gene.genomic_position_to_all_indices_strands_1(mutated_genomic_position_1);
      for (vector<pair<int32_t,int8_t> >::const_iterator itc = mutated_copies.begin(); itc != mutated_copies.end(); itc++) {
        mutated_gene_nt_sequence[indeterminate_codon_pos_offset_0 + itc->first - 1] = (itc->second == 1) ? mut[NEW_SEQ][0] : reverse_complement(mut[NEW_SEQ])[0];
      }

      // Set the codon position that is mutated (including offset for indeterminate_start)
      int32_t mutated_codon_pos_1 = 1 + (mutated_index_1 + indeterminate_codon_pos_offset_0 - 1) % 3;
      
      int32_t mutated_codon_number_1 = 1 + int(floor(indeterminate_codon_pos_offset_0 + mutated_index_1 - 1)/3);
      codon_ref_seq = gene_nt_sequence.substr((mutated_codon_number_1-1)*3, 3);
      
      // Save what we know so far
      codon_position = to_string<int32_t>(mutated_codon_pos_1); // 1-indexed
      codon_number = to_string<int32_t>(mutated_codon_number_1);
      aa_position = to_string<int32_t>(mutated_codon_number_1);
      
      if (codon_ref_seq.size() != 3) {
      //>> Deal with the edge case of a mutation happening in the broken part of a truncated reading frame!!
        WARN("Mutation in last codon of CDS feature with nucleotide length that is not a multiple of 3: " + gene.get_locus_tag() + " (" + gene.name + ").\nMutation is given no snp_type and will appear as a generic coding mutation.\nIt is recommended that you fix this feature annotation in your reference file!");
        gene_position = "coding (" + gene_position + "/" + gene_nt_size + " nt)";
      } else {
      //>> Case of normal codon!
        aa_ref_seq = translate_codon(codon_ref_seq, gene.translation_table, ( gene.start_is_indeterminate() && (mutated_codon_number_1 == 1) ) ? 2 : mutated_codon_number_1, gene.get_locus_tag());
        
        // Mutated codon, from the mutated gene (already reverse-complemented for a reverse-strand gene)
        codon_new_seq = mutated_gene_nt_sequence.substr((mutated_codon_number_1-1)*3, 3);
        aa_new_seq = translate_codon(codon_new_seq, gene.translation_table, ( gene.start_is_indeterminate() && (mutated_codon_number_1 == 1) ) ? 2 : mutated_codon_number_1, gene.get_locus_tag());
        transl_table = to_string(gene.translation_table);
        
        if ((aa_ref_seq != "*") && (aa_new_seq == "*"))
          snp_type = "nonsense";
        else if (aa_ref_seq != aa_new_seq)
          snp_type = "nonsynonymous";
        else
          snp_type = "synonymous";
      }
    }
    
    codon_position_is_indeterminate_list.push_back(codon_position_is_indeterminate);
    codon_position_list.push_back(codon_position);
    codon_number_list.push_back(codon_number);
    aa_position_list.push_back(aa_position);
    codon_ref_seq_list.push_back(codon_ref_seq);
    codon_new_seq_list.push_back(codon_new_seq);
    aa_ref_seq_list.push_back(aa_ref_seq);
    aa_new_seq_list.push_back(aa_new_seq);
    transl_table_list.push_back(transl_table);
    
    // --------------  Begin "genes_inactivated" field
    if (mut.is_mutation()) {
      
      // Can only be one of inactivating and overlapping
      if (mutation_overlapping_gene_is_inactivating(mut, snp_type, start, end, gene, inactivating_overlap_fraction, inactivating_size_cutoff)) {
        genes_inactivated_list.push_back(gene.name);
        locus_tags_inactivated_list.push_back(gene.get_locus_tag());
      } else {
        genes_overlapping_list.push_back(gene.name);
        locus_tags_overlapping_list.push_back(gene.get_locus_tag());
      }
      
    }
    // --------------  End "genes_inactivated" field
    
    // Push everything on the list
    gene_name_list.push_back(gene_name);
    gene_product_list.push_back(gene_product);
    locus_tag_list.push_back(locus_tag);
    gene_position_list.push_back(gene_position);
    gene_strand_list.push_back(gene_strand);
    snp_type_list.push_back(snp_type);
  }
  
  // These are always present for every gene
  mut["gene_name"] = join(gene_name_list, multiple_separator);
  mut["gene_product"] = join(gene_product_list, multiple_separator);
  mut["locus_tag"] = join(locus_tag_list, multiple_separator);
  mut["gene_position"] = join(gene_position_list, multiple_separator);
  mut["gene_strand"] = join(gene_strand_list, multiple_separator);
  mut["snp_type"] = join(snp_type_list, multiple_separator);
  
  // These may not be present
  mut["codon_position_is_indeterminate"] = list_to_entry(codon_position_is_indeterminate_list, "0");
  mut["codon_position"] = list_to_entry(codon_position_list, "NA");
  mut["codon_number"] = list_to_entry(codon_number_list, "NA");
  mut["aa_position"] = list_to_entry(aa_position_list, "NA");
  mut["codon_ref_seq"] = list_to_entry(codon_ref_seq_list, "NA");
  mut["codon_new_seq"] = list_to_entry(codon_new_seq_list, "NA");
  mut["aa_ref_seq"] = list_to_entry(aa_ref_seq_list, "NA");
  mut["aa_new_seq"] = list_to_entry(aa_new_seq_list, "NA");
  mut["transl_table"] = list_to_entry(transl_table_list, "NA");
  
  if (genes_inactivated_list.size() > 0)
    mut["genes_inactivated"] = join(genes_inactivated_list, ",");
  if (locus_tags_inactivated_list.size() > 0)
    mut["locus_tags_inactivated"] = join(locus_tags_inactivated_list, ",");
  if (genes_overlapping_list.size() > 0)
    mut["genes_overlapping"] = join(genes_overlapping_list, ",");
  if (locus_tags_overlapping_list.size() > 0)
    mut["locus_tags_overlapping"] = join(locus_tags_overlapping_list, ",");
}
  
void cReferenceSequences::annotate_1_mutation(cDiffEntry& mut, uint32_t start, uint32_t end, bool repeat_override, bool ignore_pseudogenes, double inactivating_overlap_fraction, int32_t inactivating_size_cutoff, int32_t promoter_distance, const vector<cGeneInterval>* genes)
{
  
  // Initialize everything, even though we don't always use it.
  // This is important if our input is a GenomeDiff that already
  // has some of this information in it.
  mut["locus_tag"] = "";
  mut["aa_position"] = "";
  mut["aa_ref_seq"] = "";
  mut["aa_new_seq"] = "";
  mut["codon_position"] = "";
  mut["codon_ref_seq"] = "";
  mut["codon_new_seq"] = "";
  mut["gene_name"] = "";
  mut["gene_position"] = "";
  mut["gene_strand"] = "";
  mut["gene_product"] = "";
  
  mut["genes_overlapping"] = "";
  mut["locus_tags_overlapping"] = "";

  // ^
  // Overlaps ANY part of these genes
  
  mut["genes_inactivated"] = "";
  mut["locus_tags_inactivated"] = "";

  // ^
  // This is a SUBSET of genes_overlapping
  // Must overlap just one gene
  // For mutations within first inactivating_overlap_fraaction of a gene's length, includes:
  //  SNP if it is a nonsense mutation AND gene is protein coding.
  //  INS/DEL/SUB if it is inframe AND the size change is <= frameshift_cutoff nt AND gene is protein coding.
  //  INS/DEL/SUB if the size change is >=inactivating_size_cutoff nt for all genes
  //  MOB for all genes
  
  mut["genes_promoter"] = "";
  mut["locus_tags_promoter"] = "";

  // ^
  // Does NOT overlap gene and occurs within an intergenic region
  // within a region extending upstream of the start codon by promoter_distance
  // If two genes qualify due to divergent transcription (<-- -->), both may be included
  
  
  string seq_id = mut["seq_id"];

  cFeatureLocationList& gene_list_ref = (*this)[seq_id].m_gene_locations;
  cFeatureLocationList& repeat_list_ref = (*this)[seq_id].m_repeat_locations;

  int32_t size = end - start + 1;

  cFeatureLocation* prev_gene_loc(NULL);
  cFeatureLocation* next_gene_loc(NULL);
  vector<cFeatureLocation*> within_gene_locs;
  vector<cFeatureLocation*> between_gene_locs;
  vector<cFeatureLocation*> inside_left_gene_locs;
  vector<cFeatureLocation*> inside_right_gene_locs;

  cFeatureLocation* repeat_ptr(NULL);
  if (repeat_override)
  {
    assert(start == end);
    repeat_ptr = get_overlapping_feature(repeat_list_ref, start);
    if (repeat_ptr != NULL)
    {
      within_gene_locs.push_back(repeat_ptr);
    }
  }

  if (repeat_ptr == NULL)
    find_nearby_genes(genes ? *genes : gene_intervals(gene_list_ref), start, end, within_gene_locs, between_gene_locs, inside_left_gene_locs, inside_right_gene_locs, prev_gene_loc, next_gene_loc);

  // --------------  Begin intergenic mutation
  if (within_gene_locs.size() + between_gene_locs.size() + inside_left_gene_locs.size() + inside_right_gene_locs.size() == 0)
  {
    if ((mut._type == SNP) || (mut._type == RA)) {
      mut["snp_type"] = "intergenic";
    }
    
    cGeneFeature prev_gene, next_gene;
    if (prev_gene_loc) prev_gene = (cGeneFeature)*(prev_gene_loc->get_feature());
    if (next_gene_loc) next_gene = (cGeneFeature)*(next_gene_loc->get_feature());
    
    // --------------  Begin "genes_promoter" field
    
    // Code for assigning to multiple promoters
    //   * At most it will be the two closest genes on each side of the mutation
    
    if (mut.is_mutation()) {
      int32_t prev_gene_distance(numeric_limits<int32_t>::max()), next_gene_distance(numeric_limits<int32_t>::max());
      if (prev_gene.name.size() > 0) {
        int32_t start_coord = mut.get_reference_coordinate_start().get_position();
        for (cFeatureLocationList::iterator it = prev_gene.m_locations.begin(); it != prev_gene.m_locations.end(); it++) {
          if (it->get_strand() == -1) {
            int32_t dist = start - it->get_end_1();
            prev_gene_distance = min(dist, prev_gene_distance);
          }
        }
      }
      if (next_gene.name.size() > 0) {
        int32_t start_coord = mut.get_reference_coordinate_start().get_position();
        for (cFeatureLocationList::iterator it = next_gene.m_locations.begin(); it != next_gene.m_locations.end(); it++) {
          if (it->get_strand() == +1) {
            int32_t dist = it->get_start_1() - end;
            next_gene_distance = min(dist, next_gene_distance);
          }
        }
      }
      
      vector<string> genes_promoter_list;
      vector<string> locus_tags_promoter_list;

      if (prev_gene_distance <= promoter_distance) {
        genes_promoter_list.push_back(prev_gene.name);
        locus_tags_promoter_list.push_back(prev_gene.get_locus_tag());
      }
      
      if (next_gene_distance <= promoter_distance) {
        genes_promoter_list.push_back(next_gene.name);
        locus_tags_promoter_list.push_back(next_gene.get_locus_tag());
      }
      
      mut["genes_promoter"] = join(genes_promoter_list, ",");
      mut["locus_tags_promoter"] = join(locus_tags_promoter_list, ",");

    }
    
    // --------------  End "genes_promoter" field
    
    mut["gene_strand"] += (prev_gene.name.size() > 0) ? gene_strand_to_string(prev_gene_loc->get_strand() == 1) : no_gene_name;
    mut["gene_strand"] += intergenic_separator;
    mut["gene_strand"] += (next_gene.name.size() > 0) ? gene_strand_to_string(next_gene_loc->get_strand() == 1) : no_gene_name;
    
    mut["gene_name"] += (prev_gene.name.size() > 0) ? prev_gene.name : no_gene_name;
    mut["gene_name"] += intergenic_separator;
    mut["gene_name"] += (next_gene.name.size() > 0) ? next_gene.name : no_gene_name;

    mut["locus_tag"] += (prev_gene.get_locus_tag().size() > 0) ? prev_gene.get_locus_tag() : no_gene_name;
    mut["locus_tag"] += intergenic_separator;
    mut["locus_tag"] += (next_gene.get_locus_tag().size() > 0) ? next_gene.get_locus_tag() : no_gene_name;

    mut["gene_position"] += "intergenic (";
    if (prev_gene.name.size() > 0)
    {
      mut["gene_position"] += prev_gene_loc->is_top_strand() ? "+" : "-"; //hyphen
      mut["gene_position"] += to_string(start - prev_gene_loc->get_end_1());
    }
    else
    {
      mut["gene_position"] += no_gene_name;
    }
    mut["gene_position"] += intergenic_separator;
    if (next_gene.name.size() > 0)
    {
      mut["gene_position"] += next_gene_loc->is_top_strand() ? "-" : "+"; //hyphen
      mut["gene_position"] += to_string(next_gene_loc->get_start_1() - end);
    }
    else
    {
      mut["gene_position"] += no_gene_name; //en-dash
    }
    mut["gene_position"] += ")";

    mut["gene_product"] += (prev_gene.product.size() > 0) ? prev_gene.product : no_gene_name; //en-dash
    mut["gene_product"] += intergenic_separator;
    mut["gene_product"] += (next_gene.product.size() > 0) ? next_gene.product : no_gene_name; //en-dash

    return;
  }
  // --------------  End intergenic mutation
  
  // --------------  Begin mutation is completely contained in one or more genes
  else if (within_gene_locs.size() > 0)
  {
    annotate_1_mutation_in_genes(mut, within_gene_locs, start, end, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance);
  }
  // --------------  End mutation is completely contained in one or more genes

  
  // --------------  Begin mutation contains several genes or overlaps the ends of a genes
  else if (between_gene_locs.size() + inside_left_gene_locs.size() + inside_right_gene_locs.size() > 0)
  {

    vector<string> gene_name_list, locus_tag_list; // human readable, indicates partial overlaps with brackets []

    for (vector<cFeatureLocation*>::iterator it=inside_left_gene_locs.begin(); it != inside_left_gene_locs.end(); it++)
    {
      cGeneFeature gene = (cGeneFeature)(*((*it)->get_feature()));

      gene_name_list.push_back("[" + gene.name + "]");

      if (gene.get_locus_tag().size()) {
        locus_tag_list.push_back("[" + gene.get_locus_tag() + "]");
      }

    }
    for (vector<cFeatureLocation*>::iterator it=between_gene_locs.begin(); it != between_gene_locs.end(); it++)
    {
      cGeneFeature gene = (cGeneFeature)(*((*it)->get_feature()));
      
      gene_name_list.push_back(gene.name);

      if (gene.get_locus_tag().size()) {
        locus_tag_list.push_back("[" + gene.get_locus_tag() + "]");
      }

    }
    for (vector<cFeatureLocation*>::iterator it=inside_right_gene_locs.begin(); it != inside_right_gene_locs.end(); it++)
    {
      cGeneFeature gene = (cGeneFeature)(*((*it)->get_feature()));

      gene_name_list.push_back("[" + gene.name + "]");

      if (gene.get_locus_tag().size()) {
        locus_tag_list.push_back("[" + gene.get_locus_tag() + "]");
      }

    }
    
    // --------------  Begin "genes_inactivated" and other genes fields
    vector<string> genes_overlapping_list, locus_tags_overlapping_list; // straight list of genes

    if (mut.is_mutation()) {
    
      vector<string> inactivated_gene_list, inactivated_locus_tag_list;

      for (vector<cFeatureLocation*>::iterator it = inside_left_gene_locs.begin(); it != inside_left_gene_locs.end(); it++) {
        
        cGeneFeature gene = (cGeneFeature)(*((*it)->get_feature()));
        
        if (mutation_overlapping_gene_is_inactivating(mut, "", start, end, gene, inactivating_overlap_fraction, inactivating_size_cutoff)) {
          inactivated_gene_list.push_back(gene.name);
          inactivated_locus_tag_list.push_back(gene.get_locus_tag());
        } else {
          genes_overlapping_list.push_back(gene.name);
          locus_tags_overlapping_list.push_back(gene.get_locus_tag());
        }
        
      }
      
      // Note difference for within is that we know these are inactivating for DEL and not for INV (or others?)
      // Also, we don't count internal genes as overlapping for an INV
      for (vector<cFeatureLocation*>::iterator it = between_gene_locs.begin(); it != between_gene_locs.end(); it++) {
        
        cGeneFeature gene = (cGeneFeature)(*((*it)->get_feature()));
        
        if (mut._type == DEL) {
          inactivated_gene_list.push_back(gene.name);
          inactivated_locus_tag_list.push_back(gene.get_locus_tag());
        } else if (mut._type != INV) {
          genes_overlapping_list.push_back(gene.name);
          locus_tags_overlapping_list.push_back(gene.get_locus_tag());
        }
      }
      
      for (vector<cFeatureLocation*>::iterator it = inside_right_gene_locs.begin(); it != inside_right_gene_locs.end(); it++) {
        
        cGeneFeature gene = (cGeneFeature)(*((*it)->get_feature()));
        
        if (mutation_overlapping_gene_is_inactivating(mut, "", start, end, gene, inactivating_overlap_fraction, inactivating_size_cutoff)) {
          inactivated_gene_list.push_back(gene.name);
          inactivated_locus_tag_list.push_back(gene.get_locus_tag());
        } else {
          genes_overlapping_list.push_back(gene.name);
          locus_tags_overlapping_list.push_back(gene.get_locus_tag());
        }
        
      }
      
      mut["genes_inactivated"] = join(inactivated_gene_list, ",");
      mut["locus_tags_inactivated"] = join(inactivated_locus_tag_list, ",");
      
      mut["genes_overlapping"] = join(genes_overlapping_list, ",");
      mut["locus_tags_overlapping"] = join(locus_tags_overlapping_list, ",");
      
    }
    
    // --------------  End "genes_inactivated" field
    
    // We ended up calling this function a lot.
    mut["gene_product"] = join(gene_name_list, gene_list_separator);

    if (gene_name_list.size() == 1) {
      mut["gene_name"] = gene_name_list[0];
    } else {
      mut["gene_name"] = gene_name_list.front() + gene_range_separator + gene_name_list.back();  //en-dash
    }

    if (locus_tag_list.size() == 1) {
      mut["locus_tag"] = locus_tag_list[0];
    }
    else if (locus_tag_list.size() > 1) {
      mut["locus_tag"] = locus_tag_list.front() + gene_range_separator + locus_tag_list.back();  //en-dash
    }
  }
  // --------------  End mutation contains several genes or overlaps the ends of a genes
  
}
  
// Adds "mutation_category" to GD entry
void cReferenceSequences::categorize_1_mutation(cDiffEntry& mut, int32_t large_size_cutoff)
{
  if (mut._type == SNP) {
    
    ASSERT(mut.entry_exists("snp_type"), "Attempt to classify SNP before annotating its snp type");
    mut["mutation_category"] = "snp_" + mut["snp_type"];
    
  } else if (mut._type == DEL) {
    
    if (from_string<int32_t>(mut["size"]) > large_size_cutoff) {
      mut["mutation_category"] = "large_deletion";
    } else {
      mut["mutation_category"] = "small_indel";
    }
    
  } else if (mut._type == INS) {
    int32_t ins_size = mut[NEW_SEQ].size();
    
    if (ins_size > large_size_cutoff) {
      mut["mutation_category"] = "large_insertion";
    } else {
      mut["mutation_category"] = "small_indel";
    }
    
  } else if (mut._type == SUB) {
    int32_t old_size = from_string<int32_t>(mut[SIZE]);
    int32_t new_size = mut[NEW_SEQ].size();
    
    if (abs(new_size - old_size) > large_size_cutoff) {
      mut["mutation_category"] ="large_substitution";
    } else {
      mut["mutation_category"] = "small_indel";
    }
  } else if (mut._type == CON) {
    
    mut["mutation_category"] = "gene_conversion";
    
  } else if (mut._type == MOB) {
    
    mut["mutation_category"] = "mobile_element_insertion";
    
  } else if (mut._type == AMP) {
    int32_t this_size = from_string<uint32_t>(mut[SIZE]) * (from_string<uint32_t>(mut["new_copy_number"]) - 1);
    
    if (this_size > large_size_cutoff) {
      mut["mutation_category"] = "large_amplification";
    } else {
      mut["mutation_category"] = "small_indel";
    }
    
  } else if (mut._type == INV) {
    
    mut["mutation_category"] = "inversion";
    
  } else if (mut._type == INT) {
    
    mut["mutation_category"] = "integration";
    
  } else {
    ERROR("Could not classify mutation:\n" + mut.as_string());
  }

}

void cReferenceSequences::annotate_mutations(cGenomeDiff& gd, bool only_muts, bool ignore_pseudogenes, bool compare_mode, int32_t large_size_cutoff, bool verbose, double inactivating_overlap_fraction, int32_t inactivating_size_cutoff, int32_t promoter_distance)
{
  //keep track of other mutations that affect SNPs
  //because we may double-hit a codon
  //=>must be sure that these are from the same input file...so special flag for compare mode!

  // The proper way to do this is to create list of SNPs that have been hit
  // hashed by gene protein accession ID and AA position within gene
  // and have the annotation point to them (and back at them)
  // so that the codon will be correctly updated with all changes and we can notify the
  // changes that their SNP_type is not really SNP, but multiple hit SNP.
  
  // Be sure that we are sorted.
  gd.sort();
  
  diff_entry_list_t muts = gd.show_list();
  
  string default_key = "default";
  vector<string>compare_key_list;
  if (compare_mode && muts.size()) {
    diff_entry_ptr_t p = *muts.begin();
    for(cDiffEntry::iterator it = p->begin(); it != p->end(); ++it) {
      if (it->first.compare(0, 10, "frequency_") == 0) {
        compare_key_list.push_back(it->first);
      }
    }
  }
  if (compare_key_list.size() == 0) compare_key_list.push_back(default_key);
  
  map<string, list<cDiffEntry*> > snp_muts;

  // Every entry is compared to all of the genes on its sequence
  map<string, vector<cGeneInterval> > genes_by_seq_id;
  for (vector<cAnnotatedSequence>::iterator it_as = this->begin(); it_as != this->end(); it_as++)
    genes_by_seq_id[it_as->m_seq_id] = gene_intervals(it_as->m_gene_locations);

  for (diff_entry_list_t::iterator it=muts.begin(); it!=muts.end(); it++)
  {
    cDiffEntry& mut= **it;
    if (verbose) cerr << "Annotating: " << mut << endl;

    if (only_muts && !(mut.is_mutation())) continue;
    
    switch (mut._type)
    {
      case SNP:{
        annotate_1_mutation(mut, mut.get_reference_coordinate_start().get_position(), mut.get_reference_coordinate_end().get_position(), false, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[mut[SEQ_ID]]);
      } break;
        
      case SUB:
      case DEL:
      case INS:
      case CON:
      case INT:
      case MOB:
      case AMP:
      case INV: {
        annotate_1_mutation(mut, mut.get_reference_coordinate_start().get_position(), mut.get_reference_coordinate_end().get_position(), false, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[mut[SEQ_ID]]);
      } break;
        
      case JC:
      case DP:
      case PD:{
        cDiffEntry side_1;
        side_1[SEQ_ID] = mut["side_1_seq_id"];
        annotate_1_mutation(side_1, from_string<int32_t>(mut["side_1_position"]), from_string<int32_t>(mut["side_1_position"]), true, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[side_1[SEQ_ID]]);
        //copy over entries with prefix
        for(diff_entry_map_t::iterator it=side_1.begin(); it!=side_1.end(); it++)
        {
          mut["side_1_" + it->first] = it->second;
        }
        
        cDiffEntry side_2;
        side_2[SEQ_ID] = mut["side_2_seq_id"];
        annotate_1_mutation(side_2, from_string<int32_t>(mut["side_2_position"]), from_string<int32_t>(mut["side_2_position"]), true, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[side_2[SEQ_ID]]);
        //copy over entries with prefix
        for(diff_entry_map_t::iterator it=side_2.begin(); it!=side_2.end(); it++)
        {
          mut["side_2_"+ it->first] = it->second;
        }
        
      } break;
        
      case RA:{
        annotate_1_mutation(mut, from_string<int32_t>(mut["position"]), from_string<int32_t>(mut["position"]), false, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[mut[SEQ_ID]]);
      } break;
        
      case MC:{
        annotate_1_mutation(mut, from_string<int32_t>(mut["start"]), from_string<int32_t>(mut["end"]), false, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[mut[SEQ_ID]]);
      } break;
        
      case CN:{
        annotate_1_mutation(mut, from_string<int32_t>(mut["start"]), from_string<int32_t>(mut["end"]), false, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[mut[SEQ_ID]]);
      } break;

      case SC:
      case MP:{
        // Annotate the single soft-clipping / missing-pair position like a JC side
        // (repeat_override=true) so that gene/product/annotation fields are populated for the
        // evidence item.
        annotate_1_mutation(mut, from_string<int32_t>(mut[POSITION]), from_string<int32_t>(mut[POSITION]), true, ignore_pseudogenes, inactivating_overlap_fraction, inactivating_size_cutoff, promoter_distance, &genes_by_seq_id[mut[SEQ_ID]]);
      } break;

      default:{
      } break;
    }
    
    // Add start and end position info and perform mutation classification
    if (mut.is_mutation()) {
      
      int32_t ref_start_1 = mut.get_reference_coordinate_start().get_position();
      int32_t ref_end_1 = mut.get_reference_coordinate_end().get_position();
      
      mut["position_start"] = to_string<int32_t>(ref_start_1);
      mut["position_end"] = to_string<int32_t>(ref_end_1);
      
      // New 2019-06-26: Add reference sequence
      if (ref_end_1 - ref_start_1 + 1 > 20) {
        mut["ref_seq"] = to_string<int32_t>(ref_end_1 - ref_start_1 + 1) + "-bp";
      } else {
        mut["ref_seq"] = this->get_sequence_1(mut[SEQ_ID], ref_start_1, ref_end_1);
      }
      
      // @JEB: We look for repeat sequence in original reference sequence.
      //       This saves us from possibly looking at a shifted location...
      if (mut._type == MOB) {
        string rep_string = this->repeat_family_sequence(mut["repeat_name"], from_string<int16_t>(mut["strand"]));
        mut["repeat_size"] = to_string(rep_string.length()); // saving this for shifting
      }
      
      categorize_1_mutation(mut, large_size_cutoff);
    }
    
    // Track codon hits for multiple SNPs (or RA) in same codon.
    if ( ( mut._type == SNP || mut._type == RA ) && mut.entry_exists("codon_number") && mut.entry_exists("codon_position") ) {
      for(vector<string>::iterator itc = compare_key_list.begin(); itc != compare_key_list.end(); ++itc) {
        if (*itc == default_key) {
          snp_muts[default_key].push_back(&mut);
        } else {
          if (verbose) {
            cout << *itc << endl;
            cout << mut.as_string() << endl;
          }
          if ( from_string<double>(mut[*itc]) != 0)
            snp_muts[*itc].push_back(&mut);
        }
      }
    }
  }
  
  // @JEB 2020-05-24 Sped up this step by enforcing a lookahead distance and inserting wrapped entries
  //
  // Scan SNPs to see if they affect the same codon, merge changes, and 
  // update amino acid changes. Assumes the lists of snps are sorted.
  
  const uint32_t k_num_entries_to_look_ahead(6);
  for(vector<string>::iterator it_key = compare_key_list.begin(); it_key != compare_key_list.end(); it_key++) {
    string on_key = *it_key;
    
    /*
    // Debug
    cout << "====" << endl;
    for (list<cDiffEntry*>::iterator it_i = snp_muts[on_key].begin(); it_i != snp_muts[on_key].end(); it_i++){
      cDiffEntry& i = **it_i;
      cout << i.as_string() << endl;
    }
     */
    
    // We need to fix copy entries from the beginning of each seq_id to the end of each seq_id in order to wrap around the origin
    // There's no need to check if it is circular. The distance calculation later takes care of this
    list<cDiffEntry*> seq_id_begin_list;
    list<cDiffEntry*>& this_gd_list(snp_muts[on_key]);
    
    string current_seq_id;
    uint32_t begin_count(0);
    for (list<cDiffEntry*>::iterator it_i = this_gd_list.begin(); it_i != this_gd_list.end(); it_i++){
      cDiffEntry& i = **it_i;
      if (i["seq_id"] != current_seq_id){
        begin_count = 0;
        if (current_seq_id.size() > 0) {
          // Insert after the one before... resetting it_i to the end of this seq_id
          this_gd_list.insert(std::prev(it_i), seq_id_begin_list.begin(), seq_id_begin_list.end());
          seq_id_begin_list.clear();
        }
        current_seq_id = i["seq_id"];
      } else {
        begin_count++;
      }
      
      // If we are at the beginning of the seq_id add to the list we will concatenate to the end of the seq_id
      if (begin_count < k_num_entries_to_look_ahead) {
        seq_id_begin_list.push_back(*it_i);
      }
    }
    // Insert at the end of the last seq_id
    this_gd_list.insert(this_gd_list.end(), seq_id_begin_list.begin(), seq_id_begin_list.end());
    
    /*
    // Debug
    cout << "====" << endl;
    for (list<cDiffEntry*>::iterator it_i = snp_muts[on_key].begin(); it_i != snp_muts[on_key].end(); it_i++){
      cDiffEntry& i = **it_i;
      cout << i.as_string() << endl;
    }
     */
    
    for (list<cDiffEntry*>::iterator it_i = snp_muts[on_key].begin(); it_i != snp_muts[on_key].end(); it_i++){
      cDiffEntry& i = **it_i;
      
      //cout << "+++" << i.as_string() << endl;

      
      string i_seq_id = i["seq_id"];
      int32_t i_position = from_string<int32_t>(i["position"]);
      
      vector<string> codon_number_list_i = split(i["codon_number"], multiple_separator);
      vector<string> codon_position_list_i = split(i["codon_position"], multiple_separator);

      for (size_t ii = 0; ii < codon_number_list_i.size(); ii++) {
      
        if ((codon_number_list_i[ii] == "") || (codon_position_list_i[ii] == ""))
          continue;
        int32_t i_codon_number = from_string<int32_t>(codon_number_list_i[ii]);
        
        // @JEB -- now look at most 10 snp muts ahead... greatly bounding the search
        uint32_t look_ahead_index = 0;
        for (list<cDiffEntry*>::iterator it_j= std::next(it_i); it_j != snp_muts[on_key].end(); it_j++) {
          look_ahead_index++;
          if (look_ahead_index > k_num_entries_to_look_ahead)
            break;
          cDiffEntry& j = **it_j;
          //cout << "***" << j.as_string() << endl;
          
          string j_seq_id = j["seq_id"];
          int32_t j_position = from_string<int32_t>(j["position"]);
          
          if (i_seq_id != j_seq_id)
            continue;
          
          // This skips cases of the same SNP and RA
          if (i_position == j_position)
            continue;
          
          vector<string> codon_number_list_j = split((**it_j)["codon_number"], multiple_separator);
          vector<string> codon_position_list_j = split((**it_j)["codon_position"], multiple_separator);
          
          for (size_t jj = 0; jj < codon_number_list_j.size(); jj++) {
            
            if ((codon_number_list_j[jj] == "") || (codon_position_list_j[jj] == ""))
              continue;
            int32_t j_codon_number = from_string<int32_t>(codon_number_list_j[jj]);
            
            if (i_codon_number != j_codon_number)
              continue;
            
            int32_t i_codon_position = from_string<int32_t>(codon_position_list_i[ii]);
            int32_t j_codon_position = from_string<int32_t>(codon_position_list_j[jj]);
            
            if ((*this)[i_seq_id].get_circular_distance_1(i_position, j_position) != abs(i_codon_position-j_codon_position))
              continue;
            
            // Only do this for SNPs that are not 100% frequency.
            //
            // Through mutation_frequency(), because this list holds RA evidence as well as SNP
            // mutations (see where snp_muts is filled). Evidence reports its fitted estimate in
            // [frequency] and its call in [prediction], so a fixed RA entry reads 0.982 here and a
            // bare != 1.0 test would treat two consensus SNPs sharing a codon as polymorphic --
            // degrading their codon_new_seq to N and aa_new_seq to '?'.
            if (   (i.entry_exists(FREQUENCY) && ( from_string<double>(i.mutation_frequency()) != 1.0 ))
                || (j.entry_exists(FREQUENCY) && ( from_string<double>(j.mutation_frequency()) != 1.0 )) )
            {
              
              // Create the field for marking multiple SNPs in the same codon if necessary
              if (!i.entry_exists("multiple_polymorphic_SNPs_in_same_codon")) {
                vector<string> empty(codon_number_list_i.size(), "0");
                i["multiple_polymorphic_SNPs_in_same_codon"] = join(empty, multiple_separator);
              }
                
              // Fill in this one as a multiple hit
              {
                vector<string> current = split(i["multiple_polymorphic_SNPs_in_same_codon"], multiple_separator);
                current[ii] = "1";
                i["multiple_polymorphic_SNPs_in_same_codon"] = join(current, multiple_separator);
              }
              
              // Create the field for marking multiple SNPs in the same codon if necessary
              if (!j.entry_exists("multiple_polymorphic_SNPs_in_same_codon")) {
                vector<string> empty(codon_number_list_j.size(), "0");
                j["multiple_polymorphic_SNPs_in_same_codon"] = join(empty, multiple_separator);
              }
              
              // Fill in this one as a multiple hit
              {
                vector<string> current = split(j["multiple_polymorphic_SNPs_in_same_codon"], multiple_separator);
                current[jj] = "1";
                j["multiple_polymorphic_SNPs_in_same_codon"] = join(current, multiple_separator);
              }
              
              continue;
            }
            
            vector<string> codon_new_seq_list_i = split(i["codon_new_seq"], multiple_separator);
            string new_codon = codon_new_seq_list_i[ii];
            vector<string> codon_new_seq_list_j = split(j["codon_new_seq"], multiple_separator);
            vector<string> codon_ref_seq_list_j = split(j["codon_ref_seq"], multiple_separator);

            // Add j's change by copying every base where j's own mutated codon differs from the
            // reference codon. Usually that is the one base at j_codon_position, but a base that a
            // join() lists twice can sit twice in one codon, and j's codon then has both copies changed.
            if ( (jj < codon_new_seq_list_j.size()) && (jj < codon_ref_seq_list_j.size())
                && (codon_new_seq_list_j[jj].size() == 3) && (codon_ref_seq_list_j[jj].size() == 3) && (new_codon.size() == 3) ) {
              for (size_t k = 0; k < 3; k++) {
                if (codon_new_seq_list_j[jj][k] != codon_ref_seq_list_j[jj][k])
                  new_codon[k] = codon_new_seq_list_j[jj][k];
              }
            } else {
              char new_char = j["new_seq"][0];
              if (i["gene_strand"] == gene_strand_reverse_char) new_char = reverse_complement(new_char);
              new_codon[j_codon_position - 1] = new_char;
            }

            vector<string> aa_new_seq_list_i = split(i["aa_new_seq"], multiple_separator);
            vector<string> aa_new_seq_list_j = split(j["aa_new_seq"], multiple_separator);
            
            // If translation table is NA, then we don't translate for that gene!
            vector<string> transl_table_list_i = split(i["transl_table"], multiple_separator);
            vector<string> transl_table_list_j = split(j["transl_table"], multiple_separator);

            // The explicit <uint32_t> matters: a bare from_string() used to pick a bool overload, turning
            // both the table and the codon number into 1, so that every combined codon was translated
            // with the *initiation* codon table (CTG/TTG => M) no matter where it was in the gene.
            //
            // The first codon of a gene whose start is indeterminate is not an initiation codon, so, as
            // when annotating a single SNP, it is translated as codon 2. The gene is not in scope here,
            // but [codon_position_is_indeterminate] is "1" for exactly the genes with such a start (and
            // the field is empty when that is none of them).
            vector<string> start_is_indeterminate_list_i = split(i["codon_position_is_indeterminate"], multiple_separator);
            vector<string> start_is_indeterminate_list_j = split(j["codon_position_is_indeterminate"], multiple_separator);

            if (transl_table_list_i[ii] != "NA") {
              bool start_is_indeterminate = (ii < start_is_indeterminate_list_i.size()) && (start_is_indeterminate_list_i[ii] == "1");
              codon_new_seq_list_i[ii] = new_codon;
              aa_new_seq_list_i[ii] =  translate_codon(new_codon, from_string<uint32_t>(transl_table_list_i[ii]), ( start_is_indeterminate && (i_codon_number == 1) ) ? 2 : static_cast<uint32_t>(i_codon_number));
            }
            if (transl_table_list_j[jj] != "NA") {
              bool start_is_indeterminate = (jj < start_is_indeterminate_list_j.size()) && (start_is_indeterminate_list_j[jj] == "1");
              codon_new_seq_list_j[jj] = new_codon;
              aa_new_seq_list_j[jj] =  translate_codon(new_codon, from_string<uint32_t>(transl_table_list_j[jj]), ( start_is_indeterminate && (j_codon_number == 1) ) ? 2 : static_cast<uint32_t>(j_codon_number));
            }
            i["codon_new_seq"] = join(codon_new_seq_list_i, multiple_separator);
            j["codon_new_seq"] = join(codon_new_seq_list_j, multiple_separator);
            i["aa_new_seq"] = join(aa_new_seq_list_i, multiple_separator);
            j["aa_new_seq"] = join(aa_new_seq_list_j, multiple_separator);
            
            // @JEB: Debatable what we should do with SNP-type here. For now it remains that of the single mutations...
          }
        }
      }
    } // SNP handling
  }//for
}


std::string GetWord(std::string &s) {
  RemoveLeadingWhitespace(s);
  int found = s.find_first_of(" =\n\r");
  std::string w = s.substr(0,found);
  s.erase(0, found);
  return w;
}


void RemoveLeadingWhitespace(std::string &s) {
  int found = s.find_first_not_of(" \t");
  s.erase(0,found);
}

void RemoveLeadingTrailingWhitespace(std::string &s) {
  int found = s.find_first_not_of(" \t\n\r");
  s.erase(0,found);
  found = s.find_last_not_of(" \t\n\r");
  s.erase(found+1,s.length());
}

  
/*
 Count the number of nonmatching bases in the alignment between the read and reference sequences
   Unmatched (padded) bases at the end of a read count as mismatches.
 */
uint32_t alignment_mismatches(const alignment_wrapper& a, const cReferenceSequences& ref_seq_info)
{
  bool verbose = false;
  uint32_t mismatches = 0;

  const string ref_string = ref_seq_info[a.reference_target_id()].get_sequence_1(a.reference_start_1(), a.reference_end_1());
  uint32_t ref_pos = 0;

  string read_string = a.read_char_sequence().substr(a.query_start_0(), a.query_match_length());
  uint32_t read_pos = 0;

  uint32_t* cigar_list = a.cigar_array(); // cigar array for this alignment

  if (verbose)
  {
    cout << a.read_name() << endl;
  }

  for (uint32_t i = 0; i < a.cigar_array_length(); i++)
  {
    char op = cigar_list[i] & BAM_CIGAR_MASK;
    uint32_t len = cigar_list[i] >> BAM_CIGAR_SHIFT;

    // soft padding counts as a mismatch
    if (op == BAM_CSOFT_CLIP)
    {
      mismatches += len;
    }
    else if (op == BAM_CDEL)
    {
      mismatches += len;
      ref_pos += len;
    }
    else if (op == BAM_CINS)
    {
      mismatches += len;
      read_pos += len;
    }
    else if (op == BAM_CMATCH)
    {
      for (uint32_t j = 0; j < len; j++)
      {
        if (verbose)
        {
          cout << "REF: " << ref_pos << "  " << ref_string[ref_pos] << endl;
          cout << "READ: " << read_pos << "  " << read_string[read_pos] << endl;
        }
        if (ref_string[ref_pos] != read_string[read_pos])
        {
          mismatches++;
        }
        read_pos++;
        ref_pos++;
      }
    }
    else if (op == BAM_CEQUAL) {
      read_pos++;
      ref_pos++;
    } else if (op == BAM_CDIFF) {
      mismatches++;
      read_pos++;
      ref_pos++;
    }
    else if ( (op != BAM_CHARD_CLIP) && (op != BAM_CREF_SKIP) ) {
      ERROR("Unrecognized CIGAR operation in string: " + a.cigar_string());
    }
  }

  return mismatches;
}
  
  
/*
 Sometimes scoring by bowtie2 is inconsistent (the same alignment on different strands gives a slightly different "AS")
 This function is to recalculate the score.
 
 Assumes reads were aligned with thse scoring options:
 --ma 1 --mp 3 --np 0 --rdg 2,3 --rfg 2,3 --ignore-quals";

 NOTE: For some reason bowtie2 scores are still lower than given (perhaps due to qual issues)
 */
int32_t alignment_score(const alignment_wrapper& a, const cReferenceSequences& ref_seq_info)
{
  const int32_t match_score = +1;
  const int32_t mismatch_score = -3;
  const int32_t gap_open_score = -2;
  const int32_t gap_extend_score = -3;

  
  bool verbose = false;
  int32_t alignment_score = 0;
  
  const string ref_string = ref_seq_info[a.reference_target_id()].get_sequence_1(a.reference_start_1(), a.reference_end_1());
  uint32_t ref_pos = 0;
  
  string read_string = a.read_char_sequence().substr(a.query_start_0(), a.query_match_length());
  uint32_t read_pos = 0;
  
  uint32_t* cigar_list = a.cigar_array(); // cigar array for this alignment
  
  if (verbose)
  {
    cout << a.read_name() << endl;
  }
  
  for (uint32_t i = 0; i < a.cigar_array_length(); i++)
  {
    char op = cigar_list[i] & BAM_CIGAR_MASK;
    uint32_t len = cigar_list[i] >> BAM_CIGAR_SHIFT;
    
    if (op == BAM_CDEL)
    {
      alignment_score += gap_open_score;
      alignment_score += gap_extend_score*len;
      ref_pos += len;
    }
    else if (op == BAM_CINS)
    {
      alignment_score += gap_open_score;
      alignment_score += gap_extend_score*len;
      read_pos += len;
    }
    else if (op == BAM_CMATCH)
    {
      for (uint32_t j = 0; j < len; j++)
      {
        if (verbose)
        {
          cout << "REF: " << ref_pos << "  " << ref_string[ref_pos] << endl;
          cout << "READ: " << read_pos << "  " << read_string[read_pos] << endl;
        }
        
        alignment_score += (ref_string[ref_pos] != read_string[read_pos]) ? mismatch_score : match_score;
        read_pos++;
        ref_pos++;
      }
    }
    else if (op == BAM_CEQUAL) {
      alignment_score +=  match_score;
      read_pos++;
      ref_pos++;
    } else if (op == BAM_CDIFF) {
      alignment_score +=  mismatch_score;
      read_pos++;
      ref_pos++;
    }
    else if ((op != BAM_CSOFT_CLIP) && (op != BAM_CHARD_CLIP))
    {
      ERROR("Unrecognized CIGAR operation in string: " + a.cigar_string());
    }
  }
  
  return alignment_score;
}


namespace {

  // log10 P(base read correctly) and log10 P(base read as one specific WRONG base), indexed by the
  // raw BAM quality score. Tabulated because alignment_log10_likelihood() runs a per-base walk for
  // every alignment of every read, and a pow() per base would dominate it.
  struct base_quality_log10_table {
    double match[256];
    double mismatch[256];
    base_quality_log10_table() {
      for (int32_t q = 0; q < 256; q++) {
        // 0xff is the SAM/BAM sentinel for "quality unavailable", NOT a quality of 255. Read
        // literally it would make a base infinitely trustworthy -- the single most dangerous
        // misreading available here -- so it is given the no-information value instead.
        double eps = (q == 0xff) ? 0.75 : pow(10.0, -static_cast<double>(q) / 10.0);
        // Cap at 3/4, the error rate at which a base carries no information at all: there
        // (1-eps) and eps/3 are both 1/4, so the base contributes the same term under every
        // hypothesis and drops out of the ratio. Without the cap, Q0 gives eps = 1 and log10(0).
        if (eps > 0.75) eps = 0.75;
        match[q] = log10(1.0 - eps);
        mismatch[q] = log10(eps / 3.0);
      }
    }
  };
  const base_quality_log10_table g_base_quality_log10;

  inline double _base_log10_likelihood(char read_base, char ref_base, uint8_t qual)
  {
    return (read_base == ref_base) ? g_base_quality_log10.match[qual]
                                   : g_base_quality_log10.mismatch[qual];
  }

  // Charge for a read base this hypothesis cannot place at all, because extending the alignment
  // through its soft clip ran off the end of the reference sequence. log10(1/4) is the
  // maximum-entropy reading -- the hypothesis has no information about the base -- and it is
  // exactly the value the table above already assigns to a base whose quality carries no
  // information, so "unplaceable" and "unreadable" cost the same thing.
  //
  // Charging zero instead is the failure this exists to prevent: it asserts that the two
  // hypotheses are EQUALLY likely over bases only one of them explains, which is the same-data
  // violation that makes a likelihood ratio meaningless. Measured on tmv_plasmid_circular_deletion
  // _end_only, where the junction sits at the contig edge so every supporting read's reference
  // alignment clips off the end: 39% of the junction's 770 reads scored an exact ratio of 0 and the
  // reported frequency fell from 0.98 to 0.58 on evidence that was never weighed.
  //
  // KNOWN LIMITATION: a circular reference genuinely continues at the other end, and this does not
  // wrap. breseq treats a contig end as a hard boundary elsewhere too -- it predicts a junction at
  // the origin rather than joining across it -- so this is consistent with the surrounding model,
  // not with the biology.
  const double kUnplaceableBaseLog10 = -0.6020599913279624;   // log10(1/4)

} // anonymous namespace


/*
 Quality-aware companion to alignment_score(), used ONLY by the junction read weighting.
 See the declaration in reference_sequence.h for what it is for and why it is separate.

 Returns 100 * log10 P(read bases | this alignment's reference).
 */
int32_t alignment_log10_likelihood(const alignment_wrapper& a, const cReferenceSequences& ref_seq_info)
{
  // Gaps get no quality term -- a base quality says nothing about how likely an indel is -- so they
  // keep the affine penalty alignment_score() charges (-2 to open, -3 per base), converted into
  // log10 units at the 4-score-units-per-order-of-magnitude rate that the retired fixed `base` of
  // junction_read_weight() used to encode. This is the one modelling constant that survives, and it
  // applies only to indels; substitutions are now derived entirely from base qualities.
  const double log10_per_score_unit = log10(4.0);
  const double gap_open_log10   = -2.0 * log10_per_score_unit;
  const double gap_extend_log10 = -3.0 * log10_per_score_unit;

  const cAnnotatedSequence& target = ref_seq_info[a.reference_target_id()];
  const int32_t target_length = static_cast<int32_t>(target.get_sequence_length());

  uint32_t* cigar_list = a.cigar_array();
  const uint32_t cigar_length = a.cigar_array_length();

  // Soft-clipped bases are scored too, by extending the alignment straight through them against
  // this same reference. A likelihood ratio is only valid over the SAME data: when one hypothesis
  // explains a base and the other clips it, charging the clip nothing silently asserts that the two
  // are equally likely there -- and the unexplained bases are precisely the discriminating ones
  // this model exists to weigh. Under --end-to-end (breseq's default) bowtie2 clips little, so this
  // rarely fires, but when it does it is exactly on the marginal read that matters.
  uint32_t lead_clip = 0, trail_clip = 0;
  if (cigar_length > 0) {
    if ((cigar_list[0] & BAM_CIGAR_MASK) == BAM_CSOFT_CLIP)
      lead_clip = cigar_list[0] >> BAM_CIGAR_SHIFT;
    if ((cigar_list[cigar_length-1] & BAM_CIGAR_MASK) == BAM_CSOFT_CLIP)
      trail_clip = cigar_list[cigar_length-1] >> BAM_CIGAR_SHIFT;
  }

  // Clamp the extension to the reference. Bases falling off the end of the sequence have no
  // reference to be scored against and are charged kUnplaceableBaseLog10 instead -- see there for
  // why charging them nothing is not an option.
  const int32_t align_start_1 = static_cast<int32_t>(a.reference_start_1());
  const int32_t align_end_1   = static_cast<int32_t>(a.reference_end_1());
  int32_t window_start_1 = align_start_1 - static_cast<int32_t>(lead_clip);
  if (window_start_1 < 1) window_start_1 = 1;
  int32_t window_end_1 = align_end_1 + static_cast<int32_t>(trail_clip);
  if (window_end_1 > target_length) window_end_1 = target_length;

  const string ref_string = target.get_sequence_1(window_start_1, window_end_1);
  const string read_string = a.read_char_sequence();

  double ll = 0.0;

  // Positions of the alignment's first aligned base, in ref_string and in the stored read.
  int32_t ref_pos = align_start_1 - window_start_1;
  int32_t read_pos = 0;
  bool seen_aligned = false;

  for (uint32_t i = 0; i < cigar_length; i++)
  {
    char op = cigar_list[i] & BAM_CIGAR_MASK;
    uint32_t len = cigar_list[i] >> BAM_CIGAR_SHIFT;

    if (op == BAM_CSOFT_CLIP)
    {
      if (!seen_aligned) {
        // Leading clip: walk outward (leftward) from the alignment, over as much reference
        // continuation as exists. The clipped bases nearest the alignment are the ones scored.
        uint32_t n = min(len, static_cast<uint32_t>(ref_pos));
        for (uint32_t j = 1; j <= n; j++)
          ll += _base_log10_likelihood(read_string[read_pos + len - j], ref_string[ref_pos - j],
                                       a.read_base_quality_0(read_pos + len - j));
        ll += kUnplaceableBaseLog10 * (len - n);   // ran off the start of the sequence
      } else {
        // Trailing clip: walk rightward from just past the alignment.
        uint32_t n = min(len, static_cast<uint32_t>(ref_string.size() - ref_pos));
        for (uint32_t j = 0; j < n; j++)
          ll += _base_log10_likelihood(read_string[read_pos + j], ref_string[ref_pos + j],
                                       a.read_base_quality_0(read_pos + j));
        ll += kUnplaceableBaseLog10 * (len - n);   // ran off the end of the sequence
      }
      read_pos += len;
    }
    else if (op == BAM_CDEL)
    {
      ll += gap_open_log10 + gap_extend_log10 * len;
      ref_pos += len;
      seen_aligned = true;
    }
    else if (op == BAM_CINS)
    {
      ll += gap_open_log10 + gap_extend_log10 * len;
      read_pos += len;
      seen_aligned = true;
    }
    else if ((op == BAM_CMATCH) || (op == BAM_CEQUAL) || (op == BAM_CDIFF))
    {
      for (uint32_t j = 0; j < len; j++)
      {
        ll += _base_log10_likelihood(read_string[read_pos], ref_string[ref_pos],
                                     a.read_base_quality_0(read_pos));
        read_pos++;
        ref_pos++;
      }
      seen_aligned = true;
    }
    else if (op != BAM_CHARD_CLIP)
    {
      ERROR("Unrecognized CIGAR operation in string: " + a.cigar_string());
    }
  }

  double scaled = ll * kAlignmentLogLikelihoodScale;
  return static_cast<int32_t>((scaled < 0.0) ? (scaled - 0.5) : (scaled + 0.5));
}


// debug utility function
// ref sequence is subsequence matching CIGAR string only
// read sequence is the entire read sequence
void print_CIGAR_pieces(const string& ref_seq, const string& read_seq, const vector<pair<char,uint16_t> >& cigar_pair_array)
{
  uint32_t ref_seq_index = 0;
  uint32_t read_seq_index = 0;
  
  for (vector<pair<char,uint16_t> >::const_iterator it = cigar_pair_array.begin(); it != cigar_pair_array.end(); it++)
  {
    char op = it->first;
    uint16_t len = it->second;
    
    cout << "Operation " << len << to_string(op) << endl;

    if (op == 'D')
    {
      cout << "read:: " << "." << endl;
      cout << "ref :: " << ref_seq.substr(ref_seq_index, len)  << endl;
      ref_seq_index += len;
    }
    else if (op == 'I')
    {
      cout << "read:: " << read_seq.substr(read_seq_index, len) << endl;
      cout << "ref :: " "." << endl;
      read_seq_index += len;
    }
    else if (op == 'M')
    {
      cout << "read:: " << read_seq.substr(read_seq_index, len) << endl;
      cout << "ref :: " << ref_seq.substr(ref_seq_index, len) << endl;
      ref_seq_index += len;
      read_seq_index += len;
    }
    else if (op == 'S')
    {
      cout << "read:: " << read_seq.substr(read_seq_index, len) << endl;
      cout << "ref :: " << "." << endl;
      read_seq_index += len;
    }
    else if (op == 'H')
    {
      cout << "read:: " << "" << endl;
      cout << "ref :: " << "." << endl;
    }
    else
    {
      ERROR("Unknown operation in CIGAR string: " + to_string(op));
    }
  }
}


uint32_t CIGAR_edit_distance(const string& ref_seq, const string& read_seq, const vector<pair<char,uint16_t> >& cigar_pair_array)
{
  uint32_t ref_seq_index = 0;
  uint32_t read_seq_index = 0;
  uint32_t edit_distance = 0;
  
  for (vector<pair<char,uint16_t> >::const_iterator it = cigar_pair_array.begin(); it != cigar_pair_array.end(); it++)
  {
    char op = it->first;
    uint16_t len = it->second;
    
    if (op == 'D')
    {
      ref_seq_index += len;
      edit_distance += len;
    }
    else if (op == 'I')
    {
      read_seq_index += len;
      edit_distance += len;
    }
    else if (op == 'M')
    {
      for (size_t i=0; i<len; i++) {
        if (read_seq[read_seq_index+i] != ref_seq[ref_seq_index+i]) {
          edit_distance++;
        }
      }
      
      ref_seq_index += len;
      read_seq_index += len;
      
    }
    else if (op == 'S')
    {
      read_seq_index += len;
      edit_distance += len;
    }
    else if (op == 'H')
    {
      read_seq_index += 0;
      edit_distance += 0;
    }
    else
    {
      ERROR("Unknown operation in CIGAR string: " + to_string(op));
    }
  }
  return edit_distance;
}


// Slides D/I ops as far RIGHT as the surrounding repeat allows, in place, so that every read
// carrying the same indel in a tandem repeat places it at the same reference coordinate.
//
// This works for a repeat unit of ANY length, not just homopolymers, and needs no explicit unit
// or rotation: a deletion of ref[r, r+L) can move one base to the right exactly when
// ref[r] == ref[r+L] (the base leaving the deleted span on the left is the same as the one
// entering it on the right, so the read sequence is unchanged). Repeating that test base by base
// walks the indel to the right end of the repeat, however long the unit is and whatever phase of
// the unit the aligner happened to open the gap in. For a homopolymer it reduces to the old
// "while the next base is the same base" loop. Insertions are the same test on the read.
//
// ref_seq/read_seq must start exactly at cigar_pair_array's own first reference/query position
// (e.g. the full alignment's matched span, or an arbitrary sub-span of it -- the shift logic
// only ever looks at ref_seq_index/read_seq_index relative to that start).
void shift_indels_in_cigar_array(vector<pair<char,uint16_t> >& cigar_pair_array, const string& ref_seq, const string& read_seq)
{
  bool verbose = false;

  uint32_t ref_seq_index = 0;
  uint32_t read_seq_index = 0;

  for (vector<pair<char,uint16_t> >::iterator it = cigar_pair_array.begin(); it != cigar_pair_array.end(); it++)
  {
    char op = it->first;
    uint16_t len = it->second;

    if (verbose) {
      cout << "Handling " << len << to_string(op) << endl;
    }

    // We must be between two 'M' for shifting to work
    // This catches cases of I and D next to each other in minimap2 output with nanopore reads.
    // A *missing* neighbor (leading/trailing indel) is NOT shiftable: shifting an indel
    // needs a real 'M' on both sides. This matters when callers pass a split CIGAR half whose first/
    // last op can be a bare indel (write_moved_alignment) -- without this guard the boundary branches
    // below would prepend/append an 'M' with no compensating decrement and inflate the query length.
    bool has_before = (it != cigar_pair_array.begin());
    bool has_after  = (it != cigar_pair_array.end() - 1);
    char before_op  = has_before ? (it - 1)->first : 'X';   // sentinel: no neighbor -> not 'M'
    char after_op   = has_after  ? (it + 1)->first : 'X';
    bool valid_for_shift = (before_op == 'M') && (after_op == 'M');

    if (op == 'D')
    {
      if (valid_for_shift)
      {
        // Explicit bounds: the old homopolymer loop stopped on the string's null terminator, which
        // could never equal a real base. Comparing base against base, it could.
        uint16_t shift_amount = 0;
        while ((ref_seq_index + len + shift_amount < ref_seq.size())
               && (ref_seq[ref_seq_index + len + shift_amount] == ref_seq[ref_seq_index + shift_amount]))
          shift_amount++;

        // Cap amount at length of next CIGAR feature so we don't get a negative length after adjusting (zero length is OK)
        shift_amount = min(shift_amount, (it + 1)->second);

        if (shift_amount > 0)
        {
          if (verbose)
          {
            cout << "Shifting D by " << shift_amount << endl;
          }

          // valid_for_shift guarantees real 'M' neighbors on both sides, so no boundary
          // insert/append is ever needed (and (it-1)/(it+1) are always valid here).
          (it - 1)->second += shift_amount;
          (it + 1)->second -= shift_amount;
        }

        ref_seq_index += len + shift_amount;
        read_seq_index += shift_amount;  //does not include the length of the deletion
      }
      else
      {
        ref_seq_index += len;
      }
    }
    else if (op == 'I')
    {
      if (valid_for_shift)
      {
        uint16_t shift_amount = 0;
        while ((read_seq_index + len + shift_amount < read_seq.size())
               && (read_seq[read_seq_index + len + shift_amount] == read_seq[read_seq_index + shift_amount]))
          shift_amount++;

        // Cap amount at length of next CIGAR feature so we don't get a negative length after adjusting (zero length is OK)
        shift_amount = min(shift_amount, (it + 1)->second);

        if (shift_amount > 0)
        {
          if (verbose)
          {
            cout << "Shifting I by " << shift_amount << endl;
          }

          // valid_for_shift guarantees real 'M' neighbors on both sides, so no boundary
          // insert/append is ever needed (and (it-1)/(it+1) are always valid here).
          (it - 1)->second += shift_amount;
          (it + 1)->second -= shift_amount;
        }

        read_seq_index += len + shift_amount;
        ref_seq_index += shift_amount;  //does not include the length of the insertion
      }
      else
      {
        read_seq_index += len;
      }
    }
    else if (op == 'M')
    {
      ref_seq_index += len;
      read_seq_index += len;
    }
    else if (op == 'S')
    {
      read_seq_index += len;
    }
    else if (op == 'H')
    {
      read_seq_index += 0;
    }
    else
    {
      ERROR("Unknown operation in CIGAR string: " + to_string(op));
    }
  }

  // A shift can consume an adjacent M op's entire length, leaving a zero-length entry --
  // remove these so every caller gets a normal, directly-serializable CIGAR back.
  for (vector<pair<char,uint16_t> >::iterator it = cigar_pair_array.begin(); it != cigar_pair_array.end(); )
  {
    if (it->second == 0)
      it = cigar_pair_array.erase(it);
    else
      it++;
  }
}

string shifted_cigar_string(const alignment_wrapper& a, const cReferenceSequences& ref_seq_info)
{
  bool verbose = false;

  // Slow, so we only calculate this when debugging
  bool edit_distance_check = false;

  const string ref_seq = ref_seq_info[a.reference_target_id()].get_sequence_1(a.reference_start_1(), a.reference_end_1());
  string read_seq = a.read_char_sequence();
  vector<pair<char,uint16_t> > cigar_pair_array = a.cigar_pair_char_op_array();
  uint32_t original_edit_distance = 0;
  if (edit_distance_check) {
    original_edit_distance = CIGAR_edit_distance(ref_seq, read_seq, cigar_pair_array);
  }

  // For debugging
  //if (a.read_name() == "1:3943") {
  //  verbose = true;
  //}

  if (verbose) {
    cout << endl << a.read_name() << endl;
    cout << a.cigar_string() << endl;
    print_CIGAR_pieces(ref_seq, read_seq, cigar_pair_array);
    cout << "Original Edit distance: " << original_edit_distance << endl;
  }

  shift_indels_in_cigar_array(cigar_pair_array, ref_seq, read_seq);

  stringstream shifted_cigar_string_ss;
  for (vector<pair<char,uint16_t> >::iterator it = cigar_pair_array.begin(); it != cigar_pair_array.end(); it++) {
    // don't write zero length entries!!
    if (it->second > 0) {
      shifted_cigar_string_ss << it->second << it->first;
    }
  }
  
  string shifted_cigar_string = shifted_cigar_string_ss.str();
  if (verbose)
  {
    cout << shifted_cigar_string << endl;
    print_CIGAR_pieces(ref_seq, read_seq, cigar_pair_array);
  }
  
  if (edit_distance_check) {
    uint32_t final_edit_distance = CIGAR_edit_distance(ref_seq, read_seq, cigar_pair_array);
    ASSERT(final_edit_distance == original_edit_distance, "Edit distance of read alignment changed for read: " + a.read_name());
    if (verbose) {
      cout << "Final Edit distance: " << final_edit_distance << endl;
    }
  }

  return shifted_cigar_string;
}


} // breseq namespace

