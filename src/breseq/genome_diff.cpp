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

#include "genome_diff.h"

#include "flagged_regions.h"
#include "reference_sequence.h"
#include "candidate_junctions.h"
#include "mutation_predictor.h"
#include "output.h"

#include <unordered_map>
#include <unordered_set>

namespace breseq {

uint32_t cGenomeDiff::s_input_order_counter(0);

// Index for looking up many ids in one list, giving the same entry as cGenomeDiff::find_by_id(): the
// first with that id. Build it where it is used and do not keep it, because ids are reassigned.
typedef std::unordered_map<string, diff_entry_ptr_t> diff_entry_id_index_t;

static diff_entry_id_index_t index_by_id(const diff_entry_list_t& entries)
{
  diff_entry_id_index_t index;
  index.reserve(entries.size());
  for (diff_entry_list_t::const_iterator it = entries.begin(); it != entries.end(); ++it)
    index.insert(make_pair((*it)->_id, *it));
  return index;
}

// Erases every entry that should_remove() accepts, and all mentions of them as evidence for the
// mutations that remain. The result is that of calling cGenomeDiff::remove() on each in turn, but
// remove() looks through all of the mutations every time.
template <typename Predicate>
static void remove_entries_if(diff_entry_list_t& entries, Predicate should_remove)
{
  std::unordered_set<string> removed_ids;
  for (diff_entry_list_t::iterator it = entries.begin(); it != entries.end(); ) {
    if (should_remove(**it)) {
      removed_ids.insert((*it)->_id);
      it = entries.erase(it);
    } else {
      ++it;
    }
  }
  if (removed_ids.empty()) return;

  for (diff_entry_list_t::iterator it = entries.begin(); it != entries.end(); ++it) {
    if (!(*it)->is_mutation()) continue;
    vector<string>& evidence = (*it)->_evidence;
    evidence.erase(std::remove_if(evidence.begin(), evidence.end(),
                                  [&removed_ids](const string& id) { return removed_ids.count(id) > 0; }),
                   evidence.end());
  }
}
  
/*! Constructor.
 */
cGenomeDiff::cGenomeDiff(const string& filename)
  : _unique_id_counter(0) 
{
 read(filename);  
}

/*! Merge Constructor.
 */
cGenomeDiff::cGenomeDiff(cGenomeDiff& merge1, cGenomeDiff& merge2, bool new_id, bool verbose)
 : _unique_id_counter(0)
{
  this->merge(merge1, new_id, verbose);
  this->merge(merge2, new_id, verbose);
}
  
/*! Read a genome diff(.gd) from the given file to class member
 _entry_list
 */
cFileParseErrors cGenomeDiff::read(const string& filename, bool suppress_errors) {
  _file_path = filename;
  
  // title (old base_name) defaults to file name with no extension
  this->set_title(cString(filename).get_base_name_no_extension(true));
  
  ifstream in(get_file_path().c_str());

  ASSERT(in.good(), "Could not open file for reading: " + get_file_path());
  uint32_t line_number = 0;
  cFileParseErrors parse_errors(get_file_path());
  
  //! Step: Handle header parameters.
  //Example header:
  //#=GENOME_DIFF 1.0
  //#=AUTHOR    Barrick JE
  //#=REFSEQ    Genbank:NC_012967.1
  //#=READSEQ   SRA:SRR066595
  
  /*#=GENOME_DIFF version must be initialized for this file to be recognized
   as a genome diff file. */
  metadata.version = "";
  while(in.peek() == '#') {
    in.get();
    if (in.peek() != '=') {
      in.unget();
      break;
    } else {
      in.unget();
    }
    
    string whole_line = "";
    string second_half = "";
    
    getline(in, whole_line);
    line_number++;
    
    vector<string> split_line = split_on_whitespace(whole_line);
    
    if(split_line.size() > 1)second_half = split_line[1];
    for(size_t j = 2; j < split_line.size(); j++)  {
      second_half += " " + split_line[j];  }    
    
    //Evaluate key.
    if (split_line[0] == "#=GENOME_DIFF" && split_line.size() > 1) {
      metadata.version = second_half;
    }
    else if (split_line[0] == "#=AUTHOR") { 
      metadata.author = second_half;
    }
    else if (split_line[0] == "#=CREATED") {
      metadata.created = second_half;
    }
    else if (split_line[0] == "#=PROGRAM") {
      metadata.program = second_half;
    }
    else if (split_line[0] == "#=COMMAND") {
      metadata.command = second_half;
    }
    else if (split_line[0] == "#=REFSEQ" && split_line.size() > 1) {
      metadata.ref_seqs.push_back(second_half);
    }
    else if (split_line[0] == "#=TOPOLOGY") {
      // #=TOPOLOGY <seq_id> CIRCULAR|LINEAR
      // Sets a reference sequence's topology when the GD is applied (see apply_topology). Kept in
      // its own list rather than breseq_data, which holds one value per key and would silently
      // drop every line after the first.
      string topology = (split_line.size() == 3) ? to_upper(split_line[2]) : "";
      if ((topology != "CIRCULAR") && (topology != "LINEAR")) {
        parse_errors.add_line_error(line_number, whole_line, "Expected '#=TOPOLOGY <seq_id> CIRCULAR' or '#=TOPOLOGY <seq_id> LINEAR'.", true);
      } else {
        const bool is_circular = (topology == "CIRCULAR");
        bool seen = false, conflict = false;
        for (vector<pair<string,bool> >::iterator it = metadata.topologies.begin(); it != metadata.topologies.end(); it++) {
          if (it->first != split_line[1]) continue;
          seen = true;
          if (it->second != is_circular) conflict = true;
        }
        if (conflict) {
          parse_errors.add_line_error(line_number, whole_line, "#=TOPOLOGY gives sequence [" + split_line[1] + "] as both CIRCULAR and LINEAR.", true);
        } else if (!seen) {
          metadata.topologies.push_back(make_pair(split_line[1], is_circular));
        }
      }
    }
    else if (split_line[0] == "#=READSEQ" && split_line.size() > 1) {
      
      string read_name = second_half;
      metadata.read_seqs.push_back(read_name);
      if (metadata.adapter_seqs.size() > 0) {
        metadata.adapters_for_reads[read_name] = metadata.adapter_seqs.back();
      }
      
      // Search for corresponding pair
      // Allow _1./_2. or _R1./_R2.
      string pair_name = read_name;
      size_t pos = pair_name.find("_R1.fastq");
      if (pos != string::npos) {
        pair_name = pair_name.replace(pos+2, 1, "2");
      }
      else {
        pos = pair_name.find("_R2.fastq");
        if (pos != string::npos) {
          pair_name = pair_name.replace(pos+2, 1, "1");
        }
      }
      
      pos = pair_name.find("_1.fastq");
      if (pos != string::npos) {
        pair_name = pair_name.replace(pos+1, 1, "2");
      }
      else {
        pos = pair_name.find("_2.fastq");
        if (pos != string::npos) {
          pair_name = pair_name.replace(pos+1, 1, "1");
        }
      }
      
      bool found = false;
      for (vector<vector<string> >::iterator it=metadata.reads_by_pair.begin(); it != metadata.reads_by_pair.end(); it++) {
        for (vector<string>::iterator it2=it->begin(); it2 != it->end(); it2++) {
          if (*it2 == pair_name) {
            it->push_back(read_name);
            found = true;
            break;
          }
        }
        if (found) break;
      }
      
      if (!found) {
        metadata.reads_by_pair.push_back(make_vector<string>(read_name));
      }
      
    }
    else if (split_line[0] == "#=ADAPTSEQ" && split_line.size() > 1) {
      metadata.adapter_seqs.push_back(second_half);
    }
    
    else if (split_line[0] == "#=TITLE" && split_line.size() > 1) {
      this->set_title(second_half);
    }
    else if (split_line[0] == "#=TIME" && split_line.size() > 1) {
      metadata.time = from_string<double>(second_half);
    }
    else if (split_line[0] == "#=POPULATION" && split_line.size() > 1) {
      metadata.population = second_half;
      replace(metadata.population.begin(), metadata.population.end(), ' ', '_');
    }
    else if (split_line[0] == "#=TREATMENT" && split_line.size() > 1) {
      metadata.treatment = second_half;
      replace(metadata.treatment.begin(), metadata.treatment.end(), ' ', '_');
    }
    else if (split_line[0] == "#=CLONE" && split_line.size() > 1) {
      metadata.clone = second_half;
      replace(metadata.clone.begin(), metadata.clone.end(), ' ', '_');
    }
    
    // Add every header line to be output
    else {
      if (split_line[0].substr(0, 2) == "#=" && split_line.size() > 1) {                                                                     
        string key = split_line[0].substr(2, split_line[0].size());
        this->add_breseq_data(key, second_half);
        continue;
      } else {
        //Unknown metadata header lines are a fatal formatting error.
        parse_errors.add_line_error(line_number, whole_line, "Metadata header line not recognized.", true);
      }
    }
  }
  
  /*Error if #=GENOME_DIFF is not found. Genome diff files are required to have
   this header line. */
  
  if (metadata.version.empty()) {
    
    parse_errors.add_line_error(1,"", "No #=GENOME_DIFF XX header line in this file.", true);
    if (!suppress_errors) {
      parse_errors.print_errors();
      exit(1);
    } else { 
      return parse_errors;
    }
  }
  
  //! Step: Handle the diff entries.
  while (in.good()) {
    string line = "";
    breseq::getline(in, line);
    line_number++;
    //Warn if commented out or a possibly blank line is encountered.
    if (line.empty()) {
      continue;
    } else if (line[0] == '#') {
      //printf("Discarding Genome Diff comment file:%s line:\n%s\n", filename.c_str(), line.c_str());
      continue;
    } else if (line.find_first_not_of(' ') == string::npos) {
      continue;
    }
    cDiffEntry de(line, line_number, &parse_errors);
    de.valid_field_variable_types(parse_errors);
    
    // Have to check for unique ids being used at this level
    if (unique_id_used[de._id]) {
      parse_errors.add_line_error(line_number,de.as_string(), "ID for this entry is not unique.", true);
    }
    if (de._type != UNKNOWN) add(de, false); // Don't reassign ids yet    
  }
  
  // Check to be sure all evidence referred to exists

  // Currently don't require this check...
  if (false) {
    for (diff_entry_list_t::iterator it=_entry_list.begin(); it != _entry_list.end(); it++) {
      for (vector<string>::iterator ev_it = (*it)->_evidence.begin(); ev_it != (*it)->_evidence.end(); ev_it++) {
        if (unique_id_used[*ev_it]) {
          parse_errors.add_line_error(line_number,(*it)->as_string(), "Attempt to refer to nonexistent evidence ID.", true);
        }
      }
    }
  }
  
  this->sort_and_check_for_duplicates(&parse_errors);
  
  if (!suppress_errors) {
    parse_errors.print_errors();
    if (parse_errors.fatal() )
    {
      ERROR("Parse errors in loading GenomeDiff File. Not safe to continue");
      exit(1);
    }
  }
  
  // Assign ids to any entries that don't have them (e.g., '.' or '' put in by user)
  diff_entry_list_t the_list = this->get_list();
  for(diff_entry_list_t::iterator it = the_list.begin(); it != the_list.end(); it++ ) {
    if (!cDiffEntry::valid_id((*it)->_id))
        this->assign_unique_id_to_entry(**it);
    //cout << (*it)->as_string() << endl;
  }
  
  return parse_errors;
}
  
// Helper struct for below
typedef struct  {
  cReferenceCoordinate start;
  cReferenceCoordinate end;
  string mutation_id; // of the mutation leading to the requirements
} dr_item;
  
// Checks to see whether seq_ids and coordinates make sense
// Overlaps and before/after consistence are only checked if polymorphism_mode=true
// Defined with the other helpers for mutations that cross the origin of a circular sequence
static string wrapped_reference_bases(cReferenceSequences& ref_seq_info, const string& seq_id, int32_t start_1, int32_t end_1);

cFileParseErrors cGenomeDiff::valid_with_reference_sequences(cReferenceSequences& ref_seq, bool suppress_errors)
{
  // For now we do rather generic checking... nothing specific to certain kind of entries
  cFileParseErrors parse_errors(get_file_path());

  // First pass -- check generic things
  for(diff_entry_list_t::iterator it=_entry_list.begin(); it!=_entry_list.end(); ++it) {
    diff_entry_ptr_t& de = *it;
    
    if (de->entry_exists("seq_id")) {
      string seq_id = (*de)["seq_id"];
      if (!ref_seq.seq_id_exists(seq_id)) {
        parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]),de->as_string(), "Seq ID [" + seq_id + "] not found in reference sequence files provided for entry.", true);
        
      } else {
        int32_t valid_start = 1;
        int32_t valid_end = ref_seq[seq_id].get_sequence_length();
      
        // You only have a position if you have a seq_id
        if (de->entry_exists("position")) {
          int32_t position = from_string<int32_t>((*de)["position"]);
          if ((position < valid_start) || (position > valid_end)) {
            parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]),de->as_string(), "Position [" + (*de)["position"] + "] is out of valid range for seq_id [" + to_string<int32_t>(valid_start) + "," + to_string<int32_t>(valid_end) + "] for entry.", true);
          }
          
          /* @JEB:TODO need to be able to figure out if genome is circular to check here...
          
          // You only have a size if you have a position
          if (de->entry_exists("size")) {
            
            // All entries with a size (SUB, DEL, INV, AMP, CON) include first base as part of size.
            //    which is why we subtract 1 here
            int32_t test_position = position + from_string<int32_t>((*de)["size"]) - 1;
            
            if ((test_position < valid_start) || (test_position > valid_end)) {  
              parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Position + Size  [" + to_string<uint32_t>(test_position) + "] is out of valid range for seq_id [" + to_string<int32_t>(valid_start) + "," + to_string<int32_t>(valid_end) + "] for entry.", true);
            
            }
          } // end of size
          
          */
          
        } // end of position
      }
    } // end of seq_id
  }
  
  // Test that specified mobile elements exist in reference when we will need their sequences
  // including (1) for MOBs and (2) for AMPs with 'mediated' specified.
  
  diff_entry_list_t mut_list = mutation_list();
  
  for(diff_entry_list_t::iterator it=mut_list.begin(); it!=mut_list.end(); ++it) {
    diff_entry_ptr_t& de = *it;
    
    string check_repeat_family_name("");
    if (de->_type == MOB) {
      check_repeat_family_name = (*de)[REPEAT_NAME];
    } else if (de->_type == AMP) {
      if (de->entry_exists(MEDIATED))
        check_repeat_family_name = (*de)[MEDIATED];
    }
          
    if (check_repeat_family_name.size() > 0) {
      string found_seq = ref_seq.repeat_family_sequence(check_repeat_family_name, 1, NULL, NULL, NULL, false);
      
      if (found_seq.size() == 0) {
        parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Repeat family name '" + check_repeat_family_name + "' does not exist in reference sequence.", true);
      }
    }
    
  }
  
  // Second pass -- build up a list of coordinates where we require the 'before' or 'within' tag to
  // disambiguate what base has changed. Only applies to MOB and AMP types

  map<string, vector<dr_item> > disambiguate_requirements;

  if (!parse_errors.fatal()) {
    for(diff_entry_list_t::iterator it=mut_list.begin(); it!=mut_list.end(); ++it) {
      diff_entry_ptr_t& de = *it;
      
      // Only have this requirement for consensus mutations!
      // ---> Polymorphic mutations can overlap with other mutations without 'before' or 'after' tags.
      if (de->is_polymorphism()) continue;
      
      if ( (de->_type == MOB) || (de->_type == AMP) || (de->_type == DEL) || (de->_type == SUB) || (de->_type == CON) || (de->_type == INT) ) {
        
        dr_item new_dr_item;
        new_dr_item.mutation_id = de->_id;
        new_dr_item.start = de->get_reference_coordinate_start();
        new_dr_item.end = de->get_reference_coordinate_end();
        // @JEB: Note this works properly with respect to negative duplication sizes -> they never overlap anything
        if (new_dr_item.start<=new_dr_item.end) {
          disambiguate_requirements[(*de)[SEQ_ID]].push_back(new_dr_item);
        }
        
      }
    }
  }

  // Third pass -- check for specific requirements concerning 'before' and 'within' tags.
  // some code may only be safe if all entries are properly there, which is why this does
  // not happen in the generic main loop or if fatal errors have been encountered so far.
  
  if (!parse_errors.fatal()) {

    for(diff_entry_list_t::iterator it=mut_list.begin(); it!=mut_list.end(); ++it) {
      diff_entry_ptr_t& de = *it;      

      if (de->is_mutation()) {
        
        // Don't try to have both attributes!! 
        if (de->entry_exists("within") && de->entry_exists("before")) {
          
          // @JEB actually this is OK as long as they are the same within...
          //parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Both 'within' and 'before' attributes found for mutation. Only one of the two is allowed", true);
        }
        
        if (de->entry_exists("within")) {
          
          vector<string> split_within = split(de->get("within"), ":");
          string &within_mutation_id = split_within[0];
          
          // Track down the mutation
          diff_entry_ptr_t within_de = find_by_id(within_mutation_id);
          
          if (within_de.get() == NULL) {
            parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Attempt to put mutation 'within' a mutation with an id that does not exist in file: " + within_mutation_id, true);
          } else {
            
            uint32_t position = from_string<uint32_t>((*de)[POSITION]);
            uint32_t size = de->entry_exists(SIZE) ? from_string<uint32_t>((*de)[SIZE]) : 0;
            uint32_t within_position = from_string<uint32_t>((*within_de)[POSITION]);

            uint32_t valid_start(0);
            uint32_t valid_end(0);
            
            if ((*within_de)[SEQ_ID] != (*de)[SEQ_ID]) {
              parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Attempt to put mutation 'within' a mutation on a different reference sequence id:\n" + within_de->as_string() , true);
            }
            
            if (within_de->_type == AMP) {
              if (split_within.size() != 2) {
                parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Expected AMP field 'within' to be of form 'within=mutation_id:copy_index'. Instead, found: " + (*de)["within"], true);
              }
              
              // check coords to be sure it actually is 'within'
              valid_start = within_position;
              valid_end = valid_start + from_string<uint32_t>((*within_de)[SIZE]) - 1;
              
              // special case for amplified with repeats
              
              if ( within_de->entry_exists("mediated") && within_de->entry_exists("mediated_strand") ) {
                string picked_seq_id;
                cFeatureLocation picked_sequence_feature;
                string mob_region;
                if (within_de->entry_exists("mob_region")) {
                  mob_region = (*within_de)["mob_region"];
                }
                string rep_string = ref_seq.repeat_family_sequence((*within_de)["mediated"], from_string<int16_t>((*within_de)["mediated_strand"]), within_de->entry_exists("mob_region") ? &mob_region : NULL, &picked_seq_id, &picked_sequence_feature);
              
                valid_end += rep_string.size();
              }
              
            } else if (within_de->_type == MOB) {
              
              // check coords to be sure it actually is 'within'
              if (split_within.size() == 1) {
               // it is within the newly inserted sequence, tricky coordinates in play 
                
                string picked_seq_id;
                cFeatureLocation picked_sequence_feature;
                string mob_seq = mob_replace_sequence(ref_seq, *within_de, &picked_seq_id, &picked_sequence_feature);
                
                int32_t ins_end_length = 0;
                if (within_de->entry_exists(INS_END)) ins_end_length = (*within_de)[INS_END].length();
                int32_t ins_start_length = 0;
                if (within_de->entry_exists(INS_START)) ins_start_length = (*within_de)[INS_START].length();
                
                valid_start = within_position + max(0, from_string<int32_t>((*within_de)[DUPLICATION_SIZE]));
                valid_end = valid_start + ins_end_length + ins_start_length + mob_seq.size() - 1;
                
              }
              else if (split_within.size() == 2) {
                  
                
                valid_start = within_position;
                valid_end = valid_start + max(from_string<int32_t>((*within_de)[DUPLICATION_SIZE]), 0) - 1;
                
                int32_t within_copy = from_string<int32_t>(split_within[1]);
                
                if ( (within_copy == 1) && (within_de->entry_exists(INS_START)) ) {
                  valid_end += (*within_de)[INS_START].size();
                }
                if ( (within_copy == 1) && (within_de->entry_exists(INS_START)) ) {
                  valid_end += (*within_de)[INS_START].size();
                }
                if ( (within_copy == 2) && (within_de->entry_exists(INS_END)) ) {
                  valid_end += (*within_de)[INS_END].size();
                }
                
              }
              
            } else if (within_de->_type == INS) {
              if (split_within.size() != 2) {
                parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Expected INS field 'within' to be of form 'within=mutation_id:position'. Instead, found: " + (*de)["within"], true);
              }
              
              // check coords to be sure it actually is 'within'
              
              // test position is in new coordinates that are within this insertion
              uint32_t within_test_position = from_string<int32_t>(split_within[1]);
              uint32_t valid_within_start = 1; // new bases will start after this position
              uint32_t valid_within_end = (*within_de)[NEW_SEQ].size();
              
              if (!( (within_test_position >= valid_within_start) && (within_test_position <= valid_within_end) ) ) {
                parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Position of mutation in 'within=mutation_id:position tag must be within the size of the INS" + to_string(valid_within_start) + "-" + to_string(valid_within_end) + " for mutation that is 'within' this mutation:\n" + within_de->as_string(), true);
              }
              
              // actual position must match base INS occurs after
              valid_start = within_position;
              valid_end = within_position;
              
            } else {
              parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Field 'within' provided for an entry that is not of AMP, MOB, or INS type.", true);
            }
            
            // Last, check the position to be sure that within makes sense
            // this is not as strict as it could be (requiring whole mutation to be inside copy)
            // because we need the leeway for mutations that DEL across an AMP boundary, for instance
            
            // Special case to allow INS before given position for IS-adjacent mutations
            // MOB	27	14,9	REL606	16990	IS150	1	3
            // INS	2625	.	REL606	16989	C	within=27:2
            if (de->_type == INS) valid_start -= 1;
            
            if (!( ((position >= valid_start) && (position <= valid_end)) 
                || ((valid_start >= position) && (valid_start <= position + size - 1)) )) {
              parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Mutation must overlap interval " + to_string(valid_start) + "-" + to_string(valid_end) + " for mutation that is 'within' this mutation:\n" + within_de->as_string(), true);
            }
            
          } // end has 'within' attribute
        } else if (de->entry_exists("before")) {  
          
          // Probably never a case we will see, but a polymorphic mutation can't be
          // assigned to occur before any other mutation. That doesn't make sense.
          if (de->is_polymorphism()) {
            parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Polymorphic mutations cannot be assigned to occur 'before' another mutation.\n", true);
          }
          
          uint32_t position = from_string<uint32_t>((*de)[POSITION]);
          uint32_t size = de->entry_exists(SIZE) ? from_string<uint32_t>((*de)[SIZE]) : 0;

          string before_mutation_id = (*de)["before"];
          
          // Track down the mutation
          diff_entry_ptr_t before_de = find_by_id(before_mutation_id);
          
          // Check to be sure the specified entry exists...
          if (before_de.get() == NULL) {
            parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Attempt to put mutation 'before' a mutation with an id that does not exist in file: " + before_mutation_id, true);
          } else {
            // And that it is actually necessary for ordering
            
            //These are good tests, but they can fail when the mutations are actually 'within' and 'before'
 /*
            if (before_de->_type == MOB) {
              
              uint32_t start = from_string<uint32_t>((*before_de)[POSITION]);
              uint32_t end = start + from_string<uint32_t>((*before_de)[DUPLICATION_SIZE]) - 1;
              
              if ((position < start) || (position > end)) {
                parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Position must be >= " + to_string(start) + " and <= " + to_string(end) + " for the 'before' field to have an effect when referring to this mutation:\n" + before_de->as_string(), true);
              }
              
              
            } else if (before_de->_type == AMP) {
              
              uint32_t start = from_string<uint32_t>((*before_de)[POSITION]);
              uint32_t end = start + from_string<uint32_t>((*before_de)[SIZE]) - 1;
              
              if ((position < start) || (position > end)) {
                parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Position must be >= " + to_string(start) + " and <= " + to_string(end) + " for the 'before' field to have an effect when referring to this mutation:\n" + before_de->as_string(), true);
              }              
            
            } else if (before_de->_type == INV) {
              
              uint32_t start = from_string<uint32_t>((*before_de)[POSITION]);
              uint32_t end = start + from_string<uint32_t>((*before_de)[SIZE]) - 1;
              
              if ((position < start) || (position > end)) {
                parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Position must be >= " + to_string(start) + " and <= " + to_string(end) + " for the 'before' field to have an effect when referring to this mutation:\n" + before_de->as_string(), true);
              }
              
            } else {
              parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Field 'before' refers to a mutation that is not of type AMP, MOB, or INV where it will have no effect:\n" + before_de->as_string(), true);
            }
 */
          }
          
        } else {
          // Check to see if we are in a spot that would be ambiguous without a 'within' or 'before' attribute!
          
          // @JEB If this line is uncommented then we allow a polymorphic mutation to overlap
          // a consensus mutation --> That won't make any sense in terms of an APPLY but
          // could potentially be something that breseq predicts in polymorphism mode...
          if (de->is_polymorphism()) continue;
          
          vector<dr_item> check_ambiguous = disambiguate_requirements[(*de)[SEQ_ID]];
          cReferenceCoordinate position_start = de->get_reference_coordinate_start();
          cReferenceCoordinate position_end = de->get_reference_coordinate_end();

          for (vector<dr_item>::iterator ita=check_ambiguous.begin(); ita!=check_ambiguous.end(); ita++) {
            
            if ((de->_id != ita->mutation_id) && (position_start >= ita->start) && (position_end <= ita->end)) {
              
              // It's possible that the mutation creating ambiguity is actually 'within' the current mutation
              // in which case the position of the current mutation is not ambiguous
              diff_entry_ptr_t dis_de = find_by_id(ita->mutation_id);
              if (dis_de->entry_exists("within")) {
                
                // @JEB 9-2-2015: We have to allow this for complicated cases...
                
                //vector<string> split_within = split((*dis_de)["within"], ":");
                //if (split_within[0] == de->_id)
                  continue;
              }
              
              parse_errors.add_line_error(from_string<uint32_t>((*de)["_line_number"]), de->as_string(), "Mutation requires 'before' or 'within' field to disambiguate when and how it occurs because it overlaps bases that are duplicated or deleted by mutation  with id " + ita->mutation_id + ".", true);
            } 
          }
        }
      }
    } // end third pass loop
    
  } // end not polymorphism or already hit fatal error
  
  
  // Fourth pass loop -- check for bonehead sequence entries
  if (!parse_errors.fatal()) {
    for(diff_entry_list_t::iterator it=_entry_list.begin(); it!=_entry_list.end(); ++it) {
      cDiffEntry& de = **it;
      
      if (de.entry_exists("within"))
        continue;

      if (de._type == RA) {
        
        // Special case for previous way of handling RA bases... we skip these b/c both
        // of the bases used are not the reference base
        if (de.count("error") && (de["error"] == "polymorphic_without_reference_base")) {
          continue;
        }
        
        uint32_t position = from_string<uint32_t>(de[POSITION]);
        uint32_t insert_position = from_string<uint32_t>(de[INSERT_POSITION]);
        string test_ref_base = ((insert_position == 0) ? ref_seq.get_sequence_1(de[SEQ_ID], position, position) : ".");
            
        if (de[REF_BASE] != test_ref_base) {
          parse_errors.add_line_error(from_string<uint32_t>(de["_line_number"]), de.as_string(), "Specified REF_BASE does not match actual reference base (" + test_ref_base + ") at the specified positon.", false);
        }
        
        if (de[REF_BASE] == de[NEW_BASE]) {
          parse_errors.add_line_error(from_string<uint32_t>(de["_line_number"]), de.as_string(), "Specified REF_BASE and NEW_BASE are the same.", false);
        }
      }
      if (de._type == SNP) {
        uint32_t position = from_string<uint32_t>(de[POSITION]);
        if (de[NEW_SEQ] == ref_seq.get_sequence_1(de[SEQ_ID], position, position)) {
          parse_errors.add_line_error(from_string<uint32_t>(de["_line_number"]), de.as_string(), "Specified NEW_SEQ is the same as the reference sequence at the specified position.", false);
        }
      } else if (de._type == SUB) {
        uint32_t position = from_string<uint32_t>(de[POSITION]);
        uint32_t size = from_string<uint32_t>(de[SIZE]);
        if (de[NEW_SEQ] == wrapped_reference_bases(ref_seq, de[SEQ_ID], position, position+size-1)) {
          parse_errors.add_line_error(from_string<uint32_t>(de["_line_number"]), de.as_string(), "Specified NEW_SEQ is the same as the reference sequence at the specified positions.", false);
        }
      }
      
    } // end fourth pass loop
  } // end already hit fatal error
  
  
  if (!suppress_errors) {
    parse_errors.print_errors();
    if (parse_errors.fatal() )
    {
      ERROR("Errors in GenomeDiff File. Not safe to continue");
      exit(1);
    }
  }
  
  return parse_errors;
}


/*! Write this genome diff to a file.
 NOTES:
 1) If you want a diff entry to be commented out(prefix with '#') add the key
 "comment_out" to the diff entry.
 */
void cGenomeDiff::write(const string& filename, bool include_unprintable_fields) {
  string basename = cString(filename).get_base_name();
  string dir = cString(filename).remove_ending(basename);
  if (dir.size()) {
    create_path(dir);
  }
  ofstream os(filename.c_str());
  
  
  //! Step: Header lines.
  /*Always write version tag. It's how we identify it as a genome diff file
   in cGenomeDiff::read(). */
  os << "#=GENOME_DIFF\t" << metadata.version << endl;
  
  if (metadata.title != "") {
    os << "#=TITLE\t" << this->get_title() << endl;
  }
  if (metadata.author != "") {
    os << "#=AUTHOR\t" << metadata.author << endl;
  }
  if (metadata.created != "") {
    os << "#=CREATED\t" << metadata.created << endl;
  }
  if (metadata.program != "") {
    os << "#=PROGRAM\t" << metadata.program << endl;
  }
  if (metadata.command != "") {
    os << "#=COMMAND\t" << metadata.command << endl;
  }
  if (metadata.time != -1.0) {
    os << "#=TIME\t" << to_string<double>(metadata.time) << endl;
  }
  if (metadata.population != "") {
    os << "#=POPULATION\t" << metadata.population << endl;
  }
  if (metadata.treatment != "") {
    os << "#=TREATMENT\t" << metadata.treatment << endl;
  }
  if (metadata.clone != "") {
    os << "#=CLONE\t" << metadata.clone << endl;
  }
  for (vector<string>::iterator it=metadata.ref_seqs.begin(); it !=metadata.ref_seqs.end(); it++) {
    os << "#=REFSEQ\t" << *it << endl;
  }
  for (vector<pair<string,bool> >::iterator it=metadata.topologies.begin(); it !=metadata.topologies.end(); it++) {
    os << "#=TOPOLOGY\t" << it->first << "\t" << (it->second ? "CIRCULAR" : "LINEAR") << endl;
  }
  for (vector<string>::iterator it=metadata.adapter_seqs.begin(); it !=metadata.adapter_seqs.end(); it++) {
    os << "#=ADAPTSEQ\t" << *it << endl;
  }
  for (vector<string>::iterator it=metadata.read_seqs.begin(); it !=metadata.read_seqs.end(); it++) {
    os << "#=READSEQ\t" << *it << endl;
  }

  if (!metadata.breseq_data.empty()) {
    for (map<key_t,string>::iterator it = metadata.breseq_data.begin(); it != metadata.breseq_data.end(); it ++) {
      os << "#=" << it->first << "\t" << it->second << endl;
    }
  }
  
  // sort
  cFileParseErrors fpe;
  this->sort_and_check_for_duplicates(&fpe);
  
  // @JEB: "comment_out" tag is legacy used internally for filtering where
  // deletion from the list should really be used.
  
  for(diff_entry_list_t::iterator it=_entry_list.begin(); it!=_entry_list.end(); ++it) {
    if (!(*it)->entry_exists("comment_out")) {
      os << (**it).as_string(include_unprintable_fields).c_str() << '\n';
    } else {
      (*it)->erase("comment_out");
      os << "#" << (**it).as_string(include_unprintable_fields).c_str() << '\n';
    }
  }
  os.close();

  if (fpe.fatal()) {
    fpe.print_errors();
    ERROR("Fatal formatting error in GD file being written: " + filename);
  }

}
  
/*! Find the next unused unique id.
 */
uint32_t cGenomeDiff::new_unique_id()
{ 
  // Ids are never taken out of unique_id_used, so all of those passed over here can be skipped the
  // next time. Starting over again made adding many entries to a large list slow.
  do {
    ++_unique_id_counter;
  } while (unique_id_used.count(to_string<uint32_t>(_unique_id_counter)));
  
  return _unique_id_counter;
}

/*! Be sure we have a valid unique id
 */
void cGenomeDiff::assign_unique_id_to_entry(cDiffEntry &de) {
  
  //Get a new valid id if needed
  de._id = to_string<int32_t>(new_unique_id());
  
  // Record that we used this
  unique_id_used[de._id] = true;
}
  
/*! Add evidence to this genome diff.
 */
diff_entry_ptr_t cGenomeDiff::add(const cDiffEntry& item, bool assign_unique_id) {
  
  ASSERT(item._type != UNKNOWN, "Tried to add item of type UNKNOWN to Genome Diff file.");
  
 /* This is SLOW, now we only check this when specifically asking about it
  // check to see if we are adding a duplicate item
  // -- we don't allow, give a warning, and return existing item
  for (diff_entry_list_t::iterator it = _entry_list.begin(); it != _entry_list.end(); it++) {
    
    // don't do this on validation like NOTEs
    if ((*it)->is_validation()) {
      continue;
    }
    
    if (**it == item) {
      WARN("Ignored attempt to add GD item:\n" + item.as_string() + "\nwhich is a duplicate of existing item:\n" + (*it)->as_string());
      return *it;
    }
  }
*/
  
  // allocating counted_ptr takes care of disposal
  cDiffEntry* diff_entry_copy = new cDiffEntry(item);
  diff_entry_ptr_t added_item(diff_entry_copy);
  _entry_list.push_back(added_item);
  

  // Record that we have used this id
  if (assign_unique_id) {
    assign_unique_id_to_entry(*added_item);
  }
  
  if (cDiffEntry::valid_id(added_item->_id)) {
    unique_id_used[added_item->_id] = true;
  }

  //cout << added_item->as_string() << endl;  
  return added_item;
}
  
diff_entry_list_t::iterator cGenomeDiff::remove(diff_entry_list_t::iterator remove_it)
{  
  /// Begin code for deleting evidence from all lists that refer to it
  // Goes through the mutations in place: copying mutation_list() for each removal is slow
  const string& remove_id = (*remove_it)->_id;
  for (diff_entry_list_t::iterator mut_it=_entry_list.begin(); (mut_it!=_entry_list.end()) && (*mut_it)->is_mutation(); mut_it++) {
    vector<string>& evidence = (*mut_it)->_evidence;
    evidence.erase(std::remove(evidence.begin(), evidence.end(), remove_id), evidence.end());
  }
  // End code for deleting evidence
  
  return _entry_list.erase(remove_it);
}
  
void cGenomeDiff::remove_group(cGenomeDiff::group group)
{
  remove_entries_if(_entry_list, [group](const cDiffEntry& de) {
    return ((group == cGenomeDiff::MUTATIONS) && de.is_mutation())
        || ((group == cGenomeDiff::EVIDENCE) && de.is_evidence())
        || ((group == cGenomeDiff::VALIDATION) && de.is_validation());
  });
}
  
void cGenomeDiff::remove_type(gd_entry_type _type)
{
  remove_entries_if(_entry_list, [_type](const cDiffEntry& de) { return de._type == _type; });
}
  
void cGenomeDiff::remove_all_but_mutations_and_unknown()
{
  remove_group(cGenomeDiff::VALIDATION);
  remove_type(RA);
  remove_type(MC);
  remove_type(CN);
  remove_type(JC);
}
  
void cGenomeDiff::remove_mutations_on_deleted_reference_sequence(const string& seq_id, const int32_t seq_length)
{
  diff_entry_list_t::iterator it = _entry_list.begin();
  
  bool advance_it(true);
  while (it != _entry_list.end()) {
    advance_it = true;
    
    
    if ((*it)->is_mutation()) {
      if ((**it)[SEQ_ID]==seq_id) {
        if (((*it)->_type != DEL) || ! ( ((**it)[POSITION] == "1")  && ((**it)[SIZE]==to_string<int32_t>(seq_length)) )) {
          //cout << (**it) << endl;
          it = remove(it);
          advance_it = false;
        }
      }
    }
    
    if (advance_it) ++it;
  }
}


/*! Given an id return the entry if it exists. NULL otherwise.
 */ 

diff_entry_ptr_t cGenomeDiff::find_by_id(string _id)
{
  for (diff_entry_list_t::iterator itr_diff_entry = _entry_list.begin();
      itr_diff_entry != _entry_list.end(); itr_diff_entry++)
  {
    
    if ( (*itr_diff_entry)->_id == _id)
      return *itr_diff_entry;
  }
  return diff_entry_ptr_t(NULL);
}


  
  
/*! Given a list of types, search and return the cDiffEntry's within diff_entry_list_t whose 
 * _type parameter matches one of those within input types. 
 */ 
diff_entry_list_t cGenomeDiff::get_list(const vector<gd_entry_type>& types) const
{
  // default is to have no types
  if (types.size() == 0)
    return _entry_list;
  
  diff_entry_list_t return_list;
  
  for (diff_entry_list_t::const_iterator itr_diff_entry = _entry_list.begin();
       itr_diff_entry != _entry_list.end(); itr_diff_entry++)
  {
    for (vector<gd_entry_type>::const_iterator requested_type = types.begin();
         requested_type != types.end(); requested_type++)
    {
      if((*itr_diff_entry)->_type == *requested_type)
        return_list.push_back(*itr_diff_entry);
    }
  }
  
  return return_list;
}


diff_entry_list_t cGenomeDiff::show_list(const vector<gd_entry_type>& types) const
{
  diff_entry_list_t ret_list = get_list(types);
  ret_list.remove_if(cDiffEntry::fields_exist(make_vector<diff_entry_key_t>("deleted")));
  ret_list.remove_if(cDiffEntry::fields_exist(make_vector<diff_entry_key_t>("no_show")));
  return ret_list;
}
  
  
/*! Returns all entries using input as evidence
 */
diff_entry_list_t cGenomeDiff::using_evidence_list(const cDiffEntry& evidence) const
{
  diff_entry_list_t return_list;

  for(diff_entry_list_t::const_iterator itr_test_item = _entry_list.begin();
      itr_test_item != _entry_list.end(); itr_test_item ++) {
    
    cDiffEntry& test_item = **itr_test_item;
    
    for(vector<string>::iterator itr = test_item._evidence.begin();
        itr != test_item._evidence.end(); itr ++) {
      string& test_evidence_id = (*itr);
      if(test_evidence_id == evidence._id) {
        return_list.push_back(*itr_test_item);
      }
    }
  }
  return return_list;
}
  
/*! Return all entries that are evidence for item
 */ 
diff_entry_list_t cGenomeDiff::in_evidence_list(const cDiffEntry& item) const
{
  diff_entry_list_t return_list;
  
  //return diff_entries with matching evidence
  for (vector<string>::const_iterator itr_i = item._evidence.begin(); itr_i != item._evidence.end(); itr_i ++) 
  {  
    const string& evidence = *itr_i;
    
    for (diff_entry_list_t::const_iterator itr_j = _entry_list.begin(); itr_j != _entry_list.end(); itr_j ++)
    {  
      cDiffEntry& entry = **itr_j;
      
      if (entry._id == evidence)
        return_list.push_back(*itr_j);
    }   
  }
  return return_list;
}
  

  
// return items with types that are 3 characters long
diff_entry_list_t cGenomeDiff::mutation_list()
{
  diff_entry_list_t::iterator it = _entry_list.begin();
  while (it != _entry_list.end()) {
    if (!(**it).is_mutation()) {
      break;
    } else {
      ++it;
    }
  }
  
  return diff_entry_list_t(_entry_list.begin(), it);
}

// return items with types that are 2 characters long
diff_entry_list_t cGenomeDiff::evidence_list()
{
  diff_entry_list_t mut_list;
  
  for(diff_entry_list_t::iterator itr = _entry_list.begin();
      itr != _entry_list.end(); itr ++) {
    cDiffEntry& item = **itr;
    if(item.is_evidence()) {
      mut_list.push_back(*itr);
    }
  }
  
  return mut_list;
}

// return items with types that are 4 characters long
diff_entry_list_t cGenomeDiff::validation_list()
{
  this->sort();
  diff_entry_list_t::reverse_iterator it = _entry_list.rend();
  while (it != _entry_list.rbegin()) {
    if (!(**it).is_validation()) {
      --it;
      break;
    } else {
      ++it; 
    }
  }
  return diff_entry_list_t(it.base(), _entry_list.end());
}

//! REMOVE all GD entries that aren't used as evidence from the current GD
void cGenomeDiff::filter_not_used_as_evidence(bool verbose)
{
  // Yes, I know the bool is useless.
  map<string,bool> used_evidence;
  
  diff_entry_list_t muts = this->mutation_list();
  //Iterate through all mutations
  for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++)
  {    
    //For every piece of evidence this entry has
    for(uint32_t iter = 0; iter < (**it)._evidence.size(); iter++)
    {
      //Each piece of evidence will only get assigned to the map once.
      used_evidence[(**it)._evidence[iter]] = true;
    }
  }
  
  // We will be erasing inside the it loop.  This is to keep
  // track of whether or not we should iterate to the next element.
  bool it_iterate = true;
  
  //Iterate through all entries
  for (diff_entry_list_t::iterator it = _entry_list.begin(); it != _entry_list.end(); )
  {
    bool it_iterate = true;
    
    //Is this ID in our map of used_evidence?
    if(!(used_evidence.count((**it)._id)) && (**it).is_evidence())
    {
      //Inform the user
      if(verbose){cout << "NOT USED AS EVIDENCE: " << (**it)._id << endl;}
      
      //Remove this entry from the list.
      it = _entry_list.erase(it);
      
      //We just removed the current feauture, do not iterate.
      it_iterate = false;
    }
    
    // Iterate it ONLY if we haven't erased something.
    if(it_iterate)it++;
  }
}

// RETURNS entries NOT used as evidence by other entries.
diff_entry_list_t cGenomeDiff::filter_used_as_evidence(const diff_entry_list_t& input) const
{
  // first we make a map with everything used as evidence by any entry in the entire genome diff
  map<string,bool> used_as_evidence;
  for (diff_entry_list_t::const_iterator it = _entry_list.begin(); it != _entry_list.end(); it++)
  {
    const diff_entry_ptr_t& de = *it;
    for (vector<string>::const_iterator ev_it = de->_evidence.begin(); ev_it != de->_evidence.end(); ev_it++) 
    {  
      used_as_evidence[*ev_it] = true;
    }   
  }
  
  // then construct a list of all items in input with ids not in this map
  diff_entry_list_t return_list;
  for (diff_entry_list_t::const_iterator it = input.begin(); it != input.end(); it++)
  {
    const diff_entry_ptr_t& de = *it;
    if ( !used_as_evidence.count(de->_id) )
      return_list.push_back(de);
  }
  
  return return_list;
}
  
void cGenomeDiff::strip_to_spec()
{
  for (diff_entry_list_t::iterator it = _entry_list.begin(); it != _entry_list.end(); it++) {
    (*it)->strip_to_spec();
  }
}

// Helper function for mutation_unknown and mutation_deleted
// --> should optimize for nonoverlapping intervals
bool cGenomeDiff::mutation_in_entry_of_type(const cDiffEntry& mut, const gd_entry_type type)
{
  cReferenceCoordinate start = mut.get_reference_coordinate_start();
  cReferenceCoordinate end = mut.get_reference_coordinate_end();
  const string& seq_id = mut.at(SEQ_ID);
  
  for (diff_entry_list_t::const_iterator itr = _entry_list.begin(); itr != _entry_list.end(); itr++) {
    const cDiffEntry& de(**itr);
    if (de._type != type) continue;
    if (seq_id != de.at(SEQ_ID)) continue;
    if ( (start >= de.get_reference_coordinate_start()) && (end <= de.get_reference_coordinate_end()) ) {
      return true;
    }
  }
  return false;
}

// The same test as mutation_in_entry_of_type(), for asking about many mutations: the intervals of
// one Genome Diff's entries of the given types, in order of their starts, each with the largest end
// up to that point. A range is inside of some interval if the largest end among those that start
// at or before it reaches its end.
class cContainingIntervals {
  typedef pair<cReferenceCoordinate, cReferenceCoordinate> interval_t;
  map<string, vector<interval_t> > m_intervals;
  
public:
  cContainingIntervals(const cGenomeDiff& gd, const vector<gd_entry_type>& types)
  {
    const diff_entry_list_t entries = gd.get_list(types);
    for (diff_entry_list_t::const_iterator it = entries.begin(); it != entries.end(); ++it)
      m_intervals[(*it)->at(SEQ_ID)].push_back(interval_t((*it)->get_reference_coordinate_start(), (*it)->get_reference_coordinate_end()));
    
    for (map<string, vector<interval_t> >::iterator it = m_intervals.begin(); it != m_intervals.end(); ++it) {
      vector<interval_t>& v = it->second;
      std::sort(v.begin(), v.end(), [](const interval_t& a, const interval_t& b) { return a.first < b.first; });
      for (size_t i = 1; i < v.size(); i++)
        if (v[i].second < v[i-1].second) v[i].second = v[i-1].second;
    }
  }
  
  bool contains(const string& seq_id, const cReferenceCoordinate& start, const cReferenceCoordinate& end) const
  {
    map<string, vector<interval_t> >::const_iterator found = m_intervals.find(seq_id);
    if (found == m_intervals.end()) return false;
    const vector<interval_t>& v = found->second;
    vector<interval_t>::const_iterator after = std::upper_bound(v.begin(), v.end(), start,
      [](const cReferenceCoordinate& value, const interval_t& interval) { return value < interval.first; });
    return (after != v.begin()) && (end <= (after - 1)->second);
  }
};

//! Subtract mutations in the input gd file from this one
//Note: Preserves all evidence in the file being subtracted from
void cGenomeDiff::set_subtract(cGenomeDiff& gd, bool phylogeny_id_aware, bool population_id_aware, bool frequency_aware, bool verbose)
{
  (void)verbose; //unused
  
  // Temporarily delete 'phylogeny_id' if we are not phylogeny aware
  if (!phylogeny_id_aware) {
    
    // ... in the subtracted genome diff
    for (diff_entry_list_t::iterator it = gd._entry_list.begin(); it != gd._entry_list.end(); it++) {
      
      // Save this info in field that won't affect comparisons
      if ((*it)->entry_exists("phylogeny_id")) {
        (**it)["_phylogeny_id"] = (**it)["phylogeny_id"];
      }
      
      (*it)->erase("phylogeny_id");
    }
    
    // ... in this genome diff
    for (diff_entry_list_t::iterator it = this->_entry_list.begin(); it != this->_entry_list.end(); it++) {
      
      // Save this info in field that won't affect comparisons
      if ((*it)->entry_exists("phylogeny_id")) {
        (**it)["_phylogeny_id"] = (**it)["phylogeny_id"];
      }
      
      (*it)->erase("phylogeny_id");
    }
  }
  
  if (!population_id_aware) {
    
    // ... in the subtracted genome diff
    for (diff_entry_list_t::iterator it = gd._entry_list.begin(); it != gd._entry_list.end(); it++) {
      
      // Save this info in field that won't affect comparisons
      if ((*it)->entry_exists("population_id")) {
        (**it)["_population_id"] = (**it)["population_id"];
      }
      
      (*it)->erase("population_id");
    }
    
    // ... in this genome diff
    for (diff_entry_list_t::iterator it = this->_entry_list.begin(); it != this->_entry_list.end(); it++) {
      
      // Save this info in field that won't affect comparisons
      if ((*it)->entry_exists("population_id")) {
        (**it)["_population_id"] = (**it)["population_id"];
      }
      
      (*it)->erase("population_id");
    }
  }
  
  // We need to sort both lists to be sure iterating in this way matches everything up
  gd.sort();
  this->sort();
  
  // Iterator for subtracted genome diff (mutations only)
  diff_entry_list_t subtract_muts = gd.mutation_list();
  diff_entry_list_t::iterator it_subtract = subtract_muts.begin();
  
  // Iterator for this genome diff (authentic entries)
  diff_entry_list_t::iterator it = this->_entry_list.begin();

  while ( (it_subtract != subtract_muts.end()) && (it != _entry_list.end()) ) {
    
    // Stop once we are past mutations
    if ( !(*it)->is_mutation() ) break;
    
    //cout << **it_subtract << endl;
    //cout << **it << endl << endl;
    if (**it_subtract < **it) {
      it_subtract++;
    }
    else if (**it_subtract > **it) {
      it++;
    }
    else {
      
      if (!frequency_aware) {
        it = _entry_list.erase(it);
        it_subtract++;
      }
      else {

        double this_freq = ( (**it).entry_exists(FREQUENCY) ) ? from_string<double>((**it).get(FREQUENCY)) : 1.0;
        double subtract_freq = ( (**it_subtract).entry_exists(FREQUENCY) ) ? from_string<double>((**it_subtract).get(FREQUENCY)) : 1.0;
        
        this_freq -= subtract_freq;
        if (this_freq <= 0) {
          it = _entry_list.erase(it);
          it_subtract++;
        } else {
          (**it)[FREQUENCY] = to_string<double>(this_freq);
          it_subtract++;
          it++;
        }
      }
    }
  }
  
  // Restore fields that we hid if we are not phylogeny aware
  if (!phylogeny_id_aware) {
    for (diff_entry_list_t::iterator it_new = _entry_list.begin(); it_new != _entry_list.end(); it_new++) {
      if ((*it_new)->entry_exists("_phylogeny_id")) {
        (**it_new)["phylogeny_id"] = (**it_new)["_phylogeny_id"];
      }
    }
  }
  
  if (!population_id_aware) {
    for (diff_entry_list_t::iterator it_new = _entry_list.begin(); it_new != _entry_list.end(); it_new++) {
      if ((*it_new)->entry_exists("_population_id")) {
        (**it_new)["population_id"] = (**it_new)["_population_id"];
      }
    }
  }
  
  this->reassign_unique_ids();
}
 
  
// no_normalize is not part of what makes two mutations the same, so when equal ones are combined
// the one that is kept is marked if either was. Otherwise, it would depend on the order of the files.
static void keep_no_normalize(cDiffEntry& kept, const cDiffEntry& dropped)
{
  if (kept.is_mutation() && dropped.entry_exists("no_normalize") && !kept.entry_exists("no_normalize"))
    kept["no_normalize"] = dropped.get("no_normalize");
}

// Strips files of all items that are not in common AND all non-mutation items
void cGenomeDiff::set_intersect(cGenomeDiff &gd, bool verbose)
{
  (void)verbose; //unused
  
  set<cDiffEntry> seen;
  diff_entry_list_t muts = gd.mutation_list();
  
  for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); ++it) {
    seen.insert(**it);
  }

  // Same mutations, for carrying over a no_normalize mark
  set<cDiffEntry> marked;
  for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); ++it) {
    if ((*it)->entry_exists("no_normalize")) marked.insert(**it);
  }

  this->remove_group(cGenomeDiff::EVIDENCE);
  this->remove_group(cGenomeDiff::VALIDATION);
  
  diff_entry_list_t::iterator it = _entry_list.begin();
  
  //Handle mutations
  bool it_advance(true);
  
  while (it != _entry_list.end()) {
    it_advance = true;
    
    if ( !seen.count(**it) ) {
      it = _entry_list.erase(it);
      it_advance = false;
    } else {
      (*it)->_evidence.clear(); // clear the evidence
      set<cDiffEntry>::const_iterator found = marked.find(**it);
      if (found != marked.end()) keep_no_normalize(**it, *found);
    }
    
    // Iterate it ONLY if we haven't erased something.
    if(it_advance) it++;
  }
  
  // Re-number entries
  reassign_unique_ids();
}
  
// Merged mutations AND all non-mutation items
void cGenomeDiff::set_union(const cGenomeDiff& gd, bool preserve_evidence, bool phylogeny_aware, bool population_aware, bool verbose)
{
  (void)verbose; //unused

  // Optimization: make a copy so we can remove these items before doing merge
  cGenomeDiff merge_gd(gd);
  
  if (!preserve_evidence) {
    this->remove_group(cGenomeDiff::EVIDENCE);
    merge_gd.remove_group(cGenomeDiff::EVIDENCE);
  }
  
  this->remove_group(cGenomeDiff::VALIDATION);
  merge_gd.remove_group(cGenomeDiff::VALIDATION);

  // Merge
  merge(merge_gd, true, phylogeny_aware, population_aware, verbose);
}


//! Merge GenomeDiff information using gd_new as potential new info.
//  Evidence IDs that are not unique are given new IDs.  Mutations
//  that refer to this evidence have their evidence updated as well.
//
//  bool new_id:  TRUE will assign all new entries the lowest available ID.
//                FALSE will allow all entries to retain their IDs if they are unique.
//
// There are some complicated cases that merge just cannot accommodate:
//
// 1) The difference between a mutation happening before an AMP (thus in all copies)
//    and after an AMP (thus in only one copy) at the same position.
//
void cGenomeDiff::merge(const cGenomeDiff& in_merge_gd, bool reassign_ids, bool phylogeny_id_aware, bool population_id_aware, bool verbose)
{
  verbose = false;
  
  // Make a copy, so we don't change the original entries by mistake
  cGenomeDiff merge_gd(in_merge_gd);
  
  // Both lists must be sorted
  merge_gd.sort();
  this->sort();
  
  // The entries that we need to add
  cGenomeDiff new_gd;
  
  if (verbose) {
    cout << "*** Current entries: " << this->_entry_list.size() << endl;
    cout << "*** Merging entries: " << merge_gd._entry_list.size() << endl;
  }
  
  /////////////////////////////////////////////////////////////
  /// Add or remove fields related to being phylogeny aware
  /////////////////////////////////////////////////////////////
  
  // Add population info if we are phylogeny aware, we do this outside the
  // loop because changing it shouldn't be able to disambiguate any entries
  // unlike phylogeny_id and population_id when in !phylogeny_id_aware mode
  if (population_id_aware) {
    
    if (merge_gd.metadata.population.size()) {
      diff_entry_list_t mut_list = merge_gd.mutation_list();
      for (diff_entry_list_t::iterator it_new = mut_list.begin(); it_new != mut_list.end(); it_new++) {
        (**it_new)["population_id"] = merge_gd.metadata.population;
      }
    }
    
  } else {
    
    // We want to iterate through all entries and strip this information
    diff_entry_list_t mut_list = this->mutation_list();
    diff_entry_list_t mut_list_merge = merge_gd.mutation_list();
    mut_list.insert(mut_list.end(), mut_list_merge.begin(), mut_list_merge.end());
    
    for (diff_entry_list_t::iterator it_new = mut_list.begin(); it_new != mut_list.end(); it_new++) {
      cDiffEntry& entry = **it_new;

      if (entry.entry_exists("population_id")) {
        entry["_population_id"] = entry["population_id"];
      }
      entry.erase("population_id");
    }
  }
 
  // If we are not phylogeny aware, hide phylogeny_id in a field that won't affect
  // comparisons so that entries differing only in phylogeny_id are treated as equal.
  // In phylogeny aware mode we leave phylogeny_id in place so that compare() keeps
  // such entries distinct (and so the tag survives into the merged output).

  if (!phylogeny_id_aware) {

    // We want to iterate through all entries and strip this information
    diff_entry_list_t mut_list = this->mutation_list();
    diff_entry_list_t mut_list_merge = merge_gd.mutation_list();
    mut_list.insert(mut_list.end(), mut_list_merge.begin(), mut_list_merge.end());

    for (diff_entry_list_t::iterator it_new = mut_list.begin(); it_new != mut_list.end(); it_new++) {
      cDiffEntry& entry = **it_new;

      if (entry.entry_exists("phylogeny_id")) {
        entry["_phylogeny_id"] = entry["phylogeny_id"];
      }

      entry.erase("phylogeny_id");
    }
  }

  /////////////////////////////////////////////////////////////
  /// Check for which entries are new in the list to be merged
  /////////////////////////////////////////////////////////////
  
  // @JEB 2018-02-02 faster merge implemented
  // Since they are sorted, we can iterate through each list simultaneously
  // The goal of this loop is to populate new_gd with the entries that we need to add to *this*
  
  diff_entry_list_t::iterator on_merge = merge_gd._entry_list.begin();
  diff_entry_list_t::iterator on_this = this->_entry_list.begin();
  
  // Only need to continue until the merge list is done
  while (on_merge != merge_gd._entry_list.end()) {
    
    if ( (on_this == this->_entry_list.end()) || (*on_merge < *on_this) ) {
      // If we are at the end of *this* or *merge* is behind, then add merge to the list
      new_gd.add(**on_merge, false);
      if(verbose) cout << "\tNEW ENTRY\t" << (*on_merge)->as_string() << "\t" << merge_gd.get_file_path() << endl;
      on_merge++;
    
    } else if (*on_this < *on_merge) {
      // If *this* is behind, just move it forward (entry already exists in *this*)
      
      on_this++;
      
    } else {
      // They are equal so move both
      keep_no_normalize(**on_this, **on_merge);
      on_merge++;
      on_this++;
    }
  }
  
  /////////////////////////////////////////////////////////////
  /// Add the new entries to *this* list and sort.
  /////////////////////////////////////////////////////////////
  
  for (diff_entry_list_t::iterator it = new_gd._entry_list.begin(); it != new_gd._entry_list.end(); it++) {
    (**it)["_just_added"] = "1";
    this->add(**it, true);
  }
  this->sort();
  
  /////////////////////////////////////////////////////////////
  /// Update evidence items
  /////////////////////////////////////////////////////////////
  // After adding the entries, they may have new evidence IDs
  
  // For finding entries by id in the list merged in, and then their equals in *this*. Neither list
  // is added to or reordered below.
  const diff_entry_id_index_t merge_gd_index = index_by_id(merge_gd._entry_list);
  const vector<diff_entry_ptr_t> sorted_entries(_entry_list.begin(), _entry_list.end());
  
  //Iterate through all the entries in the new list.
  //This is where we update the evidence IDs for mutations.
  for (diff_entry_list_t::iterator it = _entry_list.begin(); it != _entry_list.end(); it++)
  {
    cDiffEntry& mut = **it;

    // @JEB: optimization: we don't need to do this for evidence items.
    if ( !mut.is_mutation() ) continue;
    if ( !mut.entry_exists("_just_added") ) continue;
    
    //For every piece of evidence this entry has
    vector<string> new_evidence_list;
    for(vector<string>::iterator evidence_id_it = mut._evidence.begin(); evidence_id_it != mut._evidence.end(); evidence_id_it++)
    {
      string& evidence_id = *evidence_id_it;
      
      diff_entry_id_index_t::const_iterator found = merge_gd_index.find(evidence_id);
      if (found == merge_gd_index.end()) continue;
      const diff_entry_ptr_t& looking_for = found->second;
      
      //cout << "Looking for: " << looking_for->as_string() << endl;
      
      // Binary search for the match
      vector<diff_entry_ptr_t>::const_iterator match = lower_bound(sorted_entries.begin(), sorted_entries.end(), looking_for);
      
      if (match != sorted_entries.end()) {
        
        if (verbose) {
          cout << "Mutation:" << endl << mut.as_string() << endl;
        }
        
        // Fix the value
        new_evidence_list.push_back((**match)._id);
        
        if (verbose && (evidence_id != (**match)._id) ) {
          cout << "  Reassigned " << evidence_id << " to " << (**match)._id<< endl;
          cout << "Mutation:" << endl << mut.as_string() << endl;
        }
        
      // If we've gone through all the lists, and can't find the evidence
      // then remove the evidence entry completely, as it matches to nothing.
      } else {
        //Notify user of the update
        if(verbose)cout << "\tID: " << (**it)._id  << "\tEVIDENCE  \t" << evidence_id << " >> REMOVED" << endl;
      }
    }
    
    // Assign new evidence list
    mut._evidence = new_evidence_list;
  }
  
  /////////////////////////////////////////////////////////////
  /// Fix optional fields that refer to mutation IDs (before, within, ...)
  /////////////////////////////////////////////////////////////
  // Must be done after adding entries, because a before= or within= could have existed
  // only in the the original GD (so it is not present in the added list)

  for (diff_entry_list_t::iterator it=_entry_list.begin(); it!= _entry_list.end(); it++) {
    
    cDiffEntry& mut = **it;
    
    if (!mut.is_mutation()) continue;
    if (!mut.entry_exists("_just_added")) continue;
    
    for (vector<string>::const_iterator key_it=gd_keys_with_ids.begin(); key_it!= gd_keys_with_ids.end(); key_it++) {
      if (mut.entry_exists(*key_it)) {
        
        string value = mut[*key_it];
        // Replace first value = mutation_id with substituted id
        vector<string> split_value = split(value, ":");
        
        // looking for original entry
        // ---> note that this is unchanged for phylogeny mode
        diff_entry_id_index_t::const_iterator found = merge_gd_index.find(split_value[0]);
        if (found == merge_gd_index.end()) continue;
        const diff_entry_ptr_t& looking_for = found->second;
        
        //cout << "Looking for: " << looking_for->as_string() << endl;
        
        // Binary search for the match
        vector<diff_entry_ptr_t>::const_iterator match = lower_bound(sorted_entries.begin(), sorted_entries.end(), looking_for);
        
        if (match != sorted_entries.end()) {
        
          if (verbose) {
            cout << "Mutation:" << endl << mut.as_string() << endl;
          }
          
          // Fix the value
          split_value[0] = to_string((**match)._id);
          mut[*key_it] = join(split_value, ":");

          if (verbose) {
            cout << "  Reassigned " << *key_it << "=" << value << " to " << mut[*key_it] << endl;
            cout << "Mutation:" << endl << mut.as_string() << endl;
          }
          
        } else {
          WARN("Did not find entry referred to by key '" + *key_it + "' for mutation\n" + mut.as_string() + "\nThis key will be deleted.");
          mut.erase(*key_it);
        }
      }
    }
  }
  
  /////////////////////////////////////////////////////////////
  /// Clean up our list
  /////////////////////////////////////////////////////////////
  
  for (diff_entry_list_t::iterator it=_entry_list.begin(); it!= _entry_list.end(); it++) {
    cDiffEntry& entry = **it;
    
    // Very important to erase this for multiple merges!
    entry.erase("_just_added");
    
    // Restore fields that we hid if we are not phylogeny aware
    // this is necessary now so that we will match the proper first entries
    if (!phylogeny_id_aware) {

       if (entry.entry_exists("_phylogeny_id")) {
         entry["phylogeny_id"] = entry["_phylogeny_id"];
       }
    }
    
    if (!population_id_aware) {

       if ((**it).entry_exists("_population_id")) {
         entry["population_id"] = entry["_population_id"];
       }
    }
  }
  
  if (reassign_ids) this->reassign_unique_ids();
  
  //Notify user of the update
  if(verbose) cout << "\tMERGE DONE - " << merge_gd.get_file_path() << endl;
  
  if (verbose) {
    cout << "*** Final entries: " << this->_entry_list.size() << endl;
  }
}
  

void cGenomeDiff::merge_preserving_duplicates(const cGenomeDiff& gd)
{  
  diff_entry_list_t gd_list = gd.get_const_list();
  for(diff_entry_list_t::const_iterator it=gd_list.begin(); it!= gd_list.end(); it++) {
    this->add(**it);
  }
}
  
// This function is for simplifying the numbering
void cGenomeDiff::reassign_unique_ids()
{
  bool verbose = false;
  this->sort();
  
  //Handle mutations.
  _unique_id_counter = 0;
  
  // Need to map out what we reassigned (as strings!) in order to update
  // in various other fields that refer to these
  
  map<string,string> mutation_id_reassignments;
  
  // Need to know what mutation's evidence to update when
  // the evidence is renumbered
  map<string, vector<diff_entry_ptr_t> > id_table;
  
  for (diff_entry_list_t::iterator it=_entry_list.begin(); it!= _entry_list.end(); it++) {
    if (!(**it).is_mutation()) continue;
    if ((**it).count("comment_out")) continue;

    string old_id = (**it)._id;
    (**it)._id = to_string(++_unique_id_counter);
    mutation_id_reassignments[old_id] = (**it)._id;
    
    // Keep pointers back to this mutation based on evidence ids
    for (uint32_t i = 0; i < (**it)._evidence.size(); ++i) {
      id_table[(**it)._evidence[i]].push_back(*it);
    }
    (**it)._evidence.clear();
  }
  
  //Handle the evidence and validation (any non-mutation)
  for (diff_entry_list_t::iterator it=_entry_list.begin(); it!= _entry_list.end(); it++) {
    if ((**it).is_mutation()) continue;
    if ((**it).count("comment_out")) continue;

    string new_id = to_string(++_unique_id_counter);
    
    if (id_table.count((**it)._id)) {
      for (uint32_t i = 0; i < id_table[(**it)._id].size(); ++i) {
        id_table[(**it)._id][i]->_evidence.push_back(new_id);
      }
    }
    
    (**it)._evidence.clear(); // These entries should not have any evidence
    (**it)._id = new_id;
  }
  
  // Handle updating these tags which may refer to evidence
  // before=, within=, 
  
  for (diff_entry_list_t::iterator it=_entry_list.begin(); it!= _entry_list.end(); it++) {
    if (!(**it).is_mutation()) continue;    
    if ((**it).count("comment_out")) continue;

    cDiffEntry& mut = **it;
    for (vector<string>::const_iterator key_it=gd_keys_with_ids.begin(); key_it!= gd_keys_with_ids.end(); key_it++) {
      if (mut.entry_exists(*key_it)) {
        
        string value = mut[*key_it];
        // Replace first value = mutation_id with substituted id
        vector<string> split_value = split(value, ":");
        if(!mutation_id_reassignments.count(split_value[0])) {
          WARN("Mutation that this mutation was 'before' or 'within' has been removed.\n" + mut.as_string());
          mut.erase(*key_it);
        } else {
          split_value[0] = mutation_id_reassignments[split_value[0]];
          
          if (verbose) {
            cout << "Mutation:" << endl << mut.as_string() << endl;
          }
          mut[*key_it] = join(split_value, ":");
          if (verbose) {
            cout << "Reassigned " << *key_it << "=" << split_value[0] << " to " << mut[*key_it] << endl;
            cout << "New Mutation:" << endl << mut.as_string() << endl;
          }
        }
      }
    }
  }
}

/*! Write this genome diff to a file.
 */
 
// This version of sort does not discriminate between additional optional fields!!
bool cGenomeDiff::diff_entry_ptr_compare_sort(const diff_entry_ptr_t& a, const diff_entry_ptr_t& b) {
  int32_t compare_result = cDiffEntry::compare(*a,*b);

  if (compare_result < 0) {
    return true;
  } else if (compare_result > 0) {
    return false;
  }
  return false;
}
  
bool cGenomeDiff::diff_entry_ptr_sort(const diff_entry_ptr_t& a, const diff_entry_ptr_t& b) {

  int32_t compare_result = cDiffEntry::compare(*a,*b);
  
  if (compare_result < 0) {
    return true;
  } else if (compare_result > 0) {
    return false;
  }
  
  // @JEB The sorts below should not be necessary if every item is unique
  // DEPRECATE THEM WHEN WE MOVE TO STORING AS A SET
  // ** last sort by id
  
  // First as numbers
  uint32_t a_sort_id = from_string<uint32_t>(a->_id);
  uint32_t b_sort_id = from_string<uint32_t>(b->_id);
  
  if (a_sort_id < b_sort_id) {
    return true;
  } else if (a_sort_id > b_sort_id) {
    return false;
  } 
  
  // Then try as string 
  if (a->_id < b->_id) {
    return true;
  } else if (a->_id < b->_id) {
    return false;
  } 
  
  //Finally try the evidence fields
  if (join(a->_evidence, ",") < join(b->_evidence, ",")) {
    return true;
  } else if (join(a->_evidence, ",") > join(b->_evidence, ",")) {
    return false;
  }
  
  ERROR("Identical diff entry items found in sort:\n1>>\n" + a->as_string() + "\n2>>\n" + b->as_string() + "\n" );
  return false;
}

  /*! Helper struct and function for apply sort
   */

  
//Correctly accounts for 'before' and 'within' tags
void cGenomeDiff::sort_apply_order() {
  
  // Remove all items with tags into these special lists
  diff_entry_list_t add_back_list;
  
  diff_entry_list_t::iterator it = _entry_list.begin();
  while (it != _entry_list.end()) {
    bool advance_it = true;
    
    cDiffEntry& mut = **it;
    if (mut.entry_exists("before") || mut.entry_exists("within")) {
      add_back_list.push_back(*it);
      it = _entry_list.erase(it);
      advance_it = false;
    }
    
    if (advance_it) it++;
  }
  
  // Sort the normal entries
  this->sort();
  
  // Now add back the special ones (this has to be iterative until list is cleared)
  // because one may be before another that is before another, etc.
  
  while(add_back_list.size() > 0) {
    
    diff_entry_list_t::iterator it = add_back_list.begin();

    size_t old_size = add_back_list.size();
    
    while (it != add_back_list.end()) {
      
      bool advance_it = true;
      cDiffEntry& mut = **it;
      
      if (mut.entry_exists("before")) {
        
        vector<string> split_value = split(mut["before"], ":");
        string mutation_id = split_value[0];
        
        for(diff_entry_list_t::iterator find_it=_entry_list.begin(); find_it!=_entry_list.end(); find_it++)
        {
          cDiffEntry& find_mut = **find_it;
          if (find_mut._id == mutation_id) {
            
            _entry_list.insert(find_it, *it);
            it = add_back_list.erase(it);
            advance_it = false;
            break;
          }
        }
        
      } else if (mut.entry_exists("within")) {
      
        vector<string> split_value = split(mut["within"], ":");
        string mutation_id = split_value[0];
        
        for(diff_entry_list_t::iterator find_it=_entry_list.begin(); find_it!=_entry_list.end(); find_it++)
        {
          cDiffEntry& find_mut = **find_it;
          if (find_mut._id == mutation_id) {
            
            find_it++;  // we are inserting after this item
            _entry_list.insert(find_it, *it);
            it = add_back_list.erase(it);
            advance_it = false;
            break;
          }
        }
        
      }
      
      if (advance_it) it++;
    }
    
    // We're in trouble if no entries got added = infinite loop due to circular references
    if (add_back_list.size() == old_size) {
      
      string error_string = "Could not be sorted due to invalid 'before' or 'within' constraint in mutation(s):";
      for(diff_entry_list_t::iterator it=add_back_list.begin(); it!=add_back_list.end(); it++) {
        error_string += "\n" + (*it)->as_string();
      }
      ERROR(error_string);
    }
  }
}
  
bool cGenomeDiff::applied_before_id(const string& first_id, const string& second_id)
{
  set<string> before_ids;
  diff_entry_ptr_t de = this->find_by_id(first_id);
  ASSERT(de.get(), "Invalid mutation id");
  while(de->entry_exists(BEFORE)) {
    string before_id = de->get(BEFORE);
    
    // break out if we encounter a circular situation!
    if (before_ids.find(before_id) != before_ids.end()) break;
    before_ids.insert(before_id);
    de = this->find_by_id(before_id);
  }
  
  return before_ids.find(second_id) != before_ids.end();
}



bool cGenomeDiff::still_duplicates_considering_within(const cDiffEntry& a, const cDiffEntry& b)
{
  bool still_duplicate = true;

  bool a_exists = a.entry_exists("within");
  bool b_exists = b.entry_exists("within");
  
  if (a_exists || b_exists) {
    
    if (!b_exists) still_duplicate = false;
    if (!a_exists) still_duplicate = false;
    
    string a_string = a.find("within")->second;
    string b_string = b.find("within")->second;
    
    vector<string> a_string_list = split(a_string, ":");
    vector<string> b_string_list = split(b_string, ":");
    
    size_t i = 0;
    while ( ( i < a_string_list.size() ) && (i < b_string_list.size()) ) {
      if (a_string_list[i] != b_string_list[i]) {
        still_duplicate = false;
      }
      i++;
    }
  }
  
  return still_duplicate;
}
  
void cGenomeDiff::sort_and_check_for_duplicates(cFileParseErrors* file_parse_errors) {
  
  this->sort();
  
  diff_entry_list_t::iterator it2;
  
  for (diff_entry_list_t::iterator it1 = this->_entry_list.begin(); it1 != this->_entry_list.end(); it1++) {
    
    if ((*it1)->is_validation() && ((*it1)->_type != MASK) ) continue;
    
    it2 = it1;
    it2++;
    
    if ((it2 != this->_entry_list.end()) && (**it1 == **it2)) {
    
      // We allow loading these kinds of duplicates for 'within'
      if (!still_duplicates_considering_within(**it1, **it2)) continue;

      if (!file_parse_errors) {
        ERROR("Duplicate entries in Genome Diff:\n" + (*it1)->as_string() + "\n" + (*it2)->as_string()
            + "\nAdd a 'unique' tag to one if this is intentional.");
      } else {
        string line_number_1 = (**it1).entry_exists("_line_number") ? " from LINE: " + (**it1)["_line_number"] : "";
        uint32_t line_number_2 = (**it2).entry_exists("_line_number") ? from_string<uint32_t>((**it2)["_line_number"]) : 0;
        
        file_parse_errors->add_line_error(line_number_2, (*it2)->as_string(), "Attempt to add duplicate of this existing entry" + line_number_1 + ":\n" + substitute((*it1)->as_string(),"\t", "<tab>") + "\nAdd a 'unique' tag to one if this is intentional.", true);
      }
    }
  }
  
}

// This exists to get rid of very rare cases where including --user-evidence led to the prediction of a mutation
// in two different ways. This can probably only happen for JC and RA both predicting small deletions or insertions.
// The code is much like cGenomeDiff::sort_and_check_for_duplicates()
void cGenomeDiff::reconcile_mutations_predicted_two_ways()
{
#define CGENOMEDIFF_RECONCILE_MUTATIONS_PREDICTED_TWO_WAYS_VERBOSE false
  
  // Make sure gd is sorted
  this->sort();
  
  diff_entry_list_t::iterator it2;
  
  // Careful: Loop does not increment iterator
  for (diff_entry_list_t::iterator it1 = this->_entry_list.begin(); it1 != this->_entry_list.end(); ) {
    
    if ((*it1)->is_validation() && ((*it1)->_type != MASK) ) {
      it1++;
      continue;
    }
    
    it2 = it1;
    it2++;
    
    // We are on the last entry. It has no pair. Break out.
    if (it2 == this->_entry_list.end()) break;

#if CGENOMEDIFF_RECONCILE_MUTATIONS_PREDICTED_TWO_WAYS_VERBOSE
      cout << endl << "It1:" << (*it1)->as_string() << "\nIt2:" << (*it2)->as_string() << endl;
#endif
    
    bool increment_iterator = true;
    if (**it1 == **it2) {
    
      // We allow loading these kinds of duplicates for 'within'
      if (still_duplicates_considering_within(**it1, **it2)) {
        
        ///????
        // Is more complex logic needed ????
        // We could look at the evidence that was used to predict each mutation
        // and prefer the one with non-user evidence????
        ///????
        
        // For now, default is to delete it2
        bool it1_deleted = false;
        
        // If frequencies exist, delete the one with a lower frequency
        if ( (*it1)->entry_exists(FREQUENCY) && (*it2)->entry_exists(FREQUENCY) ) {
          it1_deleted = ( from_string<double>((**it1)[FREQUENCY]) < from_string<double>((**it2)[FREQUENCY]) );
        }
        
         WARN( "Removing this predicted mutation entry:\n" + (it1_deleted ? (*it1)->as_string() : (*it2)->as_string()) + "\n"
             + "Which is a duplicate of this entry:\n" + (it1_deleted ? (*it2)->as_string() : (*it1)->as_string())  + "\n"
             + "This type of double prediction from two types of evidence can happen in rare cases when --user-evidence is provided.");
                      
        it1 = this->_entry_list.erase(it1_deleted ? it1 : it2);
        if (!it1_deleted) it1--;

        increment_iterator = false;
      }
    }

    if (increment_iterator) it1++;
    if (it1 == this->_entry_list.end()) break;
  }
}


//! Call to generate random mutations.
void cGenomeDiff::random_mutations(string exclusion_file,
                                   string type,
                                   uint32_t n_muts,
                                   uint32_t buffer,
                                   cReferenceSequences& ref_seq_info,
                                   bool verbose)
{
  //Parse input option into mutation type.
  //Also determine minimum size and maximum size if provided by user. 
  vector<string> type_options = split_on_any(type, ":-,");
  string mut_type = type_options[0];
  uint32_t min_size = 1, max_size = 1;
  uint32_t min_copy_number = 2, max_copy_number = 2;
  switch(type_options.size())
  {
    case 1:  {
    }  break;
      
    case 2:  {
      min_size = un(type_options[1]);
      max_size = un(type_options[1]);
    }  break;
      
    case 3:  {
      min_size = un(type_options[1]);
      max_size = un(type_options[2]);
    }  break;
    
    case 4:  {
      min_size = un(type_options[1]);
      max_size = un(type_options[2]);
      min_copy_number = un(type_options[3]);
      max_copy_number = un(type_options[3]);
    }  break;
    
    case 5:  {
      min_size = un(type_options[1]);
      max_size = un(type_options[2]);
      min_copy_number = un(type_options[3]);
      max_copy_number = un(type_options[4]);
    }  break;
      
    default:      
      ERROR("CANNOT PARSE: " + type);
  }

  // These are repeat regions that we want to avoid when placing mutations
  cFlaggedRegions repeat_match_regions;
  if (exclusion_file.size()) {
    repeat_match_regions.read_mummer(exclusion_file, ref_seq_info);
  }

  // Currently we can only use one reference sequence
  string ref_seq_id = ref_seq_info.seq_ids()[0];
  cAnnotatedSequence& ref = ref_seq_info[ref_seq_id];

  //Container for checking that future simulated mutations are a buffered distance apart.
  cFlaggedRegions used_mutation_regions;

  const uint32_t max_attempts = 1000;
  uint32_t n_attempts = max_attempts;

  srand(cSimFastqSequence::SEED_VALUE);

  // Base identities come from the portable generator, because the helpers that pick them are shared
  // with the read simulator, which must be reproducible across platforms. NOTE that the rest of this
  // function still draws positions and sizes from rand(), so SIMULATE-MUTATIONS as a whole is not
  // yet platform-independent -- converting it is separable follow-up work.
  cPortableRandom mutation_rng(static_cast<uint32_t>(cSimFastqSequence::SEED_VALUE), 0);

  buffer +=1;

  /* TYPICAL WORKFLOW:
   *    1) Chose a random mutation size.
   *
   *    2) Chose a random position.
   *        a) Create and normalize a mutation at that position.
   *        b) Check that the normalized position and size will not overlap an excluded region plus buffer.
   *        c) Check that the normalized position and size not be within buffer distance of 
   *          another mutation.
   *        d) If necessary, check for any mutation specific changes after normalization.
   *
   *    3) Repeat #2 until a valid position is found or the max number of attempts for that 
   *      mutation size is reached.
   *        a) If the max number of attempts is reached go back to #1.
   *        b) If valid, add mutation to GD and to used_mutation_regions.
   *
   *    4) Repeat #1 until N valid mutations are found or the max number of attempts for simulating
   *      N mutations is reached.
   *        a) If the max number of attempts is reached then no more mutations can be simulated.
   *
   */

  if (mut_type == "SNP" || mut_type == "INS" || mut_type == "DEL") {      
    
    while (n_muts && n_attempts) {

      cDiffEntry new_item;
      new_item._type = cDiffEntry::type_to_enum(mut_type);
      new_item["seq_id"] = ref.m_seq_id;

      uint32_t pos_1 = 0;
      uint32_t size = mut_type == "SNP" ? 0 : rand() % (max_size - min_size + 1) + min_size;
      uint32_t n_size_attempts = max_attempts;

      while (n_size_attempts) {
        pos_1 = (rand() % (ref.get_sequence_length() - buffer - size)) + buffer;
        new_item["position"] = to_string(pos_1);

        if (mut_type == "SNP") {
          new_item["new_seq"] = cSimFastqSequence::get_random_error_base(mutation_rng, ref.get_sequence_1(pos_1));
        } 
        else 
        if (mut_type == "INS") {
          string* new_seq = &new_item["new_seq"];
          new_seq->resize(size);
          generate(new_seq->begin(), new_seq->end(),
                   [&mutation_rng]() { return cSimFastqSequence::get_random_insertion_base(mutation_rng); });
        }
        else
        if (mut_type == "DEL") {
          new_item["size"] = s(size);
        }

        new_item.normalize_to_sequence(ref, verbose);

        pos_1 = un(new_item["position"]);

        bool is_excluded = repeat_match_regions.is_flagged(ref.m_seq_id, pos_1 - buffer, pos_1 + size + buffer);
        bool is_near_mutation = used_mutation_regions.is_flagged(ref.m_seq_id, pos_1 - buffer, pos_1 + size + buffer);

        if (is_excluded || is_near_mutation) {
          --n_size_attempts;
        } else {
          break;
        }
      }

      if (n_size_attempts == 0) {
        --n_attempts;
      } else {
        --n_muts;
        n_attempts = max_attempts;
        this->add(new_item);
        used_mutation_regions.flag_region(ref.m_seq_id, pos_1, pos_1 + size);
      }

    }
  }
  else if (mut_type == "RMD") {
    //Get all available IS elements.
    cFeatureLocationList repeats = ref.m_repeat_locations;
    ASSERT(repeats.size(), "No repeat_regions / ISX elements in reference sequence.");
    CHECK(n_muts <= repeats.size(), "Too many deletions requested, creating a potential maximum of " + s(repeats.size()));


    //Unflag repeat-match regions which affect an IS element and then store them.
    cFlaggedRegions IS_element_regions;
    for (cFeatureLocationList::iterator it = repeats.begin(); it != repeats.end(); ++it) {
      cFeatureLocation& repeat = *it;
      cSequenceFeature* feature = repeat.get_feature();
      
      uint32_t start_1 = repeat.get_start_1();
      uint32_t end_1   = repeat.get_end_1();
      IS_element_regions.flag_region(ref.m_seq_id, start_1, end_1 + 1); //Want end_1 + 1 because a deletion will occur there.

      cFlaggedRegions::regions_t regions = repeat_match_regions.regions_that_overlap(ref.m_seq_id, start_1, end_1);

      if (regions.size()) {
        uint32_t lower = regions.begin()->first;
        uint32_t upper = regions.rbegin()->second;
        
        cerr << "\tRemoving repeat-match excluded region: " << lower << "-" << upper << endl;
        cerr << "\t\tFor IS element: " << (*feature)["name"] << "\t" << repeat.get_start_1() << "-" << repeat.get_end_1() << endl;
        cerr << endl;

        repeat_match_regions.remove(ref.m_seq_id, regions);

      }
    }

    while (n_muts && repeats.size() && n_attempts) {
      vector<cDiffEntry> valid_items;
      cFeatureLocationList::iterator it;

      //Randomly choose deletion size.
      uint32_t pos_1 = 0;
      uint32_t size = rand() % (max_size - min_size + 1) + min_size;
      uint32_t n_size_attempts = max_attempts;
      while (n_size_attempts) {
        //Randomly choose a repeat_region.
        it = repeats.begin();
        advance(it, rand() % repeats.size());

        //Collect potentially valid left_side and right_side positions.
        vector<int32_t> valid_pos_1;
        uint32_t start_1 = it->get_start_1(), end_1   = it->get_end_1();
        valid_pos_1.push_back(start_1 - size);
        valid_pos_1.push_back(end_1 + 1);

        //Evaluate that once normalized as DELs, the potentially valid mutations are not within an excluded region.
        for (vector<int32_t>::iterator jt = valid_pos_1.begin(); jt != valid_pos_1.end(); ++jt) {
          pos_1 = *jt ; 

          cDiffEntry temp_item;        
          temp_item._type = DEL;
          temp_item["seq_id"]   = ref.m_seq_id;
          temp_item["position"] = s(pos_1);        
          temp_item["size"]     = s(size);        

          bool overlaps_multiple_IS = IS_element_regions.regions_that_overlap(ref.m_seq_id, pos_1, pos_1 + size).size() > 1;
          bool is_excluded = repeat_match_regions.is_flagged(ref.m_seq_id, pos_1 - buffer, pos_1 + size + buffer);
          bool is_within_buffer = used_mutation_regions.is_flagged(ref.m_seq_id, pos_1 - buffer, pos_1 + size + buffer);

          if (!is_excluded && !is_within_buffer && !overlaps_multiple_IS) {
            valid_items.push_back(temp_item);
          }
        }

        if (valid_items.empty()) {
          --n_size_attempts;
        } else { 
          break;
        }
      }

      if (n_size_attempts == 0) {
        --n_attempts;
      } else {
        --n_muts;
        n_attempts = max_attempts;
        cDiffEntry new_item = valid_items[rand() % valid_items.size()];
        new_item["mediated"] = (*(it->get_feature()))["name"];
        this->add(new_item);
        pos_1 = un(new_item["position"]);
        size = un(new_item["size"]);
        used_mutation_regions.flag_region(ref.m_seq_id, pos_1, pos_1 + size);
        repeat_match_regions.flag_region(ref.m_seq_id, it->get_start_1(), it->get_end_1());

        if (verbose) {
          cerr << "[ISX]: " + (*(it->get_feature()))["name"] << "\t[start_1]: " << it->get_start_1() << "\t[end_1]: " << it->get_end_1() << endl;
          cerr << "\t[DEL]: " << new_item << endl;
          cerr << endl;
        }
        repeats.erase(it);

      }

    }
    //Validate mutations.

    //Check that neighboring mutations are a buffered distance from each other.
    diff_entry_list_t muts = this->mutation_list();
    diff_entry_list_t::iterator it = muts.begin();
    diff_entry_list_t::iterator jt = it;
    for (++jt; jt != muts.end(); ++it, ++jt) {
      //Left mutation.
      uint32_t lpos_1 = un((**it)["position"]);
      uint32_t lsize = un((**it)["size"]);

      //Right mutation.
      uint32_t rpos_1 = un((**jt)["position"]);

      ASSERT(static_cast<uint32_t>(abs(static_cast<int32_t>(lpos_1 + lsize - rpos_1))) >=  buffer,
          "Mutation: " + (*it)->to_spec().as_string() + "\n" +
          "\tand\n" +
          "Mutation: " + (*it)->to_spec().as_string() +"\n" +
          "are less then the buffered distance away from each other.");
    }

    //Check that each mutation only effects one IS element.
    for (it = muts.begin(); it != muts.end(); ++it) {
      uint32_t pos_1 = un((**it)["position"]);
      uint32_t size = un((**it)["size"]);
      uint32_t n_IS_elements = IS_element_regions.regions_that_overlap(ref.m_seq_id, pos_1, pos_1 + size).size();
      ASSERT(n_IS_elements == 1,
          "Mutation overlaps more then one IS element: " + (*it)->to_spec().as_string());
    }

    //Display IS elements that could not be used.
    for (cFeatureLocationList::iterator it = repeats.begin(); it != repeats.end(); ++it) {
      WARN("Unused IS element: " + it->get_feature()->SafeGet("name")+ '\t' + s(it->get_start_1()) + '-' + s(it->get_end_1()));
    }

  }
  else
  if (mut_type == "AMP") {
    while (n_muts && n_attempts) {
      uint32_t pos_1 = 0;
      uint32_t size = rand() % (max_size - min_size + 1) + min_size;
      
      cDiffEntry new_item;        
      new_item._type = AMP;
      new_item["seq_id"] = ref.m_seq_id;

      uint32_t n_size_attempts = max_attempts;

      while (n_size_attempts) {
        pos_1 = (rand() % (ref.get_sequence_length() - buffer - size)) + buffer;

        new_item["position"] = to_string(pos_1);
        new_item["size"] = s(size);
        new_item["new_copy_number"] = s((rand() % (max_copy_number - min_copy_number + 1)) + min_copy_number);

        new_item.normalize_to_sequence(ref);
        new_item.erase("norm_pos");
        uint32_t norm_pos_1 = un(new_item["position"]);

        bool is_excluded      = repeat_match_regions.is_flagged(ref.m_seq_id, pos_1 - buffer, pos_1 + size + buffer);
        bool is_near_mutation = used_mutation_regions.is_flagged(ref.m_seq_id, pos_1 - buffer, pos_1 + size + buffer);
        bool is_new_pos_1     = pos_1 != norm_pos_1;
        bool is_new_type      = to_string(new_item._type) != mut_type;

        if (is_excluded  || is_near_mutation || is_new_pos_1 || is_new_type) {
          --n_size_attempts;
        } else {
          break;
        }

      }

      if (n_size_attempts == 0) {
        --n_attempts;
      } else {
        --n_muts;
        n_attempts = max_attempts;
        new_item.erase("norm");
        this->add(new_item);
        used_mutation_regions.flag_region(ref.m_seq_id, pos_1, pos_1 + (size * un(new_item["new_copy_number"])));
        if (verbose) {
          cerr << "\t" << new_item << endl;
        }

      }

    }

  }
  else 
  if (mut_type == "MOB") {
    //@JEB: Update.. it does. But this comment from Matt is too fun to remove.
    //ERROR("THE BRESEQENSTEIN MUTATION GENERATOR DOES NOT YET HANDLE MOBS\nESPECIALLY IF THEY HAVE TORCHES AND PITCHFORKS");

    cSequenceFeatureList repeats = ref.m_repeats;
    ASSERT(repeats.size(), "No repeat_regions / ISX elements in reference sequence.");

    while (n_muts && n_attempts) {
      uint32_t pos_1 = 0;
      uint32_t size = rand() % (max_size - min_size + 1) + min_size;
      int8_t strand = rand() % 2 ? 1 : -1;
      cSequenceFeatureList:: iterator it = repeats.begin();
      advance(it, rand() % repeats.size());

      uint32_t n_size_attempts = max_attempts;
      while (n_size_attempts) {
        pos_1 = (rand() % (ref.get_sequence_length() - buffer)) + buffer;
        string temp_seq = ref.get_sequence_1(pos_1, pos_1 + size - 1);
        cDiffEntry temp_item;        
        temp_item._type = INS;
        temp_item["seq_id"] = ref.m_seq_id;
        temp_item["position"] = s(pos_1);
        temp_item["new_seq"] = temp_seq;
        
        temp_item.normalize_to_sequence(ref);
        uint32_t norm_pos_1   = un(temp_item["position"]);

        bool is_excluded      = repeat_match_regions.is_flagged(ref.m_seq_id, norm_pos_1 - buffer, norm_pos_1 + size + buffer);
        bool is_near_mutation = used_mutation_regions.is_flagged(ref.m_seq_id, norm_pos_1 - buffer, norm_pos_1 + size + buffer);
        bool is_new_pos_1     = pos_1 != norm_pos_1; 
        bool is_new_seq       = temp_seq != temp_item["new_seq"];
        bool is_not_INS       = temp_item._type != INS;

        if (is_excluded || is_near_mutation || is_new_pos_1 || is_new_seq || is_not_INS) {
          --n_size_attempts;
        } else {
          break;
        }

      }

      if (n_size_attempts == 0) {
        --n_attempts;
      } else {
        --n_muts;
        n_attempts = max_attempts;
        cDiffEntry new_item;        
        new_item._type = MOB;
        new_item["seq_id"] = ref.m_seq_id;
        new_item["position"] = s(pos_1);
        new_item["repeat_name"] = (*it)->SafeGet("name");
        new_item["strand"] = s(strand);        
        new_item["duplication_size"] = s(size);

        new_item.normalize_to_sequence(ref);
        new_item.erase("norm_pos");

        this->add(new_item);
        used_mutation_regions.flag_region(ref.m_seq_id, pos_1, pos_1 + size);

        if (verbose) {
          cerr << "\t" << new_item << endl;
        }

      }

    }
  }
  else { 
    ERROR("MUTATION TYPE NOT HANDLED: " + mut_type);
  }
  
  CHECK(max_attempts == n_attempts, "Forced to halt mutation generation.\nAttempted " +
        s(max_attempts - n_attempts) + " times to generate another mutation.\n" + 
        "It's likely that it's no longer possible to add new mutations.");
  
}
  
// Shifts all entries in file as appropriate for applying current_mut
  
void cGenomeDiff::shift_positions(cDiffEntry &current_mut, cReferenceSequences& ref_seq_info, bool verbose)
{  
  int32_t delta = current_mut.mutation_size_change(ref_seq_info);
  
  if (verbose) {
    if (current_mut._type != INV) {
      cout << "Shifting remaining entries by: " << delta << " bp." << endl;
    } else {
      cout << "Inverting region: " << current_mut[POSITION] << "-" << s(n(current_mut[POSITION]) + n(current_mut[SIZE]) - 1) << "." << endl;
    }
  }
  if (delta == UNDEFINED_INT32)
    ERROR("Size change not defined for mutation.");
  
  // Nothing moves when the size does not change, except in or around these types: an INV turns
  // over what is inside of it and the others put what is 'within' them in a new place.
  if ((delta == 0) && (current_mut._type != INV) && (current_mut._type != AMP) && (current_mut._type != MOB) && (current_mut._type != INS))
    return;
  
  cReferenceCoordinate shift_start = current_mut.get_reference_coordinate_start();
  cReferenceCoordinate shift_end = current_mut.get_reference_coordinate_start();

  diff_entry_list_t muts = this->mutation_list();
  for (diff_entry_list_t::iterator itr = muts.begin(); itr != muts.end(); itr++) {
    cDiffEntry& mut = **itr;
  
    // Mutations don't shift themselves or already applied mutations
    if (mut[HAS_BEEN_APPLIED] == "1") continue;
    
    // Not necessary with flagging of what has been applied
    // if (mut == current_mut) continue;
    
    // the position to be updated
    int32_t position = from_string<uint32_t>(mut[POSITION]);

    // Check to see whether this is listed as being nested within the current item
    
    // Special case -- we are nested within current_mut so coord updates are more complicated
    bool was_nested = false;
    
    // This is the entry we are testing to see if we reach the current mutation
    // that is being tested by iterating through nesting
    diff_entry_ptr_t test_nest_entry(*itr);
        
    while (!was_nested && test_nest_entry->entry_exists("within")) {
      
      //  Form is mutation_id:copy_index
      //  For MOB/INS, index can be blank, which implies the mutation is within the new sequence
      //  Note that the following code is not guaranteed safe unless validate_with_reference_sequence has been called
 
      vector<string> split_within = split((*test_nest_entry)["within"], ":");
      string within_mutation_id = split_within[0];
            
      // Mutation that we are CURRENTLY SHIFTING is within the mutation that we are shifting FOR
      if (current_mut._id == within_mutation_id) {
        was_nested = true; // handle offset here
        int32_t within_copy_index = -1;     

        if (split_within.size() == 2) {
          within_copy_index = from_string<int32_t>(split_within[1]);
        }

        uint64_t special_delta(0);

        if (current_mut._type == AMP) {
          
          // Inside an AMP means we shift to the desired copy
          uint64_t amp_unit_size = from_string<uint64_t>(current_mut[SIZE]);
          
          // Special case of IS mediated AMP, must add in size of IS element to offset
          if (current_mut.entry_exists(MEDIATED)) {
            
            cFeatureLocation repeat_feature_picked;
            string seq_id_picked;
            string mediated_string;
            string mob_region;
            
            if (current_mut.entry_exists(MOB_REGION)) {
              mob_region = current_mut[MOB_REGION];
            }
            
            mediated_string = ref_seq_info.repeat_family_sequence(current_mut[MEDIATED], from_string<int16_t>(current_mut[MEDIATED_STRAND]), mob_region.size() ? &mob_region : NULL, &seq_id_picked, &repeat_feature_picked);
            
            amp_unit_size += mediated_string.size();
          }
          
          special_delta = amp_unit_size * (within_copy_index-1);
          
        } else if (current_mut._type == MOB) {
          // Normal delta is size of mobile element plus the duplication size
          // this is the default if we are in the second copy
          if (within_copy_index == 2) {
            special_delta = delta;
          } else {
            // For first copy (within_copy_index=1) or inside the IS (within_copy_index -1) we don't need to move things
            special_delta = 0;
          }
         
        } else if ( current_mut._type == INS ) {
          // Inside an INS means copy_index is actually the nucleotide within the insertion
          special_delta = within_copy_index;
        }
        
        // -1 used as offset to force update of position because we are within it...
        mut.mutation_shift_position(current_mut[SEQ_ID], cReferenceCoordinate(-1, 0), cReferenceCoordinate(-1, 0), special_delta);
        
      }

      // Recurse outward
      if (!was_nested) {
        test_nest_entry = find_by_id(within_mutation_id);
      }
    }
    
    // Normal behavior -- offset mutations later in same reference sequence
    if (!was_nested) {
      if (current_mut._type == INV) {
          mut.mutation_invert_position_sequence(current_mut, this);
      } else {
        mut.mutation_shift_position(current_mut[SEQ_ID], shift_start, shift_end, delta);
      }
    }
  }
}

// Restore positive insert_position values after an inversion.
//
// cDiffEntry::mutation_invert_position_sequence negates insert_position for insertions carried
// through an INV, because chained insertions at one position come out in the opposite order when
// the region is read in reverse, and negating is what makes the sort produce that order (the field
// sorts as a signed integer). The negative is a sort key, not a coordinate: an insertion "-1 bases
// after" a position describes nothing, and it must not survive into the output, where it would
// misorder against any positive insert_position later placed alongside it.
//
// So once the sort has consumed it, renumber each affected group back to 1..n in the order the
// sort just established, which reproduces the same applied sequence. Groups that never held a
// negative are left alone -- an insertion the inversion did not touch keeps the number its author
// gave it. An entry that came in without the field and returns to 1 also returns to being written
// without it, since '_dont_print_insert_position' only suppresses the implicit value.
void cGenomeDiff::renumber_inverted_insert_positions() {

  // Group by the position the insertions share; entries carrying 'before'/'within' have been
  // moved to the end of the list by sort_apply_order, so group by key rather than by adjacency.
  map<string, vector<cDiffEntry*> > ins_groups;

  diff_entry_list_t muts = this->mutation_list();
  for (diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
    cDiffEntry& mut = **it;
    if (mut._type != INS) continue;
    if (!mut.entry_exists(INSERT_POSITION)) continue;
    ins_groups[mut[SEQ_ID] + "\t" + mut[POSITION]].push_back(&mut);
  }

  for (map<string, vector<cDiffEntry*> >::iterator it = ins_groups.begin(); it != ins_groups.end(); it++) {
    vector<cDiffEntry*>& group = it->second;

    bool has_negative = false;
    for (vector<cDiffEntry*>::iterator it_ins = group.begin(); it_ins != group.end(); it_ins++) {
      if (from_string<int32_t>((**it_ins)[INSERT_POSITION]) < 0) has_negative = true;
    }
    if (!has_negative) continue;

    std::stable_sort(group.begin(), group.end(), [](cDiffEntry* a, cDiffEntry* b) {
      return from_string<int32_t>((*a)[INSERT_POSITION]) < from_string<int32_t>((*b)[INSERT_POSITION]);
    });

    int32_t assign_insert_position = 0;
    for (vector<cDiffEntry*>::iterator it_ins = group.begin(); it_ins != group.end(); it_ins++) {
      (**it_ins)[INSERT_POSITION] = to_string<int32_t>(++assign_insert_position);
    }
  }
}

// The return sequence includes just the MOB part to be inserted
// It DOES include any deleted/inserted bases at the end of the MOB.
// It DOES NOT include any target site duplication. 
string cGenomeDiff::mob_replace_sequence(cReferenceSequences& ref_seq_info, 
                                         cDiffEntry& mut, 
                                         string* picked_seq_id, 
                                         cFeatureLocation* picked_sequence_feature)
{
  bool verbose = false;

  ASSERT(mut._type == MOB, "Attempt to get mob_replace_sequence for non-MOB diff entry.");

  if (verbose) cout << "Building MOB replace sequence..." << endl << mut << endl;
    
  //Size to delete from start of repeat string.
  int32_t iDelStart = 0;
  int32_t iDelEnd = 0;
  if(mut.entry_exists("del_start")) 
    iDelStart = from_string<int32_t>(mut["del_start"]);
  if(mut.entry_exists("del_end"))   
    iDelEnd = from_string<int32_t>(mut["del_end"]);
  ASSERT((iDelStart >= 0) && (iDelEnd >= 0), (to_string(mut._type) + " " + mut._id) + " - NEGATIVE DELETION");
    
  // @JEB: We look for repeat sequence in original reference sequence.
  //       This saves us from possibly looking at a shifted location...
  string rep_string = ref_seq_info.repeat_family_sequence(mut["repeat_name"], from_string<int16_t>(mut["strand"]), mut.entry_exists("mob_region") ? &mut["mob_region"] : NULL, picked_seq_id, picked_sequence_feature);
  mut["repeat_size"] = to_string(rep_string.length()); // saving this for shifting
  
  // This is the string we're going to pass to be inserted.
  // It will eventually contain the repeat string, insertions
  // and the duplicate_sequence.
  string new_seq_string = rep_string;
  
  // Do we have deletes?  Go ahead and delete them from the repeat.
  // This happens before inserts -- deletes are always part of the repeat element.

  if(iDelStart) {
    // Overflows happen if there are bad repeat annotations. See Issue #355
    if (static_cast<size_t>(iDelStart) > new_seq_string.length()) {
      WARN("Attempt to add element sequence with a length < 0. This can occur if you have mobile elements or repeat regions with very different sequences/lengths annotated in the reference sequence. The variant sequence for " + to_string(mut._type) + " " + to_string(mut._id) + "will be incorrect.");
      iDelStart = new_seq_string.length();
    }
    new_seq_string.replace(0,iDelStart,"");
  }
  if(iDelEnd) {
    // Overflows happen if there are bad repeat annotations. See Issue #355
    if (static_cast<size_t>(iDelEnd) > new_seq_string.length()) {
      WARN("Attempt to add element sequence with a length < 0. This can occur if you have mobile elements or repeat regions with very different sequences/lengths annotated in the reference sequence. The variant sequence for " + to_string(mut._type) + " " + to_string(mut._id) + "will be incorrect.");
      iDelEnd = new_seq_string.length();
    }
    new_seq_string.resize(new_seq_string.size() - iDelEnd);
  }
  // If there are any inserts, put them in front of or behind the repeat sequence.
  if(mut.entry_exists("ins_start")) {
    new_seq_string = mut["ins_start"] + new_seq_string;
  }
  
  if(mut.entry_exists("ins_end"))   {
    new_seq_string += mut["ins_end"];
  }
  
  if (verbose) cout << "  Final sequence:" << endl << new_seq_string << endl;
  
  return new_seq_string;
}
  
// Adds original_<key> and, inside inserted sequence, original_<key>_offset for every coordinate
// field of every entry. Entries on a sequence with no map, and validation entries, are left alone.
// The field names are the same for every entry type, so the HTML output can find the original of
// any coordinate cell by the key it displays.
void cGenomeDiff::annotate_original_coordinates(const cReferenceSequences& ref_seq_info)
{
  // (coordinate key, seq_id key) pairs per entry type
  typedef vector<pair<string, string> > coordinate_key_list_t;
  static map<gd_entry_type, coordinate_key_list_t> coordinate_keys;
  if (coordinate_keys.empty()) {
    coordinate_key_list_t position_only = make_vector<pair<string, string> >(make_pair(string(POSITION), string(SEQ_ID)));
    coordinate_key_list_t start_end = make_vector<pair<string, string> >(make_pair(string(START), string(SEQ_ID)))(make_pair(string(END), string(SEQ_ID)));
    coordinate_key_list_t two_sided = make_vector<pair<string, string> >(make_pair(string(SIDE_1_POSITION), string(SIDE_1_SEQ_ID)))(make_pair(string(SIDE_2_POSITION), string(SIDE_2_SEQ_ID)));
    coordinate_key_list_t linkage = make_vector<pair<string, string> >(make_pair(string(POSITION), string(SEQ_ID)))(make_pair(string(END), string(SEQ_ID)))(make_pair(string(LN_POSITION_2), string(SEQ_ID)))(make_pair(string(LN_END_2), string(SEQ_ID)));

    const gd_entry_type position_only_types[] = { SNP, SUB, DEL, INS, MOB, AMP, INV, CON, INT, MASK, RA, SC, MP };
    for (size_t i = 0; i < sizeof(position_only_types) / sizeof(position_only_types[0]); i++) coordinate_keys[position_only_types[i]] = position_only;
    coordinate_keys[MC] = start_end;
    coordinate_keys[CN] = start_end;
    coordinate_keys[UN] = start_end;
    coordinate_keys[JC] = two_sided;
    coordinate_keys[DP] = two_sided;
    coordinate_keys[PD] = two_sided;
    coordinate_keys[LN] = linkage;
  }

  for (diff_entry_list_t::iterator it = _entry_list.begin(); it != _entry_list.end(); it++) {
    cDiffEntry& de = **it;
    map<gd_entry_type, coordinate_key_list_t>::const_iterator keys_it = coordinate_keys.find(de._type);
    if (keys_it == coordinate_keys.end()) continue;

    for (coordinate_key_list_t::const_iterator key_it = keys_it->second.begin(); key_it != keys_it->second.end(); key_it++) {
      const string& coordinate_key = key_it->first;
      const string& seq_id_key = key_it->second;
      if (!de.entry_exists(coordinate_key) || !de.entry_exists(seq_id_key)) continue;

      const string& seq_id = de[seq_id_key];
      if (!ref_seq_info.seq_id_exists(seq_id) || !ref_seq_info[seq_id].has_original_coordinates()) continue;

      int32_t position = from_string<int32_t>(de[coordinate_key]);
      if ((position < 1) || (position > static_cast<int32_t>(ref_seq_info[seq_id].get_sequence_length()))) continue;

      cOriginalCoordinate original = ref_seq_info[seq_id].original_coordinate(position);
      de["original_" + coordinate_key] = to_string(original.position);
      if (original.offset > 0) {
        de["original_" + coordinate_key + "_offset"] = to_string(original.offset);
      } else {
        de.erase("original_" + coordinate_key + "_offset");
      }
    }
  }
}

// This function will use the current GD and apply it to the new_ref_seq_info.
// When calling this function make SURE that you load ref_seq_info and
// new_ref_seq_info separately.
//
// This function also annotates IS-mediates, adjacent, etc. mutations
//
// Finally, it will set bases added, bases changed, bases deleted in the GD header
//
// ---- Mutations that cross the origin of a circular sequence -------------------------------------
//
// Such a mutation has a position near the end of the sequence and a size that runs past the last
// base. Asking the sequence for that range gets it cut off at the last base (with a warning), so
// everything that reads or replaces the bases of a mutation goes through these.

// Reference bases [start_1, end_1], wrapping around on a circular sequence
static string wrapped_reference_bases(cReferenceSequences& ref_seq_info, const string& seq_id, int32_t start_1, int32_t end_1)
{
  int32_t length = static_cast<int32_t>(ref_seq_info[seq_id].get_sequence_length());
  if ((end_1 > length) && ref_seq_info.is_circular(seq_id) && (start_1 <= length) && (end_1 - length < start_1)) {
    return ref_seq_info.get_sequence_1(seq_id, start_1, length) + ref_seq_info.get_sequence_1(seq_id, 1, end_1 - length);
  }
  return ref_seq_info.get_sequence_1(seq_id, start_1, end_1);
}

// The replacement for a range that crosses the origin goes partly before it and partly after it.
// As many of its bases as there were before the origin stay there, so that a change that keeps
// the length (SUB, INV, MASK) leaves the origin and every other coordinate where they were.
static void split_replacement_at_origin(const string& replacement, int32_t bases_before_origin, string& before_origin, string& after_origin)
{
  size_t n = min(replacement.size(), static_cast<size_t>(max(bases_before_origin, 0)));
  before_origin = replacement.substr(0, n);
  after_origin = replacement.substr(n);
}

// replace_sequence_1() for a range that may cross the origin
static void replace_sequence_across_origin_1(cReferenceSequences& ref_seq_info, const string& seq_id, int32_t start_1, int32_t end_1,
                                             const string& replacement_seq, const string& mut_type, const cDiffEntry& mut)
{
  int32_t length = static_cast<int32_t>(ref_seq_info[seq_id].get_sequence_length());
  if (end_1 <= length) {
    ref_seq_info.replace_sequence_1(seq_id, start_1, end_1, replacement_seq, mut_type);
    return;
  }

  int32_t overhang = end_1 - length;
  if (!ref_seq_info.is_circular(seq_id) || (start_1 > length) || (overhang >= start_1)) {
    WARN("Mutation extends past the end of a linear reference sequence. Only the bases up to its end are replaced. If the sequence is actually circular, mark it CIRCULAR in the reference file (on the LOCUS line of a GenBank file, or with Is_circular=true on the region feature of a GFF3 file) and the mutation will be applied across the origin instead.\n" + mut.as_string());
    ref_seq_info.replace_sequence_1(seq_id, start_1, length, replacement_seq, mut_type);
    return;
  }

  string before_origin, after_origin;
  split_replacement_at_origin(replacement_seq, length - start_1 + 1, before_origin, after_origin);
  // The end of the sequence first, which does not move the bases at its start
  ref_seq_info.replace_sequence_1(seq_id, start_1, length, before_origin, mut_type);
  ref_seq_info.replace_sequence_1(seq_id, 1, overhang, after_origin, mut_type);
}

// Where the donor of a CON/INT is in the mutated genome now, as the pieces that are copied to the
// target, in the order and orientation they go in.
//
// The region names bases of the original reference. Each run of them is looked up in the map of
// original coordinates that the applied sequence keeps, which gives the range from the first to
// the last of those bases that still exists -- so sequence inserted inside the donor by an earlier
// mutation is part of it, bases an earlier mutation deleted are not, and a donor that an earlier
// inversion turned over is read from its other strand. A region that crosses the origin is two
// runs (start..end of sequence, then 1..end). A run with no surviving base is left out.
static vector<cLocation> current_donor_pieces(cReferenceSequences& new_ref_seq_info, const cDonorRegion& donor, int32_t donor_original_length)
{
  vector< pair<int32_t,int32_t> > original_runs;
  if (donor.wraps) {
    original_runs.push_back(make_pair(static_cast<int32_t>(donor.start_1), donor_original_length));
    original_runs.push_back(make_pair(1, static_cast<int32_t>(donor.end_1)));
  } else {
    original_runs.push_back(make_pair(static_cast<int32_t>(donor.start_1), static_cast<int32_t>(donor.end_1)));
  }

  vector<cLocation> pieces;
  for (size_t i = 0; i < original_runs.size(); i++) {
    int32_t applied_start_1, applied_end_1;
    int8_t applied_strand;
    if (!new_ref_seq_info[donor.seq_id].applied_interval_of_original(original_runs[i].first, original_runs[i].second, applied_start_1, applied_end_1, applied_strand)) continue;
    pieces.push_back(cLocation(applied_start_1, applied_end_1, applied_strand));
  }

  // The reverse complement of piece 1 followed by piece 2 is the reverse complement of piece 2
  // followed by the reverse complement of piece 1.
  if (donor.strand == -1) {
    std::reverse(pieces.begin(), pieces.end());
    for (size_t i = 0; i < pieces.size(); i++) {
      pieces[i] = cLocation(pieces[i].get_start_1(), pieces[i].get_end_1(), -pieces[i].get_strand());
    }
  }
  return pieces;
}

static bool donor_piece_start_descending(const cLocation& a, const cLocation& b)
{
  return a.get_start_1() > b.get_start_1();
}

// Mutations not yet applied move for the donor that an INT with 'delete=1' removed, exactly as
// they do for a DEL of the same bases.
void cGenomeDiff::shift_positions_for_donor_deletion(cDiffEntry& current_mut, const cDonorDeletion& deletion, bool verbose)
{
  if (verbose) {
    cout << "Shifting remaining entries by: " << -deletion.size << " bp for the donor removed at "
         << deletion.seq_id << ":" << deletion.start_1 << "-" << (deletion.start_1 + deletion.size - 1) << "." << endl;
  }

  cReferenceCoordinate shift_start(deletion.start_1);
  int32_t deletion_end_1 = deletion.start_1 + deletion.size - 1;

  diff_entry_list_t muts = this->mutation_list();
  for (diff_entry_list_t::iterator itr = muts.begin(); itr != muts.end(); itr++) {
    cDiffEntry& mut = **itr;
    if (mut[HAS_BEEN_APPLIED] == "1") continue;
    if (mut[SEQ_ID] != deletion.seq_id) continue;
    // A mutation applied inside another one is placed relative to it, not by its own position
    if (mut.entry_exists("within")) continue;

    int32_t mut_start_1 = mut.get_reference_coordinate_start().get_position();
    int32_t mut_end_1 = mut.get_reference_coordinate_end().get_position();
    if ( (mut_start_1 <= deletion_end_1) && (mut_end_1 >= deletion.start_1) ) {
      ERROR("This mutation is in sequence that was removed by the INT with 'delete=1' applied before it (ID: " + current_mut._id + "). "
            "If it happened in that sequence before it moved, give it 'before=" + current_mut._id + "' so that it is applied first and moves with it. Mutation (its position is shown in the genome as mutated so far):\n" + mut.as_string());
    }
    mut.mutation_shift_position(deletion.seq_id, shift_start, shift_start, -deletion.size);
  }
}

void cGenomeDiff::apply_topology(cReferenceSequences& ref_seq_info)
{
  for (vector<pair<string,bool> >::const_iterator it = metadata.topologies.begin(); it != metadata.topologies.end(); it++) {
    if (!ref_seq_info.seq_id_exists(it->first)) {
      ERROR("#=TOPOLOGY names sequence [" + it->first + "], which was not found in the reference sequence files provided.");
    }
    ref_seq_info[it->first].m_is_circular = it->second;
  }
}

void cGenomeDiff::apply_to_sequences(cReferenceSequences& ref_seq_info, cReferenceSequences& new_ref_seq_info, bool verbose, int32_t slop_distance, int32_t size_cutoff_AMP_becomes_INS_DEL_mutation)
{
  // #=TOPOLOGY lines first, on both copies: the topology has to be in force before any mutation is
  // placed, because a mutation that runs across the origin is only valid on a circular sequence.
  apply_topology(ref_seq_info);
  apply_topology(new_ref_seq_info);

  uint32_t count_SNP = 0, count_SUB = 0, count_INS = 0, count_DEL = 0, count_AMP = 0, count_INV = 0, count_MOB = 0, count_CON = 0, count_INT = 0, count_MASK = 0;
  uint32_t bases_inserted(0), bases_deleted(0), bases_changed(0);
  
  // Sort the list into apply order ('within' and 'before' tags)
  cGenomeDiff::sort_apply_order();

  // A CON or INT names its donor in original coordinates and reads it from the mutated genome,
  // so it needs the map between the two. Keep one for the length of this function if the caller
  // is not already keeping one.
  bool started_coordinate_tracking = false;
  if (!new_ref_seq_info.has_original_coordinates()) {
    diff_entry_list_t donor_mutations = this->get_list(make_vector<gd_entry_type>(CON)(INT));
    if (!donor_mutations.empty()) {
      new_ref_seq_info.start_original_coordinate_tracking();
      started_coordinate_tracking = true;
    }
  }
  
  set<string> already_warned_ids;
  
  // Handle all mutation types, plus MASK four-letter type.
  diff_entry_list_t mutation_list = this->mutation_list();
  diff_entry_list_t mask_list = this->get_list(make_vector<gd_entry_type>(MASK));
  mutation_list.insert(mutation_list.end(), mask_list.begin(), mask_list.end());
  
  for (diff_entry_list_t::iterator itr_mut = mutation_list.begin(); itr_mut != mutation_list.end(); itr_mut++)
  {
    cDiffEntry& mut(**itr_mut);
    uint32_t position = from_string<uint32_t>(mut[POSITION]);
    
    // Mark as applied so that we don't shift its coords later
    mut[HAS_BEEN_APPLIED] = "1";

    
    // Look out! -- you should not apply things that don't have frequency=1 or other markers of polymorphism mode
    //ASSERT(!((mut._type == INS) && (mut.count(INSERT_POSITION))), "Attempt to apply insertion with \"insert_position\" field set, which indicates your Genome Diff represents polymorphic mutations.\n" + mut.as_string());
    if ((mut.count(FREQUENCY)!=0) && (from_string<double>(mut[FREQUENCY]) != 1.0)) {
      WARN("Attempt to apply polymorphic mutation with frequency != 1. This mutation will be skipped.\n" + mut.as_string());
      continue;
    }
    
    // Mark 'between', 'mediated', 'adjacent' to repeat_region mutations
    //   Must be done before we apply the current mutation to the sequence
    //   But previous mutations must be applied (because for example it may be mediated by a *new* IS copy).
    mut.annotate_repeat_hotspots(new_ref_seq_info, slop_distance, size_cutoff_AMP_becomes_INS_DEL_mutation, false, false, &already_warned_ids);
    
    // Attributes used for the verbose -v output below.
    string replace_seq_id;
    uint32_t replace_start;
    uint32_t replace_end;
    string result_seq_id;
    uint32_t result_start;
    uint32_t result_end;
    string replace_seq;
    string result_seq;

    // For mutation types where the new sequence is sourced from elsewhere in the
    // genome -- or, for INV, the same locus read in reverse -- the verbose output
    // gets an extra "With:" line showing that source location, between "Replacing:"
    // and "Result:".
    bool has_with = false;
    string with_seq_id;
    uint32_t with_start = 0;
    uint32_t with_end = 0;

    // Self-check: every case below must set these to the exact number of bases
    // it inserts/deletes, so that the ASSERT after the switch (which compares
    // them against the actual change in new_ref_seq_info's length) catches any
    // case whose bookkeeping doesn't match what it actually did to the sequence.
    uint64_t sequence_length_before_apply = new_ref_seq_info.get_total_length();
    uint32_t mutation_bases_inserted = 0;
    uint32_t mutation_bases_deleted = 0;

    // Donor ranges removed by an INT with 'delete=1'. They are a second change, away from the
    // target, that the mutations still to be applied have to be shifted for as well.
    vector<cDonorDeletion> donor_deletions;

    if (verbose) cout << endl << "APPLYING MUTATION:" << endl << mut << endl;

    switch (mut._type)
    {
      case SNP :
      {
        count_SNP++;
        
        // Set up attributes
        replace_seq_id = mut[SEQ_ID];
        replace_start = position;
        replace_end = position;
        replace_seq = new_ref_seq_info.get_sequence_1(replace_seq_id, replace_start, replace_end);
        
        result_seq_id = mut[SEQ_ID];
        result_start = position;
        result_end = position;
        result_seq = mut[NEW_SEQ];
        
        // Replace sequence
        new_ref_seq_info.replace_sequence_1(mut[SEQ_ID], position, position, mut[NEW_SEQ], (to_string(mut._type) + " " + mut._id));

        bases_changed++;

      } break;

      case SUB:
      {
        count_SUB++;
        
        int32_t size = from_string<int32_t>(mut[SIZE]);
        if (mut.entry_exists(APPLY_SIZE_ADJUST)) {
          size += from_string<int32_t>(mut[APPLY_SIZE_ADJUST]);
          ASSERT(size > 0, "Attempt to apply mutation with non-positive size.");
        }

        // Set up attributes (includes base before for cases of no replaced bases)
        replace_seq_id = mut[SEQ_ID];
        replace_start = position - 1;
        replace_end = position - 1 + size;
        replace_seq = wrapped_reference_bases(new_ref_seq_info, replace_seq_id, replace_start, replace_end);
        replace_seq.insert(0,"(");
        replace_seq.insert(2,")");
        
        result_seq_id = mut[SEQ_ID];
        result_start = position - 1;
        result_end = position - 1 + mut[NEW_SEQ].size();
        result_seq = replace_seq.substr(0,3) + mut[NEW_SEQ];

        replace_sequence_across_origin_1(new_ref_seq_info, mut[SEQ_ID], position, position + size - 1, mut[NEW_SEQ], (to_string(mut._type) + " " + mut._id), mut);

        bases_changed += min(size, static_cast<int32_t>(mut[NEW_SEQ].size()));
        mutation_bases_deleted  = max(0, size - static_cast<int32_t>(mut[NEW_SEQ].size()));
        mutation_bases_inserted = max(0, static_cast<int32_t>(mut[NEW_SEQ].size()) - size);

      } break;

      case INS:
      {          
        count_INS++;
        
        // Set up attributes
        replace_seq_id = mut[SEQ_ID];
        replace_start = position;
        replace_end = position;
        replace_seq = new_ref_seq_info.get_sequence_1(replace_seq_id, replace_start, replace_end);
        replace_seq.insert(0,"(");
        replace_seq.insert(replace_seq.size(),")");
        
        result_seq_id = mut[SEQ_ID];
        result_start = position;
        result_end = position + mut[NEW_SEQ].size();
        result_seq = replace_seq + mut[NEW_SEQ];
        
        new_ref_seq_info.insert_sequence_1(mut[SEQ_ID], position, mut[NEW_SEQ], (to_string(mut._type) + " " + mut._id));

        mutation_bases_inserted = mut[NEW_SEQ].size();

      } break;

      case DEL:
      {
        count_DEL++;
        
        int32_t size = from_string<int32_t>(mut[SIZE]);
        if (mut.entry_exists(APPLY_SIZE_ADJUST)) {
          size += from_string<int32_t>(mut[APPLY_SIZE_ADJUST]);
          ASSERT(size > 0, "Attempt to apply mutation with non-positive size.");
        }
        
        // A deletion can cross the origin of a circular sequence, in which case it runs past the last
        // base and takes this many bases from the start of the sequence too. Mutations are applied in
        // order of position, so everything before this one has been applied and its position and the
        // sequence length have shifted together: the overhang is the same in the current coordinates.
        const int32_t del_seq_length = static_cast<int32_t>(new_ref_seq_info[mut[SEQ_ID]].get_sequence_length());
        int32_t del_overhang = position + size - 1 - del_seq_length;
        if (del_overhang > 0) {
          if (!new_ref_seq_info.is_circular(mut[SEQ_ID]) || (del_overhang >= position)) {
            WARN("DEL extends past the end of a linear reference sequence. Only the bases up to its end are deleted. If the sequence is actually circular, mark it CIRCULAR in the reference file (on the LOCUS line of a GenBank file, or with Is_circular=true on the region feature of a GFF3 file) and the mutation will be applied across the origin instead.\n" + mut.as_string());
            size -= del_overhang;
            del_overhang = 0;
          }
        } else {
          del_overhang = 0;
        }
        
        // We normally show the base before (if there is one)
        int32_t remaining_base_start_shown = 1;
        int32_t remaining_base_end_shown = 0;

        // Set up attributes
        replace_seq_id = mut[SEQ_ID];
        
        if (position == 1) {
          // Show the base after if deletion starts on first base
          remaining_base_start_shown = 0;
          remaining_base_end_shown = 1;
          
          // Show no bases if deletion encompasses entire genome fragment
          if ( position - 1 + size == new_ref_seq_info[replace_seq_id].get_sequence_length() ) {
            remaining_base_end_shown = 0;
          }
        }
        
        replace_start = position - remaining_base_start_shown;
        replace_end = position - 1 + size + remaining_base_end_shown;
        
        if (del_overhang > 0) {
          replace_seq = new_ref_seq_info.get_sequence_1(replace_seq_id, replace_start, del_seq_length)
                      + new_ref_seq_info.get_sequence_1(replace_seq_id, 1, del_overhang);
        } else {
          replace_seq = new_ref_seq_info.get_sequence_1(replace_seq_id, replace_start, replace_end);
        }
        if (remaining_base_start_shown) {
          replace_seq.insert(0,"(");
          replace_seq.insert(2,")");
        } else if (remaining_base_end_shown) {
          replace_seq.insert(replace_seq.size()-1,"(");
          replace_seq.insert(replace_seq.size(),")");
        } else {
          replace_seq.insert(0, "(.)");
        }
        
        result_seq_id = mut[SEQ_ID];
        if (remaining_base_start_shown) {
          result_start = position - 1;
          result_end = position - 1;
          result_seq = new_ref_seq_info.get_sequence_1(result_seq_id, result_start, result_end);
        } else if (remaining_base_end_shown) {
          result_start = position - 1 + size + remaining_base_end_shown;
          result_end = position - 1 + size + remaining_base_end_shown;
          result_seq = new_ref_seq_info.get_sequence_1(result_seq_id, result_start, result_end);
        } else {
          result_start = 0;
          result_end = 0;
          result_seq = ".";
        }
        result_seq.insert(0,"(");
        result_seq.insert(2,")");

        ASSERT(size >= 1, "Attempt to apply DEL mutation with size ≤ 0:\n" + mut.as_string());
        if (del_overhang > 0) {
          // The end of the sequence first, which does not move the bases at its start
          new_ref_seq_info.replace_sequence_1(mut[SEQ_ID], position, del_seq_length, "", (to_string(mut._type) + " " + mut._id));
          new_ref_seq_info.replace_sequence_1(mut[SEQ_ID], 1, del_overhang, "", (to_string(mut._type) + " " + mut._id));
        } else {
          new_ref_seq_info.replace_sequence_1(mut[SEQ_ID], position, position + size -1, "", (to_string(mut._type) + " " + mut._id));
        }

        mutation_bases_deleted = size;

      } break;

      case MASK:
      {
        count_MASK++;
        const uint32_t& size = from_string<uint32_t>(mut[SIZE]);
        string mask_string(size, 'N');
        
        // Set up attributes
        replace_seq_id = mut[SEQ_ID];
        replace_start = position;
        replace_end = position + size - 1;
        replace_seq = wrapped_reference_bases(new_ref_seq_info, replace_seq_id, replace_start, replace_end);
        
        result_seq_id = mut[SEQ_ID];
        result_start = position;
        result_end = position + size - 1;
        result_seq = mask_string;
        
        replace_sequence_across_origin_1(new_ref_seq_info, mut[SEQ_ID], position, position + size - 1, mask_string, (to_string(mut._type) + " " + mut._id), mut);
        
      } break;
        
      case AMP:
      {
        count_AMP++;
        
        int32_t size = from_string<int32_t>(mut[SIZE]);
        if (mut.entry_exists(APPLY_SIZE_ADJUST)) {
          size += from_string<int32_t>(mut[APPLY_SIZE_ADJUST]);
          ASSERT(size > 0, "Attempt to apply mutation with non-positive size.");
        }
        
        // Special case of mediated AMP
        cFeatureLocation repeat_feature_picked;
        string seq_id_picked;
        string mediated_string;
        if (mut.entry_exists(MEDIATED)) {
          //cout << mut.as_string() << endl;
          mediated_string = ref_seq_info.repeat_family_sequence(mut[MEDIATED], from_string<int16_t>(mut[MEDIATED_STRAND]), mut.entry_exists("mob_region") ? &mut["mob_region"] : NULL, &seq_id_picked, &repeat_feature_picked);
        }

        // We insert the pieces one at a time, so that we can update annotations
        cLocation duplicated_region;
        cLocation duplicated_region_wrap;

        bool wraps_around_circular_chromosome = (position+size-1 > new_ref_seq_info.get_sequence_length(mut[SEQ_ID]));
        
        string duplicated_sequence_one_copy;
        if (!wraps_around_circular_chromosome) {
          duplicated_region = cLocation(position, position+size-1, 1);
          duplicated_sequence_one_copy = new_ref_seq_info.get_sequence_1(mut[SEQ_ID], position, position+size-1);
        } else {
          duplicated_sequence_one_copy = new_ref_seq_info.get_sequence_1(mut[SEQ_ID], position, new_ref_seq_info.get_sequence_length(mut[SEQ_ID]));
          duplicated_sequence_one_copy += new_ref_seq_info.get_sequence_1(mut[SEQ_ID], 1, position+size-1 - new_ref_seq_info.get_sequence_length(mut[SEQ_ID]));
          duplicated_region = cLocation(position, new_ref_seq_info.get_sequence_length(mut[SEQ_ID]), 1);
          duplicated_region_wrap = cLocation(1, position+size-1 - new_ref_seq_info.get_sequence_length(mut[SEQ_ID]), 1);
        }
        
        //Also build full duplicated sequence (strictly for debugging output)
        string duplicated_sequence_full_addition;
        // Real inserted-base count, excluding the "[" "]" debug-display brackets above.
        uint32_t duplicated_sequence_full_addition_size = 0;

        // Loop executed new_copy_number - 1 times.
        for (uint32_t i = 1; i < from_string<uint32_t>(mut["new_copy_number"]); i++) {
          
          // Everything is inserted BEFORE the existing copy, pushing the earlier copies forward!
          
          // <---------------- Order of insertion
          // [++++ => ++++ =>] ++++
          
          // We have to insert a copy of the IS element first (so all copies end up between repeats)
          if (mediated_string.size()) {
            
            // inserted BEFORE specified position
            new_ref_seq_info.insert_sequence_1(mut[SEQ_ID], position-1, mediated_string, (to_string(mut._type) + " " + mut._id));
            
            duplicated_region.offset(mediated_string.size());
            
            // We've repeated the sequence, now it's time to repeat all the features
            // inside of and including the repeat region.
            
            // Starts at specified position (NOT after it)
            // For the repeat we MUST use the original reference sequence!
            new_ref_seq_info.repeat_feature_1(mut[SEQ_ID], position, 0, 0, ref_seq_info, seq_id_picked, from_string<int16_t>(mut[MEDIATED_STRAND]), repeat_feature_picked);
            
            // This is constructed *only* for debugging output!
            duplicated_sequence_full_addition = "[" + mediated_string + "]" + duplicated_sequence_full_addition;
            duplicated_sequence_full_addition_size += mediated_string.size();
          }
          
          
          // inserted AFTER specified position
          new_ref_seq_info.insert_sequence_1(mut[SEQ_ID], position-1, duplicated_sequence_one_copy, (to_string(mut._type) + " " + mut._id));
          duplicated_region.offset(duplicated_sequence_one_copy.size());
          
          // Starts at specified position (NOT after it)
          // For the duplication, use the current, modified genome!
          new_ref_seq_info.repeat_feature_1(mut[SEQ_ID], position, 0, 0, new_ref_seq_info, mut[SEQ_ID], +1, duplicated_region);

          // TEMPORARY check
          new_ref_seq_info.update_feature_lists();
          
          // Note: the wrapped region does not need to be offset in new ref coords. Why? It starts at position 1
          // and all of the new bases therefore do not shift its position
          if (wraps_around_circular_chromosome) {
            new_ref_seq_info.repeat_feature_1(mut[SEQ_ID], position + (new_ref_seq_info.get_sequence_length(mut[SEQ_ID]) - position) + 1, 0, 0, new_ref_seq_info, mut[SEQ_ID], +1, duplicated_region_wrap);
          }
          
          // This is constructed *only* for debugging output!
          duplicated_sequence_full_addition = duplicated_sequence_one_copy + duplicated_sequence_full_addition;
          duplicated_sequence_full_addition_size += duplicated_sequence_one_copy.size();
        }
        ASSERT(!duplicated_sequence_full_addition.empty(), "Duplicate sequence is empty. You may have specified an AMP with a new copy number of 1.");

        // Set up attributes
        replace_seq_id = mut[SEQ_ID];
        replace_start = position;
        replace_end = position + size - 1;
        replace_seq = wrapped_reference_bases(new_ref_seq_info, replace_seq_id, replace_start, replace_end);

        result_seq_id = mut[SEQ_ID];
        result_start = position;
        // Covers the newly-added copies *and* the trailing original copy
        // (replace_seq) appended below, so the range matches result_seq fully.
        result_end = position + duplicated_sequence_full_addition_size + replace_seq.size() - 1;
        result_seq = duplicated_sequence_full_addition + replace_seq;

        mutation_bases_inserted = duplicated_sequence_full_addition_size;

      } break;

      case INV:
      {
        int32_t size = from_string<int32_t>(mut[SIZE]);
        if (mut.entry_exists(APPLY_SIZE_ADJUST)) {
          size += from_string<int32_t>(mut[APPLY_SIZE_ADJUST]);
          ASSERT(size > 0, "Attempt to apply mutation with non-positive size.");
        }

        replace_seq_id = mut[SEQ_ID];
        replace_start = position;
        replace_end = position + size - 1;
        replace_seq = wrapped_reference_bases(new_ref_seq_info, replace_seq_id, replace_start, replace_end);
        
        string inv_seq = reverse_complement(replace_seq);

        result_seq_id = mut[SEQ_ID];
        result_start = position;
        result_end = position + inv_seq.size() - 1;
        result_seq = inv_seq;

        // The verbose "With:" line shows the span in reverse (start>end) since the
        // applied sequence is the reverse complement of what's being replaced.
        has_with = true;
        with_seq_id = result_seq_id;
        with_start = result_end;
        with_end = result_start;

        count_INV++;
        if (position + size - 1 > static_cast<int32_t>(new_ref_seq_info[mut[SEQ_ID]].get_sequence_length())) {
          // invert_sequence_1() moves the features inside of the inversion to where they end up, which it
          // cannot do for a range that crosses the origin. The sequence is still right.
          WARN("INV crosses the origin of a circular sequence. Features inside of it are not carried over to the new sequence.\n" + mut.as_string());
          replace_sequence_across_origin_1(new_ref_seq_info, mut[SEQ_ID], position, position + size - 1, inv_seq, (to_string(mut._type) + " " + mut._id), mut);
        } else {
          new_ref_seq_info.invert_sequence_1(mut[SEQ_ID], position, position + size - 1, (to_string(mut._type) + " " + mut._id));
        }
        
      } break;
        
      case MOB:
      {
        ASSERT(mut["strand"] != "?", "Unknown MOB strand (?)\n" + mut.as_string());
        
        count_MOB++;
        int32_t iDelStart = 0;
        int32_t iDelEnd = 0;
        int32_t iInsStart = 0;
        int32_t iInsEnd = 0;
        int32_t iDupLen = 0;
        int32_t iDupSeqLen = 0; // Size of any sequence inserted
        
        //Size to delete from start of repeat string.
        if(mut.entry_exists("del_start")) 
          iDelStart = from_string<int32_t>(mut["del_start"]);
        if(mut.entry_exists("del_end"))   
          iDelEnd = from_string<int32_t>(mut["del_end"]);
        ASSERT((iDelStart >= 0) && (iDelEnd >= 0), (to_string(mut._type) + " " + mut._id) + " - NEGATIVE DELETION");
             
        if(mut.entry_exists("duplication_size"))
          iDupLen = from_string<int32_t>(mut["duplication_size"]);
          
        
        // Set up attributes
        replace_seq_id = mut[SEQ_ID];
        replace_start = position - 1;
        replace_end = position - 1 + abs(iDupLen);
        // A MOB at the first base has no base before it to show. Asking for position zero gets a
        // string that is one base short, and the bracket positions below then ran off of its end.
        if (position > 1) {
          replace_seq = wrapped_reference_bases(new_ref_seq_info, replace_seq_id, replace_start, replace_end);
        } else {
          replace_seq = "-" + ((iDupLen != 0) ? new_ref_seq_info.get_sequence_1(replace_seq_id, 1, abs(iDupLen)) : "");
        }
        replace_seq.insert(0,"(");
        replace_seq.insert(2,")");
        if (iDupLen > 0) {
          replace_seq.insert(3, "[");
          replace_seq.insert(4 + iDupLen, "]");
        }
        else if (iDupLen < 0) {
          replace_seq.insert(3, "<");
          replace_seq.insert(4 + abs(iDupLen), ">");
        }
          
        result_seq_id = mut[SEQ_ID];
        result_start = position - 1;
        result_end = position - 1;
        result_seq = (position > 1) ? new_ref_seq_info.get_sequence_1(result_seq_id, result_start, result_end) : "-";
        result_seq.insert(0,"(");
        result_seq.insert(2,")");

        if (iDupLen > 0) {
          iDupSeqLen = iDupLen;
        } else if (iDupLen < 0) {
          // A negative duplication length indicates that this many bases were deleted from the
          // original genome starting at the specified base. Note that is does not affect the later insert
          // which occurs prior to this location.
          // When these cross the origin of a circular sequence, the ones that go from its start move
          // everything else back, including where the element goes in (now the end of the sequence).
          int32_t bases_deleted_after_origin = static_cast<int32_t>(position) + abs(iDupLen) - 1 - static_cast<int32_t>(new_ref_seq_info[mut[SEQ_ID]].get_sequence_length());
          if ((bases_deleted_after_origin < 0) || (bases_deleted_after_origin >= static_cast<int32_t>(position)) || !new_ref_seq_info.is_circular(mut[SEQ_ID])) bases_deleted_after_origin = 0;
          replace_sequence_across_origin_1(new_ref_seq_info, mut[SEQ_ID], position, position + abs(iDupLen)-1, "", (to_string(mut._type) + " " + mut._id), mut);
          position -= bases_deleted_after_origin;
          mutation_bases_deleted = abs(iDupLen);
        }
        
        // If there are any inserts, put them in front of or behind the
        // repeat sequence.
        if(mut.entry_exists("ins_start")) 
          iInsStart = mut["ins_start"].length();
        if(mut.entry_exists("ins_end"))
          iInsEnd = mut["ins_end"].length();
        
        
        // Duplicated region must be from new ref seq, b/c the position
        // of the mutation has been shifted at this point.
        string new_seq_string;
        if (iDupLen > 0) new_seq_string = wrapped_reference_bases(new_ref_seq_info, replace_seq_id, position, position + iDupLen - 1);
        
        // This includes all but the duplicated target site bases --
        // notice we pass the original reference sequence in case
        // a relevant feature has been deleted in the new reference
        cFeatureLocation repeat_feature_picked;
        string seq_id_picked;
        new_seq_string += mob_replace_sequence(ref_seq_info, mut, &seq_id_picked, &repeat_feature_picked);

        // The verbose "With:" line shows the donor repeat copy that was picked,
        // in the direction it was actually read (reverse-complemented if needed
        // to match the requested strand) to build the inserted sequence above.
        has_with = true;
        with_seq_id = seq_id_picked;
        if (from_string<int16_t>(mut["strand"]) == -1) {
          with_start = repeat_feature_picked.get_end_1();
          with_end = repeat_feature_picked.get_start_1();
        } else {
          with_start = repeat_feature_picked.get_start_1();
          with_end = repeat_feature_picked.get_end_1();
        }

        //if (verbose) cout << new_seq_string << endl;
        
        result_end = position - 1 + new_seq_string.size();
        result_seq += new_seq_string;
        if (iDupLen > 0) {
          result_seq.insert(3, "[");
          result_seq.insert(4 + iDupLen, "]");
          // The duplicated target site also leaves a second, original copy right
          // after the inserted repeat -- extend the range to cover it too.
          result_seq += "[" + wrapped_reference_bases(new_ref_seq_info, replace_seq_id, position, position + iDupLen - 1) + "]";
          result_end += iDupLen;
        }

        // @JEB 2014-01-05
        // Special case for target site duplication of size zero so that
        // we always insert AFTER the specified position. Without this correction
        // we insert before the specified base when target site duplication is zero.
        if (iDupLen == 0) {
          position = position + 1;
        }
        
        // The position of a MOB is the first position that is duplicated
        // Inserting at the position means we have to copy the duplication
        // in FRONT OF the repeat sequence
        new_ref_seq_info.insert_sequence_1(mut[SEQ_ID], position-1, new_seq_string, (to_string(mut._type) + " " + mut._id));
        
        // We've repeated the sequence, now it's time to repeat all the features
        // inside of and including the repeat region.
        new_ref_seq_info.repeat_feature_1(mut[SEQ_ID], position+iInsStart+iDupSeqLen, iDelStart, iDelEnd, ref_seq_info, seq_id_picked, from_string<int16_t>(mut["strand"]), repeat_feature_picked);

        mutation_bases_inserted = new_seq_string.size();

      } break;

      case CON:
      case INT:
      {
        if (mut._type == CON) {
          count_CON++;
        } else if (mut._type == INT) {
          count_INT++;
        }
        
        int32_t size = from_string<int32_t>(mut[SIZE]);
        if (mut.entry_exists(APPLY_SIZE_ADJUST)) {
          size += from_string<int32_t>(mut[APPLY_SIZE_ADJUST]);
          ASSERT(size > 0, "Attempt to apply mutation with non-positive size.");
        }
        
        // The donor is named in the coordinates of the ORIGINAL reference, but it is read from the
        // genome as it stands now, like everything else APPLY does: mutations applied earlier may
        // have moved it, changed its length, or changed its bases. Mutations are applied in
        // position order, so 'before' is how a mutation that sorts later gets into the copy.
        const cDonorRegion donor = mut.get_donor_region();
        uint32_t donor_target_id = ref_seq_info.seq_id_to_index(donor.seq_id);
        const int32_t donor_original_length = static_cast<int32_t>(ref_seq_info[donor_target_id].get_sequence_length());
        ASSERT( (donor.start_1 >= 1) && (static_cast<int32_t>(donor.start_1) <= donor_original_length)
             && (donor.end_1 >= 1) && (static_cast<int32_t>(donor.end_1) <= donor_original_length),
               "Donor region is outside of sequence " + donor.seq_id + " (1-" + to_string(donor_original_length) + ") for mutation:\n" + mut.as_string());
        if (donor.wraps) {
          ASSERT(ref_seq_info.is_circular(donor.seq_id),
                 "Donor region has a start after its end and a 'strand' key, which means that it crosses the origin, but sequence " + donor.seq_id + " is not circular. Mark it CIRCULAR in the reference file or with a #=TOPOLOGY line. Mutation:\n" + mut.as_string());
        }

        // Shown on the verbose "With:" line as written in the region attribute
        has_with = true;
        with_seq_id = donor.seq_id;
        {
          string region_seq_id;
          cReferenceSequences::parse_region(mut[REGION], region_seq_id, with_start, with_end);
        }

        // Current locations of the donor, in the order and orientation they go into the target.
        // A region that crosses the origin is two pieces.
        vector<cLocation> donor_pieces = current_donor_pieces(new_ref_seq_info, donor, donor_original_length);
        ASSERT(!donor_pieces.empty(), "The donor region no longer exists: mutations applied earlier removed all of it. Mutation:\n" + mut.as_string());

        string donor_sequence;
        for (vector<cLocation>::const_iterator it_piece = donor_pieces.begin(); it_piece != donor_pieces.end(); it_piece++) {
          string piece_sequence = new_ref_seq_info.get_sequence_1(donor.seq_id, it_piece->get_start_1(), it_piece->get_end_1());
          if (it_piece->get_strand() == -1) piece_sequence = reverse_complement(piece_sequence);
          donor_sequence += piece_sequence;
        }

        // INT 'mediated': a new copy of a mobile element sits between the upstream flank and the donor
        cFeatureLocation mediated_feature_picked;
        string mediated_seq_id_picked;
        string mediated_string;
        if ((mut._type == INT) && mut.entry_exists(MEDIATED)) {
          mediated_string = ref_seq_info.repeat_family_sequence(mut[MEDIATED], from_string<int16_t>(mut[MEDIATED_STRAND]), mut.entry_exists(MOB_REGION) ? &mut[MOB_REGION] : NULL, &mediated_seq_id_picked, &mediated_feature_picked);
        }

        string replacing_sequence = mediated_string + donor_sequence;

        // Set up attributes -- must capture the target-side bases here, before
        // they are overwritten below, so "Replacing:" reflects what was there.
        replace_seq_id = mut[SEQ_ID];
        replace_start = position - 1;
        replace_end = position - 1 + size;
        replace_seq = (size>0) ? wrapped_reference_bases(new_ref_seq_info, replace_seq_id, replace_start, replace_end) : " ";
        replace_seq.insert(0,"(");
        replace_seq.insert(2,")");

        if (size > 0) {
          replace_sequence_across_origin_1(new_ref_seq_info, mut[SEQ_ID], position, position + size - 1, replacing_sequence, (to_string(mut._type) + " " + mut._id), mut);
        } else {
          new_ref_seq_info.insert_sequence_1(mut[SEQ_ID], position, replacing_sequence, (to_string(mut._type) + " " + mut._id));
        }

        // INT's get special treatment => we copy over the gene annotations!
        if (mut._type == INT) {
          // Note that the zero base inserted case leads to starting the annotations one base over!
          int32_t copy_position = (size > 0) ? position : position + 1;

          if (mediated_string.size()) {
            // For the repeat we MUST use the original reference sequence!
            new_ref_seq_info.repeat_feature_1(mut[SEQ_ID], copy_position, 0, 0, ref_seq_info, mediated_seq_id_picked, from_string<int16_t>(mut[MEDIATED_STRAND]), mediated_feature_picked);
            copy_position += mediated_string.size();
          }

          // The donor may have moved again if it is downstream of the target on the same sequence
          vector<cLocation> donor_pieces_now = current_donor_pieces(new_ref_seq_info, donor, donor_original_length);
          string donor_seq_id = donor.seq_id;
          for (vector<cLocation>::const_iterator it_piece = donor_pieces_now.begin(); it_piece != donor_pieces_now.end(); it_piece++) {
            // For the donor, use the current, modified genome!
            new_ref_seq_info.repeat_feature_1(mut[SEQ_ID], copy_position, 0, 0, new_ref_seq_info, donor_seq_id, +1, *it_piece);
            copy_position += it_piece->get_end_1() - it_piece->get_start_1() + 1;
          }
        }

        // INT 'delete=1': the donor moved rather than being copied, so take the original away.
        uint32_t donor_bases_deleted = 0;
        if (mut.deletes_donor()) {
          vector<cLocation> donor_pieces_now = current_donor_pieces(new_ref_seq_info, donor, donor_original_length);
          // Highest coordinate first, so that removing one piece does not move the next
          std::sort(donor_pieces_now.begin(), donor_pieces_now.end(), donor_piece_start_descending);
          for (vector<cLocation>::const_iterator it_piece = donor_pieces_now.begin(); it_piece != donor_pieces_now.end(); it_piece++) {
            int32_t piece_length = it_piece->get_end_1() - it_piece->get_start_1() + 1;
            new_ref_seq_info.replace_sequence_1(donor.seq_id, it_piece->get_start_1(), it_piece->get_end_1(), "", (to_string(mut._type) + " " + mut._id));
            donor_bases_deleted += piece_length;
            donor_deletions.push_back(cDonorDeletion(donor.seq_id, it_piece->get_start_1(), piece_length));
          }
        }

        // What mutation_size_change() reports for the target (see APPLY_INSERTED_SIZE)
        mut[APPLY_INSERTED_SIZE] = to_string(replacing_sequence.size());

        result_seq_id = mut[SEQ_ID];
        result_start = position - 1;
        result_end = position - 1 + replacing_sequence.size();
        result_seq = replace_seq.substr(0,3) + replacing_sequence;

        if (mut._type == INT) {
          // INT tracks the target span removed and donor span inserted as two
          // separate quantities, even if they happen to be the same size.
          // A donor removed by 'delete=1' counts as deleted too.
          mutation_bases_deleted = size + donor_bases_deleted;
          mutation_bases_inserted = replacing_sequence.size();
        } else {
          // CON only tracks the net size change, in one direction or the other.
          int32_t net_change = static_cast<int32_t>(replacing_sequence.size()) - size;
          if (net_change > 0) mutation_bases_inserted = net_change;
          else if (net_change < 0) mutation_bases_deleted = -net_change;
        }

      } break;

      default:
        result_seq_id = "";
        result_start = 0;
        result_end = 0;
        ASSERT(false, "Can't handle mutation type: " + to_string(mut._type));
    }
    
    if (verbose)
    {
      cout << "Replacing: " << replace_seq_id << ":" << replace_start << "-" << replace_end << endl;
      cout << "(Sequence) " << replace_seq << endl;
      if (has_with) {
        cout << "With:      " << with_seq_id << ":" << with_start << "-" << with_end << endl;
      }
      cout << "Result:    " << result_seq_id << ":" << result_start << "-" << result_end << endl;
      cout << "(Sequence) " << result_seq << endl;
    }

    // Check that the case above reported the exact number of bases it inserted/deleted.
    int64_t observed_length_change = static_cast<int64_t>(new_ref_seq_info.get_total_length())
                                    - static_cast<int64_t>(sequence_length_before_apply);
    int64_t expected_length_change = static_cast<int64_t>(mutation_bases_inserted)
                                    - static_cast<int64_t>(mutation_bases_deleted);
    ASSERT(observed_length_change == expected_length_change,
           "Recorded bases inserted/deleted do not match the actual genome size change ("
           + to_string(observed_length_change) + " observed vs. " + to_string(expected_length_change)
           + " expected from " + to_string(mutation_bases_inserted) + " inserted / "
           + to_string(mutation_bases_deleted) + " deleted) for mutation:\n" + mut.as_string());

    bases_inserted += mutation_bases_inserted;
    bases_deleted  += mutation_bases_deleted;

    this->shift_positions(mut, new_ref_seq_info, verbose);

    // Then for any donor that was removed. These coordinates are in the genome as it is after
    // the change at the target, which is what the positions were just shifted to.
    for (vector<cDonorDeletion>::const_iterator it_del = donor_deletions.begin(); it_del != donor_deletions.end(); it_del++) {
      this->shift_positions_for_donor_deletion(mut, *it_del, verbose);
    }
    
    // TEMPORARY! Check earlier mutations
    int32_t i=0;
    diff_entry_list_t::iterator prev_it = itr_mut;
    if (prev_it != mutation_list.begin()) prev_it--;
    while ( (prev_it != mutation_list.begin()) && (i < 5) ) {
      (*prev_it)->annotate_repeat_hotspots(new_ref_seq_info, slop_distance, size_cutoff_AMP_becomes_INS_DEL_mutation, false, true, &already_warned_ids);
      prev_it--;
      i++;
    }
    
    // Re-sort ... invalidates the iterator
    if (mut._type == INV) {
      // Sort the list into apply order ('within' and 'before' tags)
      cGenomeDiff::sort_apply_order();
      // The sort has now consumed the negated insert_position values the inversion used to put
      // chained insertions in reverse order, so put them back on a 1..n footing. Sort once more
      // afterwards so the list order still agrees with the numbers we just assigned -- the two
      // can only disagree if an inverted insertion landed on the same position as one the
      // inversion did not touch, but then the file would contradict itself.
      cGenomeDiff::renumber_inverted_insert_positions();
      cGenomeDiff::sort_apply_order();
    }
    
  }
  
  // BEGIN Fix duplicate accessions locus_tags
  map<string,int32_t> locus_tag_tracker;
  for (vector<cAnnotatedSequence>::iterator it_as = new_ref_seq_info.begin(); it_as < new_ref_seq_info.end(); it_as++) {
    for(cSequenceFeatureList::iterator it_feat = it_as->m_features.begin(); it_feat != it_as->m_features.end(); it_feat++) {
      if ((*it_feat)->SafeGet("accession") == "") continue;
      string type_accession =  (*it_feat)->SafeGet("type") + "__" + (*it_feat)->SafeGet("accession");
      if (locus_tag_tracker.find(type_accession) == locus_tag_tracker.end())
        locus_tag_tracker[type_accession]=1;
      else
        locus_tag_tracker[type_accession]++;
    }
  }
  
  // Second pass, rename all that occur multiple times
  map<string,int32_t> locus_tag_tracker_count;
  for (vector<cAnnotatedSequence>::iterator it_as = new_ref_seq_info.begin(); it_as < new_ref_seq_info.end(); it_as++) {
    for(cSequenceFeatureList::iterator it_feat = it_as->m_features.begin(); it_feat != it_as->m_features.end(); it_feat++) {
      if ((*it_feat)->SafeGet("accession") == "") continue;
      string type_accession =  (*it_feat)->SafeGet("type") +  "__" + (*it_feat)->SafeGet("accession");
      
      if (locus_tag_tracker[type_accession] == 1) continue;
      
      if (locus_tag_tracker_count.find(type_accession) == locus_tag_tracker_count.end())
        locus_tag_tracker_count[type_accession]=1;
      else
        locus_tag_tracker_count[type_accession]++;
      
       (*it_feat)->append_to_accession("_" + to_string<int32_t>(locus_tag_tracker_count[type_accession]) );
    }
  }
  // END  fix of duplicate accessions
  
  
  // Fix all of the sublists we have not been paying attention to
  new_ref_seq_info.update_feature_lists();
  
  // Regenerate
  
  if (verbose)
  {    
    cout << "MUTATION COUNT" << endl;
    cout << "\tSNP: " << count_SNP << endl;
    cout << "\tSUB: " << count_SUB << endl;
    cout << "\tINS: " << count_INS << endl;
    cout << "\tDEL: " << count_DEL << endl;
    cout << "\tAMP: " << count_AMP << endl;
    cout << "\tINV: " << count_INV << endl;
    cout << "\tMOB: " << count_MOB << endl;
    cout << "\tCON: " << count_CON << endl;
    cout << "\tINT: " << count_INT << endl;
    cout << "\tMASK: " << count_MASK << endl;
  }
  
  this->add_breseq_data("BASES-CHANGED", to_string<uint32_t>(bases_changed));
  this->add_breseq_data("BASES-INSERTED", to_string<uint32_t>(bases_inserted));
  this->add_breseq_data("BASES-DELETED", to_string<uint32_t>(bases_deleted));
  this->add_breseq_data("GENOME-SIZE-INITIAL", to_string(ref_seq_info.get_total_length()));
  this->add_breseq_data("GENOME-SIZE-FINAL", to_string(new_ref_seq_info.get_total_length()));
  
  // The coordinate map was only for locating donors if nobody asked for it
  if (started_coordinate_tracking) {
    for (vector<cAnnotatedSequence>::iterator it_as = new_ref_seq_info.begin(); it_as < new_ref_seq_info.end(); it_as++) {
      it_as->stop_original_coordinate_tracking();
    }
  }

  //Cleanup.  If any of the sequences are of zero length, remove them.
  vector<string> deleted_seq_ids;
  
  for (vector<cAnnotatedSequence>::iterator it_as = new_ref_seq_info.begin(); it_as < new_ref_seq_info.end(); it_as++) {
    if(!it_as->m_length) {
      deleted_seq_ids.push_back(it_as->m_seq_id);
    }
  }
    
  for (vector<string>::iterator it_seq_id = deleted_seq_ids.begin(); it_seq_id < deleted_seq_ids.end(); it_seq_id++) {
    new_ref_seq_info.remove_seq(*it_seq_id);
  }
  
}
  
void cGenomeDiff::mask_mutations(cGenomeDiff& mask_gd, bool mask_only_small, bool verbose,
                                  bool mark_instead_of_delete)
{
  diff_entry_list_t masks = mask_gd.get_list(make_vector<gd_entry_type>(MASK));

  // Create all of the flagged regions
  cFlaggedRegions flagged_regions;
  for (diff_entry_list_t::iterator mask_it = masks.begin(); mask_it != masks.end(); mask_it++) {
    diff_entry_ptr_t& mask = *mask_it;
    flagged_regions.flag_region(mask->at(SEQ_ID), from_string<uint32_t>(mask->at(POSITION)), from_string<uint32_t>(mask->at(POSITION)) + from_string<uint32_t>(mask->at(SIZE)) - 1);
  }

  // Mask mutations by removing or marking entries in the current GD file
  diff_entry_list_t::iterator mut_it = this->_entry_list.begin();

  bool advance_it(true);
  while (mut_it != this->_entry_list.end()) {

    diff_entry_ptr_t& mut = *mut_it;

    // ONLY mutations
    if (!mut->is_mutation()) {
      ++mut_it;
      continue;
    }

    // Bail if we are not a small mutation
    bool is_small = false;
    if (mask_only_small) {

      // Use default definition of small mutation size
      is_small = mut->is_small_mutation();

      // Don't remove these...
      if ( mut->entry_exists(MEDIATED) || mut->entry_exists(BETWEEN) ) {
        is_small = false;
      }

      if (!is_small) {
        ++mut_it;
        continue;
      }
    }

    cReferenceCoordinate start_coord = mut->get_reference_coordinate_start();
    cReferenceCoordinate end_coord = mut->get_reference_coordinate_end();

    cFlaggedRegions::regions_t contained_within = flagged_regions.regions_that_contain(mut->at(SEQ_ID), start_coord, end_coord);

    advance_it = true;

    if (contained_within.size() != 0) {

      if (verbose) {
        cout << endl << (mark_instead_of_delete ? "Marking" : "Removing") << " mutation:" << endl << "  " << *mut << endl;
        cout << "  Contained within MASK region(s):";
        for (cFlaggedRegions::regions_t::iterator region_it = contained_within.begin(); region_it != contained_within.end(); region_it++) {
          cout << " " << mut->at(SEQ_ID) << ":" << region_it->first << "-" << region_it->second;
        }
        cout << endl;
      }

      if (mark_instead_of_delete) {
        (*mut)[IGNORE] = "masked";
        ++mut_it;
        advance_it = false;
      } else {
        mut_it = this->remove(mut_it);
        advance_it = false;
      }
    }

    if (advance_it) ++mut_it;
  }

  if (mark_instead_of_delete) {
    // Build set of evidence IDs used by mutations that were NOT masked.
    // We must never hide evidence that supports a non-masked mutation.
    set<string> evidence_ids_of_unmasked_mutations;
    for (diff_entry_list_t::iterator it = _entry_list.begin(); it != _entry_list.end(); it++) {
      diff_entry_ptr_t& entry = *it;
      if (!entry->is_mutation()) continue;
      if (entry->entry_exists(IGNORE)) continue; // this mutation was masked
      for (vector<string>::iterator ev_it = entry->_evidence.begin(); ev_it != entry->_evidence.end(); ev_it++) {
        evidence_ids_of_unmasked_mutations.insert(*ev_it);
      }
    }

    // Mark evidence entries that fall within masked regions,
    // unless they are used as evidence by an unmasked mutation.
    for (diff_entry_list_t::iterator it = _entry_list.begin(); it != _entry_list.end(); it++) {
      diff_entry_ptr_t& ev = *it;
      if (!ev->is_evidence()) continue;
      if (evidence_ids_of_unmasked_mutations.count(ev->_id)) continue;

      bool in_masked_region = false;
      gd_entry_type type = ev->_type;

      if (type == RA) {
        // RA is always a single base — always treated as small
        cReferenceCoordinate coord(from_string<int32_t>(ev->at(POSITION)), from_string<int32_t>(ev->at(INSERT_POSITION)));
        in_masked_region = (flagged_regions.regions_that_contain(ev->at(SEQ_ID), coord, coord).size() != 0);
      } else if (type == MC || type == CN) {
        int32_t size = from_string<int32_t>(ev->at(END)) - from_string<int32_t>(ev->at(START)) + 1;
        if (mask_only_small && size > kBreseq_large_mutation_size_cutoff) continue;
        cReferenceCoordinate start_coord(from_string<int32_t>(ev->at(START)));
        cReferenceCoordinate end_coord(from_string<int32_t>(ev->at(END)));
        in_masked_region = (flagged_regions.regions_that_contain(ev->at(SEQ_ID), start_coord, end_coord).size() != 0);
      } else if (type == SC || type == JC) {
        // SC and JC are always treated as large — skip in SMALL mode
        if (mask_only_small) continue;
        if (type == SC) {
          cReferenceCoordinate coord(from_string<int32_t>(ev->at(POSITION)));
          in_masked_region = (flagged_regions.regions_that_contain(ev->at(SEQ_ID), coord, coord).size() != 0);
        } else { // JC
          uint32_t side1_pos = from_string<uint32_t>(ev->at(SIDE_1_POSITION));
          uint32_t side2_pos = from_string<uint32_t>(ev->at(SIDE_2_POSITION));
          in_masked_region = flagged_regions.is_flagged(ev->at(SIDE_1_SEQ_ID), side1_pos, side1_pos)
                          || flagged_regions.is_flagged(ev->at(SIDE_2_SEQ_ID), side2_pos, side2_pos);
        }
      }

      if (in_masked_region) {
        (*ev)[IGNORE] = "masked";
      }
    }

    return;
  }

  // Merge UN evidence into flagged regions
  diff_entry_list_t uns = get_list(make_vector<gd_entry_type>(UN));
  for (diff_entry_list_t::iterator un_it = uns.begin(); un_it != uns.end(); un_it++) {
    diff_entry_ptr_t& un = *un_it;
    flagged_regions.flag_region(un->at(SEQ_ID), from_string<uint32_t>(un->at(START)), from_string<uint32_t>(un->at(END)));
  }

  // Delete all evidence (including old UN entries)
  remove_group(EVIDENCE);

  // Add back UN evidence that includes original UN and MASKS
  std::list<std::string> seq_ids = flagged_regions.get_seq_ids();
  for (std::list<std::string>::iterator its=seq_ids.begin(); its != seq_ids.end(); its++) {
    cFlaggedRegions::regions_t regions = flagged_regions.all_regions(*its);
    for(cFlaggedRegions::regions_t::iterator it=regions.begin(); it!=regions.end(); it++ ) {
      cDiffEntry mask_entry(UN);
      mask_entry[SEQ_ID] = *its;
      mask_entry[START] = to_string<uint32_t>(it->first);
      mask_entry[END] = to_string<uint32_t>(it->second);
      this->add(mask_entry);
    }
  }

  // Let's fix the IDs to be in order
  this->reassign_unique_ids();
}
  
  
void cGenomeDiff::filter_to_within_region(cReferenceSequences& ref_seq_info, const string& region) {
  
  uint32_t target_id, start_pos, end_pos, insert_start, insert_end;
  ref_seq_info.parse_region(region, target_id, start_pos, end_pos);
  string seq_id = ref_seq_info[target_id].m_seq_id;
  
  // Create one flagged region
  cFlaggedRegions flagged_regions;
  flagged_regions.flag_region(seq_id, start_pos, end_pos);
  
  // Remove mutations (and ONLY mutations) that do not overlap the region of interest
  remove_entries_if(_entry_list, [&flagged_regions](const cDiffEntry& mut) {
    if (!mut.is_mutation()) return false;
    return flagged_regions.regions_that_overlap(mut.at(SEQ_ID), mut.get_reference_coordinate_start(), mut.get_reference_coordinate_end()).empty();
  });
}

  
// Drops the bases that a SUB replaces with themselves, from its start and then its end, which can
// leave a SNP, INS or DEL.
void cGenomeDiff::trim_substitutions(cReferenceSequences& ref_seq_info)
{
  const diff_entry_list_t mut_list = this->mutation_list();
  set<pair<string, int32_t> > insertion_sites;
  for (diff_entry_list_t::const_iterator it = mut_list.begin(); it != mut_list.end(); it++) {
    if (((*it)->_type == INS) && !(*it)->entry_exists("within"))
      insertion_sites.insert(make_pair((*it)->get(SEQ_ID), from_string<int32_t>((*it)->get(POSITION))));
  }

  for (diff_entry_list_t::const_iterator it = mut_list.begin(); it != mut_list.end(); it++) {
    cDiffEntry& mut = **it;
    if (mut._type != SUB) continue;
    if (mut.entry_exists("within") || mut.entry_exists("no_normalize") || mut.entry_exists("mediated") || mut.entry_exists("between"))
      continue;

    int32_t position = from_string<int32_t>(mut[POSITION]);
    const int32_t size = from_string<int32_t>(mut[SIZE]);
    if ((size < 1) || (position + size - 1 > static_cast<int32_t>(ref_seq_info.get_sequence_length(mut[SEQ_ID]))))
      continue;

    const string ref = to_upper(ref_seq_info.get_sequence_1_start_size(mut[SEQ_ID], position, size));
    const string alt = to_upper(mut[NEW_SEQ]);
    const size_t shared = min(ref.size(), alt.size());
    size_t front = 0;
    while ((front < shared) && (ref[front] == alt[front])) front++;
    size_t back = 0;
    while ((back < shared - front) && (ref[ref.size() - 1 - back] == alt[alt.size() - 1 - back])) back++;

    const size_t new_size = ref.size() - front - back;
    const string new_seq = alt.substr(front, alt.size() - front - back);
    if ((front + back == 0) && !((new_size == 1) && (new_seq.size() == 1))) continue; // 1 bp for 1 bp is a SNP
    if ((new_size == 0) && new_seq.empty()) continue; // changes nothing: left as it was written

    position += static_cast<int32_t>(front);
    if (new_size == 0) {
      // Goes in after the base before it. Which of two insertions there comes first would be a guess.
      position--;
      if (!insertion_sites.insert(make_pair(mut[SEQ_ID], position)).second) continue;
      mut._type = INS;
      mut.erase(SIZE);
    } else if (new_seq.empty()) {
      mut._type = DEL;
    } else if ((new_size == 1) && (new_seq.size() == 1)) {
      mut._type = SNP;
      mut.erase(SIZE);
    }
    mut[POSITION] = to_string<int32_t>(position);
    if (mut.entry_exists(SIZE)) mut[SIZE] = to_string(new_size);
    if (new_seq.empty()) mut.erase(NEW_SEQ);
    else mut[NEW_SEQ] = new_seq;
  }
}

void cGenomeDiff::normalize_mutations(cReferenceSequences& ref_seq_info, Settings& settings, bool verbose)
{
  (void) verbose;
  
  // Pull settings variables
  int32_t AMP_size_cutoff = settings.size_cutoff_AMP_becomes_INS_DEL_mutation;

  // Convert all AMP to INS -- except the ones that we don't normalize
  //   so that INS/DEL normalization can take care of them
  diff_entry_list_t mut_list = this->mutation_list();
  for(diff_entry_list_t::iterator it=mut_list.begin(); it!=mut_list.end(); it++) {
    cDiffEntry& mut = **it;
    if (mut._type != AMP)
      continue;
    
    if ( mut.entry_exists("within") || mut.entry_exists("no_normalize") )
      continue;
    
    mut["_was_AMP"] = "1";
      
    int32_t new_copy_number = from_string<uint32_t>(mut["new_copy_number"]);
    int32_t unit_size = from_string<int32_t>(mut[SIZE]);
    int32_t size = unit_size * (new_copy_number - 1);
    
    int32_t pos = from_string<uint32_t>(mut[POSITION]);
    // SKIP AMPS THAT GO PAST THE END OF THE SEQUENCE
    if (pos + size - 1 > static_cast<int32_t>(ref_seq_info.get_sequence_length(mut[SEQ_ID])))
      continue;
    
    mut._type = INS;
    string amped_seq = ref_seq_info.get_sequence_1(mut[SEQ_ID], pos, pos + unit_size - 1);
    mut[NEW_SEQ] = "";
    for(int32_t i=1; i< new_copy_number; i++){
      mut[NEW_SEQ] =  mut[NEW_SEQ] + amped_seq;
    }
    
    // note shift down by one position is correct
    // because INS are after this position, but AMP start at this position
    mut["position"] = to_string<int32_t>(pos - 1);
    mut.erase("new_copy_number");
    mut.erase("size");
  }
  
  MutationPredictor mp(ref_seq_info);
  Summary summary; // don't pass these through currently
  mp.normalize_and_annotate_tandem_repeat_mutations(settings, summary, *this);
  mp.normalize_INS_to_AMP(settings, summary, *this);

}
  
  
// Normalized read counts for variant (new) and ancestor (ref)
// Returns false, 0.0, 0.0 if there is no valide read count
bool cGenomeDiff::read_counts_for_entry(const cDiffEntry& de, double& new_read_count, double& total_read_count)
{
  total_read_count = 0.0;
  new_read_count = 0.0;
  
  // Mutations traverse into their evidence
  if (de.is_mutation()) {
    double in_sub_entries(0.0);
    diff_entry_list_t ev = this->in_evidence_list(de);
    for ( diff_entry_list_t::const_iterator it = ev.begin(); it != ev.end(); it++ ) {
      double add_total_read_count = 0.0;
      double add_new_read_count = 0.0;
      if (read_counts_for_entry(**it, add_new_read_count, add_total_read_count)) {
        total_read_count += add_total_read_count;
        new_read_count += add_new_read_count;
        in_sub_entries++;
      }
    }
    
    if (in_sub_entries > 1.0) {
      total_read_count /= in_sub_entries;
      new_read_count /= in_sub_entries;
    }

  } else if (de.is_evidence()) {
    
    switch (de._type) {
        
      case RA:
      {
        vector<string> new_cov = split(de.get(NEW_COV), "/");
        vector<string> total_cov = split(de.get(TOTAL_COV), "/");
        split(de.get(NEW_COV), "/");
        new_read_count = from_string<int32_t>(new_cov[0]) + from_string<int32_t>(new_cov[1]);
        total_read_count = from_string<int32_t>(total_cov[0]) + from_string<int32_t>(total_cov[1]);
        break;
      }
        
      case JC:
      {
        // Prefer the frequency the JC entry actually reports, expressed as a count out of its
        // effective depth. Callers combine two junctions as (new_1+new_2)/(total_1+total_2), which
        // then becomes a depth-weighted average of the two junction frequencies -- and the
        // Clopper-Pearson bounds built on it end up centred on that average with the pooled depth,
        // matching how the junctions themselves were classified.
        //
        // Recomputing from raw counts here instead would silently disagree with the entry: the
        // reported frequency is normalized by each window's overlap registers and by how well each
        // read distinguishes the junction from the reference, and neither correction is visible in
        // the integer counts. A MOB and the JC evidence it was predicted from would then report
        // different frequencies for the same event.
        if (de.entry_exists(FREQUENCY) && de.entry_exists("junction_effective_depth")) {
          double f = from_string<double>(de.get(FREQUENCY));
          double n_eff = from_string<double>(de.get("junction_effective_depth"));
          if (n_eff > 0.0) {
            new_read_count = f * n_eff;
            total_read_count = n_eff;
            return true;
          }
        }

        // Fall back to the raw counts for entries written before those fields existed.
        double a = from_string<uint32_t>(de.get(SIDE_1_READ_COUNT));
        double b = from_string<uint32_t>(de.get(SIDE_2_READ_COUNT));
        double c = from_string<uint32_t>(de.get(NEW_JUNCTION_READ_COUNT));
        double d = 2.0;
        
        if (de.get(SIDE_1_READ_COUNT) == "NA") {
          a = 0; //"NA" in read count sets value to 1 not 0
          d--;
        }
        if (de.get(SIDE_2_READ_COUNT) == "NA") {
          b = 0; //"NA" in read count sets value to 1 not 0
          d--;
        }
        
        // We only count if at least one ref side exists in a non-repeat
        if (d!=0) {
          new_read_count = c;
          total_read_count = c + (a + b) / d;
        }
        break;
      }
        
      default:
        break;
      }
  }
  
  return (total_read_count != 0);
}


cGenomeDiff cGenomeDiff::check(cGenomeDiff& ctrl, cGenomeDiff& test, bool verbose)
{
  bool (*comp_fn) (const diff_entry_ptr_t&, const diff_entry_ptr_t&) = diff_entry_ptr_compare_sort;
  typedef set<diff_entry_ptr_t, bool(*)(const diff_entry_ptr_t&, const diff_entry_ptr_t&)> diff_entry_set_t;
  
  //Isolate control and test mutations into sets for quick lookup.
  diff_entry_list_t muts = ctrl.mutation_list();
  for(diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
    (**it).erase("phylogeny_id");
    (**it).erase("population_id");
    (**it).erase("unique");
  }
  
  diff_entry_set_t ctrl_muts(comp_fn);
  copy(muts.begin(), muts.end(), inserter(ctrl_muts, ctrl_muts.begin()));
  
  muts = test.mutation_list();
  for(diff_entry_list_t::iterator it = muts.begin(); it != muts.end(); it++) {
    (**it).erase("phylogeny_id");
    (**it).erase("population_id");
    (**it).erase("unique");
  }
  
  diff_entry_set_t test_muts(comp_fn);
  copy(muts.begin(), muts.end(), inserter(test_muts, test_muts.begin()));
  
  if (verbose) {
    printf("\tComparing %u control mutations versus %u test mutations.\n\n",
           static_cast<unsigned int>(ctrl_muts.size()), static_cast<unsigned int>(test_muts.size()));
  }
  
  /* Combine alike mutations, however we may lose information like supporting evidence IDs
   * which we will search ctrl_muts and test_muts for.
   */
  
  
  diff_entry_set_t uniq_muts(comp_fn);
  std::set_union(
                 ctrl_muts.begin(),
                 ctrl_muts.end(),
                 test_muts.begin(),
                 test_muts.end(),
                 inserter(uniq_muts, uniq_muts.begin()),
                 comp_fn
                 );
  
  uint32_t n_tp = 0, n_fn = 0, n_fp = 0;
  
  cGenomeDiff ret_val;
  ret_val.metadata = test.metadata;
  
  for (diff_entry_set_t::iterator it = uniq_muts.begin(); it != uniq_muts.end(); ++it) {
    assert(ctrl_muts.count(*it) || test_muts.count(*it));
    
    string key = "";
    diff_entry_set_t::iterator it_ctrl = ctrl_muts.find(*it);
    diff_entry_set_t::iterator it_test = test_muts.find(*it);
    bool in_ctrl = (it_ctrl != ctrl_muts.end());
    bool in_test = (it_test != test_muts.end());
    if (in_ctrl && in_test) {
      key = "TP";
      ++n_tp;
    }
    else if (in_ctrl && !in_test) {
      key = "FN";
      ++n_fn;
    }
    else if (!in_ctrl && in_test) {
      key = "FP";
      ++n_fp;
    } 
    
    if (verbose) {
      string temp = "";
      if (key == "TP") temp = "[True  Positive]:\t";
      if (key == "FN") temp = "[False Negative]:\t";
      if (key == "FP") temp = "[False Positive]:\t";
      if (key == "")   temp = "[ERROR]         :\t";
      cout << "\t\t"<< temp << **it << endl;
    }
    
    (**it)["compare"] = key;
    (**it)._evidence.clear();
    
    //Add supporting evidence and assign new IDs to the mutation.
    diff_entry_ptr_t mut = ret_val.add(**it);
    
    
    /* Something can go awry here
    if (evidence.size()) {
      for (diff_entry_list_t::iterator jt = evidence.begin(); jt != evidence.end(); ++jt) {
        (**jt)["compare"] = key;
        mut->_evidence.push_back(ret_val.add(**jt)->_id);
      }
    } else {
      mut->_evidence.push_back(".");
    }
    */
  }
  
  /*
  if (verbose) {
    printf("\tUpdating mutation's evidence.\n"); 
  }
  */
  
  //Add TP|FN|FP header info.
  string value = "";
  sprintf(value, "%u|%u|%u", n_tp, n_fn, n_fp);
  ret_val.add_breseq_data("TP|FN|FP", value);
  
  printf("\t#=TP|FN|FP	%s \t for %s versus %s \n",
         value.c_str(),
         ctrl.get_file_name().c_str(),
         test.get_file_name().c_str());
  
  return ret_val;
}

  
///// Helper functions for check_evidence
  
// Returns true if two junction sequences are considered equivalent
//  -- subsequence or subsequence of reverse complement
bool equivalent_junction_sequences(string s1, string s2) {
  if (s1.size() < s2.size()) {
    
    if (s2.find(s1) != string::npos ) {
      return true;
    }
    if (s2.find(reverse_complement(s1)) != string::npos) {
      return true;
    }
  }
  else {
    if (s1.find(s2) != string::npos ) {
      return true;
    }
    if (s1.find(reverse_complement(s2)) != string::npos) {
      return true; 
    }
  }
  return false;
}
  
typedef map<string, diff_entry_ptr_t> jc_data_t;  
  
// Helper function that returns keys of all equivalent junctions
vector<string> equivalent_junction_keys(jc_data_t& jcs, string& key)
{
  vector<string> matching_keys;
  
  for (jc_data_t::iterator it = jcs.begin(); it != jcs.end(); it++) {
    
    if (equivalent_junction_sequences(key, it->first))
      matching_keys.push_back(it->first);
  }
  
  return matching_keys;
}

//TODO currently only compares JC evidence.
cGenomeDiff cGenomeDiff::check_evidence(cReferenceSequences& sequence, 
                                           uint32_t buffer,
                                           uint32_t shorten_length,
                                           cGenomeDiff& ctrl,
                                           cGenomeDiff& test,
                                           bool jc_only_accepted,
                                           bool verbose) {
  
  cGenomeDiff ret_val;
  ret_val.metadata = test.metadata;
  
  WARN("Currently only JC evidence is checked!");

  // START JC Evidence Block
  //
  // Conceptually we build up two sets containing equivalent junction sequences.
  // One is from the control set and one is from the test set.
  // 
  // * The control set must have no equivalent junctions in it.
  //
  // * The test set isn't penalized for predicting an equivalent junction many times
  //   Subsequent appearances of the same junction are not forwarded.
  
  // This keeps track of all unique sequences.
  // We assume that each sequence will only occur ONCE in each genome diff file.
  // Otherwise you can have more True Positives than the total that should be possible if you
  // predict the same junction twice...
  
  jc_data_t ctrl_jc;
  
  diff_entry_list_t ctrl_list = ctrl.get_list(make_vector<gd_entry_type>(JC));
  ctrl_list.remove_if(cDiffEntry::field_exists(IGNORE));
  
  ////////////////////////////
  //      CONTROL list      //
  ////////////////////////////
  
  for (diff_entry_list_t::iterator it = ctrl_list.begin(); it != ctrl_list.end(); ++it) {
    cDiffEntry& jc = **it;
    
    string jc_segment = CandidateJunctions::construct_junction_sequence(sequence, jc, buffer, true);
    jc["segment"] = jc_segment;
    ASSERT(jc_segment.size(), "Could not locate JC sequence for: " + (*it)->as_string());
    
    // This properly deals with reverse-complements and subsequences
    vector<string> equivalent_segments = equivalent_junction_keys(ctrl_jc, jc_segment);
    if ( equivalent_segments.size() > 0 ) {
      ERROR("Duplicate junction sequence in control data set for entry:\n" + jc.as_string() + "\n" + ctrl_jc[jc_segment]->as_string());
    }
    
    // We have to shorten the control segments to allow for this situation to be equivalent...
    // GATCTAGTCATGCTAC
    //  ATCTAGTCATGCTACG
    
    jc_segment = jc_segment.substr(shorten_length, jc_segment.size()-2*shorten_length);
    
    ctrl_jc[jc_segment] = *it;
  }
  
  
  /////////////////////////
  //      TEST list      //
  /////////////////////////
  
  // For recovering full information about a junction from the set
  jc_data_t test_jc;
  
  diff_entry_list_t test_list = test.get_list(make_vector<gd_entry_type>(JC));
  test_list.remove_if(cDiffEntry::field_exists(IGNORE));
  if (jc_only_accepted) test_list.remove_if(cDiffEntry::field_exists("reject")); 
  
  int32_t i = 0;
  for (diff_entry_list_t::iterator it = test_list.begin(); it != test_list.end(); ++it) {
    
    cDiffEntry& jc = **it;
    
    string jc_segment = CandidateJunctions::construct_junction_sequence(sequence, jc, buffer, true);
    jc["segment"] = jc_segment;
    ASSERT(jc_segment.size(), "Could not locate JC sequence for: " + (*it)->as_string());
    
    vector<string> equivalent_segments = equivalent_junction_keys(test_jc, jc_segment);
    
    for (vector<string>::iterator its=equivalent_segments.begin(); its != equivalent_segments.end(); its++) {
      
      diff_entry_ptr_t prev_jc = test_jc[*its];
      
      WARN("Duplicate junction sequence in test data set for entry:\n" + jc.as_string() + "\n" + prev_jc->as_string());
      
      if (verbose) {
        cerr << "*** Merged two junctions:" << endl;
        cerr << jc << endl;
        cerr << "AND:" << endl;
        cerr << *(prev_jc) << endl;
      }
      
      if (verbose) {
        cerr << "Result:" << endl;
        cerr << jc << endl;
      }
      
      test_jc.erase(*its);
    }
    
    test_jc[jc_segment] = *it;
  }
  
  //////////////////////////////////////
  //     Assignment of TP, FP, FN     //
  //////////////////////////////////////
  
  uint32_t n_tp = 0, n_fn = 0, n_fp = 0;
  
  // Create the new item, which must either be a true-positive or a false-positive!
  
  for (jc_data_t::iterator it = test_jc.begin(); it != test_jc.end(); it++) {
    
    string test_junction_seq = it->first;
    cDiffEntry& jc = *(it->second);
    
    cDiffEntry new_item = jc.to_spec();
    new_item["segment"] = test_junction_seq;
    
    if (jc.count("score")) {
      new_item["score"] = jc["score"];
    } else if (jc.count("neg_log10_pos_hash_p_value")) {
      new_item["score"] = jc["neg_log10_pos_hash_p_value"];
    } else {
      new_item["score"] = "9999999";
    }
    
    vector<string> equivalent_segments = equivalent_junction_keys(ctrl_jc, test_junction_seq);
    
    // One item found = TP
    if (equivalent_segments.size() == 1) {    
      new_item["compare"] = "TP";
      ++n_tp;
      // delete from control set
      ctrl_jc.erase(equivalent_segments[0]);
      // Zero items found = FP
    } else if (equivalent_segments.size() == 0) {
      new_item["compare"] = "FP";
      ++n_fp;
    }
    // More than one item found = ERROR! (Should be ruled out above.)
    else {
      ERROR("More than one match in control found for junction:\n" + jc.as_string());
    }
    
    ret_val.add(new_item);
  }
  
  // Now iterate through remaining control items, which are false-negatives
  for (jc_data_t::iterator it = ctrl_jc.begin(); it != ctrl_jc.end(); it++) {
    string test_junction_seq = it->first;
    cDiffEntry& jc = *(it->second);
    
    cDiffEntry new_item = jc.to_spec();
    new_item["segment"] = test_junction_seq;
    new_item["compare"] = "FN";
    new_item["score"] = "0"; // Control items don't have a score...
    ++n_fn;
    ret_val.add(new_item);
  }
  
  // END JC Evidence Block
  
  //Add TP|FN|FP header info.
  string value = "";
  sprintf(value, "%u|%u|%u", n_tp, n_fn, n_fp);
  ret_val.add_breseq_data("TP|FN|FP", value);
  
  printf("\t#=TP|FN|FP	%s \t for %s versus %s \n",
         value.c_str(),
         ctrl.get_file_name().c_str(),
         test.get_file_name().c_str());
  
  return ret_val;
}

// @JEB: This is only partially implemented -- it adds JC items for mutations involving these
void cGenomeDiff::mutations_to_evidence(cReferenceSequences &ref_seq, bool remove_mutations)
{
  diff_entry_list_t muts = mutation_list();
  this->remove_group(EVIDENCE);
  this->remove_group(VALIDATION);
  for(diff_entry_list_t::iterator it=muts.begin(); it!=muts.end(); ++it) {
    cDiffEntry& de = **it;
    if (de._type == MOB) {
      // Return the actual copy of the sequence feature found...
      cFeatureLocation repeat_feature;
      string repeat_seq_id;
      string requested_repeat_region;
      ref_seq.repeat_family_sequence(de["repeat_name"], +1, de.entry_exists("mob_region") ? &de["mob_region"] : NULL, &repeat_seq_id, &repeat_feature);
      
      cDiffEntry de1;
      de1._type = JC;
      de1["side_1_seq_id"] = de["seq_id"];
      de1["side_1_position"] = s(n(de["position"]) + n(de["duplication_size"]) - 1);
      de1["side_1_strand"] = "-1";
      de1["side_2_seq_id"] = repeat_seq_id;
      int32_t strand = repeat_feature.get_strand() * n(de["strand"]);
      de1["side_2_position"] = (strand > 0) ? s(repeat_feature.get_start_1()) : s(repeat_feature.get_end_1());
      de1["side_2_strand"] = s(strand);
      de1["overlap"] = "0";
      (*it)->_evidence.push_back(this->add(de1)->_id);
      
      cDiffEntry de2;
      de2._type = JC;
      de2["overlap"] = "0";
      de2["side_1_seq_id"] = de["seq_id"];
      de2["side_1_position"] = s(n(de["position"]));
      de2["side_1_strand"] = "1";
      de2["side_2_seq_id"] = repeat_seq_id;
      de2["side_2_position"] = (strand > 0) ? s(repeat_feature.get_end_1()) : s(repeat_feature.get_start_1());
      de2["side_2_strand"] = s(-strand);
      (*it)->_evidence.push_back(this->add(de2)->_id);
      
    } else if (de._type == DEL) {
      
      cDiffEntry de1;
      de1._type = JC;
      de1["overlap"] = "0";
      de1["side_1_seq_id"] = de["seq_id"];
      de1["side_1_position"] = s(n(de["position"])-1);
      de1["side_1_strand"] = "-1";
      de1["side_2_seq_id"] = de["seq_id"];
      de1["side_2_position"] = s(n(de["position"])+n(de["size"]));
      de1["side_2_strand"] = "1";
      (*it)->_evidence.push_back(this->add(de1)->_id);
      
    }
  }
  if (remove_mutations) {
    this->remove_group(MUTATIONS);
  }
}
  

// Used to add frequency_base-name columns to the master gd by
// finding equivalent mutations in 
void cGenomeDiff::tabulate_mutation_frequencies_from_multiple_gds(
                                                         cGenomeDiff& master_gd, 
                                                         vector<cGenomeDiff>& gd_list, 
                                                         vector<string> &title_list,
                                                         bool phylogeny_id_aware,
                                                         bool population_id_aware,
                                                         bool verbose,
                                                         bool merge_amp_endpoints
                                                         )
{
  // Create a list of unique titles, which may require some renaming
  // so that every one has a unique key in the resulting Genome Diff entries
  set<string> used_titles; // for reassigning duplicate names
  title_list.resize(0);
  
  for (vector<cGenomeDiff>::iterator it = gd_list.begin(); it != gd_list.end(); it++) {
    
    // Assign unique names to every file and warn if names were changed.
    string this_title = it->get_title();
    uint32_t counter=0;
    while (used_titles.find(this_title) != used_titles.end() ) {
      this_title = it->get_title() + "_" + to_string(++counter);
    }
    
    if (this_title != it->get_title()) {
      WARN("Duplicate title changed from '" + it->get_title() + "' to '" + this_title + "'\nFor genome diff file with path: " + it->get_file_path());
      it->set_title(this_title);
    }
    
    title_list.push_back(this_title);
    used_titles.insert(this_title);
  }
  
  // Need the DEL intervals of each sample for assigning 'D', and MC and UN for question marks
  vector<diff_entry_list_t> mut_lists;
  vector<cContainingIntervals> deleted, unknown_or_missing_coverage;
  vector<string> freq_keys;
  for (uint32_t i = 0; i < gd_list.size(); i++) {
    mut_lists.push_back(gd_list[i].mutation_list());
    deleted.push_back(cContainingIntervals(gd_list[i], make_vector<gd_entry_type>(DEL)));
    unknown_or_missing_coverage.push_back(cContainingIntervals(gd_list[i], make_vector<gd_entry_type>(UN)(MC)));
    freq_keys.push_back("frequency_" + title_list[i]);
  }

  
  diff_entry_list_t de_list = master_gd.mutation_list();

  if (verbose) cout << "Tabulating frequencies for mutation..." << endl;
  
  for (diff_entry_list_t::iterator it = de_list.begin(); it != de_list.end(); it++) { 
    
    diff_entry_ptr_t& this_mut = *it;
    
    if (!phylogeny_id_aware) {
      this_mut->erase("phylogeny_id");
    }
    if (!population_id_aware) {
      this_mut->erase("population_id");
    }
    
    if (verbose) cout << ">> Master Mutation" << endl<< this_mut->as_string() << endl;
    
    const string this_seq_id = this_mut->at(SEQ_ID);
    const cReferenceCoordinate this_start = this_mut->get_reference_coordinate_start();
    const cReferenceCoordinate this_end = this_mut->get_reference_coordinate_end();
    
    // for each genome diff compared
    for (uint32_t i=0; i<mut_lists.size(); i++) { 
      
      const string& freq_key = freq_keys[i];
      (*this_mut)[freq_key] = "0";
      
      diff_entry_list_t& mut_list = mut_lists[i];
      
      if (mut_list.size() == 0) 
        continue; 
    
      // for top mutation in this genomedff (they are sorted by position)
      diff_entry_ptr_t check_mut = mut_list.front();
      
      if (verbose)
        cout << ">" << title_list[i] << endl << check_mut->as_string() << endl;
      
      // we found the exact same mutation
      if ( (check_mut.get() != NULL) && (*check_mut == *this_mut) ) {
        
        if (check_mut->count(FREQUENCY))
          (*this_mut)[freq_key] = (*check_mut)[FREQUENCY];
        else
          (*this_mut)[freq_key] = "1";
        
        // remove the item
        mut_list.pop_front();
        continue;
      }
      
      // we didn't find the mutation, so we might need to consider it deleted or unknown...
      if (deleted[i].contains(this_seq_id, this_start, this_end)) {
        (*this_mut)[freq_key] = "D";
        continue;
      }
      
      if (unknown_or_missing_coverage[i].contains(this_seq_id, this_start, this_end)) {
        (*this_mut)[freq_key] = "?";
        continue;
      }
    }
  }

  if (merge_amp_endpoints) {
    // One row per amplified block. An AMP's new_copy_number is part of its identity, so the same
    // block called at two copies in one sample and three in another lands on two rows above. In
    // polymorphism mode that split is not even a difference in the data: only the mean copy number
    // 1 + f (N - 1) is measured, and N is just the smallest whole number that keeps f <= 1, so two
    // samples with nearly the same coverage can come out at N = 2 and N = 3. That mean is also the
    // one value that compares across samples, so it is what each sample's cell shows.
    //
    // mediated= and mob_region= stay in the key: they change the sequence that is amplified.
    diff_entry_list_t* entries = master_gd.get_mutable_list_ptr();
    map<string, diff_entry_ptr_t> row_for_block;
    for (diff_entry_list_t::iterator it = entries->begin(); it != entries->end(); ) {
      cDiffEntry& amp = **it;
      if (amp._type != AMP) { it++; continue; }

      int32_t copies = from_string<int32_t>(amp[NEW_COPY_NUMBER]);
      for (uint32_t i = 0; i < title_list.size(); i++) {
        string freq_key = "frequency_" + title_list[i];
        if (!amp.entry_exists(freq_key)) continue;
        string v = amp[freq_key];
        if ((v == "D") || (v == "?") || v.empty()) continue;
        double f = from_string<double>(v);
        if (f == 0.0) continue;
        if (f == 1.0) amp["_fixed_" + title_list[i]] = "1";
        ostringstream mean_copies;
        mean_copies << fixed << setprecision(2) << (1.0 + f * (copies - 1));
        string s = mean_copies.str();
        s.erase(s.find_last_not_of('0') + 1);
        if (!s.empty() && (s[s.size() - 1] == '.')) s.erase(s.size() - 1);
        amp[freq_key] = s;
      }
      amp["_amp_merged"] = "1";

      string block_key = amp[SEQ_ID] + "\t" + amp[POSITION] + "\t" + amp[SIZE]
                       + "\t" + (amp.entry_exists(MEDIATED) ? amp[MEDIATED] : "")
                       + "\t" + (amp.entry_exists(MOB_REGION) ? amp[MOB_REGION] : "");
      map<string, diff_entry_ptr_t>::iterator found = row_for_block.find(block_key);
      if (found == row_for_block.end()) {
        row_for_block[block_key] = *it;
        it++;
        continue;
      }

      // Fold this row into the first one for the block. A sample matched at most one of them, so a
      // numeric cell here replaces the other row's 0, D or ? for that sample.
      cDiffEntry& keep = *(found->second);
      for (uint32_t i = 0; i < title_list.size(); i++) {
        string freq_key = "frequency_" + title_list[i];
        if (!amp.entry_exists(freq_key)) continue;
        string v = amp[freq_key];
        bool numeric = !((v == "D") || (v == "?") || v.empty());
        if (numeric && (from_string<double>(v) == 0.0)) continue;
        string kv = keep.entry_exists(freq_key) ? keep[freq_key] : "0";
        bool keep_numeric = !((kv == "D") || (kv == "?") || kv.empty());
        if (numeric || (keep_numeric && (from_string<double>(kv) == 0.0))) {
          keep[freq_key] = v;
          if (amp.entry_exists("_fixed_" + title_list[i])) keep["_fixed_" + title_list[i]] = "1";
        }
      }
      // The row's own copy number only decides "duplication" vs "amplification": take the largest.
      if (copies > from_string<int32_t>(keep[NEW_COPY_NUMBER]))
        keep[NEW_COPY_NUMBER] = to_string<int32_t>(copies);
      it = entries->erase(it);
    }
  }

}

  
// This output is meant to be a dump to be parsable in R
// it includes extra metadata on every row to identify the file, population, time, clone, etc.
void cGenomeDiff::write_separated_values_file(
                            string& output_file_name,
                            const char* separator,
                            vector<cGenomeDiff>& gd_list,
                            bool preserve_evidence,
                            bool verbose
                            )
{
  (void)verbose;
  bool add_read_count = true;

  // Need to quote for CSV
  string quote = (string(separator) != "\t") ? "\"" : "";
  
  set<string> key_set;
  
  // Go through all entries and merge keys into one big map
  // Go through each row and write everything, with blanks for when keys are missing
  
  uint32_t on_gd_index = -1;
  for (vector<cGenomeDiff>::iterator gd_it = gd_list.begin(); gd_it != gd_list.end(); gd_it++)  {
    on_gd_index++;
    
    diff_entry_list_t de_list = gd_it->get_list();
    const diff_entry_id_index_t id_index = index_by_id(de_list);
    for (diff_entry_list_t::iterator de_it = de_list.begin(); de_it != de_list.end(); de_it++)  {
      
      if (!preserve_evidence && (**de_it).is_evidence()) continue;
      
      (**de_it)["type"] = gd_entry_type_lookup_table[(*de_it)->_type];
      (**de_it)["title"] = gd_it->metadata.title;
      // Set the title to the filename if it wasn't provided!
      if ((**de_it)["title"]=="") (**de_it)["title"] = gd_it->get_file_name();
      (**de_it)["treatment"] = gd_it->metadata.treatment;
      (**de_it)["population"] = gd_it->metadata.population;
      (**de_it)["time"] = to_string<double>(gd_it->metadata.time);
      (**de_it)["clone"] = gd_it->metadata.clone;
      
      (**de_it)["mutator_status"] = (gd_it->metadata.breseq_data.find("MUTATOR_STATUS") != gd_it->metadata.breseq_data.end()) ? gd_it->metadata.breseq_data["MUTATOR_STATUS"] : "";

      

      
      // Find the applicable evidence and add together read counts
      // the 'basis' is the number of coverage values added together
      //
      // Keys added: new_read_count, ref_read_count, new_read_count_basis, ref_read_count_basis
      //
      // Ex1: for a two base pair insertion, there will be two RA items
      //      and the ref and new bases will both be two
      //
      // Ex2: for an IS element insertion there will be two JC items
      //      each has one side that is unique in the ref and can be counted
      //      and each has one count of reads spanning the new junction
      //      so the ref and new bases will both be two
      if (add_read_count) {
        
        vector<string> ev = (**de_it)._evidence;
        int32_t new_read_count(0), ref_read_count(0);
        int32_t new_read_count_basis(0), ref_read_count_basis(0);
        for(vector<string>::iterator ev_id_it = ev.begin(); ev_id_it != ev.end(); ev_id_it++) {
          
          diff_entry_id_index_t::const_iterator found = id_index.find(*ev_id_it);
          if (found == id_index.end()) continue;
          const diff_entry_ptr_t& found_evidence = found->second;
          
          // cout << found_evidence->as_string() << endl;
          if (found_evidence->_type == RA) {
            
            vector<string> split_cov;
            split_cov = split((*found_evidence)[REF_COV], "/");
            ref_read_count += from_string<int32_t>(split_cov[0]) + from_string<int32_t>(split_cov[1]);
            ref_read_count_basis++;
            
            split_cov = split((*found_evidence)[NEW_COV], "/");
            new_read_count += from_string<int32_t>(split_cov[0]) + from_string<int32_t>(split_cov[1]);
            new_read_count_basis++;

          } else if (found_evidence->_type == JC) {

            if ((*found_evidence)[SIDE_1_REDUNDANT]!="1") {
              ref_read_count += from_string<int32_t>((*found_evidence)[SIDE_1_READ_COUNT]);
              ref_read_count_basis++;
            }
            
            if ((*found_evidence)[SIDE_2_REDUNDANT]!="1") {
              ref_read_count += from_string<int32_t>((*found_evidence)[SIDE_2_READ_COUNT]);
              ref_read_count_basis++;
            }
              
            new_read_count += from_string<int32_t>((*found_evidence)[NEW_JUNCTION_READ_COUNT]);
            new_read_count_basis++;
          }
        }
        
        // Save results
        (**de_it)["new_read_count"] = to_string(new_read_count);
        (**de_it)["ref_read_count"] = to_string(ref_read_count);
        
        (**de_it)["new_read_count_basis"] = to_string(new_read_count_basis);
        (**de_it)["ref_read_count_basis"] = to_string(ref_read_count_basis);
      }
      
      // Add other keys
      for (diff_entry_map_t::iterator it = (*de_it)->begin(); it != (*de_it)->end(); it++) {
        if (it->first[0] != '_') {
          key_set.insert(it->first);
        }
      }
      
    }
  }
  
  vector<string> header_list( key_set.begin(), key_set.end() );
  
  // Output header line
  ofstream output_file(output_file_name.c_str());
  bool header_first_time = true;
  for (vector<string>::iterator header_it = header_list.begin(); header_it != header_list.end(); header_it++)  {
    if (!header_first_time) output_file << separator;
    output_file << quote << *header_it << quote;
    header_first_time = false;
  }
  output_file << endl;

  // Output item lines
  for (vector<cGenomeDiff>::iterator gd_it = gd_list.begin(); gd_it != gd_list.end(); gd_it++)  {
  
    diff_entry_list_t de_list = gd_it->get_list();
    for (diff_entry_list_t::iterator de_it = de_list.begin(); de_it != de_list.end(); de_it++)  {
      
      if (!preserve_evidence && (**de_it).is_evidence()) continue;
      
      bool first_time = true;
      for (vector<string>::iterator it = header_list.begin(); it != header_list.end(); it++) {
        if (!first_time) output_file << separator;
        string to_print = (*de_it)->entry_exists(*it) ? (*de_it)->get(*it) : "";
        if (quote.size()) to_print = substitute(to_print, quote, quote + quote);
        output_file << quote << to_print<< quote;
        first_time = false;
      }
      output_file << '\n';
    }
  }
  
}


// Simple text file that looks like HTML output, with columns for each sample
// Entries are quoted if the separator is not \t
void cGenomeDiff::write_table_file(
                string& output_file_name,
                const char* separator,
                cGenomeDiff& gd,
                const vector<string>& gd_titles,
                const MutationTableOptions& mutation_table_options
                )

{
  string quote = (string(separator) != "\t") ? "\"" : "";
  
  diff_entry_list_t muts = gd.mutation_list();
  for (diff_entry_list_t::iterator itr = muts.begin(); itr != muts.end(); itr ++) {
    cDiffEntry& mut = (**itr);
    output::add_text_fields_to_mutation(mut, mutation_table_options);
  }
  
  string field_prefix = "TEXT_";
  
  // Create a key list with columns for frequency
  vector<string> key_list;
    
  key_list.push_back(field_prefix + "SEQ_ID");
  key_list.push_back(field_prefix + "POSITION");
  key_list.push_back(field_prefix + "MUTATION");
  for(vector<string>::const_iterator it = gd_titles.begin(); it != gd_titles.end(); it++) {
    key_list.push_back("frequency_" + *it);
  }
  key_list.push_back(field_prefix + "MUTATION_ANNOTATION");
  key_list.push_back(field_prefix + "GENE_NAME");
  key_list.push_back(field_prefix + "GENE_PRODUCT");

  // Create a simplified header list that matches HTML
  vector<string> header_list;
  header_list.push_back("seq_id");
  header_list.push_back("position");
  header_list.push_back("mutation");
  for(vector<string>::const_iterator it = gd_titles.begin(); it != gd_titles.end(); it++) {
    header_list.push_back(*it);
  }
  header_list.push_back("annotation");
  header_list.push_back("gene");
  header_list.push_back("description");

  // Output header line
  ofstream output_file(output_file_name.c_str());
  output_file << quote << "type" << quote;
  for (vector<string>::iterator header_it = header_list.begin(); header_it != header_list.end(); header_it++)  {
    output_file << separator << quote << *header_it << quote;
  }
  output_file << endl;

  // Output item lines
  diff_entry_list_t de_list = gd.get_list();
  for (diff_entry_list_t::iterator de_it = de_list.begin(); de_it != de_list.end(); de_it++)  {
    
    cDiffEntry& item = **de_it;
        
    output_file << quote << to_string( item._type ) << quote;
    for (vector<string>::iterator it = key_list.begin(); it != key_list.end(); it++) {
      string to_print = item.entry_exists(*it) ? item[*it] : "";
      if (quote.size()) to_print = substitute(to_print, quote, quote + quote);
      output_file << separator << quote << to_print  << quote;
    }
    output_file << '\n';
  }
}

  
// Convert GD file to VCF file
//
// VCF Format https://github.com/amarcket/vcf_spec
// This function was written by consulting v4.2
// (which gives the example below)
//
// ##fileformat=VCFv4.2
// ##fileDate=20090805
// ##source=myImputationProgramV3.1
// ##reference=file:///seq/references/1000GenomesPilot-NCBI36.fasta
// ##contig=<ID=20,length=62435964,assembly=B36,md5=f126cdf8a6e0c7f379d618ff66beb2da,species="Homo sapiens",taxonomy=x>
// ##phasing=partial
// ##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">
// ##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
// ##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
// ##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral Allele">
// ##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP membership, build 129">
// ##INFO=<ID=H2,Number=0,Type=Flag,Description="HapMap2 membership">
// ##FILTER=<ID=q10,Description="Quality below 10">
// ##FILTER=<ID=s50,Description="Less than 50% of samples have data">
// ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
// ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
// ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
// ##FORMAT=<ID=HQ,Number=2,Type=Integer,Description="Haplotype Quality">
// #CHROM POS ID REF ALT QUAL FILTER INFO FORMAT NA00001 NA00002 NA00003
//   20 14370 rs6054257 G A 29 PASS NS=3;DP=14;AF=0.5;DB;H2 GT:GQ:DP:HQ 0|0:48:1:51,51 1|0:48:8:51,51 1/1:43:5:.,.
//   20 17330 . T A 3 q10 NS=3;DP=11;AF=0.017 GT:GQ:DP:HQ 0|0:49:3:58,50 0|1:3:5:65,3 0/0:41:3
//   20 1110696 rs6040355 A G,T 67 PASS NS=2;DP=10;AF=0.333,0.667;AA=T;DB GT:GQ:DP:HQ 1|2:21:6:23,27 2|1:2:0:18,2 2/2:35:4
//   20 1230237 . T . 47 PASS NS=3;DP=13;AA=T GT:GQ:DP:HQ 0|0:54:7:56,60 0|0:48:4:51,51 0/0:61:2
//   20 1234567 microsat1 GTC G,GTCT 50 PASS NS=3;DP=9;AA=G GT:GQ:DP 0/1:35:4 0/2:17:2 1/1:40:3
//
// IMPORTANT: Although it doesn't seem to specify -- ALL columns must be separated by TABS, not spaces
  
// ---- Mutations as sequence replacements --------------------------------------------------------
//
// VCF and GVF both describe a mutation as reference bases being replaced by other bases. This is the
// one place that works that out for each type of GD mutation, so that the two writers cannot
// disagree, and what it produces has to be exactly the change that gdtools APPLY makes for the entry.

struct cSequenceReplacement {
  string seq_id;
  int32_t start;          // reference bases [start, end] are replaced...
  int32_t end;
  bool is_insertion;      // ...or none are, and variant_seq goes in 3' of start
  string reference_seq;   // empty for an insertion
  string variant_seq;     // empty for a deletion
  string gvf_type;        // SO sequence_alteration term
  vector<string> gvf_attributes;

  cSequenceReplacement() : start(0), end(0), is_insertion(false) {}
};

// Reserved characters in column 9 of a GVF file are URL-escaped.
static string gvf_escape(const string& s)
{
  string escaped;
  for (size_t i = 0; i < s.size(); i++) {
    unsigned char c = static_cast<unsigned char>(s[i]);
    if ((c == ';') || (c == '=') || (c == '%') || (c == '&') || (c == ',') || (c < 0x20) || (c == 0x7F)) {
      char buffer[4];
      snprintf(buffer, sizeof(buffer), "%%%02X", c);
      escaped += buffer;
    } else {
      escaped += s[i];
    }
  }
  return escaped;
}

static string file_date(const char* format)
{
  time_t now = time(NULL);
  char buffer[32];
  strftime(buffer, sizeof(buffer), format, localtime(&now));
  return buffer;
}

// Returns false, and says why, for a mutation that cannot be described this way.
static bool mutation_as_sequence_replacement(cGenomeDiff& gd, cReferenceSequences& ref_seq_info, cDiffEntry& de, cSequenceReplacement& r, string& why_not)
{
  r = cSequenceReplacement();

  // The position of a mutation inside of a newly inserted sequence (e.g., within a new MOB copy)
  // counts bases of that insertion. It is not a reference coordinate.
  if (de.entry_exists(WITHIN)) {
    why_not = "It is 'within' another mutation, so its position is not a reference coordinate.";
    return false;
  }

  r.seq_id = de[SEQ_ID];
  const string& seq_id = r.seq_id;
  const int32_t pos = from_string<int32_t>(de[POSITION]);
  const int32_t size = de.entry_exists(SIZE) ? from_string<int32_t>(de[SIZE]) : 0;
  r.start = r.end = pos;

  switch (de._type)
  {
    case SNP:
    {
      r.gvf_type = "SNV";
      r.variant_seq = de[NEW_SEQ];
    } break;

    case SUB:
    {
      r.variant_seq = de[NEW_SEQ];
      r.gvf_type = (static_cast<int32_t>(r.variant_seq.size()) == size) ? "MNV" : "indel";
      r.end = pos + size - 1;
    } break;

    case DEL:
    {
      r.gvf_type = "deletion";
      r.end = pos + size - 1;
    } break;

    case INS:
    {
      r.gvf_type = "insertion";
      r.is_insertion = true;
      r.variant_seq = de[NEW_SEQ];
    } break;

    case AMP:
    {
      uint32_t new_copy_number = from_string<uint32_t>(de[NEW_COPY_NUMBER]);
      if (new_copy_number < 2) {
        why_not = "It is an AMP with a new copy number of less than two.";
        return false;
      }
      r.gvf_type = (new_copy_number == 2) ? "tandem_duplication" : "copy_number_gain";
      r.end = pos + size - 1;
      string one_copy = wrapped_reference_bases(ref_seq_info, seq_id, r.start, r.end);
      for (uint32_t i = 0; i < new_copy_number; i++) r.variant_seq += one_copy;
      r.gvf_attributes.push_back("copy_number=" + to_string(new_copy_number));
    } break;

    case MOB:
    {
      int32_t duplication_size = from_string<int32_t>(de["duplication_size"]);

      // Includes everything but the target site duplication (ins_start, del_start, ...)
      r.variant_seq = gd.mob_replace_sequence(ref_seq_info, de);

      if (duplication_size > 0) {
        // The position is the first duplicated base. The new copy of the target site and then
        // the element go in before it, leaving the original copy of the target site after them.
        r.gvf_type = "mobile_element_insertion";
        r.is_insertion = true;
        r.start = r.end = pos - 1;
        r.variant_seq = wrapped_reference_bases(ref_seq_info, seq_id, pos, pos + duplication_size - 1) + r.variant_seq;
      } else if (duplication_size == 0) {
        r.gvf_type = "mobile_element_insertion";
        r.is_insertion = true;
      } else {
        // Target site bases are deleted rather than duplicated: the element replaces them, which
        // is not an insertion as SO defines one. [gd_type] still says what this is.
        r.gvf_type = "indel";
        r.end = pos - duplication_size - 1;
      }

      r.gvf_attributes.push_back("repeat_name=" + gvf_escape(de["repeat_name"]));
      r.gvf_attributes.push_back("repeat_strand=" + string((from_string<int32_t>(de["strand"]) > 0) ? "+" : "-"));
      r.gvf_attributes.push_back("duplication_size=" + to_string(duplication_size));
    } break;

    case INV:
    {
      r.gvf_type = "inversion";
      r.end = pos + size - 1;
      r.variant_seq = reverse_complement(wrapped_reference_bases(ref_seq_info, seq_id, r.start, r.end));
    } break;

    case CON:
    case INT:
    {
      // The donor as the region and its optional 'strand' key name it in this reference
      const cDonorRegion donor = de.get_donor_region();
      if (donor.wraps) {
        const string& donor_seq_id = donor.seq_id;
        int32_t donor_length = static_cast<int32_t>(ref_seq_info.get_sequence_length(donor_seq_id));
        r.variant_seq = ref_seq_info.get_sequence_1(donor_seq_id, donor.start_1, donor_length) + ref_seq_info.get_sequence_1(donor_seq_id, 1, donor.end_1);
      } else {
        r.variant_seq = ref_seq_info.get_sequence_1(donor.seq_id, donor.start_1, donor.end_1);
      }
      if (donor.strand == -1) r.variant_seq = reverse_complement(r.variant_seq);
      if (de.entry_exists(MEDIATED) && de.entry_exists(MEDIATED_STRAND)) {
        string mob_region = de.entry_exists(MOB_REGION) ? de[MOB_REGION] : "";
        r.variant_seq = ref_seq_info.repeat_family_sequence(de[MEDIATED], from_string<int16_t>(de[MEDIATED_STRAND]), mob_region.size() ? &mob_region : NULL) + r.variant_seq;
      }

      if (size == 0) {
        r.gvf_type = "insertion";
        r.is_insertion = true;
      } else {
        r.gvf_type = (static_cast<int32_t>(r.variant_seq.size()) == size) ? "substitution" : "indel";
        r.end = pos + size - 1;
      }

      r.gvf_attributes.push_back("Breakpoint_detail=" + gvf_escape(donor.seq_id)
                                 + ":" + to_string(donor.start_1) + "-" + to_string(donor.end_1) + ":" + ((donor.strand == -1) ? "-" : "+"));
    } break;

    default:
      why_not = "Mutations of this type are not handled.";
      return false;
  }

  if (r.is_insertion && (r.start == 0)) {
    // There is no base for an insertion before the first base to be 3' of. It becomes the first
    // base being replaced by the inserted bases followed by itself.
    r.is_insertion = false;
    r.gvf_type = "indel";
    r.start = r.end = 1;
    r.reference_seq = ref_seq_info.get_sequence_1(seq_id, 1, 1);
    r.variant_seq += r.reference_seq;
  } else if (!r.is_insertion) {
    r.reference_seq = wrapped_reference_bases(ref_seq_info, seq_id, r.start, r.end);
  }

  return true;
}

// Average score of the evidence items supporting a mutation, for the VCF QUAL and GVF score
// columns. Returns false when none of them has a score.
static bool average_evidence_score(const diff_entry_list_t& ev, double& average_score)
{
  double num_evidence(0.0);
  double quality(0.0);
  for(diff_entry_list_t::const_iterator it=ev.begin(); it != ev.end(); it++) {
    // One score now covers both prediction kinds, so the branch on PREDICTION that used to
    // pick which of two scores to read is gone.
    if ((*it)->entry_exists(SCORE)) {
      num_evidence++;
      quality += from_string<double>((*it)->get(SCORE));
    } else if ((*it)->entry_exists(CONSENSUS_SCORE) || (*it)->entry_exists(POLYMORPHISM_SCORE)) {
      // Evidence written before the scores were merged.
      const char* legacy = ((*it)->entry_exists(PREDICTION) && ((*it)->get(PREDICTION) == "consensus")) ? CONSENSUS_SCORE : POLYMORPHISM_SCORE;
      if ((*it)->entry_exists(legacy)) {
        num_evidence++;
        quality += from_string<double>((*it)->get(legacy));
      }
    }
  }
  if (num_evidence == 0.0) return false;
  average_score = quality / num_evidence;
  return true;
}

// One VCF record. Neither REF nor ALT may be empty, so an insertion or a deletion takes in the base
// before it (or the base after it, at the start of a sequence) as an anchor.
// [samples] is appended as is: empty, or the FORMAT and per-sample columns with leading tabs.
static string vcf_record(cReferenceSequences& ref_seq_info, const string& seq_id, int32_t start, int32_t end, bool is_insertion,
                         string ref, string alt, const string& qual, const string& info, const string& samples = "")
{
  int32_t pos = start;
  if (is_insertion) {
    // goes in 3' of [start], which is the anchor
    ref = ref_seq_info.get_sequence_1(seq_id, start, start);
    alt = ref + alt;
  } else if (alt.empty()) {
    if (start > 1) {
      pos = start - 1;
      string anchor = ref_seq_info.get_sequence_1(seq_id, pos, pos);
      ref = anchor + ref;
      alt = anchor;
    } else {
      string anchor = ref_seq_info.get_sequence_1(seq_id, end + 1, end + 1);
      ref = ref + anchor;
      alt = anchor;
    }
  }
  return seq_id + "\t" + to_string(pos) + "\t.\t" + ref + "\t" + alt + "\t" + qual + "\tPASS\t" + info + samples;
}

// The FORMAT column and one GT:AF column per sample, from the frequency_<sample> fields that gdtools
// COMPARE tabulates. A sample's value is a frequency, or '?' (not enough coverage to call) or 'D'
// (inside a deletion in that sample), which have no genotype. GT is haploid: 1 when the mutation is
// present at any frequency (the level is in AF), 0 when it is absent.
static string vcf_sample_columns(const cDiffEntry& mut, const vector<string>& sample_names)
{
  string s = "\tGT:AF";
  for (vector<string>::const_iterator it = sample_names.begin(); it != sample_names.end(); ++it) {
    string key = "frequency_" + *it;
    string v = mut.entry_exists(key) ? mut.get(key) : "0";
    char* parse_end = NULL;
    double f = strtod(v.c_str(), &parse_end);
    if (v.empty() || (*parse_end != '\0')) {
      s += "\t.:.";
    } else if (f > 0.0) {
      s += "\t1:" + formatted_double(f, 4).to_string();
    } else {
      s += "\t0:0";
    }
  }
  return s;
}

// INFO key for a mutation marked no_normalize=1. Its value is the position in the Genome Diff,
// because a VCF file may put an indel at a different equivalent position. MutInt uses the same key.
static const char* VCF_NO_NORMALIZE = "NO_NORMALIZE";

static bool vcf_keeps_position(const cDiffEntry& mut)
{
  return mut.entry_exists("no_normalize") && ((mut._type == SNP) || (mut._type == SUB) || (mut._type == INS) || (mut._type == DEL));
}

// Rewrites an INS or DEL at an equivalent position. Returns false, leaving it as it was, when it
// would be a different change there.
static bool move_indel_to_position(cReferenceSequences& ref_seq_info, cDiffEntry& mut, const int32_t position)
{
  if (!ref_seq_info.seq_id_exists(mut[SEQ_ID])) return false;
  const string& seq = ref_seq_info[mut[SEQ_ID]].m_fasta_sequence.get_sequence();
  const int32_t length = static_cast<int32_t>(seq.size());

  // [start] is the first base deleted, or the base that the insertion goes in before
  const bool is_insertion = (mut._type == INS);
  const int32_t size = is_insertion ? 0 : from_string<int32_t>(mut[SIZE]);
  const int32_t target = position + (is_insertion ? 1 : 0);
  int32_t start = from_string<int32_t>(mut[POSITION]) + (is_insertion ? 1 : 0);
  if ((start < 1) || (start + size - 1 > length) || (target < 1)) return false;
  string bases = is_insertion ? mut[NEW_SEQ] : seq.substr(start - 1, size);
  const size_t unit = bases.size();
  size_t turn = 0; // the change now reads from here, around the end of [bases]

  while ((start > target) && (start > 1) && (seq[start - 2] == bases[(turn + unit - 1) % unit])) {
    turn = (turn + unit - 1) % unit;
    start--;
  }
  while ((start < target) && (start + size <= length) && (seq[start + size - 1] == bases[turn])) {
    turn = (turn + 1) % unit;
    start++;
  }
  if (start != target) return false;

  mut[POSITION] = to_string<int32_t>(position);
  if (is_insertion) mut[NEW_SEQ] = bases.substr(turn) + bases.substr(0, turn);
  return true;
}

void cGenomeDiff::write_vcf(const string &vcffile, cReferenceSequences& ref_seq_info, const vector<string>& sample_names)
{
  const bool with_samples = !sample_names.empty();

  ofstream output( vcffile.c_str() );
  output << "##fileformat=VCFv4.1" << endl;
  output << "##fileDate=" << file_date("%Y%m%d") << endl;
  output << "##source=" << PACKAGE_STRING << " gdtools CONVERT" << endl;

  // Write contig information.
  for(cReferenceSequences::iterator it=ref_seq_info.begin(); it!=ref_seq_info.end(); it++) {
    output << "##contig=<ID=" << it->m_seq_id << ",length=" << it->get_sequence_length() << ">" << endl;
  }

  diff_entry_list_t muts = mutation_list();
  for (diff_entry_list_t::iterator it=muts.begin(); it!=muts.end(); it++) {
    if (!vcf_keeps_position(**it)) continue;
    output << "##INFO=<ID=" << VCF_NO_NORMALIZE << ",Number=A,Type=Integer,Description=\"GenomeDiff position this mutation is kept at, separate from the same change written elsewhere (no_normalize=1)\">" << endl;
    break;
  }

  // Write header line. Without sample names there are no sample columns, since a single GD file does
  // not describe genotypes, and the mutation's frequency and read counts go in INFO. With them (gdtools
  // COMPARE) each sample has a GT:AF column and INFO is empty: the merged entry's own frequency and
  // read counts would describe only one of the samples.
  if (with_samples) {
    output << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Haploid genotype: 1 = mutation present at any frequency (see AF), 0 = absent, . = no call at this position\">" << endl;
    output << "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Frequency of the mutation in this sample\">" << endl;
    output << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" << join(sample_names, "\t") << endl;
  } else {
    output << "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">" << endl;
    output << "##INFO=<ID=AD,Number=1,Type=Float,Description=\"Allele Depth (avg read count)\">" << endl;
    output << "##INFO=<ID=DP,Number=1,Type=Float,Description=\"Total Depth (avg read count)\">" << endl;
    output << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" << endl;
  }

  for (diff_entry_list_t::iterator it=muts.begin(); it!=muts.end(); it++) {

    cDiffEntry& mut = **it;

    cSequenceReplacement r;
    string why_not;
    if (!mutation_as_sequence_replacement(*this, ref_seq_info, mut, r, why_not)) {
      WARN("Mutation cannot be written as VCF (will be omitted). " + why_not + "\n" + mut.as_string());
      continue;
    }

    // Allele frequency
    double freq = mut.entry_exists(FREQUENCY) ? from_string<double>(mut[FREQUENCY]) : 1.0;

    // Per-sample columns (empty without samples)
    string samples = with_samples ? vcf_sample_columns(mut, sample_names) : "";

    // Insertions at one site (INS entries that differ in insert_position) would be records with the
    // same POS and REF, which tools that apply a VCF file treat as alternatives to one another, not
    // as all being present. They are written as one record when they are at the same frequency --
    // in every sample, when there are samples.
    bool keeps_position = vcf_keeps_position(mut);
    if (r.is_insertion) {
      diff_entry_list_t::iterator it_next = it;
      for (++it_next; it_next != muts.end(); ++it_next) {
        cDiffEntry& next_mut = **it_next;
        cSequenceReplacement next_r;
        string next_why_not;
        double next_freq = next_mut.entry_exists(FREQUENCY) ? from_string<double>(next_mut[FREQUENCY]) : 1.0;
        bool same_frequency = with_samples ? (vcf_sample_columns(next_mut, sample_names) == samples) : (next_freq == freq);
        if ( (next_mut._type != INS) || (mut._type != INS) || !same_frequency
            || !mutation_as_sequence_replacement(*this, ref_seq_info, next_mut, next_r, next_why_not)
            || !next_r.is_insertion || (next_r.seq_id != r.seq_id) || (next_r.start != r.start) )
          break;
        r.variant_seq += next_r.variant_seq;
        keeps_position = keeps_position || vcf_keeps_position(next_mut);
        it = it_next;
      }
    }

    vector<string> info_entries;
    if (!with_samples) {
      info_entries.push_back("AF=" + formatted_double(freq, 4).to_string());

      double new_read_count(0.0), total_read_count(0.0);
      if (read_counts_for_entry(mut, new_read_count, total_read_count)) {
        info_entries.push_back("AD=" + to_string<double>(new_read_count));
        info_entries.push_back("DP=" + to_string<double>(total_read_count));
      }
    }
    if (keeps_position) info_entries.push_back(string(VCF_NO_NORMALIZE) + "=" + mut[POSITION]);
    const string info = info_entries.empty() ? "." : join(info_entries, ";");

    // Quality
    // Gets carried forward from the supporting evidence (and averaged if multiple apply)
    string qual = ".";
    double average_score(0.0);
    if (average_evidence_score(in_evidence_list(mut), average_score)) {
      qual = formatted_double(average_score, 1).to_string();
    }

    int32_t length = static_cast<int32_t>(ref_seq_info[r.seq_id].get_sequence_length());
    if (r.end > length) {
      // VCF has no way to write a record that crosses the origin of a circular sequence. It becomes
      // two records, for the bases on each side of it, with the replacement divided between them
      // in the same way that gdtools APPLY does.
      int32_t bases_before_origin = length - r.start + 1;
      if (ref_seq_info.is_circular(r.seq_id) && (r.start <= length) && (r.end - length < r.start - 1)) {
        string before_origin, after_origin;
        split_replacement_at_origin(r.variant_seq, bases_before_origin, before_origin, after_origin);
        output << vcf_record(ref_seq_info, r.seq_id, 1, r.end - length, false, r.reference_seq.substr(bases_before_origin), after_origin, qual, info, samples) << endl;
        output << vcf_record(ref_seq_info, r.seq_id, r.start, length, false, r.reference_seq.substr(0, bases_before_origin), before_origin, qual, info, samples) << endl;
      } else {
        WARN("Mutation cannot be written as VCF (will be omitted). It extends past the end of a linear reference sequence. If the sequence is actually circular, mark it CIRCULAR in the reference file (on the LOCUS line of a GenBank file, or with Is_circular=true on the region feature of a GFF3 file) and the mutation will be written as two records, one on each side of the origin.\n" + mut.as_string());
      }
      continue;
    }

    output << vcf_record(ref_seq_info, r.seq_id, r.start, r.end, r.is_insertion, r.reference_seq, r.variant_seq, qual, info, samples) << endl;
  }

  output.close();
}
  
// ---- GVF output -------------------------------------------------------------------------------
//
// Genome Variation Format 1.10
//   https://github.com/The-Sequence-Ontology/Specifications/blob/master/gvf.md
//
// The points of the specification that decide how a GD mutation has to be written:
//
//  * Reference_seq and Variant_seq are required on every line, and Variant_seq is what REPLACES
//    Reference_seq between start and end. "-" means no sequence (an insertion has Reference_seq=-,
//    a deletion Variant_seq=-); "." means unknown, which is never true of a breseq prediction.
//    "~<length>" stands in for a sequence that is too long to be worth writing out.
//  * A zero-length feature has start == end and its site is 3' of that base. This is the same
//    convention as the position of a GD INS.
//  * Sequences are given on the strand in column 7. Everything here is reference (+) strand, so
//    that column is always "+", including for a MOB whose repeat is in the reverse orientation.
//  * A mixed sample lists every allele that is present, the reference allele included, with a
//    Variant_freq for each. Variant_reads separates the per-allele counts with ":".
//  * The type (column 3) is an SO sequence_alteration term. SO substitution/MNV mean the two
//    sequences have the same length; "indel" is the term for a replacement that changes length.
//
// What replaces what is worked out by mutation_as_sequence_replacement(), above.

// How one allele is written: "-" for no sequence, "~<length>" when it is longer than the cutoff
// (a cutoff of zero means never abbreviate).
static string gvf_allele(const string& seq, uint32_t max_sequence_length)
{
  if (seq.empty()) return "-";
  if ((max_sequence_length != 0) && (seq.size() > max_sequence_length)) return "~" + to_string(seq.size());
  return seq;
}

// Convert GD file to GVF file
void cGenomeDiff::write_gvf(const string &gvffile, cReferenceSequences& ref_seq_info, bool snv_only, uint32_t max_sequence_length)
{
  vector<string> lines;

  // We only write entries for mutations
  diff_entry_list_t mut_list = this->mutation_list();

  for (diff_entry_list_t::iterator it=mut_list.begin(); it != mut_list.end(); it++)
  {
    cDiffEntry& de = **it;

    if (snv_only && (de._type != SNP)) continue;

    cSequenceReplacement r;
    string why_not;
    if (!mutation_as_sequence_replacement(*this, ref_seq_info, de, r, why_not)) {
      WARN("Mutation cannot be written as GVF (will be omitted). " + why_not + "\n" + de.as_string());
      continue;
    }

    const string& seq_id = r.seq_id;
    const string& type = r.gvf_type;
    const int32_t start(r.start), end(r.end);
    const string& reference_seq = r.reference_seq;
    const string& variant_seq = r.variant_seq;
    const vector<string>& extra_attributes = r.gvf_attributes;
    
    // A mutation that is not at 100% frequency is a mixed sample: the reference allele is there too.
    double frequency = de.entry_exists(FREQUENCY) ? from_string<double>(de[FREQUENCY]) : 1.0;
    bool is_mixed = (frequency < 1.0);

    vector<string> attributes;
    attributes.push_back("ID=" + gvf_escape(seq_id) + ":breseq:" + type + ":" + to_string(start) + ":" + gvf_escape(de._id));
    attributes.push_back("Reference_seq=" + gvf_allele(reference_seq, max_sequence_length));
    attributes.push_back("Variant_seq=" + gvf_allele(variant_seq, max_sequence_length)
                         + (is_mixed ? "," + gvf_allele(reference_seq, max_sequence_length) : ""));
    attributes.push_back("Variant_freq=" + (is_mixed ? formatted_double(frequency, 4).to_string() + "," + formatted_double(1.0 - frequency, 4).to_string() : string("1")));

    // Read counts and score come from whatever evidence supports the mutation. There need not be
    // any (e.g. a hand-written GD file), in which case they are left out.
    double new_read_count(0.0), total_read_count(0.0);
    if (read_counts_for_entry(de, new_read_count, total_read_count) && (total_read_count > 0.0)) {
      int64_t total_reads = static_cast<int64_t>(floor(total_read_count + 0.5));
      int64_t variant_reads = min(total_reads, static_cast<int64_t>(floor(new_read_count + 0.5)));
      attributes.push_back("Total_reads=" + to_string(total_reads));
      attributes.push_back("Variant_reads=" + to_string(variant_reads)
                           + (is_mixed ? ":" + to_string(total_reads - variant_reads) : ""));
    }

    string score = ".";
    double average_score(0.0);
    if (average_evidence_score(in_evidence_list(de), average_score))
      score = formatted_double(average_score, 1).to_string();

    // Effects on genes are only known for a SNP in an annotated GD file. The lists have one item
    // per overlapping gene.
    if ((de._type == SNP) && de.entry_exists("snp_type") && !de["snp_type"].empty()) {
      vector<string> snp_type_list = split(de["snp_type"], cReferenceSequences::multiple_separator);
      vector<string> locus_tag_list = split(de["locus_tag"], cReferenceSequences::multiple_separator);

      vector<string> effects;
      for (size_t i = 0; i < snp_type_list.size(); i++) {
        string term, feature_type("CDS");
        if (snp_type_list[i] == "nonsynonymous") term = "missense_variant";
        else if (snp_type_list[i] == "synonymous") term = "synonymous_variant";
        else if (snp_type_list[i] == "nonsense") term = "stop_gained";
        else if ((snp_type_list[i] == "noncoding") || (snp_type_list[i] == "RNA")) { term = "non_coding_transcript_variant"; feature_type = "ncRNA_gene"; }
        else if (snp_type_list[i] == "pseudogene") { term = "non_coding_transcript_variant"; feature_type = "pseudogene"; }
        else if (snp_type_list[i] == "intergenic") { term = "intergenic_variant"; feature_type = "intergenic_region"; }
        else continue;

        // sequence_variant, index of the allele in Variant_seq, feature type, feature ID
        string effect = term + " 0 " + feature_type;
        // Feature IDs are separated by spaces: an intergenic mutation has the gene on either side,
        // except where there is none before the end of the sequence.
        if (i < locus_tag_list.size()) {
          vector<string> feature_ids = split(locus_tag_list[i], cReferenceSequences::intergenic_separator);
          for (size_t j = 0; j < feature_ids.size(); j++) {
            if (feature_ids[j].empty() || (feature_ids[j] == cReferenceSequences::no_gene_name)) continue;
            effect += " " + gvf_escape(feature_ids[j]);
          }
        }
        effects.push_back(effect);
      }
      if (!effects.empty()) attributes.push_back("Variant_effect=" + join(effects, ","));

      // These take one value per allele, so they can only be given when there is a single gene
      if ((snp_type_list.size() == 1) && de.entry_exists("codon_ref_seq") && !de["codon_ref_seq"].empty()
          && de.entry_exists("codon_new_seq") && de.entry_exists("aa_ref_seq") && de.entry_exists("aa_new_seq")) {
        attributes.push_back("Reference_codon=" + de["codon_ref_seq"]);
        attributes.push_back("Variant_codon=" + de["codon_new_seq"] + (is_mixed ? "," + de["codon_ref_seq"] : ""));
        attributes.push_back("Reference_aa=" + de["aa_ref_seq"]);
        attributes.push_back("Variant_aa=" + de["aa_new_seq"] + (is_mixed ? "," + de["aa_ref_seq"] : ""));
      }
    }

    attributes.insert(attributes.end(), extra_attributes.begin(), extra_attributes.end());

    // Attributes that begin with a lowercase letter are free for an application to define
    attributes.push_back("gd_type=" + to_string(de._type));
    attributes.push_back("gd_id=" + gvf_escape(de._id));

    vector<string> columns;
    columns.push_back(seq_id);
    columns.push_back("breseq");
    columns.push_back(type);
    columns.push_back(to_string(start));
    columns.push_back(to_string(end));
    columns.push_back(score);
    columns.push_back("+");
    columns.push_back(".");
    columns.push_back(join(attributes, ";"));
    lines.push_back(join(columns, "\t"));
  }

  // Write results to file
  ofstream output( gvffile.c_str() );
  output << "##gff-version 3" << endl;
  output << "##gvf-version 1.10" << endl;
  output << "##file-date " << file_date("%Y-%m-%d") << endl;
  output << "##source-method Source=breseq;Dbxref=https://github.com/barricklab/breseq;Comment=Mutations predicted by " << PACKAGE_STRING << " and converted from Genome Diff format;" << endl;
  output << "##score-method Source=breseq;Comment=Average of the breseq scores of the evidence items supporting a mutation. Not Phred scaled;" << endl;
  for(cReferenceSequences::iterator it=ref_seq_info.begin(); it!=ref_seq_info.end(); it++) {
    output << "##sequence-region " << it->m_seq_id << " 1 " << it->get_sequence_length() << endl;
  }
  for (size_t i = 0; i < lines.size(); i++) {
    output << lines[i] << "\n";
  }
  output.close();
}
  
// Convert GD file to json file
void cGenomeDiff::write_json(const string &jsonfile)
{
  // Write results to file
  ofstream output( jsonfile.c_str() );
  
  json j;
  
  // Header fields
  if (this->metadata.version.size())
    j["metadata"]["version"] = this->metadata.version;
  if (this->metadata.title.size())
    j["metadata"]["title"] = this->metadata.title;
  if (this->metadata.author.size())
    j["metadata"]["author"] = this->metadata.author;
  if (this->metadata.created.size())
    j["metadata"]["created"] = this->metadata.created;
  if (this->metadata.program.size())
    j["metadata"]["program"] = this->metadata.program;
  if (this->metadata.command.size())
    j["metadata"]["command"] = this->metadata.command;
  if (this->metadata.ref_seqs.size())
    j["metadata"]["ref_seqs"] = this->metadata.ref_seqs;
  for (vector<pair<string,bool> >::const_iterator it=this->metadata.topologies.begin(); it!=this->metadata.topologies.end(); it++)
    j["metadata"]["topologies"][it->first] = it->second ? "CIRCULAR" : "LINEAR";
  if (this->metadata.read_seqs.size())
    j["metadata"]["read_seqs"] = this->metadata.read_seqs;
  if (this->metadata.adapter_seqs.size())
    j["metadata"]["adapter_seqs"] = this->metadata.adapter_seqs;
  if (this->metadata.adapters_for_reads.size())
    j["metadata"]["adapters_for_reads"] = this->metadata.adapters_for_reads;
  if (this->metadata.reads_by_pair.size())
    j["metadata"]["reads_by_pair"] = this->metadata.reads_by_pair;
  if (this->metadata.reads_by_pair.size())
    j["metadata"]["reads_by_pair"] = this->metadata.reads_by_pair;
  for (map<string,string>::const_iterator it=this->metadata.breseq_data.begin(); it!=this->metadata.breseq_data.begin(); it++) {
    j["metadata"][it->first] = it->second;
  }
  if (this->metadata.population.size())
    j["metadata"]["population"] = this->metadata.population;
  if (this->metadata.treatment.size())
    j["metadata"]["treatment"] = this->metadata.treatment;
  if (this->metadata.time != -1.0)
    j["metadata"]["time"] = this->metadata.time;
  if (this->metadata.clone.size())
    j["metadata"]["clone"] = this->metadata.clone;
  
  
  for (diff_entry_list_t::const_iterator it=this->_entry_list.begin(); it!=this->_entry_list.end(); it++) {
    const cDiffEntry& de = **it;
    json je;
    je["type"] = to_string(de._type);
    je["id"] = de._id;
    
    // Only add evidence if not empty
    if ((de._evidence.size() > 0) && (de._evidence[0] != ".")) {
      je["evidence_ids"] = de._evidence;
    }

    for(diff_entry_map_t::const_iterator itd=de.begin(); itd != de.end(); itd++) {
      if (!cDiffEntry::is_unprintable_key(itd->first)) {
        je[itd->first] = itd->second;
      }
    }
    
    j["entries"].push_back(je);
  }

  output << j.dump(2);
  output.close();
}

void cGenomeDiff::read_vcf(const string &file_name, cReferenceSequences* ref_seq_info)
{
  //VCF Column order.
  enum {CHROM = 0, POS, ID, REF, ALT, QUAL, FILTER, INFO};

  ifstream in(file_name.c_str());
  ASSERT(in.good(), "Could not open file for reading: " + file_name);
  string line = "";
  
  while (!in.eof()) {
    getline(in, line);
    if (!in.good() || line.empty()) break;
    //Discard header lines for now.
    if (line[0] == '#') continue;
    const vector<string> &tokens = split(line, "\t");
    
    cDiffEntry de;
    const cString &rseq = tokens[REF], &aseq = tokens[ALT];
    if (aseq.contains(',')) {
      //! TO DO: Classify these mutations, GATK doesn't predict these(?)
      //        de._type = SUB;
      //        de[SEQ_ID]   = tokens[CHROM];
      //        de[POSITION] = tokens[POS];
      //        de[SIZE]     = to_string(tokens[ALT].size());
      //        de[NEW_SEQ]  = tokens[ALT];
      ERROR("Can't classify VCF line (unsupported multi-allelic or complex variant): " + line);
      continue;
    }
    // An allele that is not bases: <DEL> and other symbols, breakends, '*', and '.' for no variant
    const string ref = to_upper(rseq), alt = to_upper(aseq);
    if (ref.empty() || alt.empty()
        || (ref.find_first_not_of("ABCDGHKMNRSTVWY") != string::npos)
        || (alt.find_first_not_of("ABCDGHKMNRSTVWY") != string::npos)) {
      WARN("Can't classify VCF line (REF and ALT must be bases). It will be skipped: " + line);
      continue;
    }
    if (ref == alt) {
      WARN("VCF line does not change the reference sequence. It will be skipped: " + line);
      continue;
    }

    // The bases that the alleles share at their start and end. An INS or DEL has at least one, because
    // neither allele can be empty in VCF. It is the base before the change, or the base after it at the
    // start of a sequence: when all of the shorter allele is at the end of the other, it is taken there.
    const size_t shared = min(ref.size(), alt.size());
    size_t front = 0;
    while ((front < shared) && (ref[front] == alt[front])) front++;
    size_t back = 0;
    while ((back < shared) && (ref[ref.size() - 1 - back] == alt[alt.size() - 1 - back])) back++;
    if ((back == shared) && (front < shared)) front = 0;
    else back = min(back, shared - front);

    const int32_t vcf_position = from_string<int32_t>(tokens[POS]);
    de[SEQ_ID] = tokens[CHROM];
    if ((front + back == shared) && (ref.size() > alt.size())) {
      de._type = DEL;
      de[POSITION] = to_string<int32_t>(vcf_position + static_cast<int32_t>(front));
      de[SIZE]     = to_string(ref.size() - alt.size());
    }
    else if ((front + back == shared) && (ref.size() < alt.size())) {
      de._type = INS;
      de[POSITION] = to_string<int32_t>(vcf_position + static_cast<int32_t>(front) - 1);
      de[NEW_SEQ]  = aseq.substr(front, alt.size() - ref.size());
    }
    else if ((ref.size() == 1) && (alt.size() == 1)) {
      de._type = SNP;
      de[POSITION] = tokens[POS];
      de[NEW_SEQ]  = aseq;
    }
    else {
      // Kept as it is on the line, shared bases included, so that a SUB written to VCF comes back the
      // same. NORMALIZE trims it.
      de._type = SUB;
      de[POSITION] = tokens[POS];
      de[SIZE]     = to_string(ref.size());
      de[NEW_SEQ]  = aseq;
    }
    
    const vector<string> &info_tokens = split(tokens[INFO], ";");
    //size_t n = info_tokens.size();
    for (size_t i = 0, n = info_tokens.size(); i < n; ++i) {
      cKeyValuePair kvp(info_tokens[i], '=');
      if (kvp.get_key() == VCF_NO_NORMALIZE) {
        // Without a value it is a flag that means the position on this line
        const bool is_flag = (info_tokens[i].find('=') == string::npos);
        const string value = is_flag ? de[POSITION] : kvp.get_value();
        if (value.empty() || (value == ".")) continue;

        const bool is_indel = (de._type == INS) || (de._type == DEL);
        if (value.find_first_not_of("0123456789") != string::npos) {
          WARN("NO_NORMALIZE=" + value + " is not a position. This mutation will not be marked no_normalize=1.\n" + line);
        } else if (!is_indel || (value == de[POSITION])) {
          de["no_normalize"] = "1";
        } else if (!ref_seq_info) {
          WARN("NO_NORMALIZE=" + value + " is not the position on this line. Provide the reference sequence (-r) to move the mutation there. It will not be marked no_normalize=1.\n" + line);
        } else if (move_indel_to_position(*ref_seq_info, de, from_string<int32_t>(value))) {
          de["no_normalize"] = "1";
        } else {
          WARN("NO_NORMALIZE=" + value + " is not a position this mutation can be written at. It will not be marked no_normalize=1.\n" + line);
        }
        continue;
      }
      de[kvp.get_key()] = kvp.get_value();
    }
    
    add(de);
  }
  
}
 
// Creates a PHYLIP input file from a master list of mutations (from merged file), a list of genome diffs, and reference sequences. 
  void cGenomeDiff::write_genotype_sequence_file(
                                                  const string& format,
                                                  const string& output_file_name,
                                                  cGenomeDiff& master_gd,
                                                  vector<cGenomeDiff>& gd_list,cReferenceSequences& ref_seq_info,
                                                  bool missing_as_ancestral,
                                                  bool verbose
                                                  )
{
  (void) verbose;
  const uint32_t phylip_name_max_length = 10;

  ASSERT( (format=="PHYLIP") || (format=="FASTA"), "Unknown format requested: " + format);
  
  // We have to check for uniqueness of truncated names for PHYLIP format
  if (format=="PHYLIP") {
    map<string,string> used_titles;
    for (vector<cGenomeDiff>::iterator gd_it = gd_list.begin(); gd_it != gd_list.end(); gd_it++) {
      
      string full_title = gd_it->get_title();
      string truncated_title = full_title.substr(0,phylip_name_max_length);

      if ( used_titles.find(truncated_title) != used_titles.end() ) {
        ERROR("PHYLIP output only accommodates ten-letter names for each sequence. Two of your input GenomeDiff sample files have the same title after truncation to ten letters:\n" + full_title + "\nAND\n" + used_titles[truncated_title]  + "\nChange the #=TITLE <title> metadata line of one file to something unique to proceed. If your input files do not have these metadata lines, change the name of one file.");
      } else {
        used_titles[truncated_title] = full_title;
      }
    }
  }
  
  diff_entry_list_t mut_list = master_gd.mutation_list();
  
  ofstream out(output_file_name.c_str());
  
  // Special PHYLIP header giving the number of sequences and the alignment length
  if (format=="PHYLIP") {
    out << gd_list.size() << " " << mut_list.size() << endl;
  }
  
  for (vector<cGenomeDiff>::iterator gd_it = gd_list.begin(); gd_it != gd_list.end(); gd_it++) {
    
    string base_name = gd_it->get_title();
    
    // Write the name of the sequence
    if (format=="PHYLIP") {
      string base_name_truncated;
      if (base_name.size() > phylip_name_max_length)
        base_name_truncated = base_name.substr(0,phylip_name_max_length);
      else
        base_name_truncated = base_name + repeat_char(' ', phylip_name_max_length - base_name.size());
      out << base_name_truncated;
    } else if (format=="FASTA") {
      out << ">" << base_name << endl;
    }
    
    // Write the genotype sequence
    string alignment_string;
    const string key = "frequency_" + base_name;
    for (diff_entry_list_t::iterator it=mut_list.begin(); it != mut_list.end(); it++) {
      cDiffEntry& mut = **it;
      // Tested first because ASSERT writes out the whole mutation for its message even when it passes
      cDiffEntry::const_iterator found = mut.find(key);
      if (found == mut.end())
        ERROR("Did not find expected key: " + key + "\nIn item:\n" + mut.as_string());
      const string& val = found->second;
      
      if (mut._type == SNP) {
        if ((val == "?") || (val == "D")) {
          if (missing_as_ancestral) {
            uint32_t position_1 = from_string<uint32_t>(mut[POSITION]);
            alignment_string += ref_seq_info.get_sequence_1(mut[SEQ_ID], position_1, position_1);
          } else {
            alignment_string += "N";
          }
        } else {
          //ASSERT(is_double(val), )
          double freq = from_string<double>(val);
          if (freq == 0.0) {        
            uint32_t position_1 = from_string<uint32_t>(mut[POSITION]);
            alignment_string +=  ref_seq_info.get_sequence_1(mut[SEQ_ID], position_1, position_1);
          }
          else if (freq == 1.0) alignment_string += mut[NEW_SEQ];
          else alignment_string +=  "N";
        }        
      } else {
        if ((val == "?") || (val == "D")) {
          if (missing_as_ancestral) {
            alignment_string += "A";
          } else {
            alignment_string += "N";
          }
        } else {
          //ASSERT(is_double(val), )
          double freq = from_string<double>(val);
          if (freq == 0.0) alignment_string += "A";
          else if (freq == 1.0) alignment_string += "T";
          else alignment_string += "N";
        }
      }
    }
    
    // Write the rest of the line (or the new line for FASTA)
    out << alignment_string << endl;
  }
}
    
 
  
/*
Temporary format for exchange with Olivier Tenaillon to analyze parallelism
 
 Example lines
 
 Ancestor	0	B_REL606	3040	880528	Duplication_2_fold	24169_bp	Multigenic	888	ECB_00814	Multigenic	926	ECB_misc_RNA_22	12	Ara+6_500_B_Ara+6_773A	Ara+5_1500_B_Ara+5_1066B	Ara+5_1000_B_Ara+5_962A	Ara+2_500_B_Ara+2_769B	Ara+2_500_B_Ara+2_769A	Ara+1_2000_B_Ara+1_1158A	Ara+1_1000_B_Ara+1_958A	Ara-2_2000_B_Ara-2_1165A	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	Ara-1_2000_B_Ara-1_1164B	Ancestor_0_B_REL606	
 Ara-1	2000	B_Ara-1_1164B	3040	880528	Duplication_2_fold	24169_bp	Multigenic	888	ECB_00814	Multigenic	926	ECB_misc_RNA_22	12	Ara+6_500_B_Ara+6_773A	Ara+5_1500_B_Ara+5_1066B	Ara+5_1000_B_Ara+5_962A	Ara+2_500_B_Ara+2_769B	Ara+2_500_B_Ara+2_769A	Ara+1_2000_B_Ara+1_1158A	Ara+1_1000_B_Ara+1_958A	Ara-2_2000_B_Ara-2_1165A	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	Ara-1_2000_B_Ara-1_1164B	Ancestor_0_B_REL606	
 Ara-1	2000	B_Ara-1_1164B	4572	1329516	Mutation	C->T	Gene	1356	topA	NonSynonymous H33Y	33	865	23	Ara-1_50000_Ara-1_11330A	DVS3S5_0_DVS3S5	Ara-1_50000_11331	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_1000_964B	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_27000_B_Ara-1_10273	Ara-1_5000_B_Ara-1_2179B	Ara-1_15000_B_Ara-1_7177C	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164B	4970	1435468	Mutation	C->T	Gene	1470	ydbH	NonSynonymous A271V	271	879	1	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164B	5978	1733582	Insertion	7_bp	Gene	1777	pykF	Frameshift	206	470	1	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164B	12964	3762741	Mutation	A->T	Gene	3824	spoT	NonSynonymous K662I	662	702	23	Ara-1_50000_Ara-1_11330A	DVS3S5_0_DVS3S5	Ara-1_50000_11331	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_1000_964B	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_27000_B_Ara-1_10273	Ara-1_5000_B_Ara-1_2179B	Ara-1_15000_B_Ara-1_7177C	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164B	13303	3875627	Insertion	1_bp	Intergenic	3941	glmU(61)	Intergenic	atpC(292)	Intergenic_1_bp_Insertion	23	Ara-1_1000_964B	Ara-1_50000_11331	Ara-1_1500_1068C	Ara-1_1500_1068B	DVS3S5_0_DVS3S5	Ara-1_50000_Ara-1_11330A	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_27000_B_Ara-1_10273	Ara-1_5000_B_Ara-1_2179B	Ara-1_15000_B_Ara-1_7177C	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164B	13398	3895000	LargeDeletion	6923_bp	Multigenic	3963	rbsD	Multigenic	3969	hsrA	6	Ara-1_50000_11331	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_1000_964B	
 Ara-1	2000	B_Ara-1_1164B	13443	3901929	IS_Insertion	IS150	Gene	3969	hsrA	IS_insertion	-164	475	23	DVS3S5_0_DVS3S5	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_15000_B_Ara-1_7177C	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_5000_B_Ara-1_2179B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_27000_B_Ara-1_10273	Ara-1_50000_Ara-1_11330A	Ara-1_1000_964B	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_50000_11331	
 Ara-1	2000	B_Ara-1_1164C	3040	880528	Duplication_2_fold	24169_bp	Multigenic	888	ECB_00814	Multigenic	926	ECB_misc_RNA_22	12	Ara+6_500_B_Ara+6_773A	Ara+5_1500_B_Ara+5_1066B	Ara+5_1000_B_Ara+5_962A	Ara+2_500_B_Ara+2_769B	Ara+2_500_B_Ara+2_769A	Ara+1_2000_B_Ara+1_1158A	Ara+1_1000_B_Ara+1_958A	Ara-2_2000_B_Ara-2_1165A	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	Ara-1_2000_B_Ara-1_1164B	Ancestor_0_B_REL606	
 Ara-1	2000	B_Ara-1_1164C	4572	1329516	Mutation	C->T	Gene	1356	topA	NonSynonymous H33Y	33	865	23	Ara-1_50000_Ara-1_11330A	DVS3S5_0_DVS3S5	Ara-1_50000_11331	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_1000_964B	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_27000_B_Ara-1_10273	Ara-1_5000_B_Ara-1_2179B	Ara-1_15000_B_Ara-1_7177C	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164C	5965	1733101	Mutation	G->C	Gene	1777	pykF	NonSynonymous R46P	46	470	1	Ara-1_2000_B_Ara-1_1164C	
 Ara-1	2000	B_Ara-1_1164C	6098	1757661	IS_Insertion	IS150	Intergenic	1801	ydiQ(12)	Intergenic	ydiR(8)	Intergenic_IS_insertion	1	Ara-1_2000_B_Ara-1_1164C	
 Ara-1	2000	B_Ara-1_1164C	12964	3762741	Mutation	A->T	Gene	3824	spoT	NonSynonymous K662I	662	702	23	Ara-1_50000_Ara-1_11330A	DVS3S5_0_DVS3S5	Ara-1_50000_11331	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_1000_964B	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_27000_B_Ara-1_10273	Ara-1_5000_B_Ara-1_2179B	Ara-1_15000_B_Ara-1_7177C	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164C	13303	3875627	Insertion	1_bp	Intergenic	3941	glmU(61)	Intergenic	atpC(292)	Intergenic_1_bp_Insertion	23	Ara-1_1000_964B	Ara-1_50000_11331	Ara-1_1500_1068C	Ara-1_1500_1068B	DVS3S5_0_DVS3S5	Ara-1_50000_Ara-1_11330A	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_27000_B_Ara-1_10273	Ara-1_5000_B_Ara-1_2179B	Ara-1_15000_B_Ara-1_7177C	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	
 Ara-1	2000	B_Ara-1_1164C	13398	3895000	LargeDeletion	6923_bp	Multigenic	3963	rbsD	Multigenic	3969	hsrA	6	Ara-1_50000_11331	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_1000_964B	
 Ara-1	2000	B_Ara-1_1164C	13443	3901929	IS_Insertion	IS150	Gene	3969	hsrA	IS_insertion	-164	475	23	DVS3S5_0_DVS3S5	Ara-1_20000_B_Ara-1_8593C	Ara-1_20000_B_Ara-1_8593B	Ara-1_15000_B_Ara-1_7177C	Ara-1_15000_B_Ara-1_7177B	Ara-1_10000_B_Ara-1_4536C	Ara-1_10000_B_Ara-1_4536B	Ara-1_5000_B_Ara-1_2179C	Ara-1_5000_B_Ara-1_2179B	Ara-1_2000_B_Ara-1_1164C	Ara-1_2000_B_Ara-1_1164B	Ara-1_40000_B_Ara-1_10940	Ara-1_40000_B_Ara-1_10939	Ara-1_40000_B_Ara-1_10938	Ara-1_35000_B_Ara-1_10707	Ara-1_30000_B_Ara-1_10392	Ara-1_30000_B_Ara-1_10391	Ara-1_27000_B_Ara-1_10273	Ara-1_50000_Ara-1_11330A	Ara-1_1000_964B	Ara-1_1500_1068C	Ara-1_1500_1068B	Ara-1_50000_11331	
*/
  
  
void cGenomeDiff::GD2OLI(const vector<string> &gd_file_names, 
                         const vector<string> &reference_file_names, 
                         const string& output_file_name,
                         const uint32_t large_size_cutoff,
                         const bool phylogeny_aware)
{
  cReferenceSequences ref_seq_info;
  ref_seq_info.LoadFiles(reference_file_names);
  
  ofstream out(output_file_name.c_str(), ios::out);
  
  // Create merged master list of mutations to annotate.
  cout << "Loading/Merging Genome Diff files..." << endl;

  cGenomeDiff master_gd;
  vector<cGenomeDiff> gd_list;
  for(vector<string>::const_iterator it=gd_file_names.begin(); it != gd_file_names.end(); it++) {
    cout << "   " << *it << endl;
    
    cGenomeDiff this_gd(*it);
    gd_list.push_back(this_gd);
    
    master_gd.merge(this_gd, false, phylogeny_aware); // last true is to make phylogeny aware within populations
  }
  
  cGenomeDiff::sort_gd_list_by_treatment_population_time(gd_list);
  
  
  // Annotate all the mutations once
  cout << "Annotating mutations in merged file..." << endl;
  ref_seq_info.annotate_mutations(master_gd, true, false);
  
  // Add frequency columns
  vector<string> title_list;
  cGenomeDiff::tabulate_mutation_frequencies_from_multiple_gds(master_gd, gd_list, title_list, false);

  vector<string> header_list(14, "");
  header_list[0] = "pop";
  header_list[1] = "age";
  header_list[2] = "run";
  header_list[3] = "event_number";
  header_list[4] = "position";
  header_list[5] = "Type";
  header_list[6] = "Change";
  header_list[13] = "nbtrains_affected";

  header_list[7] = "Intergenic";
  header_list[8] = "Previous_Gene_nb";
  header_list[9] = "Previous_Gene_Name(distance_bp)";
  header_list[10] = "Effect";
  header_list[11] = "Next_Gene_Name(distance_bp)";
  header_list[12] = "Intergenic_type";
  out << join(header_list, "\t") << endl;
 
  header_list[7] = "Multigenic";
  header_list[8] = "First_Gene_nb";
  header_list[9] = "First_Gene_Name";
  header_list[10] = "Effect";
  header_list[11] = "Last_Gene_nb";
  header_list[12] = "Last_Gene_Name";
  out << join(header_list, "\t") << endl;
  
  header_list[7] = "Gene";
  header_list[8] = "Gene_nb";
  header_list[9] = "Gene_Name";
  header_list[10] = "Large_Deletion";
  header_list[11] = "bp_deleted_in_Gene";
  header_list[12] = "gene_length_bp";
  out << join(header_list, "\t") << endl;
  
  // For each gd file, march through the master list and output anything with
  // a frequency of "1".
  diff_entry_list_t mut_list = master_gd.mutation_list();
  
  string pop;
  string age;
  string run;

  size_t title_counter = 0;
  for(vector<cGenomeDiff>::iterator it = gd_list.begin(); it != gd_list.end(); it++) {
    uint32_t event_num = 0;
    
    pop = it->metadata.population;
    age = to_string<double>(it->metadata.time);
    run = title_list[title_counter++];
    
    for(diff_entry_list_t::iterator mut_it = mut_list.begin(); mut_it != mut_list.end(); mut_it++) {
      event_num++;
      string key( "frequency_" + it->get_title() );
      
      cDiffEntry  mut = **mut_it;
      if (!mut.entry_exists(key)) continue;
      if (mut[key] != "1") continue;
      
      
      ///////// VARIABLES to FILL IN //////////
      string position;
      string type;
      string change;
      string genic;         // Gene, Intergenic, Multigenic
      
      vector<string> gene_columns;
      // Three different situations for these columns
      // Intergenic
      // --> Previous_Gene_nb, Previous_Gene_Name(distance_bp), Effect, Next_Gene_Name(distance_bp, Intergenic_type
      // Multigenic
      // --> First_Gene_nb	First_Gene_Name	Effect	Last_Gene_nb	Last_Gene_Name
      // Gene	
      // -->Gene_nb	Gene_Name	Large_Deletion	bp_deleted_in_Gene	gene_length_bp	
      
      // common attributes for any mutation
      position = mut[POSITION];
      
      if (mut._type == SNP) {
        type = "Mutation"; 
        
        uint32_t position_1 = from_string<uint32_t>(mut[POSITION]);
        change = ref_seq_info.get_sequence_1(mut[SEQ_ID], position_1, position_1) + "->" + mut[NEW_SEQ];
      }
      
      else if (mut._type == DEL) {
        uint32_t size = from_string<uint32_t>(mut[SIZE]);
        if (size > large_size_cutoff)
          type = "LargeDeletion";
        else
          type = "Deletion";
        change = mut[SIZE] + "_bp";
      }
      
      else if (mut._type == INS) {
        type = "Insertion";
        change = to_string<uint32_t>(mut[NEW_SEQ].size()) + "_bp";
      }
      
      else if (mut._type == SUB) {
        int32_t old_size = from_string<int32_t>(mut[SIZE]);
        int32_t new_size = mut[NEW_SEQ].size();
        
        // This is more of a big deletion. Erg.
        if (old_size - new_size > static_cast<int32_t>(large_size_cutoff)) {
          type="LargeDeletion";
          change = to_string<int32_t>(old_size - new_size) + "_bp";
        }
        else {
          type="Substitution";
          change = to_string<int32_t>(old_size) + "->" + to_string<int32_t>(new_size) + "_bp";
        }
      }
      
      // skip gene conversion
      else if (mut._type == CON) {
        continue;
      }
      
      // skip integration
      else if (mut._type == INT) {
        continue;
      }
      
      // skip inversion
      else if (mut._type == INV) {
        continue;
      }
      
      else if (mut._type == MOB) {
        type = "IS_Insertion";
        change = mut["repeat_name"];        
      } 
      
      else if (mut._type == AMP) {
        
        uint32_t size = from_string<uint32_t>(mut[SIZE]) * (from_string<uint32_t>(mut["new_copy_number"]) - 1);
        if (size > large_size_cutoff) {
          type = "Duplication_" + mut["new_copy_number"] + "_fold";
          change = mut[SIZE] + "_bp";
        }
        else {
          type = "Insertion";
          change = to_string(size) + "_bp";
        }
      }
      
      else {
        ERROR("Mutation type \"" + to_string(mut._type) + "\" is not handled!");
      }
      
      // Fill in gene information
      
      vector<string> genic_columns;
      genic_columns.push_back(".");
      genic_columns.push_back(".");
      genic_columns.push_back(".");
      genic_columns.push_back(".");
      genic_columns.push_back(".");

      
      if (mut["gene_name"].find("/") != string::npos) {
        genic = "Intergenic";
        
        /*
        genic_columns.push_back("0"); //Previous_Gene_nb ?????
        // gene_position looks like this "intergenic (+180/–)"
        size_t pos = 0;
        string s = mut["gene_position"];
        pos_start = s.find_first_of("0123456789", pos);
        pos_end = s.find_first_not_of("0123456789", pos);
        genic_columns.push_back("0");
        
        genic_columns.push_back("0");
        
        vector<string> split_line = find( "/");
                                      //Previous_Gene_Name(distance_bp)
        
        (-201/+89)
        */
      } else if (mut["gene_name"].find(",") != string::npos) {
        genic = "Multigene";
      } else {
        genic = "Gene";
      }
      
      // Intergenic
      // --> Previous_Gene_nb, Previous_Gene_Name(distance_bp), Effect, Next_Gene_Name(distance_bp, Intergenic_type
      // Multigenic
      // --> First_Gene_nb	First_Gene_Name	Effect	Last_Gene_nb	Last_Gene_Name
      // Gene	
      // -->Gene_nb	Gene_Name	Large_Deletion	bp_deleted_in_Gene	gene_length_bp	
    
       
      
      // Output the finished line
      vector<string> line_list;
      line_list.push_back(pop);
      line_list.push_back(age);
      line_list.push_back(run);
      line_list.push_back(to_string(event_num));
      line_list.push_back(position);
      line_list.push_back(type);
      line_list.push_back(change);
      line_list.push_back(genic);
      line_list.insert(line_list.end(), genic_columns.begin(), genic_columns.end());

      // Add all of the other samples with this
      for(vector<cGenomeDiff>::iterator it3 = gd_list.begin(); it3 != gd_list.end(); it3++) {
        string key( "frequency_" + it3->get_title() );
        if (!mut.entry_exists(key) || (mut[key] != "1")) continue;
        line_list.push_back(it3->get_title());
        //line_list.push_back(it3->metadata.population + "_" + formatted_double(it3->metadata.time,0) .to_string() + "_" + it3->metadata.clone);
      }
      
      out << join(line_list, "\t") << endl;
      
    }
  }
  
}
  

// For creating coverage graphs in R
void cGenomeDiff::GD2COV(const vector<string> &gd_file_names,
                         const vector<string> &reference_file_names,
                         const string& output_file_name,
                         const uint32_t chunk_size)
{
  cReferenceSequences ref_seq_info;
  ref_seq_info.LoadFiles(reference_file_names);
  
  //assumes single reference file for now, could output concatenation
  uint32_t ref_seq_length = ref_seq_info[0].get_sequence_length();
  
  cout << "Loading Genome Diff files..." << endl;
  
  vector<cGenomeDiff> gd_list;
  for(vector<string>::const_iterator it=gd_file_names.begin(); it != gd_file_names.end(); it++) {
    cout << "   " << *it << endl;
    cGenomeDiff this_gd(*it);
    gd_list.push_back(this_gd);
  }
  
  cGenomeDiff::sort_gd_list_by_treatment_population_time(gd_list);

  uint32_t num_chunk = trunc(ref_seq_length / double(chunk_size)) + 1;
  
  vector<string> headers;
  vector< vector<int32_t> > dup_cov;
  vector< vector<int32_t> > del_cov;
  
  for(vector<cGenomeDiff>::iterator it = gd_list.begin(); it != gd_list.end(); it++) {
    
    cGenomeDiff& gd = *it;
    
    headers.push_back(gd.get_title());
    vector<int32_t> this_dup_cov(num_chunk, 0);
    vector<int32_t> this_del_cov(num_chunk, 0);
    
    diff_entry_list_t mut_list = gd.get_list(make_vector<gd_entry_type>(DEL)(AMP));

    for(diff_entry_list_t::iterator mut_it = mut_list.begin(); mut_it != mut_list.end(); mut_it++) {
      
      cDiffEntry& mut = **mut_it;
      
      if (from_string<int32_t>(mut[SIZE]) < 100) {
        continue;
      }
      
      if (mut._type == DEL) {
        
        int32_t start = trunc( mut.get_reference_coordinate_start().get_position() / double(chunk_size) ) ;
        int32_t end = trunc( mut.get_reference_coordinate_end().get_position() / double(chunk_size) );
        
        for (int32_t i = start; i <= end; i++) {
          this_del_cov[i] += 1;
        }
        
      } else if (mut._type == AMP) {
        
        int32_t start = trunc( mut.get_reference_coordinate_start().get_position() / double(chunk_size) ) ;
        int32_t end = trunc( mut.get_reference_coordinate_end().get_position() / double(chunk_size) );
        int32_t add_copy_num = from_string<int32_t>(mut[NEW_COPY_NUMBER]) - 1;
        
        for (int32_t i = start; i < end; i++) {
          this_dup_cov[i] += add_copy_num;
        }
      }
    }
    
    dup_cov.push_back(this_dup_cov);
    del_cov.push_back(this_del_cov);

  }
  
  ofstream delout( (output_file_name + ".del.tab").c_str() );
  ofstream dupout( (output_file_name + ".dup.tab").c_str() );
  
  delout << join( make_vector<string>("position")("title")("population")("time")("coverage"), "\t") << endl;
  dupout << join( make_vector<string>("position")("title")("population")("time")("coverage"), "\t") << endl;

  
  uint32_t j=0;
  for(vector<cGenomeDiff>::iterator it = gd_list.begin(); it != gd_list.end(); it++) {
    
    for (uint32_t i=0; i<num_chunk; i++) {
      
      delout << (i * chunk_size);
      delout << "\t" << it->get_title();
      delout << "\t" << it->metadata.population;
      delout << "\t" << it->metadata.time;
      delout << "\t" << del_cov[j][i];
      delout << endl;
      
      dupout << (i * chunk_size);
      dupout << "\t" << it->metadata.population;
      dupout << "\t" << it->metadata.time;
      dupout << "\t" << it->get_title();
      dupout << "\t" << dup_cov[j][i];
      dupout << endl;
      
      /* Alternative method that only plots changes
      if ((i==0) || (i==num_chunk-1) || (del_cov[j][i] != del_cov[j][i-1]) || (del_cov[j][i] != del_cov[j][i+1]))
      {
        delout << (i * chunk_size);
        delout << "\t" << it->get_title();
        delout << "\t" << del_cov[j][i];
        delout << endl;
      }
      
      if ((i==0) || (i==num_chunk-1) || (dup_cov[j][i] != dup_cov[j][i-1]) || (dup_cov[j][i] != dup_cov[j][i+1]))
      {
        dupout << (i * chunk_size);
        dupout << "\t" << it->get_title();
        dupout << "\t" << dup_cov[j][i];
        dupout << endl;
      }
      */
    }
    
    j++;
  }
  
  
}
  
bool sort_gd_by_treatment_population_time(const cGenomeDiff& a, const cGenomeDiff &b)
{
  // Treatment
  if (a.metadata.treatment != b.metadata.treatment)
    return (a.metadata.treatment < b.metadata.treatment);
  // Population
  if (a.metadata.population != b.metadata.population)
    return (a.metadata.population < b.metadata.population); 
  // Time
  if (a.metadata.time != b.metadata.time)
    return (a.metadata.time < b.metadata.time); 
  // Clone
  if (a.metadata.clone != b.metadata.clone)
    return (a.metadata.clone < b.metadata.clone);
  
  return (a.metadata.input_order < b.metadata.input_order);
}

void cGenomeDiff::sort_gd_list_by_treatment_population_time(vector<cGenomeDiff>& genome_diffs)
{
  std::sort(genome_diffs.begin(), genome_diffs.end(), sort_gd_by_treatment_population_time);
}

}//namespace bresesq


