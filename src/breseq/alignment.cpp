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

#include "alignment.h"

#include <htslib/thread_pool.h>

#include "fastq.h"
#include "reference_sequence.h"

using namespace std;

namespace breseq {

const char alignment_wrapper::op_to_char[10] = "MIDNSHP=X";

bool mate_never_aligned(const alignment_wrapper& a)
{
  uint32_t v;
  // 2 marks a mate that never aligned because it is a sequencing artifact, not missing DNA.
  return a.aux_get_i(kBreseqMateNeverAlignedBAMTag, v) && (v == 1);
}

bool ambiguous_pair_placement(const alignment_wrapper& a)
{
  uint32_t v;
  return a.aux_get_i(kBreseqAmbiguousPairPlacementBAMTag, v) && (v != 0);
}

bool concordant_alternative_placement(const alignment_wrapper& a)
{
  uint32_t v;
  return a.aux_get_i(kBreseqAmbiguousPairPlacementBAMTag, v) && (v == 2);
}

string alignment_wrapper::read_char_stranded_sequence_1(uint32_t start_1, uint32_t end_1) const { 
  ASSERT(start_1 <= end_1, "Start (" + to_string(start_1) + ") must be less than end (" + to_string(end_1) + ").");
  
  string s = read_char_sequence();
  if (reversed()) s = reverse_complement(s);
  s = s.substr(start_1-1, end_1-start_1+1);
  return s;
}

  
/*! Does this alignment have any redundancies?
 */
bool alignment_wrapper::is_redundant() const {
	return (redundancy() > 1);
}


/*! Number of redundancies at this alignment.
    Defaults to 1 when custome breseq tag is missing
 */
uint32_t alignment_wrapper::redundancy() const {
      
  uint8_t *aux = bam_aux_get(_a, "X1");
  if (aux == NULL) return 1;
  return bam_aux2i(aux);
}



/*! Calculate the length of this query out to the last non-clip, non-skip.

 Replaced with cigar_query_length()
uint32_t alignment::query_length() const {
	uint32_t* cigar = bam_get_cigar(_a); // cigar array for this alignment
	uint32_t qlen = bam_cigar2qlen(_a->core.n_cigar, cigar); // total length of the query
	return qlen;
}
*/

/*! Retrieve the SAM read group ID of this alignment, or NULL if it has none.
 */
const char* alignment_wrapper::read_group_id() const {
	uint8_t* aux = bam_aux_get(_a,"RG");
	return (aux != NULL) ? bam_aux2Z(aux) : NULL;
}

//! Return number of locations on left of sequence to be trimmed
uint32_t alignment_wrapper::trim_left() const {
  uint8_t *auxl = bam_aux_get(_a,"XL");
  if(auxl)
  {
    return (uint32_t)bam_aux2i(auxl); 
  }
  else
  {
    return 0;
  }
}
//! Return number of locations on right of sequence to be trimmed
uint32_t alignment_wrapper::trim_right() const {
  uint8_t *auxr = bam_aux_get(_a,"XR");
  if(auxr)
  {
    return (uint32_t)bam_aux2i(auxr); 
  }
  else 
  {
    return 0;
  }
}


pair<uint32_t,uint32_t> alignment_wrapper::query_bounds_0(uint32_t min_qual) const {
  pair<uint32_t,uint32_t> qb = query_bounds_1(min_qual);
  if (qb.first != UNDEFINED_UINT32) qb.first--;
  if (qb.second != UNDEFINED_UINT32) qb.second--;
  return qb;
}
void alignment_wrapper::query_bounds_0(uint32_t& start, uint32_t& end, uint32_t min_qual) const {
	pair<uint32_t,uint32_t> qb = query_bounds_0(min_qual);
	start = qb.first;
	end = qb.second;
}

/*! Retrieve the start and end coordinates of the aligned part of the read.
 *  
 *  returns {-1,-1} if the entire read has lower than min_qual
 */
pair<uint32_t,uint32_t> alignment_wrapper::query_bounds_1(uint32_t min_qual) const {
  uint32_t* cigar = bam_get_cigar(_a); // cigar array for this alignment
	uint32_t start=1, end=bam_cigar2qlen(_a->core.n_cigar, cigar);
	
  /*
  if (this->read_name()=="1:369") {
    cout << "debug" << end;
  }
  */
  
	// start:
  uint32_t i;
  uint32_t op;
  uint32_t len;
  for(i=0; i<=_a->core.n_cigar; i++) {
    op = cigar[i] & BAM_CIGAR_MASK;
    len = cigar[i] >> BAM_CIGAR_SHIFT;
    
    // Skip any operations that don't involve aligning bases to the reference
    if( (op != BAM_CSOFT_CLIP) && (op != BAM_CHARD_CLIP) && (op != BAM_CREF_SKIP) ) {
			break;
    }
    
    // Only move forward our position in read for soft clipping
    if(op == BAM_CSOFT_CLIP) {
      start += len;
    }
  }
  
  //move past low quality bases
  if (min_qual) {
    
    for(; i<=_a->core.n_cigar; i++) {
      
      // Skip operations that don't involve read bases being aligned
      if((op != BAM_CSOFT_CLIP) && (op != BAM_CHARD_CLIP) && (op != BAM_CREF_SKIP) && (op != BAM_CINS)) {
        for(uint32_t j=0; j<len; j++) {
          if (read_base_quality_1(start) > min_qual) {
            goto finish_start;
          }
          start++;
        }
      }
      
      // Only move forward our position in read for soft clipping
      if (op == BAM_CSOFT_CLIP) {
        start += len;
      }
      
      op = cigar[i] & BAM_CIGAR_MASK;
      len = cigar[i] >> BAM_CIGAR_SHIFT;
    }
    finish_start: ;
    
    if (start == read_length())
      return make_pair(UNDEFINED_UINT32,UNDEFINED_UINT32);
  }
  
	// end:
  for(i=_a->core.n_cigar-1; i>0; --i) {
    op = cigar[i] & BAM_CIGAR_MASK;
    len = cigar[i] >> BAM_CIGAR_SHIFT;    
    // skip any operations that don't involve aligning bases to the reference
    if( (op != BAM_CSOFT_CLIP) && (op != BAM_CHARD_CLIP) && (op != BAM_CREF_SKIP) ) {
      break;
    }
    
    // Only move forward our position in read for soft clipping
    if(op == BAM_CSOFT_CLIP) {
      end -= len;
    }
  }
  
  //move past low quality bases
  if (min_qual) {

    for(; i>0; --i) {
      
      // Skip operations that don't involve read bases being aligned
      if((op != BAM_CSOFT_CLIP) && (op != BAM_CHARD_CLIP) && (op != BAM_CREF_SKIP) && (op != BAM_CINS)) {
        for(uint32_t j=0; j<len; j++) {
          if (read_base_quality_1(end) > min_qual) {
            goto finish_end;
          }
          end--;
        }
      }
      // Only move backward our position in read for soft clipping
      if (op == BAM_CSOFT_CLIP) {
        end -= len;
      }
      op = cigar[i] & BAM_CIGAR_MASK;
      len = cigar[i] >> BAM_CIGAR_SHIFT;
    }
  finish_end: ;
  }

	return make_pair(start,end);
}
void alignment_wrapper::query_bounds_1(uint32_t& start, uint32_t& end, uint32_t min_qual) const {
	pair<uint32_t,uint32_t> qb = query_bounds_1(min_qual);
	start = qb.first;
	end = qb.second;
}
  
/*! Retrieve the start and end coordinates of the aligned part of the read.
    switch start and end if on opposite reference strand
 */
std::pair<uint32_t,uint32_t> alignment_wrapper::query_stranded_bounds_1() const {
  
  pair<uint32_t,uint32_t> qb = query_bounds_1();
  uint32_t start = (int32_t)qb.first;
  uint32_t end = (int32_t)qb.second;
  
  if (reversed()) {
    return std::make_pair(read_length() - end + 1, read_length() - start + 1);
  }
  
  return std::make_pair(start,end);
}
void alignment_wrapper::query_stranded_bounds_1(uint32_t& start, uint32_t& end) const {
  pair<uint32_t,uint32_t> qb = query_stranded_bounds_1();
  start = (int32_t)qb.first;
  end = (int32_t)qb.second;
}

/*! Get the query start or end from the cigar string of an alignment
 */
uint32_t alignment_wrapper::query_start_1() const {
  // traverse the cigar array
  uint32_t* cigar = bam_get_cigar(_a); // cigar array for this alignment
  int32_t pos = 1;
  
  for(uint32_t j=0; j<=_a->core.n_cigar; j++) {
    uint32_t op = cigar[j] & BAM_CIGAR_MASK;
    uint32_t len = cigar[j] >> BAM_CIGAR_SHIFT;
		
    // if we encounter padding, or a gap in reference then we are done
    if(op != BAM_CSOFT_CLIP) {
			break;
    }
    
    pos += len;
  }
  
  return pos;
}


uint32_t alignment_wrapper::query_end_1() const {
  // traverse the cigar array
  uint32_t* cigar = bam_get_cigar(_a); // cigar array for this alignment
  int32_t pos = bam_cigar2qlen(_a->core.n_cigar, cigar); // total length of the query includes soft clipped nucleotides
  
  uint32_t j;
  for(j=(_a->core.n_cigar-1); j>0; j--) {
    uint32_t op = cigar[j] & BAM_CIGAR_MASK;
    uint32_t len = cigar[j] >> BAM_CIGAR_SHIFT;
    
    // if we encounter non-padding padding, or a gap in reference then we are done
    if(op != BAM_CSOFT_CLIP) {
      break;
    }

    pos -= len;
  }
	
  return pos;
}
  
// Walk the CIGAR tracking the read and reference positions TOGETHER, and report the first and
// last reference positions (0-based) whose aligned read base has quality above min_qual.
// Returns false if no aligned base clears the cutoff.
//
// The previous implementations of the callers below indexed the READ's quality array with a
// REFERENCE coordinate. On a genome-sized reference that trips the assert in read_base_quality_1();
// on a short contig (a candidate junction) it silently returned the quality of an unrelated base.
// The two coordinate spaces only coincide for a gapless alignment starting at reference position
// zero, so the accessors could never have worked, which is why callers had them commented out.
bool alignment_wrapper::confident_reference_bounds_0(uint32_t min_qual, uint32_t& first, uint32_t& last) const
{
  uint32_t* cigar = bam_get_cigar(_a);
  uint32_t ref_pos = _a->core.pos;   // 0-based reference position
  uint32_t read_pos = 0;             // 0-based into the stored read (soft clips included)
  bool found = false;

  for (uint32_t i = 0; i < _a->core.n_cigar; i++) {
    uint32_t op = cigar[i] & BAM_CIGAR_MASK;
    uint32_t len = cigar[i] >> BAM_CIGAR_SHIFT;

    switch (op) {
      case BAM_CMATCH:
      case BAM_CEQUAL:
      case BAM_CDIFF:
        // The only ops where a read base and a reference base line up.
        for (uint32_t j = 0; j < len; j++, read_pos++, ref_pos++) {
          if (read_base_quality_0(read_pos) > min_qual) {
            if (!found) { first = ref_pos; found = true; }
            last = ref_pos;
          }
        }
        break;

      case BAM_CINS:
      case BAM_CSOFT_CLIP:
        read_pos += len;    // consumes read only
        break;

      case BAM_CDEL:
      case BAM_CREF_SKIP:
        ref_pos += len;     // consumes reference only
        break;

      default:              // hard clip, padding: consumes neither
        break;
    }
  }

  return found;
}

uint32_t alignment_wrapper::reference_start_0(uint32_t min_qual) const
{
  if (!min_qual) return _a->core.pos;
  uint32_t first, last;
  if (!confident_reference_bounds_0(min_qual, first, last)) return UNDEFINED_UINT32;
  return first;
}
  
double alignment_wrapper::stranded_mean_base_quality_1(uint32_t start_1, uint32_t end_1) const
{
  const uint32_t len = read_length();
  if ((start_1 < 1) || (end_1 > len) || (start_1 > end_1)) return 0.0;
  uint64_t sum = 0;
  for (uint32_t p = start_1; p <= end_1; p++) {
    // stored orientation is reversed for a read aligned to the bottom strand
    sum += read_base_quality_0(reversed() ? (len - p) : (p - 1));
  }
  return static_cast<double>(sum) / static_cast<double>(end_1 - start_1 + 1);
}

bool alignment_wrapper::stranded_confident_bounds_1(uint32_t min_qual, uint32_t& first_1, uint32_t& last_1) const
{
  const uint32_t len = read_length();
  bool found = false;
  for (uint32_t p = 1; p <= len; p++) {
    if (read_base_quality_0(reversed() ? (len - p) : (p - 1)) > min_qual) {
      if (!found) { first_1 = p; found = true; }
      last_1 = p;
    }
  }
  return found;
}

void alignment_wrapper::side_mean_base_qualities_1(uint32_t left_end_1, uint32_t right_start_1,
                                                   double& left_mean, uint32_t& left_bases,
                                                   double& right_mean, uint32_t& right_bases,
                                                   uint32_t& five_prime_bases) const
{
  uint32_t left_last_read_pos = 0, right_first_read_pos = 0;   // 0-based into the stored read
  uint32_t* cigar = bam_get_cigar(_a);
  uint32_t ref_pos_1 = _a->core.pos + 1;
  uint32_t read_pos = 0;             // 0-based into the stored read (soft clips included)
  uint64_t left_sum = 0, right_sum = 0;
  left_bases = 0; right_bases = 0;

  for (uint32_t i = 0; i < _a->core.n_cigar; i++) {
    uint32_t op = cigar[i] & BAM_CIGAR_MASK;
    uint32_t len = cigar[i] >> BAM_CIGAR_SHIFT;

    switch (op) {
      case BAM_CMATCH:
      case BAM_CEQUAL:
      case BAM_CDIFF:
        for (uint32_t j = 0; j < len; j++, read_pos++, ref_pos_1++) {
          if (ref_pos_1 <= left_end_1) { left_sum += read_base_quality_0(read_pos); left_bases++; left_last_read_pos = read_pos; }
          else if (ref_pos_1 >= right_start_1) {
            if (!right_bases) right_first_read_pos = read_pos;
            right_sum += read_base_quality_0(read_pos); right_bases++;
          }
        }
        break;

      case BAM_CINS:
      case BAM_CSOFT_CLIP:
        read_pos += len;
        break;

      case BAM_CDEL:
      case BAM_CREF_SKIP:
        ref_pos_1 += len;
        break;

      default:
        break;
    }
  }

  left_mean = left_bases ? static_cast<double>(left_sum) / left_bases : 0.0;
  right_mean = right_bases ? static_cast<double>(right_sum) / right_bases : 0.0;

  // The stored read is reverse-complemented when it aligns to the bottom strand, so there the
  // read's 5' part is the stored RIGHT part.
  five_prime_bases = 0;
  if (left_bases && right_bases)
    five_prime_bases = reversed() ? (read_length() - right_first_read_pos) : (left_last_read_pos + 1);
}

uint32_t alignment_wrapper::reference_start_1(uint32_t min_qual) const
{
  uint32_t start = reference_start_0(min_qual);
  if (start != UNDEFINED_UINT32) start++;
  return start;
}

uint32_t alignment_wrapper::reference_end_0(uint32_t min_qual) const
{
  if (!min_qual) return bam_endpos(_a) - 1;
  uint32_t first, last;
  if (!confident_reference_bounds_0(min_qual, first, last)) return UNDEFINED_UINT32;
  return last;
}

uint32_t alignment_wrapper::reference_end_1(uint32_t min_qual) const
{
  uint32_t end = reference_end_0(min_qual);
  if (end != UNDEFINED_UINT32) end++;
  return end;
}

uint32_t alignment_wrapper::base_repeat_0(uint32_t q_pos_0) const {

  uint8_t this_base_bam = read_base_bam_0(q_pos_0);
  uint32_t base_repeat = 0;
  if (!reversed()) {
    while ( q_pos_0 < query_end_0()) {
      q_pos_0++;
      if (this_base_bam != read_base_bam_0(q_pos_0)) break;
      base_repeat++;
    }  
  } else {
    while (q_pos_0 > 0) {
      q_pos_0--;
      if (this_base_bam != read_base_bam_0(q_pos_0)) break;
      base_repeat++;
    }    
  }
  
  return base_repeat;
}
  
void alignment_wrapper::num_matches_from_end(const cReferenceSequences& ref_seq_info, bool dir, int32_t overlap, int32_t& qry_mismatch_pos, int32_t& ref_mismatch_pos)
{
  bool verbose = false;
  
  // Read
  // start, end, length  of the matching sequence (in top strand coordinates)
  uint32_t q_start, q_end;
  this->query_bounds_1(q_start, q_end);
  uint32_t q_length = q_end - q_start + 1;
  
  bool reversed = this->reversed();
  
  // sequence of the matching part of the query (top genomic strand)
  string q_str = read_char_sequence().substr(q_start - 1, q_length);
  
  // Reference
  // start, end, length of match in reference
  uint32_t r_start, r_end;
  this->reference_bounds_1(r_start, r_end);
  uint32_t r_length = r_end - r_start + 1;
  
  // sequence of match in reference (top genomic strand)
  string r_str = ref_seq_info.get_sequence_1(this->reference_target_id(), r_start, r_end);
  
  if (verbose)
  {
    cout << "====> Num Matches from End" << endl;
    cout << this->read_name() << endl;
    cout << "direction: " << dir << endl;
    cout << "Read sequence: " << this->read_char_sequence() << endl;
    cout << "Read Match coords: " << q_start << "-" << q_end << " " << reversed << endl;
    cout << "Read Match sequence: " << q_str << endl;
    cout << "Reference Match coords: " << r_start << "-" << r_end << endl;
    cout << "Reference Match sequence: " << r_str << endl;
  }
  
  if (reversed) dir = !dir;
  if (!dir)
  {
    q_str = reverse_string(q_str);
    r_str = reverse_string(r_str);
  }
  
  // Get the cigar array (reverse if direction is reversed)
  vector<pair<char,uint16_t> > cigar_pair_array = this->cigar_pair_char_op_array();
  if (!dir) reverse(cigar_pair_array.begin(), cigar_pair_array.end());

  char op_0 = cigar_pair_array.front().first;
  char op_last = cigar_pair_array.back().first;
  
  //remove soft padding
  if (op_0 == 'S') {
    cigar_pair_array.erase(cigar_pair_array.begin());
  }
  if (op_last == 'S') {
    cigar_pair_array.erase(cigar_pair_array.end()-1);
  }
  
  qry_mismatch_pos = -1;  // 1-indexed
  ref_mismatch_pos = -1;  // 1-indexed
  
  bool last_encountered_indel = false;
  uint32_t positive_overlap = (overlap > 0) ? static_cast<uint32_t>(overlap) : 0;
  uint32_t r_pos = 0; // 1-indexed
  uint32_t q_pos = 0; // 1-indexed
  uint32_t len_0 = cigar_pair_array.front().second;
  while ((q_pos < positive_overlap) && (r_pos < r_length) && (q_pos < q_length))
  {
    // get rid of previous items...
    if (len_0 == 0) cigar_pair_array.erase(cigar_pair_array.begin());
    
    // subtract one from the length
    len_0 = cigar_pair_array.front().second;
    len_0--;
    cigar_pair_array.front().second = len_0;
    
    // handle indels
    op_0 = cigar_pair_array.front().first;
    if (op_0 == 'I')
    {
      last_encountered_indel = true;
      q_pos++;
      ref_mismatch_pos = r_pos;
      qry_mismatch_pos = q_pos;
    }
    else if (op_0 == 'D')
    {
      last_encountered_indel = true;
      r_pos++;
      ref_mismatch_pos = r_pos;
      qry_mismatch_pos = q_pos;
    }
    else
    {
      r_pos++;
      q_pos++;
      if (q_str[q_pos-1] != r_str[r_pos-1])
      {
        last_encountered_indel = false;
        ref_mismatch_pos = r_pos;
        qry_mismatch_pos = q_pos;
      }

    }
    
    if (verbose)
      cout << r_pos << " " << r_str[r_pos-1] << " " << q_pos << " " << q_str[q_pos-1] << endl;
  }
  
  if (verbose)
  {
    if (qry_mismatch_pos >= 0)
      cout << "Query Mismatch At = " << qry_mismatch_pos << " Reference Mismatch At = " << ref_mismatch_pos << endl;
  }
  
  // Go back and add exact matches, which may extend after correcting for an indel!
  // @JEB - 2013-10-12 - this code is not perfect: 
  //  (1) It will not let the new match give any more than the current overlap
  //  (2) It will not correct for indels that are outside of the current overlap
  if (last_encountered_indel) {
    if (verbose)
      cout << "Indel re-correction of overlap" << endl;
    
    r_pos = ref_mismatch_pos;
    q_pos = qry_mismatch_pos;  
      
    while ((r_pos != 0) && (q_pos != 0))
    {
      if (verbose)
        cout << r_pos << " " << r_str[r_pos-1] << " " << q_pos << " " << q_str[q_pos-1] << endl;

      if ( r_str[r_pos-1] != q_str[q_pos-1] ) break;
       
      qry_mismatch_pos--;
      ref_mismatch_pos--;   
      
      r_pos--;
      q_pos--;
    }
  }
  
  if (verbose)
  {
    if (qry_mismatch_pos >= 0)
      cout << "Query Mismatch At = " << qry_mismatch_pos << " Reference Mismatch At = " << ref_mismatch_pos << " | Overlap = " << overlap << endl;
    cout << "<====" << endl;
  }
}
  
/*! Build a BAM header from a FASTA index file.
 *  Replaces the deprecated sam_header_read2() function removed in modern htslib.
 *  Accepts either the FASTA file itself or the .fai index path.
 */
void read_group_index_map::build(bam_hdr_t* hdr) {
  m_ids.clear();
  m_libraries.clear();
  if (hdr == NULL) return;

  int n = sam_hdr_count_lines(hdr, "RG");
  if (n <= 0) return;   // -1 on error, 0 for a header with no read groups

  kstring_t ks = KS_INITIALIZE;
  for (int i = 0; i < n; i++) {
    const char* id = sam_hdr_line_name(hdr, "RG", i);
    if (id == NULL) continue;   // an @RG with no ID cannot be referred to by any record
    m_ids.push_back(id);

    ks.l = 0;
    m_libraries.push_back((sam_hdr_find_tag_pos(hdr, "RG", i, "LB", &ks) == 0) ? string(ks.s) : string());
  }
  ks_free(&ks);
}

read_file_partition make_read_file_partition(const read_group_index_map& rg_map,
                                             const cReadFileSets& read_file_sets)
{
  read_file_partition p;
  if (read_file_sets.empty()) return p;

  // Flat index of the first read file of each SET, in the order base_names()/flat_files() use.
  vector<uint32_t> set_base;
  vector<uint32_t> set_count;
  uint32_t on_flat_index = 0;
  for (cReadFileSets::const_iterator it = read_file_sets.begin(); it != read_file_sets.end(); it++) {
    set_base.push_back(on_flat_index);
    set_count.push_back(static_cast<uint32_t>(it->m_files.size()));
    on_flat_index += static_cast<uint32_t>(it->m_files.size());
  }

  for (size_t g = 0; g < rg_map.size(); g++) {
    // @RG LB is the set's base name. Matching on it (rather than on the group's position) keeps a
    // re-opened BAM correct even if its header lists groups in another order.
    size_t match = 0;
    bool found = false;
    const string& lb = rg_map.library(static_cast<uint32_t>(g));
    if (!lb.empty()) {
      for (size_t s = 0; s < read_file_sets.size(); s++) {
        if (read_file_sets[s].m_base_name == lb) { match = s; found = true; break; }
      }
    }
    // No LB, or an LB naming nothing we know about: assume the header lists groups in set order.
    if (!found) { match = g; found = (g < set_base.size()); }

    if (found && (match < set_base.size())) {
      p.base.push_back(set_base[match]);
      p.count.push_back(set_count[match]);
    } else {
      p.base.push_back(0);
      p.count.push_back(1);
    }
  }

  return p;
}

bam_hdr_t* make_bam_header_from_faidx(const string& fasta_file_name, const cReadGroupList& read_groups, const string& pg_line) {
  // Strip .fai suffix to get base FASTA path for fai_load
  string fasta = fasta_file_name;
  if (fasta.size() > 4 && fasta.substr(fasta.size() - 4) == ".fai")
    fasta = fasta.substr(0, fasta.size() - 4);

  faidx_t *fai(NULL);
  if (file_exists(fasta.c_str())) {
    fai = fai_load(fasta.c_str());
  }

  // There is an instance where we call this with a non-existent FASTA file and
  // it should not throw an error in resolve_alignments
  string hdr_text = "@HD\tVN:1.6\tSO:unsorted\n";
  if (fai) {
    int n = faidx_nseq(fai);
    for (int i = 0; i < n; i++) {
      const char *name = faidx_iseq(fai, i);
      int len = faidx_seq_len(fai, name);  // faidx_seq_len returns int (portable across htslib versions)
      hdr_text += string("@SQ\tSN:") + name + "\tLN:" + to_string(len) + "\n";
    }
    fai_destroy(fai);
  }

  // @RG after @SQ, per the SAM spec's header line ordering.
  for (cReadGroupList::const_iterator it = read_groups.begin(); it != read_groups.end(); it++) {
    hdr_text += "@RG\tID:" + it->id;
    if (!it->library.empty())     hdr_text += "\tLB:" + it->library;
    if (!it->sample.empty())      hdr_text += "\tSM:" + it->sample;
    if (!it->description.empty()) hdr_text += "\tDS:" + it->description;
    if (!it->platform.empty())    hdr_text += "\tPL:" + it->platform;
    hdr_text += "\n";
  }

  // @PG last, per the SAM spec's header line ordering. Already a complete line with its own
  // terminating newline (Settings::bam_pg_header_line); empty when the caller has no run to name.
  hdr_text += pg_line;

  bam_hdr_t *hdr = sam_hdr_parse(hdr_text.size(), hdr_text.c_str());
  ASSERT(hdr, "Could not parse BAM header from FASTA index: " + fasta);
  return hdr;
}

bam_file::bam_file(const string& bam_file_name, const string& fasta_file_name, ios_base::openmode mode,
                   const cReadGroupList& read_groups, const string& pg_line)
: bam_header(NULL), m_bam_file(NULL)
{
  if (mode == ios_base::in)
  {
    open_read(bam_file_name, fasta_file_name);
  }
  else
  {
    open_write(bam_file_name, fasta_file_name, read_groups, pg_line);
  }
}

bool sam_file_constant_base_quality(const string& file_name, uint8_t& quality)
{
  samFile* in = hts_open(file_name.c_str(), "r");
  ASSERT(in, "Could not open SAM/BAM file: " + file_name);
  sam_hdr_t* header = sam_hdr_read(in);
  ASSERT(header, "Could not read header of SAM/BAM file: " + file_name);
  bam1_t* b = bam_init1();

  bool seen_base = false;
  bool constant = true;
  int ret;
  // Records without a sequence (a secondary alignment's SEQ of '*') have no qualities to compare
  while (constant && ((ret = sam_read1(in, header, b)) >= 0)) {
    const uint8_t* q = bam_get_qual(b);
    for (int32_t i = 0; i < b->core.l_qseq; i++) {
      if (!seen_base) {
        quality = q[i];
        seen_base = true;
      } else if (q[i] != quality) {
        constant = false;
        break;
      }
    }
  }
  ASSERT(!constant || (ret == -1), "Error reading SAM/BAM file: " + file_name);

  bam_destroy1(b);
  sam_hdr_destroy(header);
  hts_close(in);
  return constant && seen_base;
}

void sam_file_detect_read_type(const string& file_name, string& read_type, string& read_type_source)
{
  samFile* in = hts_open(file_name.c_str(), "r");
  ASSERT(in, "Could not open SAM/BAM file: " + file_name);
  sam_hdr_t* header = sam_hdr_read(in);
  ASSERT(header, "Could not read header of SAM/BAM file: " + file_name);
  bam1_t* b = bam_init1();

  cReadTypeDetector detector;
  string qualities;
  while ((detector.num_reads() < kReadTypeSampleReads) && (sam_read1(in, header, b) >= 0)) {
    // One record per read, and the whole read: a secondary or supplementary record repeats a
    // read and may be hard-clipped
    if (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
    if (b->core.l_qseq == 0) continue;

    const uint8_t* q = bam_get_qual(b);
    qualities.clear();
    // A QUAL of '*' is stored as 0xff for every base: no qualities to judge by
    if (q[0] != kMissingBamBaseQuality) {
      qualities.resize(b->core.l_qseq);
      for (int32_t i = 0; i < b->core.l_qseq; i++) qualities[i] = static_cast<char>(min<uint32_t>(q[i], kMaxSangerBaseQuality) + 33);
    }
    detector.add(bam_get_qname(b), "", qualities, b->core.l_qseq);
  }

  bam_destroy1(b);
  sam_hdr_destroy(header);
  hts_close(in);

  detector.detect(33, read_type, read_type_source);
}

const char* const kIntermediateBAMWriteMode = "wb1";

// Capped: BGZF blocks are small, and past a few threads the caller, not the codec, is the limit.
static const int32_t kMaximumBAMIOThreads = 4;
// Process lifetime on purpose. Files attached to it are closed at many different points, and
// htslib requires the pool to outlive every one of them.
static htsThreadPool s_bam_io_thread_pool = {NULL, 0};

void set_bam_io_threads(int32_t num_processors)
{
  if (s_bam_io_thread_pool.pool || (num_processors <= 1)) return;
  s_bam_io_thread_pool.pool = hts_tpool_init(min(num_processors, kMaximumBAMIOThreads));
}

void use_bam_io_threads(htsFile* file)
{
  if (!file || !s_bam_io_thread_pool.pool) return;
  hts_set_opt(file, HTS_OPT_THREAD_POOL, &s_bam_io_thread_pool);
}

AsyncAlignmentWriterScope::AsyncAlignmentWriterScope(AsyncAlignmentWriter*& _slot, bam_file& tam, const SequenceTrimsList* trims_list,
                                                     const cReferenceSequences* ref_seq_info, bool shift_gaps, bool soft_clip_ends, bool enabled)
: slot(_slot)
{
  if (enabled && s_bam_io_thread_pool.pool) {   // i.e. -j above 1: see set_bam_io_threads()
    writer.reset(new AsyncAlignmentWriter(tam, trims_list, ref_seq_info, shift_gaps, soft_clip_ends));
    slot = writer.get();
  }
}

bam_file::~bam_file()
{
  if (m_bam_file) { hts_close(m_bam_file); m_bam_file=NULL; }
  if (bam_header) sam_hdr_destroy(bam_header);
}

void bam_file::open_read(const string& bam_file_name, const string& fasta_file_name)
{
  string faidx_file_name(fasta_file_name);
  faidx_file_name += ".fai";

  // Alternately, we could automatically generate the index.
  ASSERT(file_exists(faidx_file_name.c_str()), "FAI file for FASTA file does not exist: " + faidx_file_name
         + "\nTry running the command:\nsamtools faidx " + fasta_file_name);

  m_bam_file = hts_open(bam_file_name.c_str(), "rb");
  ASSERT(m_bam_file, "Could not open bam file: " + bam_file_name);
  use_bam_io_threads(m_bam_file);

  bam_header = sam_hdr_read(m_bam_file);
  m_read_groups.build(bam_header);
}

void bam_file::open_write(const string& bam_file_name, const string& fasta_file_name,
                          const cReadGroupList& read_groups, const string& pg_line)
{
  m_bam_file = hts_open(bam_file_name.c_str(), kIntermediateBAMWriteMode);
  ASSERT(m_bam_file, "Could not open bam file: " + bam_file_name);
  use_bam_io_threads(m_bam_file);
  bam_header = make_bam_header_from_faidx(fasta_file_name, read_groups, pg_line);
  (void) sam_hdr_write(m_bam_file, bam_header);
  // Built from the parsed header rather than from read_groups, so a written RG:Z: value is always
  // an ID that actually appears in this file's header.
  m_read_groups.build(bam_header);
}

bool bam_file::read_alignments(alignment_list& alignments, bool paired)
{
  (void)paired;
  alignments.clear();
  
  string last_read_name = "";
  if (m_last_alignment.get() != NULL)
  {
    last_read_name = m_last_alignment->read_name();
    alignments.push_back(m_last_alignment);
    m_last_alignment = counted_ptr<bam_alignment>(NULL);
  }
  
  while (true)
  {
    bam_alignment* this_alignment_bam = new bam_alignment();
    
    counted_ptr<bam_alignment> this_alignment(this_alignment_bam);
    
    int32_t bytes = sam_read1(m_bam_file, bam_header, this_alignment_bam);
    if (bytes < 0) {
      // End of file. m_last_alignment still names the last record handed out, which is already in
      // the list being returned. It has to be let go of here: left set, the NEXT call returned
      // that record again as a list of its own, so every caller that loops until this returns
      // false saw the last alignment of a file twice, as if it were one more read. (It would also
      // leave this reader sharing a record with a list its caller may pass to another thread.)
      m_last_alignment = counted_ptr<bam_alignment>(NULL);
      break;
    }
    
    m_last_alignment = this_alignment;
    
    string read_name = this_alignment->read_name();
    
    if (last_read_name.size() == 0)
    {
      last_read_name = read_name;
    }
    else
    {
      if (read_name != last_read_name) break; 
    }
    alignments.push_back(this_alignment);
  }
  return (!alignments.empty());
}

bool soft_clip_alignment_ends(
                              vector<pair<char,uint16_t> >& cigar_list,
                              uint32_t& reference_start_1,
                              const string& read_seq_top_strand,
                              const cReferenceSequences& ref_seq_info,
                              const string& seq_id,
                              bool protect_left,
                              bool protect_right,
                              uint32_t left_trim_reads,
                              uint32_t right_trim_reads
                              )
{
  // Minimum fraction of a chewed-back terminal run that must be mismatches for it to be
  // soft-clipped. Tunable; higher = more conservative (clips only denser mismatch runs).
  // At 0.33 the walk always examines (at least) the first 3 non-trimmed bases at each end.
  const double kMinEndMismatchFraction = 0.33;

  if (cigar_list.empty()) return false;

  // An end already carrying a soft-clip is left alone (this also protects the junction/middle
  // side of -M1/-M2 split reads, which always carries padding 'S').
  if (cigar_list.front().first == 'S') protect_left = true;
  if (cigar_list.back().first == 'S') protect_right = true;
  if (protect_left && protect_right) return false;

  // Reference span (M/D consume reference) needed to fetch the aligned reference region.
  uint32_t ref_span = 0;
  for (size_t i = 0; i < cigar_list.size(); i++) {
    char op = cigar_list[i].first;
    if (op == 'M' || op == 'D' || op == 'N' || op == '=' || op == 'X') ref_span += cigar_list[i].second;
  }
  if (ref_span == 0) return false;
  const string ref_seq = ref_seq_info[seq_id].get_sequence_1(reference_start_1, reference_start_1 + ref_span - 1);

  // Expand the (non-soft-clip) core of the CIGAR into per-column records. Each column advances
  // the read and/or the reference and is flagged as a mismatch (a substituted M base, or any
  // inserted/deleted base -- each indel base counts as one mismatch column).
  struct Col { char op; bool mismatch; bool read_adv; bool ref_adv; uint32_t read_pos; };
  vector<Col> cols;
  uint32_t read_i = 0; // 0-based into read_seq_top_strand
  uint32_t ref_i = 0;  // 0-based into ref_seq
  for (size_t c = 0; c < cigar_list.size(); c++) {
    char op = cigar_list[c].first;
    uint16_t n = cigar_list[c].second;
    if (op == 'S' || op == 'H') { if (op == 'S') read_i += n; continue; }
    for (uint16_t k = 0; k < n; k++) {
      Col col; col.op = op; col.read_pos = read_i; // read base this column consumes (D: boundary)
      if (op == 'I') {
        col.mismatch = true;  col.read_adv = true;  col.ref_adv = false; read_i++;
      } else if (op == 'D' || op == 'N') {
        col.mismatch = true;  col.read_adv = false; col.ref_adv = true;  ref_i++;
      } else { // M / = / X
        bool differs = (op == 'X') ? true
                     : (op == '=') ? false
                     : (read_seq_top_strand[read_i] != ref_seq[ref_i]);
        col.mismatch = differs; col.read_adv = true; col.ref_adv = true; read_i++; ref_i++;
      }
      cols.push_back(col);
    }
  }
  if (cols.empty()) return false;

  // Walk inward from one end, returning how many columns to chew back into a soft-clip.
  // A base within the pre-clip trimmed tip that merely *matches* the reference is "unknown" -- in a
  // low-complexity / indel-adjacent region a match does not prove correct alignment -- so it is
  // skipped (counts toward neither the examined total n nor the mismatch total m), though a clip may
  // still extend physically through it. A trimmed base that *mismatches* is a real mismatch and
  // counts normally. Examine the next counted column only if a mismatch there could keep the
  // mismatch fraction >= threshold ((m+1)/(n+1) >= T); record the deepest mismatch whose fraction
  // (m/n) is >= T -- returned as a physical column depth.
  struct Walk {
    static uint32_t clip_columns(const vector<Col>& cols, bool from_left, double T,
                                 uint32_t trim_reads, uint32_t read_length) {
      uint32_t n = 0, m = 0, clip = 0;
      for (uint32_t p = 1; p <= cols.size(); p++) {
        size_t idx = from_left ? (p - 1) : (cols.size() - p);
        bool trimmed = from_left ? (cols[idx].read_pos < trim_reads)
                                 : (cols[idx].read_pos + trim_reads >= read_length);
        if (trimmed && !cols[idx].mismatch) continue; // trimmed match = unknown; clip may pass through
        if (static_cast<double>(m + 1) < T * (n + 1)) break; // even a mismatch here can't reach T
        n++;
        if (cols[idx].mismatch) {
          m++;
          if (static_cast<double>(m) >= T * n) clip = p;
        }
      }
      return clip;
    }
  };

  const uint32_t read_length = static_cast<uint32_t>(read_seq_top_strand.size());
  uint32_t left_clip = protect_left  ? 0 : Walk::clip_columns(cols, true,  kMinEndMismatchFraction, left_trim_reads, read_length);
  uint32_t right_clip = protect_right ? 0 : Walk::clip_columns(cols, false, kMinEndMismatchFraction, right_trim_reads, read_length);

  // A soft-clip must not be left adjacent to a deletion (leading/trailing 'D' is invalid), so
  // absorb any deletion columns exposed at the new boundary into the clip.
  while (left_clip > 0 && left_clip < cols.size() && cols[left_clip].op == 'D') left_clip++;
  while (right_clip > 0 && right_clip < cols.size() && cols[cols.size() - 1 - right_clip].op == 'D') right_clip++;

  if (left_clip == 0 && right_clip == 0) return false;

  // Degenerate case: the two clips would consume the whole alignment -- leave it unchanged.
  if (left_clip + right_clip >= cols.size()) return false;

  // Tally read/reference bases removed at each end.
  uint32_t lead_S = (cigar_list.front().first == 'S') ? cigar_list.front().second : 0;
  uint32_t trail_S = (cigar_list.back().first == 'S') ? cigar_list.back().second : 0;
  uint32_t left_read = 0, left_ref = 0, right_read = 0, right_ref = 0;
  for (uint32_t j = 0; j < left_clip; j++) { if (cols[j].read_adv) left_read++; if (cols[j].ref_adv) left_ref++; }
  for (uint32_t j = 0; j < right_clip; j++) { size_t idx = cols.size() - 1 - j; if (cols[idx].read_adv) right_read++; if (cols[idx].ref_adv) right_ref++; }

  // Rebuild the CIGAR: soft-clip + surviving middle columns (run-length encoded) + soft-clip.
  vector<pair<char,uint16_t> > out;
  uint32_t new_lead_S = lead_S + left_read;
  uint32_t new_trail_S = trail_S + right_read;
  if (new_lead_S > 0) out.push_back(make_pair('S', static_cast<uint16_t>(new_lead_S)));
  for (uint32_t j = left_clip; j < cols.size() - right_clip; j++) {
    char op = cols[j].op;
    if (!out.empty() && out.back().first == op && op != 'S') out.back().second += 1;
    else out.push_back(make_pair(op, static_cast<uint16_t>(1)));
  }
  if (new_trail_S > 0) out.push_back(make_pair('S', static_cast<uint16_t>(new_trail_S)));

  cigar_list = out;
  reference_start_1 += left_ref; // clipping the left end shifts the alignment start rightward
  return true;
}

void bam_file::write_alignments(
                                const read_group_ref& rg,
                                const alignment_list& alignments,
                                const SequenceTrimsList* trims_list,
                                const cReferenceSequences* ref_seq_info_ptr,
                                bool shift_gaps,
                                bool soft_clip_ends,
                                uint32_t extra_placements
                                )
{

  uint32_t i=-1;
  for (alignment_list::const_iterator it=alignments.begin(); it != alignments.end(); it++) {

    i++;
    bam_alignment& a = *(it->get());

    // --- CIGAR + POS (done first so a soft-clipped alignment's new coordinates are available
    //     when we (re)compute the XL/XR trims below) ---
    string cigar_string;
    uint32_t reference_start_1 = a.reference_start_1();
    bool soft_clip_path = false;             // took the soft-clip branch (recompute trims below)
    vector<pair<char,uint16_t> > cigar_pair; // populated only on the soft-clip path
    string read_seq;                         // full top-strand read, populated on the soft-clip path

    if (soft_clip_ends && ref_seq_info_ptr) {
      soft_clip_path = true;
      // Gap-shift (matching shifted_cigar_string) then chew back mis-mapped ends into soft-clips.
      cigar_pair = a.cigar_pair_char_op_array();
      read_seq = a.read_char_sequence();
      if (shift_gaps) {
        const string ref_region = (*ref_seq_info_ptr)[a.reference_target_id()].get_sequence_1(a.reference_start_1(), a.reference_end_1());
        shift_indels_in_cigar_array(cigar_pair, ref_region, read_seq);
      }
      // Pre-clip tip trims fed to the "unknown-tip" heuristic: genomic-only (the read-based edge
      // trim is applied once, post-clip, in the trim block below).
      uint32_t ltr = 0, rtr = 0;
      if (trims_list != NULL) {
        uint32_t tid = a.reference_target_id();
        ltr = (*trims_list)[tid].left_trim_0(a.reference_start_0())  + a.query_start_0();
        rtr = (*trims_list)[tid].right_trim_0(a.reference_end_0())   + (a.read_length() - a.query_end_1());
      }
      soft_clip_alignment_ends(cigar_pair, reference_start_1, read_seq, *ref_seq_info_ptr,
                               bam_header->target_name[a.reference_target_id()], false, false,
                               ltr, rtr);
      cigar_string = alignment_wrapper::cigar_op_array_to_cigar_string(cigar_pair);
    } else if (ref_seq_info_ptr && shift_gaps) {
      cigar_string = shifted_cigar_string(a, *ref_seq_info_ptr);
    } else {
      cigar_string = a.cigar_string();
    }

    stringstream aux_tags_ss;

    uint32_t as;
    bool AS_found = a.aux_get_i("AS", as);
    ASSERT(AS_found, "Could not find required tag AS for alignment.");

    aux_tags_ss << "AS:i:" << as << "\t" << "X1:i:" << (alignments.size() + extra_placements) << read_group_aux_tag(rg);

    if (trims_list != NULL) {
      Trims trim;
      if (soft_clip_path) {
        // The read may have been chewed back to new coordinates and a larger soft-clip offset, so
        // (re)compute its trims here -- the single place the read-based edge trim is applied. This
        // mirrors get_alignment_trims(): max(genomic trim at the mapped end, read-edge trim of the
        // aligned sequence) + the bases lying outside the match (the soft-clip). Done on both sides
        // for every soft-clip-path read, whether or not anything was actually clipped.
        uint32_t tid = a.reference_target_id();
        uint32_t ref_span = 0;
        for (size_t c = 0; c < cigar_pair.size(); c++) {
          char op = cigar_pair[c].first;
          if (op=='M'||op=='D'||op=='N'||op=='='||op=='X') ref_span += cigar_pair[c].second;
        }
        uint32_t new_ref_start_0 = reference_start_1 - 1;
        uint32_t new_ref_end_0 = new_ref_start_0 + ref_span - 1;
        uint32_t lead_S = (cigar_pair.front().first == 'S') ? cigar_pair.front().second : 0;
        uint32_t trail_S = (cigar_pair.back().first == 'S') ? cigar_pair.back().second : 0;
        Trims et = edge_trims_for_sequence(read_seq.substr(lead_S, read_seq.size() - lead_S - trail_S));
        uint32_t gtL = (*trims_list)[tid].left_trim_0(new_ref_start_0);
        uint32_t gtR = (*trims_list)[tid].right_trim_0(new_ref_end_0);
        trim.L = max(gtL, static_cast<uint32_t>(et.L)) + lead_S;
        trim.R = max(gtR, static_cast<uint32_t>(et.R)) + trail_S;
      } else {
        trim = get_alignment_trims(a, *trims_list);
      }
      aux_tags_ss << "\t" << "XL:i:" << trim.L << "\t" << "XR:i:" << trim.R;
    }

    string xp;
    if (a.aux_get_Z("XP", xp)) {
      aux_tags_ss << "\t" << "XP:Z:" << xp;
    }

    // Own and competing hypothesis log-likelihoods, stamped during alignment resolution. Written
    // as signed (a log-likelihood is <= 0) and only propagated when present, so nothing changes for
    // reads that never had a competing alignment.
    uint32_t own_log_likelihood, other_log_likelihood;
    if (a.aux_get_i(kBreseqOwnHypothesisLogLikelihoodBAMTag, own_log_likelihood)) {
      aux_tags_ss << "\t" << kBreseqOwnHypothesisLogLikelihoodBAMTag << ":i:" << static_cast<int32_t>(own_log_likelihood);
    }
    if (a.aux_get_i(kBreseqOtherHypothesisLogLikelihoodBAMTag, other_log_likelihood)) {
      aux_tags_ss << "\t" << kBreseqOtherHypothesisLogLikelihoodBAMTag << ":i:" << static_cast<int32_t>(other_log_likelihood);
    }

    // "This read's mate produced no alignment at all", stamped by mark_mate_unmapped during
    // alignment resolution. This function rebuilds the aux field from scratch, so a tag not
    // re-emitted here never reaches reference.bam -- which is where MP reads it.
    uint32_t mate_no_alignment;
    if (a.aux_get_i(kBreseqMateNeverAlignedBAMTag, mate_no_alignment) && mate_no_alignment) {
      aux_tags_ss << "\t" << kBreseqMateNeverAlignedBAMTag << ":i:" << mate_no_alignment;   // 1, or 2 for an artifact mate
    }

    // "This pair's placement required a choice", stamped by mark_pair_info. Same rebuild caveat as
    // above; PD reads it. It cannot be reconstructed from X1 below, which is computed from the
    // alignments that SURVIVED downselection.
    uint32_t ambiguous_placement;
    if (a.aux_get_i(kBreseqAmbiguousPairPlacementBAMTag, ambiguous_placement) && ambiguous_placement) {
      aux_tags_ss << "\t" << kBreseqAmbiguousPairPlacementBAMTag << ":i:" << ambiguous_placement;   // 1, or 2: see the tag
    }
    // Which mate the placement choice was about: this read's own count, when it had several.
    uint32_t read_placements;
    if (a.aux_get_i(kBreseqReadPlacementCountBAMTag, read_placements) && (read_placements > 1)) {
      aux_tags_ss << "\t" << kBreseqReadPlacementCountBAMTag << ":i:" << read_placements;
    }

    string aux_tags = aux_tags_ss.str();

    string quality_score_string = a.read_base_quality_char_string();
    if (quality_score_string[0] == ' ') {
      quality_score_string = alignments.read_base_quality_char_string;
      if (alignments.read_base_quality_char_string_reversed ^ a.reversed())
        quality_score_string = reverse_string(quality_score_string);
    }
    ASSERT(quality_score_string.size() > 0, "Attempt to write read with no quality scores: " + a.read_name());

    vector<string> ll;
    ll.push_back(a.read_name());
    ll.push_back(to_string(apply_mate_flag(fix_flags(a.flag()), rg)));
    ll.push_back(bam_header->target_name[a.reference_target_id()]);
    ll.push_back(to_string(reference_start_1));
    // A read with more than one surviving placement gets MAPQ 0 -- the standard signal for
    // "this position is one of several equally good ones", and the only ambiguity cue a genome
    // browser shades on. bowtie2 runs in -k mode here, so its own MAPQ is 255 ("unavailable") on
    // the primary record and a low graded value on the 0x100 siblings that fix_flags() strips,
    // leaving the copies of one read contradicting each other. Keyed to alignments.size() so it
    // can never disagree with the X1 tag written above, which is what every breseq consumer reads.
    ll.push_back(to_string<uint32_t>((alignments.size() > 1) ? 0 : a.mapping_quality()));
    ll.push_back(cigar_string);

    if ((a.flag() & BAM_FPAIRED) == 0) {
      ll.push_back("*");
      ll.push_back("0");
      ll.push_back("0");
    } else if (a.mate_reference_target_id() == a.reference_target_id()) {
      ll.push_back("=");
      ll.push_back(to_string<int32_t>(a.mate_start_1()));
      ll.push_back(to_string<int32_t>(a.insert_size()));
    } else {
      ll.push_back(bam_header->target_name[a.mate_reference_target_id()]);
      ll.push_back(to_string<int32_t>(a.mate_start_1()));
      ll.push_back("0"); // TLEN is undefined when mates are on different reference sequences
    }

    ll.push_back(a.read_char_sequence());
    ll.push_back(quality_score_string);
    ll.push_back(aux_tags);

    {
      string sam_line = join(ll, "\t");
      kstring_t ks = KS_INITIALIZE;
      kputs(sam_line.c_str(), &ks);
      bam1_t* b = bam_init1();
      ASSERT(sam_parse1(&ks, bam_header, b) >= 0, "sam_parse1 failed: " + sam_line);
      ASSERT(sam_write1(m_bam_file, bam_header, b) >= 0, "sam_write1 failed");
      bam_destroy1(b);
      ks_free(&ks);
    }
  }
}

void bam_file::write_moved_alignment(
                                     const alignment_wrapper& a,
                                     const string& junction_reference_name,
                                     const read_group_ref& rg,
                                     const string& seq_id,
                                     int32_t reference_pos,
                                     int32_t reference_strand,
                                     int32_t reference_overlap,
                                     uint32_t junction_side,
                                     int32_t junction_flanking,
                                     int32_t junction_overlap,
                                     const alignment_list& alignments,
                                     const SequenceTrimsList* trims_list,
                                     const cReferenceSequences* ref_seq_info_ptr,
                                     bool shift_gaps
                                     )
{
	bool verbose = false;

	// Which strand of the read are we on? Controls whether CIGAR is reversed
	int8_t read_strand = ((junction_side == 1) ? -1 : +1) * reference_strand;

	uint32_t a_read_start, a_read_end;
	a.query_bounds_1(a_read_start, a_read_end);

	// Setup all of the original read information
	uint32_t q_length = a.read_length();

  vector<char> qual_scores;
  {
    string quality_score_string = a.read_base_quality_char_string();
    if (quality_score_string[0] == ' ') {
      quality_score_string = alignments.read_base_quality_char_string;
      if (alignments.read_base_quality_char_string_reversed ^ a.reversed())
        quality_score_string = reverse_string(quality_score_string);
    }
    ASSERT(quality_score_string.size() > 0, "Attempt to write read with no quality scores: " + a.read_name());

    for (uint32_t i = 0; i < q_length; i++)
    {
      qual_scores.push_back(quality_score_string[i]);
    }
  }

	string seq = a.read_char_sequence();

	vector<pair<char,uint16_t> > cigar_list = a.cigar_pair_char_op_array();

	// Remove soft padding from CIGAR (since it does not correspond to the
	// aligned positions we are dealing with. It is added back later.
	uint16_t left_padding = 0;
	uint16_t right_padding = 0;
	if (cigar_list[0].first == 'S')
	{
		left_padding = cigar_list.front().second;
		cigar_list.erase(cigar_list.begin());
	}
	if (cigar_list.back().first == 'S')
	{
		right_padding = cigar_list.back().second;
		cigar_list.pop_back();
	}

	// If we are operating on the opposite read strand,
	// Reverse complement sequence, reverse quals, and toggle strand bit (the bit is toggled where the
	// flag is written, below)
	if (read_strand == -1)
	{
		seq = reverse_complement(seq);
		reverse(qual_scores.begin(), qual_scores.end());
	}

	// this isn't allowed!
	assert(reference_overlap >= 0);

	// $junction_pos gives the position in the CJS
	// where we want to split the read and only count one side
	// For side 1, we go up to this coordinate
	// Side 2 begins after this coordinate
	uint32_t junction_pos = junction_flanking;
	if (junction_side == 1)
	{
		// Offset position to include additional sequence on this side
		junction_pos += reference_overlap;
	}
	else if (junction_side == 2)
	{
		// Offset past the common part of the alignment overlap:
		//   for negative values, this is a gap
		//   for positive values, this is the common sequence
		junction_pos += abs(junction_overlap);

		// Offset backwards for any REMAINING positive overlap.
		junction_pos -= reference_overlap;
	}

	////
	// split the CIGAR list into two halves and keep track of their length in the read
	///

	// We want to determine how much of the read matches on each side
	// of this position, use the CIGAR to correct for indels:
	// At the same time, split the CIGAR

	vector<pair<char,uint16_t> > side_1_cigar_list, side_2_cigar_list;

	uint32_t test_read_pos = a_read_start;
	uint32_t test_junction_pos = a.reference_start_1();

	// it's possible that due to overlap we are already past the position we want
	if (test_junction_pos > junction_pos)
	{
		test_junction_pos = junction_pos;
	}
	else
	{
		// Remove CIGAR operations until we have enough length for side 1
		while (cigar_list.size() > 0)
		{
			pair<char,uint16_t> c = cigar_list[0];
			cigar_list.erase(cigar_list.begin());
			uint8_t op = c.first;
			uint16_t n = c.second;
			if (op == 'I') //insertion in read relative to reference
			{
				test_read_pos += n;
			}
			else
			{
				// If we shot past the correct position, backtrack
				int32_t overshoot = test_junction_pos + n - junction_pos - 1;
				if (overshoot > 0)
				{
					// reduce $n so that overshoot is removed
					n -= overshoot;
					// push back the reduced match length onto the CIGAR
					// so that it can become part of the side 2 match
					pair<uint8_t,uint16_t> new_element(op, overshoot);
					cigar_list.insert(cigar_list.begin(), new_element);
				}
				// After $n may have been adjusted add it to both positions
				test_junction_pos += n;
				if (op != 'D') //if not deletion in read relative to reference
					test_read_pos += n;
			}

			pair<uint8_t,uint16_t> new_element(op, n);
			side_1_cigar_list.push_back(new_element);
			if (test_junction_pos > junction_pos) break;
		}
	}

	// Use the remaining CIGAR operations to construct side 2
  side_2_cigar_list = cigar_list;

	// Determine the matched length on each side of the junction
	//  In the read:
	int32_t total_read_match_length = a_read_end - a_read_start + 1;
	int32_t side_1_read_match_length = test_read_pos - a_read_start;
	int32_t side_2_read_match_length = total_read_match_length - side_1_read_match_length;
	int32_t read_match_length = (junction_side == 1) ? side_1_read_match_length : side_2_read_match_length;

	//  In the candidate junction:
	int32_t total_junction_match_length = a.reference_end_1() - a.reference_start_1() + 1;
	int32_t side_1_junction_match_length = test_junction_pos - a.reference_start_1();
	if (side_1_junction_match_length < 0) side_1_junction_match_length = 0;
	int32_t side_2_junction_match_length = total_junction_match_length - side_1_junction_match_length;

	int32_t junction_match_length = (junction_side == 1) ? side_1_junction_match_length : side_2_junction_match_length;

	// we could still be short of the junction, which means we will
	// have to offset the reference coordinate of this piece of the match
	// both of these compute positive numbers for how short we are
	int32_t short_of_junction;
	if (junction_side == 1)
	{
		short_of_junction =  junction_pos - (a.reference_start_1() + total_junction_match_length - 1);
		//we end short of the junction if < 0, so we have to offset the reference position by this
	}
	// or started matching after the junction
	else
	{
		short_of_junction =  a.reference_start_1() - junction_pos - 1;
	}
	if (short_of_junction < 0) short_of_junction = 0;

	// get the right side of the junction
	cigar_list = (junction_side == 1) ? side_1_cigar_list : side_2_cigar_list;

	// Shift homopolymer-length indels in this half's CIGAR as far right as the real genome
	// (seq_id, NOT the candidate junction sequence a is aligned to) allows -- same normalization
	// shifted_cigar_string() does for the resolved reference BAM, applied here before padding/
	// strand-reversal while cigar_list is still bam-native (real M/I/D content only, matching
	// the reference-forward slice below).
	if (ref_seq_info_ptr && shift_gaps && (junction_match_length > 0))
	{
		int32_t reference_match_start_for_shift = (reference_strand == 1) ? reference_pos + short_of_junction : reference_pos - (junction_match_length - 1) - short_of_junction;
		uint32_t read_start_for_shift = (junction_side == 1) ? a_read_start : (a_read_start + side_1_read_match_length);
		const string junction_side_ref_seq = (*ref_seq_info_ptr)[seq_id].get_sequence_1(reference_match_start_for_shift, reference_match_start_for_shift + junction_match_length - 1);
		const string junction_side_read_seq = a.read_char_sequence().substr(read_start_for_shift - 1, read_match_length);
		shift_indels_in_cigar_array(cigar_list, junction_side_ref_seq, junction_side_read_seq);
	}

	//additional padding on the end that is blocked
	if (junction_side == 2)
		left_padding += side_1_read_match_length;
	else
		right_padding += side_2_read_match_length;

  // It's possible that we will be putting soft padding up to an inserted or deleted base
  // in the cigar string on the end that we are padding from splitting the read - correct here
  // Example without correction: 438S1I43M1S (side 2 of match)
  if (cigar_list.size() >= 1) {
    if (junction_side == 2)
    {
      pair<char,uint16_t> c = cigar_list.front();
      char op = c.first;
      uint16_t n = c.second;
      if (op == 'I') {
        left_padding += n;
        cigar_list.erase(cigar_list.begin());
      }
    }
    else
    {
      pair<char,uint16_t> c = cigar_list.back();
      char op = c.first;
      uint16_t n = c.second;
      if (op == 'I') {
        right_padding += n;
        cigar_list.pop_back();
      }
    }
  }

  // Add the padding to the cigar list
	if (left_padding > 0)
	{
		pair<char,uint16_t> new_element = make_pair('S', left_padding);
		cigar_list.insert(cigar_list.begin(), new_element);
  }
	if (right_padding > 0)
	{
		pair<char,uint16_t> new_element = make_pair('S', right_padding);
		cigar_list.push_back(new_element);
	}

	if (read_strand == -1)
		reverse(cigar_list.begin(), cigar_list.end());

	// Determine the reference coordinate we will write out for this junction side match.
	// Recall:
	//  strand == 1 means this is the lowest coordinate of that junction side sequence
	//  strand == 0 means this is the highest coordinate
	int32_t reference_match_start = (reference_strand == 1) ? reference_pos + short_of_junction : reference_pos - (junction_match_length - 1) - short_of_junction;

	// Chew back mis-mapped bases at the OUTER end of this split read into soft-clipping, the
	// same as regular reference alignments. The junction (split) side is the middle of the
	// original read across the junction and must never be clipped; protect it explicitly (it
	// also always carries padding 'S', which soft_clip_alignment_ends() leaves alone anyway).
	if (ref_seq_info_ptr) {
		bool junction_on_left = ((junction_side == 2) == (read_strand == 1));
		// Pre-clip trim on the outer (non-junction) end -- its trimmed tip bases are "unknown" to
		// the end-clipping heuristic. The junction side is protected, so its trim value is unused.
		uint32_t left_trim = 0, right_trim = 0;
		if ((trims_list != NULL) && (reference_match_start >= 1)) {
			uint32_t tid = ref_seq_info_ptr->seq_id_to_index(seq_id);
			uint32_t seq_len = ref_seq_info_ptr->get_sequence_length(seq_id);
			uint32_t pre_ref_span = 0;
			for (size_t c = 0; c < cigar_list.size(); c++) {
				char op = cigar_list[c].first;
				if (op=='M'||op=='D'||op=='N'||op=='='||op=='X') pre_ref_span += cigar_list[c].second;
			}
			uint32_t pre_start_0 = static_cast<uint32_t>(reference_match_start) - 1;
			uint32_t pre_end_0 = pre_start_0 + pre_ref_span - 1;
			// This runs before the all-soft-padded early return, so a degenerate side can have
			// out-of-range (e.g. circular-wrapped) coordinates; fall back to 0 (unused) trim then.
			if (!junction_on_left && pre_start_0 < seq_len) left_trim  = (*trims_list)[tid].left_trim_0(pre_start_0);
			if ( junction_on_left && pre_end_0  < seq_len) right_trim = (*trims_list)[tid].right_trim_0(pre_end_0);
		}
		uint32_t rms = static_cast<uint32_t>(reference_match_start);
		soft_clip_alignment_ends(cigar_list, rms, seq, *ref_seq_info_ptr, seq_id,
		                         /*protect_left=*/junction_on_left, /*protect_right=*/!junction_on_left,
		                         left_trim, right_trim);
		reference_match_start = static_cast<int32_t>(rms);
	}

	////
	//// Convert the CIGAR list back to a CIGAR string
	////
	//// at the same time check to make sure the length
	//// is correct and that there are no negative nums
	stringstream cigar_string_ss;
	uint32_t cigar_length = 0;
  bool all_soft_padded = true;
	for (uint32_t i = 0; i < cigar_list.size(); i++) //CIGAR
	{
		char op = cigar_list[i].first;
		uint32_t len = static_cast<uint32_t>(cigar_list[i].second);

		assert(len > 0);
		cigar_string_ss << len << op;
		if (op != 'D') cigar_length += len;
    if (op != 'S') all_soft_padded = false;
	}
	string cigar_string = cigar_string_ss.str();

  ////
  //// Don't write if this side turns out to be all soft-padded!  Issue #146
  ////
  if (all_soft_padded) return;

	////
	//// Assemble the quality score string
	////
	stringstream quality_score_ss;
	for (uint32_t i = 0; i < qual_scores.size(); i++)
  {
		quality_score_ss << static_cast<char>(qual_scores[i]);
	}
	string quality_score_string = quality_score_ss.str();

	////
	//// Setup custom aux tags
	////

	stringstream aux_tags_ss;

  uint32_t as;
  bool AS_found = a.aux_get_i("AS", as);
  ASSERT(AS_found, "Could not find required tag AS for alignment.");

	aux_tags_ss << "AS:i:" << as << "\t" << "X1:i:" << 1 << read_group_aux_tag(rg);

	//this flag indicates this is a junction match and which side of the match is in the middle of the read across the junction
	int32_t within_side = (reference_strand == 1) ? junction_side : (junction_side + 1) % 2;
	aux_tags_ss << "\t" << "XJ:i:" << within_side;

	// Hypothesis log-likelihoods, as in write_alignments(). Carried through so a split read placed
	// back on the reference is not silently missing the tags its whole-read siblings carry. The
	// values still describe the whole read under each hypothesis -- re-expressing one alignment in
	// reference coordinates does not change how likely the read was under it -- so they are copied
	// rather than recomputed from the rewritten CIGAR.
	uint32_t own_log_likelihood, other_log_likelihood;
	if (a.aux_get_i(kBreseqOwnHypothesisLogLikelihoodBAMTag, own_log_likelihood)) {
		aux_tags_ss << "\t" << kBreseqOwnHypothesisLogLikelihoodBAMTag << ":i:" << static_cast<int32_t>(own_log_likelihood);
	}
	if (a.aux_get_i(kBreseqOtherHypothesisLogLikelihoodBAMTag, other_log_likelihood)) {
		aux_tags_ss << "\t" << kBreseqOtherHypothesisLogLikelihoodBAMTag << ":i:" << static_cast<int32_t>(other_log_likelihood);
	}

	// XL/XR trims for this split read. The junction (middle-of-read) side is never trimmed --
	// it is a trustworthy boundary, not a read end -- so it gets 0. The outer genomic side is
	// max(genomic trim at this read's final post-soft-clip coordinate, read-edge trim of the
	// aligned sequence) + soft-clip offset, exactly as write_alignments() does for a whole read.
	if ((trims_list != NULL) && (ref_seq_info_ptr != NULL) && (reference_match_start >= 1))
	{
		bool junction_on_left = ((junction_side == 2) == (read_strand == 1));
		uint32_t tid = ref_seq_info_ptr->seq_id_to_index(seq_id);
		uint32_t ref_span = 0;
		for (size_t c = 0; c < cigar_list.size(); c++) {
			char op = cigar_list[c].first;
			if (op=='M'||op=='D'||op=='N'||op=='='||op=='X') ref_span += cigar_list[c].second;
		}
		uint32_t new_ref_start_0 = static_cast<uint32_t>(reference_match_start) - 1;
		uint32_t new_ref_end_0 = new_ref_start_0 + ref_span - 1;
		uint32_t lead_S = (cigar_list.front().first == 'S') ? cigar_list.front().second : 0;
		uint32_t trail_S = (cigar_list.back().first == 'S') ? cigar_list.back().second : 0;
		Trims et = edge_trims_for_sequence(seq.substr(lead_S, seq.size() - lead_S - trail_S));
		uint32_t gtL = (*trims_list)[tid].left_trim_0(new_ref_start_0);
		uint32_t gtR = (*trims_list)[tid].right_trim_0(new_ref_end_0);
		uint32_t xl = junction_on_left ? 0 : (max(gtL, static_cast<uint32_t>(et.L)) + lead_S);
		uint32_t xr = junction_on_left ? (max(gtR, static_cast<uint32_t>(et.R)) + trail_S) : 0;
		aux_tags_ss << "\t" << "XL:i:" << xl << "\t" << "XR:i:" << xr;
	}

	string aux_tags = aux_tags_ss.str();

	////
	//// Create the BAM line and write it
	////

  // The strand bit has to follow the sequence. When read_strand is -1 the read was reverse-
  // complemented above to put it on the reference's forward strand, so relative to the REFERENCE it
  // lies on the opposite strand to the one its junction alignment records. Leaving 0x10 as it was
  // flagged every such piece on the wrong strand -- both pieces of a read crossing a circular origin,
  // for one, so its pair read as FF/RR in an FR library -- and fed the wrong strand into the RA
  // strand counts and the error table's read-position covariate.
  uint32_t moved_flag = apply_mate_flag(fix_flags(a.flag()), rg);
  if (read_strand == -1) moved_flag ^= BAM_FREVERSE;

  vector<string> ll = make_vector<string>
		(a.read_name() + "-M" + to_string(junction_side))
		(to_string(moved_flag))
		(seq_id)
		(to_string(reference_match_start))
    ("255")
		(cigar_string)
		(a.proper_pair() ? "=" : "*")
		(to_string(a.mate_start_1()))
		(to_string(a.insert_size()))
		(seq)
		(quality_score_string)
		(aux_tags)
	;
	string l = join(ll, "\t") + "\n";
	if (verbose) cout << l;

	// Always-on invariant check. This was previously a plain C assert(), which is compiled out
	// under NDEBUG in release builds -- so a malformed CIGAR silently reached htslib and aborted
	// with a cryptic "CIGAR and query sequence are of different length". breseq's ASSERT (always
	// on) makes any future CIGAR-length bug fail loudly here, at the source, with a useful message.
	ASSERT(cigar_length == q_length,
	       "Split-read CIGAR query length (" + to_string(cigar_length) + ") does not match read length ("
	       + to_string(q_length) + ") for read " + a.read_name() + "\nCIGAR: " + cigar_string);
  {
    kstring_t ks = KS_INITIALIZE;
    kputs(l.c_str(), &ks);
    bam1_t* b = bam_init1();
    ASSERT(sam_parse1(&ks, bam_header, b) >= 0, "sam_parse1 failed: " + l);
    ASSERT(sam_write1(m_bam_file, bam_header, b) >= 0, "sam_write1 failed");
    bam_destroy1(b);
    ks_free(&ks);
  }
}

void bam_file::write_split_alignment(uint32_t min_indel_split_len, const alignment_wrapper& a, const alignment_list& alignments, const cReferenceSequences& ref_seq_info)
{
  bool debug = false;

  uint32_t q_length = a.read_length();
  string qseq_string = a.read_char_sequence();

  string quality_score_string = a.read_base_quality_char_string();
  if (quality_score_string[0] == ' ') {
    quality_score_string = alignments.read_base_quality_char_string;
    if (alignments.read_base_quality_char_string_reversed ^ a.reversed())
      quality_score_string = reverse_string(quality_score_string);
  }
  ASSERT(quality_score_string.size() > 0, "Attempt to write read with no quality scores: " + a.read_name());

  uint32_t rpos = a.reference_start_1();
  uint32_t qpos = a.query_start_1();

  vector<pair<char,uint16_t> > cigar_list = a.cigar_pair_char_op_array();
  vector<pair<char,uint16_t> > split_cigar_list;

  char op;
  uint32_t len;
  uint32_t i = 0;
  while (i < cigar_list.size())
  {
    uint32_t rstart = rpos;
    uint32_t qstart = qpos;

    string cigar_string = "";
    while (i < cigar_list.size())
    {
      op = cigar_list[i].first;
      len = cigar_list[i].second;

      if (op == 'I')
      {
        if (len >= min_indel_split_len) break;
        qpos += len;
      }
      else if (op == 'D')
      {
        if (len >= min_indel_split_len) break;
        rpos += len;
      }
      else if (op == 'M')
      {
        qpos += len;
        rpos += len;
      }

      // @JEB we must skip over soft padding at the ends, it will be added back in one chunk
      if (op != 'S')
      {
        split_cigar_list.push_back( make_pair(op, len) );
      }
      i++;
    }

    if (qpos > qstart)
    {
      // Save old values and use these if we move things
      uint32_t ins_updated_qpos = qpos;
      uint32_t ins_updated_rpos = rpos;

      // Extend the match if the inserted bases match the reference genome!
      // including past the inserted bases if necessary
      if (op == 'I') {
        if (debug) cout << "Testing insertion.." << endl;
        uint32_t tid = a.reference_target_id();
        // The extension must also stop at the end of the reference sequence. The reference left
        // after the insertion is only the alignment's trailing match, but the extension can consume
        // the inserted bases as well, so an alignment ending at a contig end walks off it. Past the
        // end get_sequence_1() warns and clamps to the LAST base, so a chance match there would
        // also lengthen the M op and write a record that extends beyond the reference.
        const uint32_t ref_length = ref_seq_info[tid].get_sequence_length();
        while ( (ins_updated_qpos < a.query_end_1() )
               && (ins_updated_rpos <= ref_length)
               && (qseq_string[ins_updated_qpos - 1] == ref_seq_info[tid].get_sequence_1(ins_updated_rpos))  )  {
          ins_updated_qpos++;
          ins_updated_rpos++;
          ASSERT(split_cigar_list[split_cigar_list.size()-1].first =='M', "Attempt to modify nonmatch cigar operation.");
          split_cigar_list[split_cigar_list.size()-1].second +=1;
        }
      }

      //add padding to the sides of the match
      uint32_t left_padding = qstart - 1;
      uint32_t right_padding = q_length - ins_updated_qpos + 1;

      cigar_string = alignment_wrapper::cigar_op_array_to_cigar_string(split_cigar_list);
      split_cigar_list.clear();

      cigar_string = ( left_padding > 0 ? to_string(left_padding) + "S" : "" ) + cigar_string + ( right_padding > 0 ? to_string(right_padding) + "S" : "" );

      // Note this deliberately does NOT run the flag through fix_flags(), unlike the other two
      // writers; only the mate bit is stamped, from the read group this BAM was opened with.
      vector<string> ll = make_vector<string>
        (a.read_name())
        (to_string(apply_mate_flag(a.flag(), m_default_read_group)))
        (to_string(this->bam_header->target_name[a.reference_target_id()]))
        (to_string(rstart))
        (to_string(a.mapping_quality()))
        (cigar_string)
        ("*")("0")("0")
        (qseq_string)
        (quality_score_string)
      ;

      // Split reads carried no aux tags at all before read groups existed. RG is added so that
      // every record breseq writes names its read group, including in this intermediate.
      string split_aux_tags = read_group_aux_tag(m_default_read_group);
      if (!split_aux_tags.empty()) ll.push_back(split_aux_tags.substr(1)); // drop the leading tab

      {
        string sam_line = join(ll, "\t");
        kstring_t ks = KS_INITIALIZE;
        kputs(sam_line.c_str(), &ks);
        bam1_t* b = bam_init1();
        ASSERT(sam_parse1(&ks, bam_header, b) >= 0, "sam_parse1 failed: " + sam_line);
        ASSERT(sam_write1(m_bam_file, bam_header, b) >= 0, "sam_write1 failed");
        bam_destroy1(b);
        ks_free(&ks);
      }
    }

    // If the inserted region matches to the next part of the match, then we want to adjust where that begins
    // (written as qpos > len, not qpos - len >= 1, since qpos/len are unsigned and the insertion can be
    // as long as or longer than the read prefix before it -- qpos - len would then wrap around instead of
    // going negative, defeating the check and sending a huge position into substr() below)
    if ( (op == 'I') && (qpos > len) )
    {
      string previous_string = qseq_string.substr(qpos - len - 1, len);
      string insert_string = qseq_string.substr(qpos - 1, len);
      if (previous_string == insert_string)
      {
        rpos -= len;
        i++;
        ASSERT(cigar_list[i].first == 'M', "Expected match in cigar string when resolving repeat insert.");
        cigar_list[i].second += len;
      }
    }

    //move up to the next match position
    while (i < cigar_list.size())
    {
      op = cigar_list[i].first;
      len = cigar_list[i].second;

      if (op == 'I')
      {
        qpos += len;
      }
      else if (op == 'D')
      {
        rpos += len;
      }
      else if (op == 'M')
      {
        break;
      }
      i++;
    }
  }
}


}
