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

#ifndef _BRESEQ_CALCULATE_TRIMS_H_
#define _BRESEQ_CALCULATE_TRIMS_H_

#include "common.h"

using namespace std;

namespace breseq {
  
  // pre defs
  class alignment_wrapper;
  class cReferenceSequences;

  //! Writes one trims file per sequence in in_fasta. in_trims_file_name is a template whose "@" is
  //! replaced by the sequence's 0-based index in the FASTA (= its FAI/BAM target id), not its name:
  //! candidate junction names embed their junction sequence and can exceed the filesystem's 255-byte
  //! filename limit.
  void calculate_trims( const string& in_fasta, const string& in_trims_file_name);
  void calculate_trims_1( const string& in_fasta, const string& in_output_path);

  /*! Trim classes
   
	 */ 
  
  struct Trims
	{
    Trims() : L(0), R(0) {}
		uint32_t L;
		uint32_t R;
	};
  
  class SequenceTrims {
  private: 
    uint8_t * trim_data;
    // Trim data stores LEFT trims in 0..m_length-1 and RIGHT trims in m_length..m_length*2-1
    uint32_t m_length;
  public: 
    
    SequenceTrims() : trim_data(NULL), m_length(0) {  };
    
    SequenceTrims(const SequenceTrims& _in) : trim_data(NULL), m_length(0)
    {      
      if ((_in.m_length == 0) && (_in.trim_data == NULL)) return;
      
      m_length = _in.m_length;
      trim_data = new uint8_t[2*m_length];
      memcpy(trim_data, _in.trim_data, 2*m_length);
    }
    
    SequenceTrims(const string& _in_seq);
    
    ~SequenceTrims() { if (trim_data) delete[] trim_data; };
    
    inline void ReadFile(const string& trim_file_name, uint32_t in_seq_length) 
    {       
      // delete any old content
      if (trim_data) delete[] trim_data;
      
      m_length = in_seq_length;
      trim_data = new uint8_t[2*in_seq_length];
      ifstream in_trim_file(trim_file_name.c_str(), ios::in | ios::binary);
      ASSERT(in_trim_file.good(), "Failed to open trim file: " + trim_file_name);
      in_trim_file.read(reinterpret_cast<char *>(trim_data), 2*in_seq_length);
      
      ASSERT(static_cast<uint32_t>(in_trim_file.gcount()) == 2*in_seq_length, 
             "Incorrect number of characters read from trim file: " + trim_file_name
             + "\nExpected: " + to_string(2*in_seq_length) + " Found: " + to_string(in_trim_file.gcount()));
      ASSERT(!in_trim_file.fail(), "Error reading from trim file: " + trim_file_name + "\n");
      in_trim_file.close();
    }

    inline void WriteFile(const string& trim_file_name) 
    {       
      ofstream out(trim_file_name.c_str(), ios::out | ios::binary);
      out.write(reinterpret_cast<char *>(trim_data), 2*m_length);
      out.close();
    }
    
    uint8_t left_trim_0(uint32_t pos_0) const
    { 
      assert(pos_0 < m_length); 
      return trim_data[pos_0];
    }
    
    uint8_t right_trim_0(uint32_t pos_0) const
    { 
      assert(pos_0 < m_length); 
      return trim_data[m_length+pos_0];
    }
    
    Trims operator[] (uint32_t pos_0) const
    { 
      assert(pos_0 < m_length); 
      Trims t; 
      t.R = trim_data[pos_0]; 
      t.L = trim_data[m_length+pos_0];  
      return t; 
    }
  };
  
  typedef vector<SequenceTrims> SequenceTrimsList;
  
  Trims get_alignment_trims(const alignment_wrapper& a, const SequenceTrimsList& trims);
  // Read-based edge trims: length of a repeat/homopolymer at each end of the given sequence.
  Trims edge_trims_for_sequence(const string& _in_seq);
  void read_trims(SequenceTrimsList& trims, const cReferenceSequences& ref_seqs, const string &in_trims_file_name);

  // Counts how many of the candidate reference start positions for a hypothetical, gapless,
  // average-length read spanning [window_start, window_end] would still confidently span it
  // (i.e. survive trimming) -- see junction_read_counter::count_confident_overlap_registers()
  // in resolve_alignments.cpp for the BAM-backed caller, and the candidate-junction pre-filter
  // in candidate_junctions.cpp for the trims-only caller.
  // A start in excluded_starts (1-based), if given, is not counted: see JunctionTiedRegisters.
  uint32_t count_confident_overlap_registers(const SequenceTrims& trims, uint32_t seq_length, int32_t window_start, int32_t window_end, uint32_t read_length_avg, const set<int32_t>* excluded_starts = NULL);

  
} // breseq

#endif
