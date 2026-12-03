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


#ifndef _BRESEQ_SETTINGS_H_
#define _BRESEQ_SETTINGS_H_

#include "common.h"
#include "storable.h"
#include "reference_sequence.h"
#include "ctpl_stl.h"

namespace breseq
{
  // constants used more places than just settings
  extern const int32_t kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation;
  extern const int32_t kBreseq_large_mutation_size_cutoff;
  extern const double kBreseq_ignore_within_this_multiple_of_average_read_length_of_contig_end;
  extern const char* kBreseqAlignmentScoreBAMTag;
  extern const char* kBreseqBestAlignmentScoreBAMTag;
  extern const char* kBreseqOtherHypothesisLogLikelihoodBAMTag;
  extern const char* kBreseqOwnHypothesisLogLikelihoodBAMTag;
  extern const char* kBreseqMateNeverAlignedBAMTag;
  extern const char* kBreseqAmbiguousPairPlacementBAMTag;
  extern const char* kBreseqReadPlacementCountBAMTag;

	class ExecutionTime : public Storable {
  public:
		string _message;
		string _name;
		time_t _time;
		string _formatted_time;
		double _time_elapsed; // in seconds
		string _formatted_time_elapsed;
		time_t _time_start;
		string _formatted_time_start;
		time_t _time_end;
		string _formatted_time_end;
    // stores a list of files that need to be cleaned up after later steps
    storable_map<string,storable_vector<string> > _done_key_intermediate_files;
    
    virtual ~ExecutionTime() {};
    
    void serialize(ofstream& f)
    {
      write_to_file(f, _message);
      write_to_file(f, _name);
      write_to_file(f, _time);
      write_to_file(f, _formatted_time);
      write_to_file(f, _time_elapsed);
      write_to_file(f, _formatted_time_elapsed);
      write_to_file(f, _time_start);
      write_to_file(f, _formatted_time_start);
      write_to_file(f, _time_end);
      write_to_file(f, _formatted_time_end);
      _done_key_intermediate_files.serialize(f);
    }
    void deserialize(ifstream& f)
    {
      read_from_file(f, _message);
      read_from_file(f, _name);
      read_from_file(f, _time);
      read_from_file(f, _formatted_time);
      read_from_file(f, _time_elapsed);
      read_from_file(f, _formatted_time_elapsed);
      read_from_file(f, _time_start);
      read_from_file(f, _formatted_time_start);
      read_from_file(f, _time_end);
      read_from_file(f, _formatted_time_end);
      _done_key_intermediate_files.deserialize(f);
    }
	};
	
	// We need to be able to group read files for two reasons
	// 1) They may be paired-end, so we want to map them together
	// 2) They may have the same error rates, so we want to treat them together for error analysis

	struct cReadFile
	{
	public:
		string m_original_file_name;  // the original name provided at the command line
		string m_base_name;           // the original name minus path and .fastq ending (if any)
    string m_converted_file_name; // the name of the converted FASTQ file (if it exists)
		uint32_t m_paired_end_group;  // indicates what file contains paired reads
		uint32_t m_error_group;       // indicates what other read files have the same error rates
		uint32_t m_id;                // index used to refer to this fastq file in BAM
    // Read type and how it was decided (see READ TYPES in fastq.h). From Init() on this holds only
    // a type given as a <type>:<path> prefix; a detected type is filled in once stage 1 has run
    // (or been reloaded), so it is "" before then for a file without a prefix.
    string m_read_type;
    string m_read_type_source;

    cReadFile()
    {
      m_paired_end_group = UINT_MAX;
      m_error_group = UINT_MAX;
      m_id = UINT_MAX;
    }

    string file_name()
    {
      if (m_converted_file_name != "") return m_converted_file_name;
      return m_original_file_name;
    }

    string base_name() const { return m_base_name; }
	};

  // A set of one (unpaired) or two (paired) read files that are mapped together.
  // Two files are paired when their base names are identical length and differ in
  // exactly one character position where one has '1' and the other has '2'.
  // The collective name substitutes 'X' at that differing position.
  struct cReadFileSet
  {
  public:
    vector<cReadFile> m_files;  // 1 file (unpaired) or 2 files (paired, R1 at [0], R2 at [1])
    string m_base_name;         // collective name (X-substituted for paired, or individual base name)
    bool m_long_read_pairs = false; // the synthetic .LP1/.LP2 mates cut from one long-read file

    bool is_paired() const { return m_files.size() == 2; }
  };

	class cReadFileSets : public vector<cReadFileSet>
	{
	public:
    map<string,string> read_file_to_fastq_file_name_map;
    map<string,string> read_file_to_converted_fastq_file_name_map;

    cReadFileSets() { };
    cReadFileSets(const vector<string>& read_file_names, bool sam_files, bool allow_paired = false) { Init(read_file_names, sam_files, allow_paired); };
    ~cReadFileSets() { };

    // A read file name may carry a read type prefix, <type>:<path> (see READ TYPES in fastq.h).
    // The prefix is removed before anything else looks at the name.
    void Init(const vector<string>& read_file_names, bool sam_files, bool allow_paired = false);

    // Sets the read type of the file with this base name, in whichever set holds it.
    void set_read_type(const string& base_name, const string& read_type, const string& read_type_source)
    {
      for (auto& rfs : *this)
        for (auto& rf : rfs.m_files)
          if (rf.m_base_name == base_name) {
            rf.m_read_type = read_type;
            rf.m_read_type_source = read_type_source;
          }
    }

    // True if any read file has this read type. Only meaningful once stage 1 has run.
    bool any_read_type(const string& read_type) const
    {
      for (const auto& rfs : *this)
        for (const auto& rf : rfs.m_files)
          if (rf.m_read_type == read_type) return true;
      return false;
    }
    string base_name_to_read_file_name(const string& base_name);

    // Returns base names of all individual files (flat, across all sets).
    vector<string> base_names() const
    {
      vector<string> return_value;
      for (const auto& rfs : *this)
        for (const auto& rf : rfs.m_files)
          return_value.push_back(rf.base_name());
      return return_value;
    }

    // Returns all individual cReadFile objects in a flat list (preserves set order, R1 before R2).
    vector<cReadFile> flat_files() const
    {
      vector<cReadFile> return_value;
      for (const auto& rfs : *this)
        for (const auto& rf : rfs.m_files)
          return_value.push_back(rf);
      return return_value;
    }

    // True if any set is paired. Ask this after sets have been rebuilt for read files dropped by
    // conversion or --limit-fold-coverage, which can turn a paired set into an unpaired one.
    bool any_paired() const
    {
      for (const auto& rfs : *this)
        if (rfs.is_paired()) return true;
      return false;
    }

    // True if any set holds synthetic pairs cut from long reads (--long-read-pair-distance). Ask
    // this, never the option value, before treating pairs as pieces of one molecule: the option is
    // on by default, and a run with no long reads must behave exactly as if it were off.
    bool any_long_read_pairs() const
    {
      for (const auto& rfs : *this)
        if (rfs.m_long_read_pairs) return true;
      return false;
    }
	};

  //
  // cReferenceSequenceSettings
  //
  // For grouping reference sequences and
  // flagging some for different treatment
  
  class cReferenceSequenceSettings
  {    
  public:
  
    // Saved directly from command line
    vector<string> m_reference_file_names;         
    vector<string> m_contig_reference_file_names;
    vector<string> m_junction_only_reference_file_names;
        
    // For lookup and iterating certain sets
    set<string> m_junction_only_seq_id_set;     // All seq_ids in junction_only reference files
    set<string> m_contig_seq_id_set;            // All seq_ids in the contig reference files
    set<string> m_call_mutations_seq_id_set;    // Has all NOT in junction_only, mutations called
    
    // For traversing groups that should have their coverage assigned together
    vector< vector<string> > m_seq_ids_by_coverage_group;
    // For looking up the coverage group id of a reference sequence
    map<string, uint32_t> m_seq_id_to_coverage_group_map;
  
    cReferenceSequenceSettings() {};
  
    cReferenceSequenceSettings(
                            cReferenceSequences& ref_seq_info,
                            vector<string>& reference_file_names,
                            vector<string>& contig_reference_file_names,
                            vector<string>& junction_only_reference_file_names  
                            );
  
  };


  //
  // Settings
  //
  // Main global command-line settings object

	class Settings
	{
    
    static string output_divider;
    static string global_bin_path;
    static string global_program_data_path;
    
  public:
    
    //! Multithreading
    static ctpl::thread_pool pool;
    static void sync_threads() { pool.sync(true); }
    
    static std::mutex lock;
    
    ////////////////////
    //! Data
    ////////////////////
    
    string byline;
		string website;
    string full_command_line;
		string arguments;
    
    //! Done file tracking
    string current_step_done_key;
    map<string,string> done_key_messages;
		vector<ExecutionTime> execution_times;
    storable_map<string,storable_vector<string> > done_key_intermediate_files;
    
    //! Read files
    cReadFileSets read_file_sets;
    
    ////////////////////
    //! Settings
    ////////////////////
    
    //! Settings: Global Workflow and Output
    string base_output_path;              // Default = cwd COMMAND-LINE OPTION
    
    //! Options that control which parts of the pipeline to execute
    string custom_run_name;                 // Default = <none> COMMAND-LINE OPTION
    string print_custom_run_name;           // custom_run_name with '_' replaced by ' '
    string sample_name;                     // Name shown atop the HTML pages; resolved by resolve_sample_name()
    string genbank_field_for_seq_id;        // Header fields to use for seq_id Default = VERSION, other valid values are LOCUS and ACCESSION
    // All of these read in the POSITIVE sense (predict/do X), matching predict_copy_number,
    // predict_soft_clipping and the three pair-based flags below. They were once spelled
    // skip_*, which meant the same concept read in two directions depending on which option
    // you were looking at, and every call site carried a negation.
    bool filter_reads;                      // Default = true
    bool predict_new_junctions;             // Default = true COMMAND-LINE OPTION
    //! Gates the whole stage-08 pileup, which produces read alignment (RA) AND missing
    //! coverage (MC) evidence -- so MC is predicted only when this AND
    //! predict_missing_coverage are both true.
    bool predict_read_alignments;           // Default = true COMMAND-LINE OPTION
    bool predict_missing_coverage;          // Default = true, set to false if targeted_sequencing
    bool predict_homologous_deletions;      // Default = true COMMAND-LINE OPTION
    //! Replace SNP/INS/DEL/SUB that make a region an exact copy of another region of the
    //! reference with a CON (gene conversion), and extend such tracts from the read alignments.
    bool predict_gene_conversions;          // Default = false COMMAND-LINE OPTION
    bool predict_copy_number;                    // Default = true COMMAND-LINE OPTION
    //! Whether the user asked for CN via the deprecated --predict-copy-number, rather than
    //! getting it by default. A missing CNery program is fatal only then; by default
    //! CNEvidence::predict warns and skips, so breseq still runs without CNery installed.
    bool copy_number_explicitly_requested;  // Default = false
    //! Spacing of the copy-number grid CNery decodes over in POLYMORPHISM MODE, in copies.
    //! Only reaches CNery alongside --polymorphism-mode, which breseq passes when it is itself
    //! run with -p; consensus runs call CNery exactly as before and never send this.
    //!
    //! It is the only thing keeping near-baseline bias out of the CN evidence, because nothing
    //! downstream applies a tolerance -- a segment is dropped as baseline only when its call is
    //! exactly 1. That is deliberate: the filter belongs in the HMM's prior, where a level has to
    //! beat the cost of a state change to be called at all, not in a threshold applied after the
    //! fact to numbers that already claim to be measurements. At CNery's own default of 0.05 the
    //! lambda test data calls its right arm 1.05 across 20.8 kb, which is residual GC/ori-ter bias
    //! (the two arms still differ by 8% after both corrections) rather than copy number; 0.1 puts
    //! that 0.04 from 1.0 and 0.06 from 1.1, so it holds at single copy.
    //!
    //! A grid spacing decides WHERE a level lands, not WHETHER a departure from single copy gets
    //! called, so do not expect this to suppress everything. tests/lambda_mult_ref_read_polymorphism
    //! has a 9.7 kb reference split by a 6 kb hole into 23 windows at 0.85 and 14 at 1.03: too
    //! little data to pin the single-copy level down, so the HMM anchors on the larger arm and reads
    //! the smaller one as a fifth of a copy higher. That 20% departure is called at every spacing
    //! measured (0.1 -> 1.2, 0.15 -> 1.14, 0.2 -> 1.2, 0.25 -> 1.25); coarsening only relabels it.
    //! Such a call is reported rather than filtered, which is the right default for a mode whose
    //! whole point is small departures from single copy -- but it is why a CN entry near 1 on a
    //! short contig deserves suspicion.
    double copy_number_resolution;          // Default = 0.1 COMMAND-LINE OPTION
    //! POLYMORPHISM MODE ONLY. The smallest MEAN copy number of an amplified block across the
    //! population -- 1 + frequency * (new_copy_number - 1), which is what both the junction reads and
    //! the relative coverage measure -- for which an AMP is predicted. 1.5 is where the old gate,
    //! round(copy_number) >= 2, sat.
    double polymorphism_amplification_copy_number_cutoff; // Default = 1.5 COMMAND-LINE OPTION
    bool do_periodicity;                   // Default = false COMMAND-LINE OPTION
    //! Validate options and all file/folder arguments, then exit without doing any work.
    //! A dry run creates nothing -- in particular it skips the command-line logging that
    //! would otherwise create the output directory (see Settings::log).
    bool dry_run;                           // Default = false COMMAND-LINE OPTION
    //! Sanity checks on how far the sample has drifted from the reference sequence. Both are OFF
    //! (0) by default and are tested in MutationPredictor::predict at exactly the point where
    //! breseq has always WARNed about a large number of differences -- so they turn that advisory
    //! warning into a fatal error for a pipeline that would rather stop than spend hours
    //! annotating 100,000s of mutations called against the wrong reference.
    double max_percent_divergence;          // Default = 0 (OFF) COMMAND-LINE OPTION
    uint64_t max_evidence_items;            // Default = 0 (OFF) COMMAND-LINE OPTION
    
    //! Settings: Read File Options
    vector<string> read_file_names;             // REQUIRED COMMAND-LINE OPTION
    bool aligned_sam_mode;                      // Default = false COMMAND-LINE OPTION
    bool nanopore_fast = false;                 // -x/--nanopore-fast was given (it acts through the options it presets)
    double  read_file_coverage_fold_limit;      // Default = 0 (OFF) COMMAND-LINE OPTION
    uint32_t read_file_read_length_min;         // Default = 18 COMMAND-LINE OPTION
    double read_file_max_same_base_fraction;    // Default = 0.9 COMMAND-LINE OPTION
    double read_file_max_N_fraction;            // Default = 0.5 COMMAND-LINE OPTION
    uint32_t read_file_long_read_trigger_length;// Default = 1000 COMMAND-LINE OPTION
    uint32_t read_file_long_read_split_length;  // Default = 200 COMMAND-LINE OPTION
    bool read_file_long_read_distribute_remainder;           // Default = false COMMAND-LINE OPTION
    uint32_t read_file_long_read_pair_distance; // Default = 2000 COMMAND-LINE OPTION (0 = OFF)
    bool detect_constant_base_quality;          // Default = true COMMAND-LINE OPTION (disable with --no-constant-base-quality-replacement)
    bool trim_mate_pair_junction_adapters;      // Default = true COMMAND-LINE OPTION (disable with --no-mate-pair-adapter-trimming; see fastq.h)
    uint32_t constant_base_quality_replacement; // Default = 20 COMMAND-LINE OPTION (see fastq.h)
    bool paired_mapping;                                     // Default = true COMMAND-LINE OPTION (disable with --no-paired-mapping)
    bool predict_discordant_pairs;                           // Default = true COMMAND-LINE OPTION (disable with --no-discordant-pair-prediction; requires paired-mapping)
    bool predict_missing_pairs;                              // Default = true COMMAND-LINE OPTION (disable with --no-missing-pair-prediction; requires paired-mapping)
    bool predict_pair_distance;                              // Default = true COMMAND-LINE OPTION (disable with --no-pair-distance-prediction; requires paired-mapping)

    // Reference sequences
    vector<string> all_reference_file_names;    // REQUIRED COMMAND-LINE OPTION (filled by below)
    vector<string> normal_reference_file_names; // Default = EMPTY COMMAND-LINE OPTION
    vector<string> contig_reference_file_names; // Default = EMPTY COMMAND-LINE OPTION
    vector<string> junction_only_file_names;    // Default = EMPTY COMMAND-LINE OPTION
    cReferenceSequenceSettings refseq_settings; // This is extra settings data initialized from
                                                // refseqs and how they are provided to the CLI

    //! DEBUG options
    
    // verbose level
    uint32_t verbose;                         // Default = 0 (OFF) COMMAND-LINE OPTION
		uint32_t alignment_read_limit;            // Default = 0 (OFF)
		uint32_t candidate_junction_read_limit;   // Default = 0 (OFF)
    uint32_t resolve_alignment_read_limit;    // Default = 0 (OFF)
    bool     alignment_mask_ref_matches;      // Default false

    //! Don't delete intermediate files
    bool keep_all_intermediates;              // Default = false

    //! Settings: Read Alignment and Candidate Junction Read Alignment
    
    int32_t num_processors;       // Default = 1

    // bowtie2 options. Each of bowtie2_stage1/stage2/junction is a complete, independent
    // command-line string -- match/mismatch/gap scoring, alignment mode, and mapping cutoffs
    // are all bundled together per stage rather than sharing one scoring string across all
    // three, since stage 2/junction can use different scoring/alignment modes than stage 1
    // (see end_to_end below).
    string bowtie2_stage1;          // COMMAND-LINE OPTION
    string bowtie2_stage2;          // COMMAND-LINE OPTION (can be blank to skip step)
    string bowtie2_junction;        // COMMAND-LINE OPTION
    //! Use --end-to-end (instead of --local) for the stage 1 bowtie2 alignment and the
    //! candidate-junction realignment pass. This is now the DEFAULT (Default = true); the
    //! --local-mapping command-line option sets it false to restore --local behavior. When
    //! true, swaps in complete, independent defaults for bowtie2_stage1/bowtie2_junction
    //! (translated to --end-to-end's scoring scale, including --ma 0 -- bowtie2 rejects a
    //! nonzero --ma whenever --score-min can go negative) rather than patching the
    //! --local-oriented pristine defaults at the point bowtie2 is actually invoked.
    //! bowtie2_stage2 is unaffected (always --local, --ma 1). An explicit
    //! --bowtie2-stage1/--bowtie2-junction always wins over the corresponding default.
    bool     end_to_end;            // COMMAND-LINE OPTION (disabled by --local-mapping)
    uint64_t bowtie2_junction_maximum_alignments_to_consider_per_read;       // Default = 2000
    uint64_t bowtie2_genome_maximum_alignments_to_consider_per_read;         // Default = 2000

    //! reads are never included in the BAM alignment file if they fail these guards
    uint32_t minimum_mapping_quality;  // COMMAND-LINE OPTION
		uint32_t require_match_length;     // Default = 0 (OFF) COMMAND-LINE OPTION
		double   require_match_fraction;   // Default = 0.9     COMMAND-LINE OPTION
    //! ignore reads with this many or more mismatches (I+D+MM)
    int32_t  maximum_read_mismatches;     // Default = -1 (OFF)

    //! Concordant rescue of a read pair (resolve_alignments.cpp): when no combination of the two
    //! mates' best-score alignments is concordant, accept a concordant combination of near-best
    //! alignments whose summed log10 likelihood loss is at most this (0 = OFF), adding at most
    //! pair_rescue_max_extra_edits mismatches/indels over the best alignments.
    double   pair_rescue_max_log10_likelihood_loss;   // Default = 3; 0 = OFF EXPERT OPTION
    uint32_t pair_rescue_max_extra_edits;             // Default = 3       EXPERT OPTION
    //! Beyond the rescue limit and up to this one, such a pair is left where it is but not counted for
    //! DP or PD evidence (X4 = 2). Must be 0 or at least the rescue limit.
    double   pair_ambiguity_max_log10_likelihood_loss; // Default = 8; 0 = OFF EXPERT OPTION
    uint32_t pair_ambiguity_max_extra_edits;           // Default = 6       EXPERT OPTION
    
    //! Settings: Candidate Junction Prediction

    //! Threshold (in bases) for splitting an indel found during candidate-junction
    //! preprocessing: an indel already present in a single alignment's own CIGAR that is this
    //! length or longer is split into separate junction-candidate-supporting alignment
    //! records (JC evidence), unless it is entirely a length-change to a reference homopolymer
    //! that was already this long or longer (in which case it is left as RA evidence).
    //! Default = 5.
    int32_t  junction_indel_split_length;
		int32_t required_both_unique_length_per_side;           // Set = junction_minimum_side_match
    double   required_both_unique_length_per_side_fraction; // Default = 0.2 
		int32_t required_one_unique_length_per_side;            // Default = 0 (OFF)
    uint32_t unmatched_end_minimum_read_length;             // Default = 50
    double   unmatched_end_length_factor;                   // Default = 0.0
    
    // The number of mismatches allowed at the end of a read is:
    //   (read_length - unmatched_end_minimum_read_length) * unmatched_end_length_factor 
    
    uint32_t required_junction_read_end_min_coordinate(uint32_t read_length) const {
      int32_t unmatched_end_max_length = static_cast<int32_t>(floor(
        static_cast<double>(static_cast<int32_t>(read_length) - static_cast<int32_t>(unmatched_end_minimum_read_length)) 
        * unmatched_end_length_factor
      ));
      if (unmatched_end_max_length <= 0) 
        return read_length;
      else
        return read_length - unmatched_end_max_length;
    }
    
    bool valid_junction_read_bounds(pair<uint32_t,uint32_t> _read_bounds, uint32_t _read_length) const {      
      return (_read_bounds.first == 1) && (_read_bounds.second >= required_junction_read_end_min_coordinate(_read_length) );
    }
    
    uint32_t maximum_junction_sequence_insertion_length;  // Default = 20
    uint32_t maximum_junction_sequence_overlap_length;    // Default = 20
    
    // The maximum overlap (negative or positive) is 
    //   (read_length - unmatched_end_minimum_read_length) * unmatched_end_length_factor 
    double maximum_junction_sequence_negative_overlap_length_fraction;    // Default = 0.1
    uint32_t maximum_junction_sequence_negative_overlap_length_minimum;   // Default = 12

    double maximum_junction_sequence_positive_overlap_length_fraction;    // Default = 0.4
    uint32_t maximum_junction_sequence_positive_overlap_length_minimum;   // Default = 0
    
    uint32_t highly_redundant_junction_ignore_passed_pair_limit;          // Default = 200
    uint64_t maximum_junction_sequence_passed_alignment_pairs_to_consider;// Default = 100000, 0 = DO NOT LIMIT
    
    // Which candidate junctions do we test?
		uint32_t minimum_candidate_junction_pos_hash_score;   // Default = 2
		uint32_t concordant_pairs_to_make_unique;             // Default = 3 (--paired-mapping side disambiguation)
		uint32_t minimum_candidate_junctions;                 // Default = 10
		uint32_t maximum_candidate_junctions;                 // Default = 5000, 0 = DO NOT LIMIT
    double maximum_candidate_junction_length_factor;      // Default = 0.1, 0 = DO NOT LIMIT
    
    bool penalize_negative_junction_overlap;              // Manually set. True for experimental treatment.
      
    //! Settings: Alignment Resolution
		bool add_split_junction_sides;                        // Default = true (possibly remove this option) 
    uint32_t minimum_alignment_resolution_pos_hash_score; // Default = 2
    double minimum_pr_no_read_start_per_position;         // Default = 0.1
    int32_t junction_minimum_side_match;                  // Default = 1 or 6;
    double junction_pos_hash_neg_log10_p_value_cutoff;    // Default = 2.0, 0 = means don't calculate (to implement)
    uint32_t junction_side_quality_cutoff;                // Default = 15; see junction_low_quality_side_p_value_cutoff
    double junction_low_quality_side_p_value_cutoff;      // Default = 0.001, 0 = OFF
    bool junction_allow_suboptimal_matches;                       // Default = false
    // Whether to split each junction-spanning read between the junction and the reference by how
    // well its alignment scores discriminate them, fitting the split and the junction frequency
    // together (see the mixture fit in assign_one_junction_read_counts). There is deliberately no
    // tunable prior: the only self-consistent per-read prior is the frequency itself. Off makes
    // every read count 1 toward whichever side it was assigned, reproducing the old behavior.
    bool junction_weight_reads;                           // Default = true
    
    
    //! Settings: Mutation Identification
    
    string user_evidence_genome_diff_file_name; // Default = none COMMAND-LINE OPTION

    //! Genome Diff whose mutations are applied to the reference sequences before the analysis.
    //! Every position in the output is then in the coordinates of the mutated reference, and each
    //! GD entry also carries original_* fields giving the same position in the original reference.
    string apply_check_genome_diff_file_name;   // Default = none COMMAND-LINE OPTION
    
    //! ignore bases below this cutoff for RA evidence (still counted for deletions?)
    uint32_t base_quality_cutoff;                         // Default 3    COMMAND-LINE OPTION
    uint32_t quality_score_trim;                          // Default OFF  COMMAND-LINE OPTION

    //! treated as read numbers if integers >= 1.0 and percentages of average coverage if > 0.0 and < 1.0
    double deletion_coverage_propagation_cutoff;          // Default = calculated COMMAND-LINE OPTION
    double deletion_coverage_seed_cutoff;                 // Default = 0;         COMMAND-LINE OPTION
    
    bool call_mutations_overlapping_missing_coverage;     // Default = false      COMMAND-LINE OPTION

    //! Settings: Discordant Pair (DP) Evidence
    int32_t discordant_pair_seed;                         // Default = 3;         COMMAND-LINE OPTION
    double discordant_pair_skew_cutoff;                   // Default = 3.0;       COMMAND-LINE OPTION
    int32_t discordant_pair_sibling_window;               // Default = 20;        COMMAND-LINE OPTION
    int32_t discordant_pair_minimum_pairs;                // Default = 2;         COMMAND-LINE OPTION
    double discordant_pair_frequency_cutoff;              // Default = tracks polymorphism_frequency_cutoff (0.10/0.05); COMMAND-LINE OPTION
    double discordant_pair_minimum_crossing;              // Default = 10.0;      COMMAND-LINE OPTION
    double discordant_pair_background_e_value_cutoff;     // Default = 0.05;      COMMAND-LINE OPTION

    //! Settings: Missing Pair (MP) Evidence
    int32_t missing_pair_seed;                            // Default = 3;         COMMAND-LINE OPTION
    double missing_pair_seed_fraction;                    // Default = 0.25;      COMMAND-LINE OPTION
    int32_t missing_pair_minimum_reads;                   // Default = 3;         COMMAND-LINE OPTION
    int32_t missing_pair_minimum_distinct;                // Default = 2;         COMMAND-LINE OPTION
    double missing_pair_log10_e_value_cutoff;             // Default = 3.0;       COMMAND-LINE OPTION (--missing-pair-score-cutoff)
    double missing_pair_minimum_rate;                     // Default = 1e-4;      COMMAND-LINE OPTION
    double missing_pair_dispersion_trim_frequency;        // Default = 0.25;      COMMAND-LINE OPTION
    double missing_pair_maximum_dispersion;               // Default = 0.05;      COMMAND-LINE OPTION
    double missing_pair_frequency_cutoff;                 // Default = tracks polymorphism_frequency_cutoff (0.10/0.05); COMMAND-LINE OPTION
    double missing_pair_maximum_mate_base_fraction;       // Default = 0.55; 0 = OFF; COMMAND-LINE OPTION
    double missing_pair_maximum_mate_run_fraction;        // Default = 0.20; 0 = OFF; COMMAND-LINE OPTION

    //! Settings: Pair Distance (PD) Evidence
    int32_t pair_distance_seed;                           // Default = 3;         COMMAND-LINE OPTION
    double pair_distance_tail_quantile;                   // Default = 0.05;      COMMAND-LINE OPTION
    double pair_distance_seed_z;                          // Default = 0 (derive from reference length); COMMAND-LINE OPTION
    int32_t pair_distance_maximum_span;                   // Default = 0 (derive: 2 * distance_cutoff);  COMMAND-LINE OPTION
    bool pair_distance_censoring_correction;              // Default = true; --pair-distance-no-censoring-correction (expert)
    int32_t pair_distance_minimum_pairs;                  // Default = 3;         COMMAND-LINE OPTION
    int32_t pair_distance_minimum_distinct;               // Default = 2;         COMMAND-LINE OPTION
    int32_t pair_distance_minimum_shift;                  // Default = 0 (no absolute floor, unless derived for long-read pairs); COMMAND-LINE OPTION
    double pair_distance_long_read_minimum_shift_fraction; // Default = 0.03;     COMMAND-LINE OPTION (expert)
    double pair_distance_frequency_cutoff;                // Default = tracks polymorphism_frequency_cutoff (0.10/0.05); COMMAND-LINE OPTION
    //! Genome-wide e-value gate on PD, as -log10(e-value): bigger is stricter, 0 = OFF. The e-value
    //! is the expected number of PD regions anywhere in this reference that would score at least this
    //! well by chance, computed against a null fitted to the run's own candidate regions. This is the
    //! test that decides a PD call; every other pair_distance_* gate is a local sanity check.
    double pair_distance_log10_e_value_cutoff;            // Default = 3;         COMMAND-LINE OPTION

    //! Settings: Soft-Clipping Evidence
    bool     predict_soft_clipping;                       // Default = false     COMMAND-LINE OPTION
    uint32_t soft_clipping_minimum_bases;                 // Default = 12        COMMAND-LINE OPTION
    double   soft_clipping_log10_e_value_cutoff;          // Default = 3.0       COMMAND-LINE OPTION

    //! Soft-clipping null model. These are used when the per-position counts are
    //! tabulated (error-count step), so changing any of them requires deleting
    //! 07_error_calibration/error_counts.done to take effect.
    double   soft_clipping_consensus_base_fraction;       // Default = 0.95      COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_dispersion_trim_frequency;     // Default = 0.25      COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_maximum_dispersion;            // Default = 0.005     COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_minimum_rate;                  // Default = 1e-5      COMMAND-LINE OPTION  0 = OFF

    //! Soft-clipping accept/reject cutoffs. These are applied when evidence is
    //! tested (mutation-identification step), so they can be re-tuned by deleting
    //! only 08_mutation_identification/mutation_identification.done.
    uint32_t soft_clipping_minimum_read_count;            // Default = 3         COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_frequency_cutoff;              // Default = tracks polymorphism_frequency_cutoff (0.10/0.05); COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_consensus_fraction_cutoff;     // Default = 0.5       COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_fisher_strand_p_value_cutoff;  // Default = 0.05      COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_maximum_tail_homopolymer_fraction; // Default = 0.66  COMMAND-LINE OPTION  0 = OFF
    double   soft_clipping_maximum_tail_base_fraction;    // Default = 0.75      COMMAND-LINE OPTION  0 = OFF


    //! These are mutually exclusive settings (polymorphism prediction overrides mixed_base_prediction)
    bool polymorphism_prediction;                         // Default = false COMMAND-LINE OPTION
    //! Predict not only consensus genotype calls, but test mixed states between them.
    bool mixed_base_prediction;                           // Default = true
    
    //! References are amplicons or ultra-deep sequencing of a small reference
    bool targeted_sequencing;                             // Default = false COMMAND-LINE OPTION
    
    //! Verbose output of bases encountered at each position
    bool print_mutation_identification_per_position_file;

    double mutation_log10_e_value_cutoff;                         // Default = 10
    uint32_t consensus_minimum_variant_coverage;                  // Default = 0
    uint32_t consensus_minimum_total_coverage;                    // Default = 0
    uint32_t consensus_minimum_variant_coverage_each_strand;      // Default = 0
    uint32_t consensus_minimum_total_coverage_each_strand;        // Default = 0
    uint32_t consensus_reject_indel_homopolymer_length;        // Default = 0 (OFF)
    uint32_t consensus_reject_surrounding_homopolymer_length;  // Default = 0 (OFF)

		// Tested against the LOWER 95% frequency bound in consensus mode ("confidently the majority")
		// and against the UPPER bound in polymorphism mode ("cannot rule out fixed"), so the two
		// defaults are not on the same scale. 0 = OFF.
    double consensus_frequency_cutoff;                            // Default = 0.80 (consensus mode), 0.95 (polymorphism mode)
    
    double polymorphism_log10_e_value_cutoff;                     // Default = mutation_log10_e_value_cutoff = 10
		// Two independent bias tests, previously a single combined cutoff. Strand bias is the one
		// that discriminates chemistry artifacts (a variant seen on only one strand); quality bias
		// also rejects strand-balanced, well-supported calls, so it is OFF by default.
		double polymorphism_fisher_strand_p_value_cutoff;             // Default = 0.05
		double polymorphism_ks_quality_p_value_cutoff;                // Default = 0 (OFF)
		double polymorphism_frequency_cutoff;                         // Default = 0.1 for mixed base | 0.05 for polymorphism
    uint32_t polymorphism_minimum_variant_coverage;               // Default = 0
    uint32_t polymorphism_minimum_total_coverage;                 // Default = 0
    uint32_t polymorphism_minimum_variant_coverage_each_strand;   // Default = 2
		uint32_t polymorphism_minimum_total_coverage_each_strand;     // Default = 0
		uint32_t polymorphism_reject_indel_homopolymer_length;        // Default = 0 (OFF)
    uint32_t polymorphism_reject_surrounding_homopolymer_length;  // Default = 0 (OFF)
		bool polymorphism_no_indels;                                  // Default = false
    double polymorphism_precision_decimal;                        // Default = 0.000001
    uint32_t polymorphism_precision_places;                       // Default = 3 for mixed base | 8 for polymorphism

    //! Settings: Read linkage (LN evidence) between RA columns, and the local realignment that
    //! refines the linked (or every) RA column. Polymorphism mode only unless --realign all.
    //!
    //! --realign modes. LINKED is today's default: polymorphism mode only, re-scoring linked runs
    //! and polymorphic indel columns. ALL turns linkage and re-scoring on in consensus mode too,
    //! and makes every RA column a candidate. NONE keeps the linkage but skips the re-scoring.
    enum eRealignMode { REALIGN_NONE, REALIGN_LINKED, REALIGN_ALL };
    bool     no_linkage;                                          // Default = false
    eRealignMode realign_mode;                                    // Default = REALIGN_LINKED
    //! --realign all, or its consequences: LN evidence in consensus mode and every RA column re-scored.
    bool realign_all() const { return realign_mode == REALIGN_ALL; }
    uint32_t linkage_window;                                      // Default = 0 (= longest read)
    uint32_t linkage_minimum_shared_reads;                        // Default = 3
    uint32_t linkage_maximum_haplotypes;                          // Default = 8
    uint32_t linkage_realignment_flank;                           // Default = 0 (= longest read)
    uint32_t linkage_realignment_cluster_distance;                // Default = 20

		
		//! Settings: Copy Number Variation
    uint32_t periodicity_method;
    uint32_t periodicity_start;
    uint32_t periodicity_end;
    uint32_t periodicity_step;
    
    //! Settings: Mutation Prediction
    int32_t size_cutoff_AMP_becomes_INS_DEL_mutation;
      // Default = kBreseq_size_cutoff_AMP_becomes_INS_DEL_mutation
    double ignore_within_this_multiple_of_average_read_length_of_contig_end;
      // Default = kBreseq_ignore_within_this_multiple_of_average_read_length_of_contig_end
    
    //! Settings: Output
    //!
    bool output_unmapped_reads;                             // Default = false COMMAND-LINE OPTION
    bool no_evidence_html;                                  // Default = false COMMAND-LINE OPTION
    bool zip_html;                                          // Default = true COMMAND-LINE OPTION (disable with --unzipped-html)
    
    //! Don't include javascript in HTML output (provided for Galaxy integration)
    bool no_javascript;                                     // Default = false COMMAND-LINE OPTION

    uint32_t max_flanking_columns;                          // Default = 100   COMMAND-LINE OPTION
    uint32_t max_displayed_reads;                           // Default = 100   COMMAND-LINE OPTION

    bool no_list_js;                                        // Default = false (use list.js for filtering tables)

    string header_genome_diff_file_name;                    // Default = NONE  COMMAND-LINE OPTION
    string mask_genome_diff_file_name;                      // Default = ""    COMMAND-LINE OPTION
    string mask_mode;                                       // Default = "NONE" COMMAND-LINE OPTION
    uint32_t max_nucleotides_to_show_in_tables;      // Default = 8
    uint32_t max_rejected_read_alignment_evidence_to_show;  // Default = 20
		uint32_t max_rejected_junction_evidence_to_show;        // Default = 10
    uint32_t max_rejected_soft_clipping_evidence_to_show;  // Default = 20
    uint32_t max_rejected_discordant_pair_evidence_to_show; // Default = 20
    uint32_t max_rejected_missing_pair_evidence_to_show;    // Default = 20
    uint32_t max_rejected_pair_distance_evidence_to_show;   // Default = 20
		bool hide_circular_genome_junctions;                    // Default = true
    //! special output for Blount paper - not implemented in C++!
		bool lenski_format;                                     // Default = false (not a public option!)
    //! don't create any HTML evidence files
		bool no_evidence;                                       // Default = false (rarely used)

    
    //! Settings: Experimental
    
    //! @GRC added in for gathering/analyzing breseq values
    bool add_metadata_to_gd;                              // Default = false COMMAND-LINE OPTION
    bool junction_debug;                                  // Default = false COMMAND-LINE OPTION


    ////////////////////
    //! File Paths
    ////////////////////
    
    //! Paths populated from location of executable
		string bin_path;                  // absolute path to where this binary resides
    string program_data_path;         // path to where R scripts and images reside
		map<string, string> installed;    // hash of paths to programs that we call
    
    //! Paths: Sequence conversion
    string sequence_conversion_path;
    string sequence_conversion_done_file_name;

		string converted_fastq_file_name;
		string unwanted_fasta_file_name;
    string reference_trim_file_name;
		string sequence_conversion_summary_file_name;
    
    //! Paths: Read alignment
		string reference_alignment_path;
    string reference_alignment_done_file_name;
    
		string reference_hash_file_name;

    // Staged alignment to final reference SAM file
    string stage1_reference_sam_file_name;
    string stage1_unmapped_reads_fastq_file_name;
    string stage2_reference_sam_file_name;
    string reference_sam_file_name;
    
    //! Paths: Junction Prediction
    string candidate_junction_path;
    
    string preprocess_junction_done_file_name;
    string preprocess_junction_best_sam_file_name;
		string preprocess_junction_split_sam_file_name;
		string preprocess_junction_split_pair_positions_file_name;

    string paired_mapping_distance_done_file_name;
    string paired_mapping_distance_distribution_file_name;
    string paired_mapping_distance_histogram_file_name;  // majority-orientation distance->count histogram
                                                         // (the empirical insert PMF for DP); lives in the
                                                         // stage directory and dies with it
    string paired_mapping_distance_plot_file_name;
    string paired_mapping_distance_summary_file_name;
    string discordant_pairs_file_name;
    string discordant_pairs_plot_file_name;

    string candidate_junction_done_file_name;
		string coverage_junction_best_bam_unsorted_file_name;
		string coverage_junction_best_bam_file_name;
		string coverage_junction_distribution_file_name;
		string coverage_junction_plot_file_name;
		string coverage_junction_summary_file_name;
    string coverage_junction_error_count_summary_file_name;

    string coverage_junction_done_file_name;
    string candidate_junction_fasta_file_name;
    string candidate_junction_detailed_file_name;
    string candidate_junction_faidx_file_name;
    string candidate_junction_trim_file_name;
		string candidate_junction_summary_file_name;
    
    //! Paths: Junction Alignment
    string candidate_junction_alignment_path;
    string candidate_junction_alignment_done_file_name;
    
    string candidate_junction_hash_file_name;
		string candidate_junction_sam_file_name;
    
    //! Paths: Alignment Resolution
    string alignment_resolution_path;
		string alignment_correction_done_file_name;
    
		string resolved_reference_sam_file_name;
		string resolved_junction_sam_file_name;
		string alignment_resolution_summary_file_name;
		string resolved_paired_mapping_distance_summary_file_name;
		// Per-seq_id interior concordant-pair crossing histogram (crossing<TAB>count), written in resolve
		// as a CSV/tab intermediate; read by the DP score and the crossing plots (# = seq_id). Lives in
		// the stage directory and dies with it.
		string concordant_pair_crossing_distribution_file_name;
    string jc_genome_diff_file_name;
    
    string junction_debug_file_name;
    // Tab-delimited, one row per (candidate junction, supporting read), written only under
    // --junction-debug. Records the read's alignment score against THIS candidate next to the
    // best-over-all-candidates difference, so the two can be compared directly.
    string junction_mapq_debug_file_name;

    //! Paths: BAM conversion
		string bam_path;
    string bam_done_file_name;

		string reference_bam_unsorted_file_name;
		string junction_bam_unsorted_file_name;
		string junction_bam_file_name;

		//! Paths: Error Calibration
		string error_calibration_path;
		string error_counts_done_file_name;
		string error_rates_done_file_name;
    
		string error_counts_file_name;
		string error_rates_file_name;
		string unique_only_coverage_distribution_file_name;
		string error_rates_summary_file_name;
		string error_rates_base_qual_error_prob_file_name;
		string soft_clipping_counts_file_name;
		string soft_clipping_summary_file_name;

		//! Paths: Mutation Identification
		string mutation_identification_path;
    
		string mutation_identification_done_file_name;    
		string mutation_identification_per_position_file_name;
		string complete_coverage_text_file_name;
    // Handoff to CNery: one row per analyzed reference sequence, naming its coverage table and the
    // reference group it belongs to (breseq's -c). Lives BESIDE the coverage tables because CNery
    // resolves a row's `file` against the table's own directory, so the rows can be plain basenames
    // and the file stays valid wherever it is read from. Written in stage 09, not 08, since that is
    // where it is used and the grouping is known throughout; removed with the rest of the directory
    // when the run completes.
    string cnery_reference_groups_file_name;
    string ra_mc_genome_diff_file_name;
    string dp_candidate_regions_file_name;
    string discordant_pair_done_file_name;
    string dp_genome_diff_file_name;
    // DP gates/model/tally, persisted because the DP step is skipped on a restart but the Output step
    // still needs these numbers for summary.html and summary.json.
    string discordant_pair_summary_file_name;
    string mp_candidate_regions_file_name;
    string missing_pair_done_file_name;
    string missing_pair_summary_file_name;
    string mp_genome_diff_file_name;
    string pd_candidate_regions_file_name;
    string pair_distance_done_file_name;
    string pd_genome_diff_file_name;
    // PD gates/model/tally, persisted for the same reason as the DP summary above.
    string pair_distance_summary_file_name;


		//! Paths: Copy Number Variation
    string copy_number_variation_path;
    string copy_number_variation_done_file_name;
    string copy_number_evidence_genome_diff_file_name;
    // Where CNery is told to write its output, and the two per-reference CSVs it produces there.
    // CNery derives the prefix it stamps on every output file from the LAST PATH COMPONENT of its
    // -o argument, so the basename of cnery_output_path is baked into the two file names below.
    string cnery_output_path;
    string cnery_cnv_csv_file_name;
    string cnery_break_points_file_name;
    // Where CNery records the origin/terminus of replication it inferred for the OTR correction.
    string cnery_otr_results_file_name;
    // Our own distillation of the above, kept because everything else in this directory is deleted
    // when the run finishes but Output still has to report it.
    string copy_number_summary_file_name;

    string periodicity_table_file_name;
    string periodicity_done_file_name;
    
    //! Paths: Output
    string output_path;
		string output_done_file_name;
    // subsets of output
    string output_mutation_prediction_done_file_name;
    string output_mutation_annotation_done_file_name;
    
		string log_file_name;
		string index_html_file_name;
		string summary_html_file_name;
		string marginal_html_file_name;

    string local_evidence_path;
		string evidence_path;
    string local_html_archive_file_name;
    string html_archive_file_name;
    string local_html_evidence_file_name;
    string html_evidence_file_name;
    string evidence_genome_diff_file_name;
    string final_genome_diff_file_name;
    string preannotated_genome_diff_file_name;
    
		string local_coverage_plot_path;
		string coverage_plot_path;
		string overview_coverage_plot_file_name;
		// Whole-reference plot of CNery's bias-corrected coverage and its HMM copy-number calls
		// (@ = seq_id). Only written under --predict-copy-number.
		string cn_overview_coverage_plot_file_name;
		// Coverage vs. window GC content, before and after the GC correction CNery fit and divided out.
		string gc_bias_plot_file_name;

		string output_calibration_path;
		string unique_only_coverage_plot_file_name;
		string concordant_pair_crossing_plot_file_name;       // single run-wide reference plot (no token)
		string concordant_pair_crossing_seq_plot_file_name;   // per-seq empirical-vs-projected overlay (# = seq_id)
		string error_rates_plot_file_name;
    
		string breseq_icon_graphic_from_file_name;
		string breseq_icon_graphic_to_file_name;
    
    //! Paths: Data
    string data_path;
    
		string reference_bam_file_name;
    string reference_fasta_file_name;
		string reference_faidx_file_name;
		string reference_gff3_file_name;
    //! Block map from mutated-reference coordinates to original ones, written by --apply-check
    string original_coordinates_file_name;
    string unmapped_reads_fastq_file_name;

    string data_vcf_file_name;
    string data_genome_diff_file_name;
    string data_annotated_genome_diff_file_name;
    string data_json_summary_file_name;
    
    //! Paths: Experimental
		string long_pairs_file_name;

    
    ////////////////////
    //! Methods
    ////////////////////
    
    // Set up defaults here -- this version does not require command line
		Settings(const string& _base_output_path = ".");
    
    // Constructor for default action
    Settings(int argc, char* argv[]);
    
    static void command_line_run_header();
    

    //! Call this at the very beginning of execution to set up program paths
    void static set_global_paths()
    {
      //debug
      //cout << "DATADIR:" << DATADIR << endl;
      
      global_bin_path = getExecPath();
      
      // 1st choice: use *absolute* DATADIR (set by XCode)
      if (string(DATADIR).substr(0, 1) == "/") {
        global_program_data_path = DATADIR;
        string test_file = global_program_data_path + "/breseq_icon.png";
        ASSERT(file_exists(test_file.c_str()), "Could not find expected data files inside of path set by development environment: " + global_program_data_path);
      }
      
      // 2nd choice: use BRESEQ_DATA_PATH environmental variable
      //             This is automatically set when running tests
      char * breseq_data_path;
      breseq_data_path = getenv ("BRESEQ_DATA_PATH");
      if (breseq_data_path!=NULL) {
        global_program_data_path = breseq_data_path;
        cerr << "Program data path set via BRESEQ_DATA_PATH: " << breseq_data_path << endl;
        
        string test_file = global_program_data_path + "/breseq_icon.png";
        ASSERT(file_exists(test_file.c_str()), "Could not find expected data files inside of data path set by environmental variable BRESEQ_DATA_PATH: " + global_program_data_path + "\nPlease correct this setting.");
      }
      
      // 3rd choice: Build it from the executable path, if we found one.
      //             DATADIR is a relative path (../share/breseq)
      //             This case is the default for binary distributions
      if (global_program_data_path.length() == 0) {
        ASSERT(global_bin_path.length() != 0, string("Failed to automatically detect the location of this executable. To continue, set the BRESEQ_DATA_PATH environmental variable to the 'share/") + PACKAGE_NAME + "' directory of your installation. For example, to '/path/to/executable/../share/'" + PACKAGE_NAME + "'");
        
        global_program_data_path = global_bin_path + "/" + DATADIR;
        
        // Get rid of any trailing slash in breseq_data_path
        if (global_program_data_path[global_program_data_path.length()-1] == '/') {
          global_program_data_path.erase(global_program_data_path.length()-1, 1);
        }
        
        string test_file = global_program_data_path + "/breseq_icon.png";
        ASSERT(file_exists(test_file.c_str()), "Could not find expected data files inside of data path set relative to executable: " + global_program_data_path + "\nPlease, see the installation instructions in the HTML documentation.");
      }
      
      //for debug
      //cout << "Global bin path: " + global_bin_path << endl;
      //cout << "Global program data path: " + global_program_data_path << endl;
    }

    //! Utility functions for getting paths
    static string get_bin_path()
    {
      return global_bin_path;
    }
    
    static string get_program_data_path()
    {
      return global_program_data_path;
    }
    
		//! Utility function to substitute specific details into a generic file name
		static string file_name(const string& _file_name_key, const string& _substitute, const string& _with)
		{
			string s(_file_name_key);
      if (_substitute.size())
        s = substitute(s, _substitute, _with);
			return s;
		}
    
    static string path_file_name(const string& _path, const string& _file_name_key, const string& _substitute, const string& _with)
		{
			string s(path_to_filename(_file_name_key));
      if (_substitute.size())
        s = substitute(s, _substitute, _with);

			return ((_path.size() > 0) ? _path + "/" + s : s);
		}
    
    static string path_file_name(const string& _path, const string& _file_name_key)
		{
			string s(path_to_filename(_file_name_key));
			return ((_path.size() > 0) ? _path + "/" + s : s);
		}
    
		//! Utility function to get relative path from two file locations for making HTML files
    static string relative_path(const string& full_path, const string& base_path) 
    {
      string s(full_path);
      if (s.substr(0, base_path.size()) == base_path)
      {
        s.erase(0,base_path.size());
      }
      
      if (s.at(0) == '/')
        s.erase(0,1);
      
      return s;
    }

		string ctool(string tool_name, bool allow_fail = false)
		{
      if (this->installed[tool_name].size() == 0)
      {
        cerr << "Executable '" << tool_name << "' not found in breseq bin path '" << this->bin_path << "'." << endl;
        if (!allow_fail) exit(-1);
        return "";
      }
			return this->installed[tool_name];
		}
    
    static string time2string(const time_t& _time)
    {
      const struct tm * time_info = localtime(&_time);
      char s[1024];
      strftime(s, 1024, "%H:%M:%S %d %b %Y", time_info);
      return s;
    }
    
    static string elapsedtime2string(double _diff_time)
    {
      stringstream ss;
      
      double t = _diff_time; // in seconds
      uint32_t tm_yday = static_cast<uint32_t>(floor( t / (60*60*24)));
      t -= tm_yday * 60*60*24;
      uint32_t tm_hour = static_cast<uint32_t>(floor( t / (60*60)));
      t -= tm_hour * 60*60;
      uint32_t tm_min = static_cast<uint32_t>(floor( t / (60)));
      t -= tm_min * 60;
      uint32_t tm_sec = static_cast<uint32_t>(floor( t / (1)));      
      if (tm_yday > 0)
      {
        if (ss.str().length() > 0) ss << " ";
        ss << tm_yday;
        ss << ((tm_yday!=1)?" days":" day");
      }

      if (tm_hour > 0)
      {
        if (ss.str().length() > 0) ss << " ";
        ss << tm_hour;
        ss << ((tm_hour!=1)?" hours":" hour");
      }
      
      if (tm_min > 0)
      {
        if (ss.str().length() > 0) ss << " ";
        ss << tm_min;
        ss << ((tm_min!=1)?" minutes":" minute");
      }
      
      //if (tm_sec > 0)
      {
        if (ss.str().length() > 0) ss << " ";
        ss << tm_sec;
        ss << ((tm_sec!=1)?" seconds":" second");
      }

      return ss.str();
    }

    
    void record_start_time(const string& message)
    {
      ExecutionTime ex_time;
      time_t this_time = time(NULL);
      ex_time._time_start = this_time;
      ex_time._formatted_time_start = time2string(this_time);
      ex_time._time_end = 0;
      ex_time._formatted_time_end = "";
      ex_time._time_elapsed = 0;
      ex_time._formatted_time_elapsed = "";
      ex_time._message = message;

      this->execution_times.push_back(ex_time);
    }

		void record_end_time(const string& message)
		{
			uint32_t i = 0;
			while (i < this->execution_times.size())
			{
				if (this->execution_times[i]._message == message)
					break;
				i++;
			}

			if (i >= this->execution_times.size())
			{
				cout << "Did not find matching start time for:" << endl << message << endl;
				ExecutionTime blank;
				this->execution_times.push_back(blank);
			}

			ExecutionTime& ex_time = this->execution_times[i];
			ex_time._message = message;

			time_t this_time = time(NULL);
			ex_time._time_end = this_time;
			ex_time._formatted_time_end = time2string(this_time);

			//if we had a previous time, calculate elapsed
			if (i < this->execution_times.size())
			{
				ex_time._time_elapsed = difftime(ex_time._time_end, ex_time._time_start);
				ex_time._formatted_time_elapsed = elapsedtime2string(ex_time._time_elapsed);
			}
		}
    
    // Convenience accessors for reference file settings.

    void init_reference_sets(cReferenceSequences& ref_seq_info) {
      refseq_settings = cReferenceSequenceSettings(ref_seq_info, normal_reference_file_names, contig_reference_file_names, junction_only_file_names);
    }
    
    bool is_junction_only_reference(string& seq_id) { return refseq_settings.m_junction_only_seq_id_set.count(seq_id); }
    set<string> call_mutations_seq_id_set() const { return refseq_settings.m_call_mutations_seq_id_set; }
    set<string> junction_only_seq_id_set() const { return refseq_settings.m_junction_only_seq_id_set; }
    vector< vector<string> > seq_ids_by_coverage_group() const { return refseq_settings.m_seq_ids_by_coverage_group; }
    uint32_t seq_id_to_coverage_group(const string& _seq_id) const { return refseq_settings.m_seq_id_to_coverage_group_map.find(_seq_id)->second; }

    // Convenience accessors for read file settings.
     
		string base_name_to_read_file_name(string base_name)
		{
      return this->read_file_sets.base_name_to_read_file_name(base_name);
		}

    //! The SAM @RG read groups for this run: one per cReadFileSet, in set order.
    //
    // A paired set is ONE group -- both mates carry the same RG:Z: and are told apart by
    // BAM_FREAD1/BAM_FREAD2 -- because a read group describes the library a fragment came from,
    // which is what an external consumer (CNery, for per-group GC correction) wants to split on.
    // Error rates are still fit per read FILE, since R2 is noisier than R1; see
    // cErrorTable::read_file_index(), which recombines the group and the mate flag.
    cReadGroupList read_groups() const;

    //! The SAM @PG header line describing this breseq run (trailing newline included).
    //
    // Written by bam_file::open_write() so that a BAM records which breseq build and command line
    // produced it -- otherwise the only @PG lines in data/reference.bam name samtools, which merely
    // sorted the file. Returns a complete "@PG\t...\n" line; never empty.
    string bam_pg_header_line() const;

		void check_installed();

    // Whether pair-based analysis has anything to work on. paired_mapping alone only says that
    // --no-paired-mapping was not given; it is true for a run of nothing but single-end reads.
    // Steps that need pairs gate on this so such a run skips them without a banner or a warning.
    bool have_paired_reads() const { return paired_mapping && read_file_sets.any_paired(); }
    //! Whether this run made synthetic pairs from long reads. Derived from the read file sets that
    //! are rebuilt from the sequence-conversion summary on every (re)start, so it is the same in
    //! every stage; see cReadFileSets::any_long_read_pairs for why it is not the option value.
    bool have_long_read_pairs() const { return read_file_sets.any_long_read_pairs(); }

    bool do_step(const string& done_key, const string& message);
    void set_current_step_done_key(const string& done_key) { current_step_done_key = done_key; }
    string get_current_step_done_key() {return current_step_done_key; };
		void done_step(const string& done_key);
    void track_intermediate_file(const string& done_key, const string& file_path);
    
    void log(const string& message);
        
    ~Settings() { }
    
  private:

		void pre_option_initialize(int argc = 0, char* argv[] = NULL);
		void post_option_initialize();
		//! Fills in sample_name from, in order of preference: --name, the title of
		//! --header-genome-diff, the output directory name, or the read file names.
		void resolve_sample_name();
    void init_installed();
    

  };

class UserOutput
{
  public:
    UserOutput(const string& command, size_t shift = 4)
      : _command(command)
      , _n_shift(shift)
      , _is_shifted(false)
      , _n_default(shift)
    {
      cerr << endl << "*** Begin " << _command << " ***" << endl;
    }
    
    UserOutput(size_t shift = 4)
      : _command("")
      , _n_shift(shift)
      , _is_shifted(false)
      , _n_default(shift)
    { }
    
    ~UserOutput()
    {
      if (_command.size()) {
        cerr << endl << "*** End " << _command << " ***" << endl;
      }
    }

    template<class T> UserOutput& operator<<(const T& value)
    {
      if (!_is_shifted) {
        cerr << string(_n_shift, ' ');
        _is_shifted = true;
      }
      cerr << value;
      return *this;
    }

    UserOutput& operator<<(ostream& (*op_ptr)(ostream&))
    {
      //TODO find way to op_ptr == &std::endl.
      if (_is_shifted) {
        _is_shifted = false; 
      }

      (*op_ptr)(cerr);
      return *this;
    }

    UserOutput& operator()(const string& step, const string& value = "")
    {
      this->end_step();

      cerr << endl << string(_n_shift, ' ') << step;
      if (value.size()) {
        cerr << ": " << value;
        this->end_step();
      } else {
        _n_shift += 4;
      } 
      cerr << endl;
      return *this;
    }

    template<class T> UserOutput& operator()(const string& step, const T& value)
    {
      this->end_step();

      cerr << string(_n_shift, ' ') << step << ": " << value << endl;
      this->end_step();

      return *this;
    }

    void end_step(void)
    {
      _n_shift = _n_default;
    }

  private:
    string        _command;
    size_t        _n_shift;
    bool          _is_shifted;
    size_t        _n_default;
};
  



   
} // breseq namespace

#endif

