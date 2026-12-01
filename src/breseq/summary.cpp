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

#include "summary.h"
#include "settings.h"
#include "reference_sequence.h"

using namespace std;
using nlohmann::json;

namespace breseq
{

// A non-finite double (NaN/Inf) gets written by json::dump() as the JSON token
// `null` (the JSON spec has no NaN/Inf), and a resumed or older summary file may
// also omit a key entirely. Either way, read it as a neutral default instead of
// letting j.at(...).get<double>() throw std::domain_error ("type must be number,
// but is null"). NaN coverage-fit values (e.g. variance of a single-position
// contig) are the concrete case this guards against.
static double get_double_or_default(const json& j, const char* key, double dflt = 0.0)
{
  auto it = j.find(key);
  if (it == j.end() || it->is_null()) return dflt;
  return it->get<double>();
}

// Same guard for integer fields added after a summary file may already exist.
static uint64_t get_uint64_or_default(const json& j, const char* key, uint64_t dflt = 0)
{
  auto it = j.find(key);
  if (it == j.end() || it->is_null()) return dflt;
  return it->get<uint64_t>();
}

// ReadFileSummary
void to_json(json& j, const ReadFileSummary& s)
{
  j = json{
    {"num_unmatched_reads", s.num_unmapped_reads},
    {"num_unmatched_bases", s.num_unmapped_read_bases},
    {"num_total_reads", s.num_total_reads},
    {"num_total_bases", s.num_total_bases},
  };
}

void from_json(const json& j, ReadFileSummary& s)
{
  s.num_unmapped_reads = j.at("num_unmatched_reads").get<uint64_t>();
  s.num_unmapped_read_bases = j.at("num_unmatched_bases").get<uint64_t>();
  s.num_total_reads = j.at("num_total_reads").get<uint64_t>();
  s.num_total_bases = j.at("num_total_bases").get<uint64_t>();
}
  
// PosHashScoreDistribution
void to_json(json& j, const PosHashScoreDistribution& s)
{
  for (PosHashScoreDistribution::const_iterator it = s.begin(); it != s.end(); it++) {
    j[to_string<int32_t>(it->first)] = it->second;
  }
}

void from_json(const json& j, PosHashScoreDistribution& s)
{
  for (json::const_iterator it = j.begin(); it != j.end(); ++it) {
    s[from_string<int32_t>(it.key())] = it.value();
  }
}
 
// AlignmentResolutionReferenceSummary
void to_json(json& j, const AlignmentResolutionReferenceSummary& s)
{
  j = json{
    {"reads_mapped_to_reference", s.reads_mapped_to_reference},
    {"bases_mapped_to_reference", s.bases_mapped_to_reference},
  };
}

void from_json(const json& j, AlignmentResolutionReferenceSummary& s)
{
  s.reads_mapped_to_reference = get_double_or_default(j, "reads_mapped_to_reference");
  s.bases_mapped_to_reference = get_double_or_default(j, "bases_mapped_to_reference");
}
  
// AlignmentResolutionSummary
void to_json(json& j, const AlignmentResolutionSummary& s)
{
  j = json{
    {"read_file", s.read_file},
    {"total_unmapped_reads", s.total_unmapped_reads},
    {"total_unmapped_read_bases", s.total_unmapped_read_bases},
    {"total_reads", s.total_reads},
    {"total_bases", s.total_bases},
    {"max_sam_base_quality_score", s.max_sam_base_quality_score},
    {"observed_pos_hash_score_distribution", s.observed_pos_hash_score_distribution},
    {"accepted_pos_hash_score_distribution", s.accepted_pos_hash_score_distribution},
    {"total_reads_mapped_to_references", s.total_reads_mapped_to_references},
    {"total_bases_mapped_to_references", s.total_bases_mapped_to_references},
    {"artifact_unaligned_mates", s.artifact_unaligned_mates},
    {"reference", s.reference},
  };
}

void from_json(const json& j, AlignmentResolutionSummary& s)
{
  s.read_file = j.at("read_file").get<map<string,ReadFileSummary> >();
  s.total_unmapped_reads = j.at("total_unmapped_reads").get<uint64_t>();
  s.total_unmapped_read_bases = j.at("total_unmapped_read_bases").get<uint64_t>();
  s.total_reads = j.at("total_reads").get<uint64_t>();
  s.total_bases = j.at("total_bases").get<uint64_t>();
  s.max_sam_base_quality_score = j.at("max_sam_base_quality_score").get<int32_t>();
  s.observed_pos_hash_score_distribution = j.at("observed_pos_hash_score_distribution").get<PosHashScoreDistribution>();
  s.accepted_pos_hash_score_distribution = j.at("accepted_pos_hash_score_distribution").get<PosHashScoreDistribution>();
  s.total_reads_mapped_to_references = j.at("total_reads_mapped_to_references").get<uint64_t>();
  s.total_bases_mapped_to_references = j.at("total_bases_mapped_to_references").get<uint64_t>();
  s.artifact_unaligned_mates = get_uint64_or_default(j, "artifact_unaligned_mates");
  s.reference = j.at("reference").get<vector<AlignmentResolutionReferenceSummary> >();
}
  
// CoverageSummary
void to_json(json& j, const CoverageSummary& s)
{
  j = json{
    {"deletion_coverage_propagation_cutoff", s.deletion_coverage_propagation_cutoff},
    {"deletion_coverage_seed_cutoff", s.deletion_coverage_seed_cutoff},
    {"nbinom_size_parameter", s.nbinom_size_parameter},
    {"nbinom_mean_parameter", s.nbinom_mean_parameter},
    {"nbinom_prob_parameter", s.nbinom_prob_parameter},
    {"nbinom_variance", s.nbinom_variance},
    {"nbinom_relative_variance", s.nbinom_relative_variance},
    {"average", s.average},
    {"variance", s.variance},
    {"relative_variance", s.relative_variance},
  };
}

void from_json(const json& j, CoverageSummary& s)
{
  s.deletion_coverage_propagation_cutoff = get_double_or_default(j, "deletion_coverage_propagation_cutoff");
  s.deletion_coverage_seed_cutoff = get_double_or_default(j, "deletion_coverage_seed_cutoff");
  s.nbinom_size_parameter = get_double_or_default(j, "nbinom_size_parameter");
  s.nbinom_mean_parameter = get_double_or_default(j, "nbinom_mean_parameter");
  s.nbinom_prob_parameter = get_double_or_default(j, "nbinom_prob_parameter");
  s.nbinom_variance = get_double_or_default(j, "nbinom_variance");
  s.nbinom_relative_variance = get_double_or_default(j, "nbinom_relative_variance");
  s.average = get_double_or_default(j, "average");
  s.variance = get_double_or_default(j, "variance");
  s.relative_variance = get_double_or_default(j, "relative_variance");
}
  
// A map<string,string> member, or an empty map if the key is absent (a summary written before
// the member existed). Read item by item: this json.hpp cannot convert a JSON object to
// map<string,string> in one get<>() with a standard library that has string_view.
static map<string, string> get_string_map_or_empty(const json& j, const string& key)
{
  map<string, string> return_value;
  if (!j.count(key)) return return_value;
  const json& object = j.at(key);
  for (json::const_iterator it = object.begin(); it != object.end(); ++it)
    return_value[it.key()] = it.value().get<string>();
  return return_value;
}

// AnalyzeFastqSummary
void to_json(json& j, const AnalyzeFastqSummary& s)
{
  j = json{
    {"read_length_min", s.read_length_min},
    {"read_length_max", s.read_length_max},
    {"read_length_avg", s.read_length_avg},
    {"num_original_reads", s.num_original_reads},
    {"num_filtered_too_short_reads", s.num_filtered_too_short_reads},
    {"num_filtered_same_base_reads", s.num_filtered_same_base_reads},
    {"num_filtered_too_many_N_reads", s.num_filtered_too_many_N_reads},
    {"num_filtered_coverage_limit_reads", s.num_filtered_coverage_limit_reads},
    {"num_reads", s.num_reads},
    {"min_quality_score", s.min_quality_score},
    {"max_quality_score", s.max_quality_score},
    {"num_original_bases", s.num_original_bases},
    {"num_bases", s.num_bases},
    {"reads_were_split", s.reads_were_split},
    {"original_read_length_q99", s.original_read_length_q99},
    {"quality_format_original", s.quality_format_original},
    {"quality_format", s.quality_format},
    {"converted_fastq_name", s.converted_fastq_name},
    {"long_read_pair_source", s.long_read_pair_source},
    {"long_read_pair_mate", s.long_read_pair_mate},
    {"read_name_file_index", s.read_name_file_index},
    {"replaced_constant_base_quality", s.replaced_constant_base_quality},
    {"read_type", s.read_type},
    {"read_type_source", s.read_type_source},
    {"junction_adapter_name", s.junction_adapter_name},
    {"junction_adapter_fraction", s.junction_adapter_fraction},
    {"junction_adapter_trimmed", s.junction_adapter_trimmed},
    {"num_junction_adapter_trimmed_reads", s.num_junction_adapter_trimmed_reads},
    {"num_junction_adapter_trimmed_bases", s.num_junction_adapter_trimmed_bases},
  };
}

void from_json(const json& j, AnalyzeFastqSummary& s)
{
  s.read_length_min = j.at("read_length_min").get<uint32_t>();
  s.read_length_max = j.at("read_length_max").get<uint32_t>();
  s.read_length_avg = get_double_or_default(j, "read_length_avg");
  s.num_original_reads = j.at("num_original_reads").get<uint64_t>();
  s.num_filtered_too_short_reads = j.at("num_filtered_too_short_reads").get<uint64_t>();
  s.num_filtered_same_base_reads = j.at("num_filtered_same_base_reads").get<uint64_t>();
  s.num_filtered_too_many_N_reads = j.at("num_filtered_too_many_N_reads").get<uint64_t>();
  s.num_filtered_coverage_limit_reads = j.at("num_filtered_coverage_limit_reads").get<uint64_t>();
  s.num_reads = j.at("num_reads").get<uint64_t>();
  s.min_quality_score = j.at("min_quality_score").get<uint32_t>();
  s.max_quality_score = j.at("max_quality_score").get<uint32_t>();
  s.num_original_bases = j.at("num_original_bases").get<uint64_t>();
  s.num_bases = j.at("num_bases").get<uint64_t>();
  s.reads_were_split = j.at("reads_were_split").get<bool>();
  s.original_read_length_q99 = j.count("original_read_length_q99") ? j.at("original_read_length_q99").get<uint32_t>() : 0;
  s.quality_format_original = j.at("quality_format_original").get<string>();
  s.quality_format = j.at("quality_format").get<string>();
  s.converted_fastq_name = j.at("converted_fastq_name").get<string>();
  // Absent from summaries written before synthetic long-read pairs existed
  s.long_read_pair_source = j.count("long_read_pair_source") ? j.at("long_read_pair_source").get<string>() : "";
  s.long_read_pair_mate = j.count("long_read_pair_mate") ? j.at("long_read_pair_mate").get<uint32_t>() : 0;
  s.read_name_file_index = j.count("read_name_file_index") ? j.at("read_name_file_index").get<uint32_t>() : 0;
  s.replaced_constant_base_quality = j.count("replaced_constant_base_quality") ? j.at("replaced_constant_base_quality").get<int32_t>() : -1;
  // Absent from summaries written before read types existed
  s.read_type = j.count("read_type") ? j.at("read_type").get<string>() : "";
  s.read_type_source = j.count("read_type_source") ? j.at("read_type_source").get<string>() : "";
  // Absent from summaries written before mate-pair junction adapters were detected
  s.junction_adapter_name = j.count("junction_adapter_name") ? j.at("junction_adapter_name").get<string>() : "";
  s.junction_adapter_fraction = j.count("junction_adapter_fraction") ? get_double_or_default(j, "junction_adapter_fraction") : 0.0;
  s.junction_adapter_trimmed = j.count("junction_adapter_trimmed") ? j.at("junction_adapter_trimmed").get<bool>() : false;
  s.num_junction_adapter_trimmed_reads = j.count("num_junction_adapter_trimmed_reads") ? j.at("num_junction_adapter_trimmed_reads").get<uint64_t>() : 0;
  s.num_junction_adapter_trimmed_bases = j.count("num_junction_adapter_trimmed_bases") ? j.at("num_junction_adapter_trimmed_bases").get<uint64_t>() : 0;
}
  
// PreprocessAlignmentsSummary
void to_json(json& j, const PreprocessAlignmentsSummary& s)
{
  j = json{
    {"aligned_reads", s.aligned_reads},
    {"alignments", s.alignments},
    {"alignments_split_on_indels", s.alignments_split_on_indels},
    {"reads_with_alignments_split_on_indels", s.reads_with_alignments_split_on_indels},
    {"split_alignments", s.split_alignments},
    {"reads_with_split_alignments", s.reads_with_split_alignments},
  };
}

void from_json(const json& j, PreprocessAlignmentsSummary& s)
{
  s.aligned_reads = j.at("aligned_reads").get<uint64_t>();
  s.alignments = j.at("alignments").get<uint64_t>();
  s.alignments_split_on_indels = j.at("alignments_split_on_indels").get<uint64_t>();
  s.reads_with_alignments_split_on_indels = j.at("reads_with_alignments_split_on_indels").get<uint64_t>();
  s.split_alignments = j.at("split_alignments").get<uint64_t>();
  s.reads_with_split_alignments = j.at("reads_with_split_alignments").get<uint64_t>();
}

// CandidateJunctionSummary
void to_json(json& j, const CandidateJunctionSummary& s)
{
  j = json{
    {"total_number", s.total_number},
    {"total_length", s.total_length},
    {"accepted_number", s.accepted_number},
    {"accepted_length", s.accepted_length},
    {"accepted_pos_hash_score_cutoff", s.accepted_pos_hash_score_cutoff},
    {"passed_alignment_pairs_considered", s.passed_alignment_pairs_considered},
    {"pos_hash_score_distribution", s.pos_hash_score_distribution},
  };
}

void from_json(const json& j, CandidateJunctionSummary& s)
{
  s.total_number = j.at("total_number").get<uint64_t>();
  s.total_length = j.at("total_length").get<uint64_t>();
  s.accepted_number = j.at("accepted_number").get<uint64_t>();
  s.accepted_length = j.at("accepted_length").get<uint64_t>();
  s.accepted_pos_hash_score_cutoff = j.at("accepted_pos_hash_score_cutoff").get<uint64_t>();
  s.passed_alignment_pairs_considered = j.at("passed_alignment_pairs_considered").get<uint64_t>();
  s.pos_hash_score_distribution = j.at("pos_hash_score_distribution").get<PosHashScoreDistribution>();
}

// SequenceConversionSummmary
void to_json(json& j, const SequenceConversionSummary& s)
{
  j = json {
    {"read_length_avg", s.read_length_avg},
    {"max_qual", s.max_qual},
    {"num_reads", s.num_reads},
    {"num_original_reads", s.num_original_reads},
    {"num_bases", s.num_bases},
    {"num_original_bases", s.num_original_bases},
    {"reads", s.reads},
    {"total_reference_sequence_length", s.total_reference_sequence_length},
    {"read_length_max", s.read_length_max},
    {"read_length_min", s.read_length_min},
    {"constant_base_quality_files", s.constant_base_quality_files},
    {"constant_base_quality_replacement", s.constant_base_quality_replacement},
    {"read_file_types", s.read_file_types},
    {"read_file_type_sources", s.read_file_type_sources},
  };
}

void from_json(const json& j, SequenceConversionSummary& s)
{
  s.read_length_avg = static_cast<float>(get_double_or_default(j, "read_length_avg"));
  s.max_qual = j.at("max_qual").get<uint32_t>();
  s.num_reads = j.at("num_reads").get<uint64_t>();
  s.num_original_reads = j.at("num_original_reads").get<uint64_t>();
  s.num_bases = j.at("num_bases").get<uint64_t>();
  s.num_original_bases = j.at("num_original_bases").get<uint64_t>();
  s.reads = j.at("reads").get<map<string, AnalyzeFastqSummary> >();
  s.total_reference_sequence_length = j.at("total_reference_sequence_length").get<uint64_t>();
  s.read_length_max = j.at("read_length_max").get<uint32_t>();
  s.read_length_min = j.at("read_length_min").get<uint32_t>();
  // Absent from summaries written before constant base qualities were detected
  s.constant_base_quality_files = j.count("constant_base_quality_files") ? j.at("constant_base_quality_files").get<map<string, uint32_t> >() : map<string, uint32_t>();
  s.constant_base_quality_replacement = j.count("constant_base_quality_replacement") ? j.at("constant_base_quality_replacement").get<uint32_t>() : 0;
  // Absent from summaries written before read types existed
  s.read_file_types = get_string_map_or_empty(j, "read_file_types");
  s.read_file_type_sources = get_string_map_or_empty(j, "read_file_type_sources");
}

// cErrorCountSummary
void to_json(json& j, const ErrorCountSummary& s)
{
  j = json{
    {"no_pos_hash_per_position_pr", s.no_pos_hash_per_position_pr}
  };
}

void from_json(const json& j, ErrorCountSummary& s)
{
  s.no_pos_hash_per_position_pr = get_double_or_default(j, "no_pos_hash_per_position_pr");
}
  
void to_json(json& j, const CoverageSummaries& s)
{
  for (CoverageSummaries::const_iterator it = s.begin(); it != s.end(); it++) {
    j[it->first] = it->second;
  }
}

void from_json(const json& j, CoverageSummaries& s)
{
  for (json::const_iterator it = j.begin(); it != j.end(); ++it) {
    s[it.key()] = it.value();
  }
}
  
void to_json(json& j, const ErrorCountSummaries& s)
{
  for (ErrorCountSummaries::const_iterator it = s.begin(); it != s.end(); it++) {
    j[it->first] = it->second;
  }
}

void from_json(const json& j, ErrorCountSummaries& s)
{
  for (json::const_iterator it = j.begin(); it != j.end(); ++it) {
    s[it.key()] = it.value();
  }
}

// PairedMappingDistanceDistributionSummary
void to_json(json& j, const PairedMappingDistanceDistributionSummary& s)
{
  j = json{
    {"median", s.median},
    {"mad", s.mad},
    {"distance_cutoff", s.distance_cutoff},
    {"majority_orientation", s.majority_orientation},
    {"mapped_pairs", s.mapped_pairs},
    {"concordant_pairs", s.concordant_pairs},
  };
}

void from_json(const json& j, PairedMappingDistanceDistributionSummary& s)
{
  s.median = get_double_or_default(j, "median");
  s.mad = get_double_or_default(j, "mad");
  s.distance_cutoff = get_double_or_default(j, "distance_cutoff");
  s.majority_orientation = j.at("majority_orientation").get<string>();
  s.mapped_pairs = j.value("mapped_pairs", 0.0);
  s.concordant_pairs = j.value("concordant_pairs", 0.0);
}

void to_json(json& j, const PairedMappingDistanceDistributionSummaries& s)
{
  for (PairedMappingDistanceDistributionSummaries::const_iterator it = s.begin(); it != s.end(); it++) {
    j[it->first] = it->second;
  }
}

void from_json(const json& j, PairedMappingDistanceDistributionSummaries& s)
{
  for (json::const_iterator it = j.begin(); it != j.end(); ++it) {
    s[it.key()] = it.value();
  }
}

// Summary
// SoftClippingSummary
void to_json(json& j, const SoftClippingSummary& s)
{
  j = json{
    {"total_spanning_read_bases", s.total_spanning_read_bases},
    {"total_spanning_read_bases_forward", s.total_spanning_read_bases_forward},
    {"total_spanning_read_bases_reverse", s.total_spanning_read_bases_reverse},
    {"total_clipped_read_ends", s.total_clipped_read_ends},
    {"soft_clipping_rate", s.soft_clipping_rate},
    {"total_agreeing_clipped_read_ends", s.total_agreeing_clipped_read_ends},
    {"total_strand_pure_agreeing_clipped_read_ends", s.total_strand_pure_agreeing_clipped_read_ends},
    {"soft_clipping_null_rate", s.soft_clipping_null_rate},
    {"soft_clipping_dispersion", s.soft_clipping_dispersion},
    {"soft_clipping_pearson_phi", s.soft_clipping_pearson_phi},
    {"soft_clipping_tested_positions", s.soft_clipping_tested_positions},
    {"soft_clipping_trimmed_positions", s.soft_clipping_trimmed_positions},
    {"soft_clipping_mean_tested_reads", s.soft_clipping_mean_tested_reads},
  };
}

void from_json(const json& j, SoftClippingSummary& s)
{
  s.total_spanning_read_bases = j.at("total_spanning_read_bases").get<uint64_t>();
  s.total_clipped_read_ends = j.at("total_clipped_read_ends").get<uint64_t>();
  s.soft_clipping_rate = get_double_or_default(j, "soft_clipping_rate");
  // Defaulted: a summary written before these fields existed must still load.
  s.total_spanning_read_bases_forward = get_uint64_or_default(j, "total_spanning_read_bases_forward");
  s.total_spanning_read_bases_reverse = get_uint64_or_default(j, "total_spanning_read_bases_reverse");
  s.total_agreeing_clipped_read_ends = get_uint64_or_default(j, "total_agreeing_clipped_read_ends");
  s.total_strand_pure_agreeing_clipped_read_ends = get_uint64_or_default(j, "total_strand_pure_agreeing_clipped_read_ends");
  s.soft_clipping_null_rate = get_double_or_default(j, "soft_clipping_null_rate");
  s.soft_clipping_dispersion = get_double_or_default(j, "soft_clipping_dispersion");
  s.soft_clipping_pearson_phi = get_double_or_default(j, "soft_clipping_pearson_phi");
  s.soft_clipping_tested_positions = get_uint64_or_default(j, "soft_clipping_tested_positions");
  s.soft_clipping_trimmed_positions = get_uint64_or_default(j, "soft_clipping_trimmed_positions");
  s.soft_clipping_mean_tested_reads = get_double_or_default(j, "soft_clipping_mean_tested_reads");
}

void to_json(json& j, const DiscordantPairSummary& s)
{
  j = json{
    {"read_length_avg", s.read_length_avg},
    {"pair_distance_median", s.pair_distance_median},
    {"pair_distance_mad", s.pair_distance_mad},
    {"pair_distance_cutoff", s.pair_distance_cutoff},
    {"pair_orientation", s.pair_orientation},
    {"crossing_reference_seq_id", s.crossing_reference_seq_id},
    {"crossing_reference_coverage", s.crossing_reference_coverage},
    {"expected_concordant_crossing", s.expected_concordant_crossing},
    {"crossing_use_empirical", s.crossing_use_empirical},
    {"crossing_normal_positions", s.crossing_normal_positions},
    {"frequency_cutoff", s.frequency_cutoff},
    {"skew_cutoff", s.skew_cutoff},
    {"minimum_crossing", s.minimum_crossing},
    {"skew_in_force", s.skew_in_force},
    {"background_e_value_cutoff", s.background_e_value_cutoff},
    {"minimum_pairs_option", s.minimum_pairs_option},
    {"minimum_pairs_used", s.minimum_pairs_used},
    {"candidate_junctions", s.candidate_junctions},
    {"background_mean", s.background_mean},
    {"background_size", s.background_size},
    {"insert_tail_pairs", s.insert_tail_pairs},
    {"insert_tail_expected_3", s.insert_tail_expected_3},
    {"insert_tail_expected_4", s.insert_tail_expected_4},
    {"items_tested", s.items_tested},
    {"items_dropped_unsupported", s.items_dropped_unsupported},
    {"items_merged_duplicate", s.items_merged_duplicate},
    {"items_accepted", s.items_accepted},
    {"items_rejected_frequency", s.items_rejected_frequency},
    {"items_rejected_skew", s.items_rejected_skew},
    {"items_rejected_support", s.items_rejected_support},
    {"items_rejected_insert_tail", s.items_rejected_insert_tail},
    {"items_sibling_pooled", s.items_sibling_pooled},
    {"items_ignored_circular", s.items_ignored_circular},
  };
}

void from_json(const json& j, DiscordantPairSummary& s)
{
  // All defaulted: a summary written before DP reporting existed must still load.
  s.read_length_avg = get_double_or_default(j, "read_length_avg");
  s.pair_distance_median = get_double_or_default(j, "pair_distance_median");
  s.pair_distance_mad = get_double_or_default(j, "pair_distance_mad");
  s.pair_distance_cutoff = get_double_or_default(j, "pair_distance_cutoff");
  s.pair_orientation = j.count("pair_orientation") ? j.at("pair_orientation").get<string>() : string("");
  s.crossing_reference_seq_id = j.count("crossing_reference_seq_id") ? j.at("crossing_reference_seq_id").get<string>() : string("");
  s.crossing_reference_coverage = get_double_or_default(j, "crossing_reference_coverage");
  s.expected_concordant_crossing = get_double_or_default(j, "expected_concordant_crossing");
  s.crossing_use_empirical = j.count("crossing_use_empirical") ? j.at("crossing_use_empirical").get<bool>() : true;
  s.crossing_normal_positions = get_uint64_or_default(j, "crossing_normal_positions");
  s.frequency_cutoff = get_double_or_default(j, "frequency_cutoff");
  s.skew_cutoff = get_double_or_default(j, "skew_cutoff");
  s.minimum_crossing = get_double_or_default(j, "minimum_crossing");
  s.skew_in_force = j.count("skew_in_force") ? j.at("skew_in_force").get<bool>() : false;
  s.background_e_value_cutoff = get_double_or_default(j, "background_e_value_cutoff");
  s.minimum_pairs_option = static_cast<int32_t>(get_double_or_default(j, "minimum_pairs_option"));
  s.minimum_pairs_used = static_cast<int32_t>(get_double_or_default(j, "minimum_pairs_used"));
  s.candidate_junctions = get_uint64_or_default(j, "candidate_junctions");
  s.background_mean = get_double_or_default(j, "background_mean");
  s.background_size = get_double_or_default(j, "background_size");
  s.insert_tail_pairs = get_uint64_or_default(j, "insert_tail_pairs");
  s.insert_tail_expected_3 = get_double_or_default(j, "insert_tail_expected_3");
  s.insert_tail_expected_4 = get_double_or_default(j, "insert_tail_expected_4");
  s.items_tested = get_uint64_or_default(j, "items_tested");
  s.items_dropped_unsupported = get_uint64_or_default(j, "items_dropped_unsupported");
  s.items_merged_duplicate = get_uint64_or_default(j, "items_merged_duplicate");
  s.items_accepted = get_uint64_or_default(j, "items_accepted");
  s.items_rejected_frequency = get_uint64_or_default(j, "items_rejected_frequency");
  s.items_rejected_skew = get_uint64_or_default(j, "items_rejected_skew");
  s.items_rejected_support = get_uint64_or_default(j, "items_rejected_support");
  s.items_rejected_insert_tail = get_uint64_or_default(j, "items_rejected_insert_tail");
  s.items_sibling_pooled = get_uint64_or_default(j, "items_sibling_pooled");
  s.items_ignored_circular = get_uint64_or_default(j, "items_ignored_circular");
}

void to_json(json& j, const PairDistanceSummary& s)
{
  j = json{
    {"read_length_avg", s.read_length_avg},
    {"pair_distance_median", s.pair_distance_median},
    {"pair_orientation", s.pair_orientation},
    {"mean_covering_gap", s.mean_covering_gap},
    {"n_effective_tests", s.n_effective_tests},
    {"seed_z_used", s.seed_z_used},
    {"z_iqr_inflation", s.z_iqr_inflation},
    {"region_tail_fit_ok", s.region_tail_fit_ok},
    {"region_tail_log_intercept", s.region_tail_log_intercept},
    {"region_tail_sigma", s.region_tail_sigma},
    {"region_tail_fit_lo", s.region_tail_fit_lo},
    {"region_tail_fit_hi", s.region_tail_fit_hi},
    {"regions_seeded", s.regions_seeded},
    {"pairs_considered", s.pairs_considered},
    {"pairs_ambiguous_placement", s.pairs_ambiguous_placement},
    {"score_cutoff", s.score_cutoff},
    {"items_censoring_corrected", s.items_censoring_corrected},
    {"items_tested", s.items_tested},
    {"items_dropped_score", s.items_dropped_score},
    {"items_accepted", s.items_accepted},
    {"items_rejected_score", s.items_rejected_score},
    {"items_rejected_other", s.items_rejected_other},
  };
}

void from_json(const json& j, PairDistanceSummary& s)
{
  // All defaulted: a summary written before PD reporting existed must still load.
  s.read_length_avg = get_double_or_default(j, "read_length_avg");
  s.pair_distance_median = get_double_or_default(j, "pair_distance_median");
  s.pair_orientation = j.count("pair_orientation") ? j.at("pair_orientation").get<string>() : string("");
  s.mean_covering_gap = get_double_or_default(j, "mean_covering_gap");
  s.n_effective_tests = get_double_or_default(j, "n_effective_tests");
  s.seed_z_used = get_double_or_default(j, "seed_z_used");
  s.z_iqr_inflation = j.count("z_iqr_inflation") ? j.at("z_iqr_inflation").get<double>() : 1.0;
  s.region_tail_fit_ok = j.count("region_tail_fit_ok") ? j.at("region_tail_fit_ok").get<bool>() : false;
  s.region_tail_log_intercept = get_double_or_default(j, "region_tail_log_intercept");
  s.region_tail_sigma = j.count("region_tail_sigma") ? j.at("region_tail_sigma").get<double>() : 1.0;
  s.region_tail_fit_lo = get_double_or_default(j, "region_tail_fit_lo");
  s.region_tail_fit_hi = get_double_or_default(j, "region_tail_fit_hi");
  s.regions_seeded = get_uint64_or_default(j, "regions_seeded");
  s.pairs_considered = get_uint64_or_default(j, "pairs_considered");
  s.pairs_ambiguous_placement = get_uint64_or_default(j, "pairs_ambiguous_placement");
  s.score_cutoff = get_double_or_default(j, "score_cutoff");
  s.items_censoring_corrected = get_uint64_or_default(j, "items_censoring_corrected");
  s.items_tested = get_uint64_or_default(j, "items_tested");
  s.items_dropped_score = get_uint64_or_default(j, "items_dropped_score");
  s.items_accepted = get_uint64_or_default(j, "items_accepted");
  s.items_rejected_score = get_uint64_or_default(j, "items_rejected_score");
  s.items_rejected_other = get_uint64_or_default(j, "items_rejected_other");
}

void to_json(json& j, const MissingPairSummary& s)
{
  j = json{
    {"pair_distance_median", s.pair_distance_median},
    {"window_width", s.window_width},
    {"n_effective_tests", s.n_effective_tests},
    {"null_rate", s.null_rate},
    {"null_rate_raw", s.null_rate_raw},
    {"dispersion", s.dispersion},
    {"dispersion_raw", s.dispersion_raw},
    {"pearson_phi", s.pearson_phi},
    {"tested_columns", s.tested_columns},
    {"trimmed_columns", s.trimmed_columns},
    {"mean_tested_reads", s.mean_tested_reads},
    {"seed_fraction_used", s.seed_fraction_used},
    {"regions_seeded", s.regions_seeded},
    {"score_cutoff", s.score_cutoff},
    {"items_tested", s.items_tested},
    {"items_dropped_score", s.items_dropped_score},
    {"items_dropped_unplaced", s.items_dropped_unplaced},
    {"items_accepted", s.items_accepted},
    {"items_rejected_score", s.items_rejected_score},
    {"items_rejected_other", s.items_rejected_other},
  };
}

void from_json(const json& j, MissingPairSummary& s)
{
  // All defaulted: a summary written before MP reporting existed must still load.
  s.pair_distance_median = get_double_or_default(j, "pair_distance_median");
  s.window_width = get_double_or_default(j, "window_width");
  s.n_effective_tests = get_double_or_default(j, "n_effective_tests");
  s.null_rate = get_double_or_default(j, "null_rate");
  s.null_rate_raw = get_double_or_default(j, "null_rate_raw");
  s.dispersion = get_double_or_default(j, "dispersion");
  s.dispersion_raw = get_double_or_default(j, "dispersion_raw");
  s.pearson_phi = get_double_or_default(j, "pearson_phi");
  s.tested_columns = get_uint64_or_default(j, "tested_columns");
  s.trimmed_columns = get_uint64_or_default(j, "trimmed_columns");
  s.mean_tested_reads = get_double_or_default(j, "mean_tested_reads");
  s.seed_fraction_used = get_double_or_default(j, "seed_fraction_used");
  s.regions_seeded = get_uint64_or_default(j, "regions_seeded");
  s.score_cutoff = get_double_or_default(j, "score_cutoff");
  s.items_tested = get_uint64_or_default(j, "items_tested");
  s.items_dropped_score = get_uint64_or_default(j, "items_dropped_score");
  s.items_dropped_unplaced = get_uint64_or_default(j, "items_dropped_unplaced");
  s.items_accepted = get_uint64_or_default(j, "items_accepted");
  s.items_rejected_score = get_uint64_or_default(j, "items_rejected_score");
  s.items_rejected_other = get_uint64_or_default(j, "items_rejected_other");
}

void to_json(json& j, const CopyNumberSummary& s)
{
  j = json{
    {"otr_detected", s.otr_detected},
    {"origin", s.origin},
    {"terminus", s.terminus},
    {"origin_coverage", s.origin_coverage},
    {"terminus_coverage", s.terminus_coverage},
    {"otr_ratio", s.otr_ratio},
    {"relative_copy_number", s.relative_copy_number},
    {"correction_type", s.correction_type},
    {"breakpoint_source", s.breakpoint_source},
    {"no_coverage_reason", s.no_coverage_reason},
    {"window_size", s.window_size},
    {"window_step", s.window_step},
    {"gc_correction_min", s.gc_correction_min},
    {"gc_correction_max", s.gc_correction_max},
    {"spread_windows", s.spread_windows},
    {"spread_single_copy", s.spread_single_copy},
    {"cv_uncorrected", s.cv_uncorrected},
    {"cv_gc_corrected", s.cv_gc_corrected},
    {"cv_otr_gc_corrected", s.cv_otr_gc_corrected},
  };
}

void from_json(const json& j, CopyNumberSummary& s)
{
  // All defaulted: a summary written before copy number reporting existed must still load.
  s.otr_detected = j.count("otr_detected") ? j.at("otr_detected").get<bool>() : false;
  s.origin = static_cast<int32_t>(get_double_or_default(j, "origin"));
  s.terminus = static_cast<int32_t>(get_double_or_default(j, "terminus"));
  s.origin_coverage = get_double_or_default(j, "origin_coverage");
  s.terminus_coverage = get_double_or_default(j, "terminus_coverage");
  s.otr_ratio = get_double_or_default(j, "otr_ratio");
  s.relative_copy_number = get_double_or_default(j, "relative_copy_number");
  s.correction_type = j.count("correction_type") ? j.at("correction_type").get<string>() : "";
  s.breakpoint_source = j.count("breakpoint_source") ? j.at("breakpoint_source").get<string>() : "";
  s.no_coverage_reason = j.count("no_coverage_reason") ? j.at("no_coverage_reason").get<string>() : "";
  s.window_size = static_cast<int32_t>(get_double_or_default(j, "window_size"));
  s.window_step = static_cast<int32_t>(get_double_or_default(j, "window_step"));
  s.gc_correction_min = get_double_or_default(j, "gc_correction_min");
  s.gc_correction_max = get_double_or_default(j, "gc_correction_max");
  s.spread_windows = get_uint64_or_default(j, "spread_windows");
  s.spread_single_copy = j.count("spread_single_copy") ? j.at("spread_single_copy").get<bool>() : false;
  s.cv_uncorrected = get_double_or_default(j, "cv_uncorrected");
  s.cv_gc_corrected = get_double_or_default(j, "cv_gc_corrected");
  s.cv_otr_gc_corrected = get_double_or_default(j, "cv_otr_gc_corrected");
}

void to_json(json& j, const CopyNumberSummaries& s)
{
  for (CopyNumberSummaries::const_iterator it = s.begin(); it != s.end(); it++) {
    j[it->first] = it->second;
  }
}

void from_json(const json& j, CopyNumberSummaries& s)
{
  for (json::const_iterator it = j.begin(); it != j.end(); ++it) {
    s[it.key()] = it.value();
  }
}

void to_json(json& j, const Summary& s)
{
  j = json{
    {"sequence_conversion", s.sequence_conversion},
    {"candidate_junction", s.candidate_junction},
    {"alignment_resolution", s.alignment_resolution},
    {"preprocess_coverage", s.preprocess_coverage},
    {"unique_coverage", s.unique_coverage},
    {"preprocess_error_count", s.preprocess_error_count},
    {"preprocess_alignments", s.preprocess_alignments},
    {"soft_clipping", s.soft_clipping},
    {"discordant_pair", s.discordant_pair},
    {"pair_distance", s.pair_distance},
    {"missing_pair", s.missing_pair},
    {"copy_number", s.copy_number},
    {"preliminary_paired_mapping_distance_distribution", s.preliminary_paired_mapping_distance_distribution},
    {"paired_mapping_distance_distribution", s.paired_mapping_distance_distribution},
  };
}

void from_json(const json& j, Summary& s)
{
  s.alignment_resolution = j.at("alignment_resolution").get<AlignmentResolutionSummary>();
  s.preprocess_coverage = j.at("preprocess_coverage").get<CoverageSummaries>();
  s.unique_coverage = j.at("unique_coverage").get<CoverageSummaries>();
  s.preprocess_alignments = j.at("preprocess_alignments").get<PreprocessAlignmentsSummary>();
  s.candidate_junction = j.at("candidate_junction").get<CandidateJunctionSummary>();
  s.sequence_conversion = j.at("sequence_conversion").get<SequenceConversionSummary>();
  s.preprocess_error_count = j.at("preprocess_error_count").get<ErrorCountSummaries>();
  if (j.count("soft_clipping"))
    s.soft_clipping = j.at("soft_clipping").get<SoftClippingSummary>();
  if (j.count("discordant_pair"))
    s.discordant_pair = j.at("discordant_pair").get<DiscordantPairSummary>();
  if (j.count("pair_distance"))
    s.pair_distance = j.at("pair_distance").get<PairDistanceSummary>();
  if (j.count("missing_pair"))
    s.missing_pair = j.at("missing_pair").get<MissingPairSummary>();
  if (j.count("copy_number"))
    s.copy_number = j.at("copy_number").get<CopyNumberSummaries>();
  if (j.count("preliminary_paired_mapping_distance_distribution"))
    s.preliminary_paired_mapping_distance_distribution = j.at("preliminary_paired_mapping_distance_distribution").get<PairedMappingDistanceDistributionSummaries>();
  if (j.count("paired_mapping_distance_distribution"))
    s.paired_mapping_distance_distribution = j.at("paired_mapping_distance_distribution").get<PairedMappingDistanceDistributionSummaries>();
}

PublicReadFileSummary::PublicReadFileSummary(const ReadFileSummary &rfs, const AnalyzeFastqSummary &afs)
{
  read_length_min = afs.read_length_min;
  read_length_max = afs.read_length_max;
  read_length_avg = afs.read_length_avg;
  num_original_reads = afs.num_original_reads;
  num_filtered_too_short_reads = afs.num_filtered_too_short_reads;
  num_filtered_same_base_reads = afs.num_filtered_same_base_reads;
  num_filtered_too_many_N_reads = afs.num_filtered_too_many_N_reads;
  num_reads = afs.num_reads;
  min_quality_score = afs.min_quality_score;
  max_quality_score = afs.max_quality_score;
  num_original_bases = afs.num_original_bases;
  num_bases = afs.num_bases;
  reads_were_split = afs.reads_were_split;
  quality_format_original = afs.quality_format_original;
  read_type = afs.read_type;
  read_type_source = afs.read_type_source;
  quality_format = afs.quality_format;
  
  num_aligned_reads = rfs.num_total_reads - rfs.num_unmapped_reads;
  num_aligned_bases = rfs.num_total_bases - rfs.num_unmapped_read_bases;
  fraction_aligned_reads = static_cast<double>(num_aligned_reads) / static_cast<double>(rfs.num_total_reads);
  fraction_aligned_bases = static_cast<double>(num_aligned_bases) / static_cast<double>(rfs.num_total_bases);
}

  
PublicReadSummary::PublicReadSummary(const Summary &s)
{
  
  for(map<string,AnalyzeFastqSummary>::const_iterator it = s.sequence_conversion.reads.begin();
      it != s.sequence_conversion.reads.end(); it++) {
    
    string seq_key = it->first;
    this->read_file.emplace(seq_key, PublicReadFileSummary(s.alignment_resolution.read_file.at(seq_key), it->second));
  }
  
  total_reads = s.alignment_resolution.total_reads;
  total_bases = s.alignment_resolution.total_bases;
  total_aligned_reads = s.alignment_resolution.total_reads - s.alignment_resolution.total_unmapped_reads;
  total_aligned_bases = s.alignment_resolution.total_bases - s.alignment_resolution.total_unmapped_read_bases;
  total_fraction_aligned_reads = static_cast<double>(total_aligned_reads) / static_cast<double>(s.alignment_resolution.total_reads);
  total_fraction_aligned_bases = static_cast<double>(total_aligned_bases) / static_cast<double>(s.alignment_resolution.total_bases);

  constant_base_quality_files = s.sequence_conversion.constant_base_quality_files;
  constant_base_quality_replacement = s.sequence_conversion.constant_base_quality_replacement;
  read_file_types = s.sequence_conversion.read_file_types;
  read_file_type_sources = s.sequence_conversion.read_file_type_sources;
}

  
PublicReferenceSummary::PublicReferenceSummary(
                                               const AlignmentResolutionReferenceSummary &arrs,
                                               const CoverageSummary &cs,
                                               const cAnnotatedSequence &r,
                                               const cReferenceSequenceSettings &rss
                                               )
{
  length = r.get_sequence_length();
  num_features = r.m_features.size();
  num_genes = r.m_genes.size();
  num_repeats = r.m_repeats.size();
  
  num_reads_mapped_to_reference = arrs.reads_mapped_to_reference;
  num_bases_mapped_to_reference = arrs.bases_mapped_to_reference;
  
  coverage_deletion_coverage_propagation_cutoff = cs.deletion_coverage_propagation_cutoff;
  coverage_deletion_coverage_seed_cutoff = cs.deletion_coverage_seed_cutoff;
  coverage_nbinom_size_parameter = cs.nbinom_size_parameter;
  coverage_nbinom_mean_parameter = cs.nbinom_mean_parameter;
  coverage_nbinom_prob_parameter = cs.nbinom_prob_parameter;
  coverage_nbinom_variance = cs.nbinom_variance;
  coverage_nbinom_relative_variance = cs.nbinom_relative_variance;
  coverage_average = cs.average;
  coverage_variance = cs.variance;
  coverage_relative_variance = cs.relative_variance;
  
  coverage_group = rss.m_seq_id_to_coverage_group_map.at(r.m_seq_id);
  junction_only = rss.m_junction_only_seq_id_set.count(r.m_seq_id);
}
  
PublicReferencesSummary::PublicReferencesSummary(
                                                 const Summary &s,
                                                 const cReferenceSequences& r,
                                                 const cReferenceSequenceSettings &rss
                                                 )
{
  total_length = r.get_total_length();
  total_features = 0;
  total_genes = 0;
  total_repeats = 0;
  
  for(size_t i = 0; i != s.alignment_resolution.reference.size(); i++) {
    const cAnnotatedSequence& seq = r.at(i);
    const string& seq_id = seq.m_seq_id;
    
    total_features += seq.m_features.size();
    total_genes += seq.m_genes.size();
    total_repeats += seq.m_repeats.size();
    
    this->reference.emplace(
                            seq_id,
                            PublicReferenceSummary(
                                                   s.alignment_resolution.reference.at(i),
                                                   s.unique_coverage.find(seq_id) != s.unique_coverage.end() ? s.unique_coverage.at(seq_id) : CoverageSummary(),
                                                   seq,
                                                   rss
                                                   )
                            );

    // Needs the whole Summary and the full reference list to find the baseline, neither of which
    // PublicReferenceSummary's constructor is given, so it is filled in here.
    this->reference.at(seq_id).coverage_relative = seq_relative_coverage(s, r, seq_id);
  }
}

PublicOptionsSummary::PublicOptionsSummary(const Settings &t)
{
  //! Settings: Workflow
  custom_run_name = t.custom_run_name;
  sample_name = t.sample_name;
  genbank_field_for_seq_id = t.genbank_field_for_seq_id;
  num_processors = t.num_processors;
  filter_reads = t.filter_reads;
  predict_new_junctions = t.predict_new_junctions;
  predict_read_alignments = t.predict_read_alignments;
  predict_missing_coverage = t.predict_missing_coverage;
  no_evidence_html = t.no_evidence_html;
  
  //! Settings: Read File
  aligned_sam_mode = t.aligned_sam_mode;
  read_file_coverage_fold_limit = t.read_file_coverage_fold_limit;
  read_file_read_length_min = t.read_file_read_length_min;
  read_file_max_same_base_fraction = t.read_file_max_same_base_fraction;
  read_file_max_N_fraction = t.read_file_max_N_fraction;
  read_file_long_read_trigger_length = t.read_file_long_read_trigger_length;
  read_file_long_read_split_length = t.read_file_long_read_split_length;
  read_file_long_read_distribute_remainder = t.read_file_long_read_distribute_remainder;
  detect_constant_base_quality = t.detect_constant_base_quality;
  trim_mate_pair_junction_adapters = t.trim_mate_pair_junction_adapters;
  constant_base_quality_replacement = t.constant_base_quality_replacement;
  
  //! Settings: Read Alignment
  bowtie2_stage1 = t.bowtie2_stage1;
  bowtie2_stage2 = t.bowtie2_stage2;
  bowtie2_junction = t.bowtie2_junction;
  bowtie2_junction_maximum_alignments_to_consider_per_read = t.bowtie2_junction_maximum_alignments_to_consider_per_read;
  bowtie2_genome_maximum_alignments_to_consider_per_read = t.bowtie2_genome_maximum_alignments_to_consider_per_read;
  minimum_mapping_quality = t.minimum_mapping_quality;
  require_match_length = t.require_match_length;
  require_match_fraction = t.require_match_fraction;
  maximum_read_mismatches = t.maximum_read_mismatches;
  
  //! Settings: Candidate Junction
  junction_indel_split_length = t.junction_indel_split_length;
  required_both_unique_length_per_side = t.required_both_unique_length_per_side;
  required_both_unique_length_per_side_fraction = t.required_both_unique_length_per_side_fraction;
  required_one_unique_length_per_side = t.required_one_unique_length_per_side;
  unmatched_end_minimum_read_length = t.unmatched_end_minimum_read_length;
  unmatched_end_length_factor = t.unmatched_end_length_factor;
  maximum_junction_sequence_insertion_length = t.maximum_junction_sequence_insertion_length;
  maximum_junction_sequence_overlap_length = t.maximum_junction_sequence_overlap_length;
  maximum_junction_sequence_negative_overlap_length_fraction = t.maximum_junction_sequence_negative_overlap_length_fraction;
  maximum_junction_sequence_negative_overlap_length_minimum = t.maximum_junction_sequence_negative_overlap_length_minimum;
  maximum_junction_sequence_positive_overlap_length_fraction = t.maximum_junction_sequence_positive_overlap_length_fraction;
  maximum_junction_sequence_positive_overlap_length_minimum = t.maximum_junction_sequence_positive_overlap_length_minimum;
  highly_redundant_junction_ignore_passed_pair_limit = t.highly_redundant_junction_ignore_passed_pair_limit;
  maximum_junction_sequence_passed_alignment_pairs_to_consider = t.maximum_junction_sequence_passed_alignment_pairs_to_consider;
  minimum_candidate_junction_pos_hash_score = t.minimum_candidate_junction_pos_hash_score;
  minimum_candidate_junctions = t.minimum_candidate_junctions;
  maximum_candidate_junctions = t.maximum_candidate_junctions;
  maximum_candidate_junction_length_factor = t.maximum_candidate_junction_length_factor;
  
  //! Settings: Alignment Resolution
  add_split_junction_sides = t.add_split_junction_sides;
  minimum_alignment_resolution_pos_hash_score = t.minimum_alignment_resolution_pos_hash_score;
  minimum_pr_no_read_start_per_position = t.minimum_pr_no_read_start_per_position;
  junction_allow_suboptimal_matches = t.junction_allow_suboptimal_matches;
  junction_minimum_side_match = t.junction_minimum_side_match;
  junction_pos_hash_neg_log10_p_value_cutoff = t.junction_pos_hash_neg_log10_p_value_cutoff;
  junction_side_quality_cutoff = t.junction_side_quality_cutoff;
  junction_low_quality_side_p_value_cutoff = t.junction_low_quality_side_p_value_cutoff;
  
  //! Settings: Mutation Identification
  user_evidence_genome_diff_file_name = t.user_evidence_genome_diff_file_name;
  apply_check_genome_diff_file_name = t.apply_check_genome_diff_file_name;
  base_quality_cutoff = t.base_quality_cutoff;
  quality_score_trim = t.quality_score_trim;
  deletion_coverage_propagation_cutoff = t.deletion_coverage_propagation_cutoff;
  deletion_coverage_seed_cutoff = t.deletion_coverage_seed_cutoff;
  polymorphism_prediction = t.polymorphism_prediction;
  mixed_base_prediction = t.mixed_base_prediction;
  targeted_sequencing = t.targeted_sequencing;
  print_mutation_identification_per_position_file = t.print_mutation_identification_per_position_file;
  mutation_log10_e_value_cutoff = t.mutation_log10_e_value_cutoff;
  consensus_minimum_variant_coverage_each_strand = t.consensus_minimum_variant_coverage_each_strand;
  consensus_minimum_total_coverage_each_strand = t.consensus_minimum_total_coverage_each_strand;
  consensus_minimum_variant_coverage = t.consensus_minimum_variant_coverage;
  consensus_minimum_total_coverage = t.consensus_minimum_total_coverage;
  consensus_frequency_cutoff = t.consensus_frequency_cutoff;
  consensus_reject_indel_homopolymer_length = t.consensus_reject_indel_homopolymer_length;
  consensus_reject_surrounding_homopolymer_length = t.consensus_reject_surrounding_homopolymer_length;
  polymorphism_log10_e_value_cutoff = t.polymorphism_log10_e_value_cutoff;
  polymorphism_fisher_strand_p_value_cutoff = t.polymorphism_fisher_strand_p_value_cutoff;
  polymorphism_ks_quality_p_value_cutoff = t.polymorphism_ks_quality_p_value_cutoff;
  polymorphism_frequency_cutoff = t.polymorphism_frequency_cutoff;
  polymorphism_minimum_variant_coverage_each_strand = t.polymorphism_minimum_variant_coverage_each_strand;
  polymorphism_minimum_total_coverage_each_strand = t.polymorphism_minimum_total_coverage_each_strand;
  polymorphism_minimum_variant_coverage = t.polymorphism_minimum_variant_coverage;
  polymorphism_minimum_total_coverage = t.polymorphism_minimum_total_coverage;
  polymorphism_reject_indel_homopolymer_length = t.polymorphism_reject_indel_homopolymer_length;
  polymorphism_reject_surrounding_homopolymer_length = t.polymorphism_reject_surrounding_homopolymer_length;
  no_indel_polymorphisms = t.polymorphism_no_indels;
  
  //! Settings: Mutation Prediction
  size_cutoff_AMP_becomes_INS_DEL_mutation = t.size_cutoff_AMP_becomes_INS_DEL_mutation;
  ignore_within_this_multiple_of_average_read_length_of_contig_end = t.ignore_within_this_multiple_of_average_read_length_of_contig_end;
  
  //! Settings: Output
  max_flanking_bases = t.max_flanking_columns;
  max_displayed_reads = t.max_displayed_reads;
  no_javascript = t.no_javascript;
  header_genome_diff_file_name = t.header_genome_diff_file_name;
  max_nucleotides_to_show_in_tables = t.max_nucleotides_to_show_in_tables;
  max_rejected_read_alignment_evidence_to_show = t.max_rejected_read_alignment_evidence_to_show;
  max_rejected_junction_evidence_to_show = t.max_rejected_junction_evidence_to_show;
}
  
  PublicSummary::PublicSummary(const Summary &s, const Settings &t, const cReferenceSequences &r)
  : reads(s)
  , references(s, r, t.refseq_settings)
  , options(t)
  , soft_clipping(s.soft_clipping)
  , discordant_pair(s.discordant_pair)
  , pair_distance(s.pair_distance)
  , missing_pair(s.missing_pair)
  , copy_number(s.copy_number)
  , preliminary_paired_mapping_distance_distribution(s.preliminary_paired_mapping_distance_distribution)
  , paired_mapping_distance_distribution(s.paired_mapping_distance_distribution)
{ }
  
// PublicReadFileSummary
void to_json(json& j, const PublicReadFileSummary& s)
{
  j = json{
    {"read_length_min", s.read_length_min},
    {"read_length_max", s.read_length_max},
    {"read_length_avg", s.read_length_avg},
    {"num_original_reads", s.num_original_reads},
    {"num_filtered_too_short_reads", s.num_filtered_too_short_reads},
    {"num_filtered_same_base_reads", s.num_filtered_same_base_reads},
    {"num_filtered_too_many_N_reads", s.num_filtered_too_many_N_reads},
    
    {"num_reads", s.num_reads},
    {"min_quality_score", s.min_quality_score},
    {"max_quality_score", s.max_quality_score},
    {"num_original_bases", s.num_original_bases},
    {"num_bases", s.num_bases},
    {"reads_were_split", s.reads_were_split},
    {"read_type", s.read_type},
    {"read_type_source", s.read_type_source},
    {"quality_format_original", s.quality_format_original},
    {"quality_format", s.quality_format},
    
    {"num_aligned_reads", s.num_aligned_reads},
    {"num_aligned_bases", s.num_aligned_bases},
    {"fraction_aligned_reads", s.fraction_aligned_reads},
    {"fraction_aligned_bases", s.fraction_aligned_bases},
  };
}
  
void from_json(const json& j, PublicReadFileSummary& s)
{
  s.read_length_min = j.at("read_length_min").get<uint32_t>();
  s.read_length_max = j.at("read_length_max").get<uint32_t>();
  s.read_length_avg = get_double_or_default(j, "read_length_avg");
  s.num_original_reads = j.at("num_original_reads").get<uint64_t>();
  s.num_filtered_too_short_reads = j.at("num_filtered_too_short_reads").get<uint64_t>();
  s.num_filtered_same_base_reads = j.at("num_filtered_same_base_reads").get<uint64_t>();
  s.num_filtered_too_many_N_reads = j.at("num_filtered_too_many_N_reads").get<uint64_t>();
  
  s.num_reads = j.at("num_reads").get<uint64_t>();
  s.min_quality_score = j.at("min_quality_score").get<uint32_t>();
  s.max_quality_score = j.at("max_quality_score").get<uint32_t>();
  s.num_original_bases = j.at("num_original_bases").get<uint64_t>();
  s.num_bases = j.at("num_bases").get<uint64_t>();
  s.reads_were_split = j.at("reads_were_split").get<bool>();
  s.read_type = j.count("read_type") ? j.at("read_type").get<string>() : "";
  s.read_type_source = j.count("read_type_source") ? j.at("read_type_source").get<string>() : "";
  s.quality_format_original = j.at("quality_format_original").get<string>();
  s.quality_format = j.at("quality_format").get<string>();

  s.num_aligned_reads = j.at("num_aligned_reads").get<uint64_t>();
  s.num_aligned_bases = j.at("num_aligned_bases").get<uint64_t>();
  s.fraction_aligned_reads = get_double_or_default(j, "fraction_aligned_reads");
  s.fraction_aligned_bases = get_double_or_default(j, "fraction_aligned_bases");
}
  
void to_json(json& j, const PublicReadFileSummaries& s)
{
  for (PublicReadFileSummaries::const_iterator it = s.begin(); it != s.end(); it++) {
    j[it->first] = it->second;
  }
}

void from_json(const json& j, PublicReadFileSummaries& s)
{
  for (json::const_iterator it = j.begin(); it != j.end(); ++it) {
    s[it.key()] = it.value();
  }
}
  
// PublicReadSummary
void to_json(json& j, const PublicReadSummary& s)
{
  
  j = json{
    {"total_reads", s.total_reads},
    {"total_bases", s.total_bases},
    {"total_aligned_reads", s.total_aligned_reads},
    {"total_aligned_bases", s.total_aligned_bases},
    {"total_fraction_aligned_reads", s.total_fraction_aligned_reads},
    {"total_fraction_aligned_bases", s.total_fraction_aligned_bases},
    {"read_file", s.read_file},
    {"constant_base_quality_files", s.constant_base_quality_files},
    {"constant_base_quality_replacement", s.constant_base_quality_replacement},
    {"read_file_types", s.read_file_types},
    {"read_file_type_sources", s.read_file_type_sources},
  };
  
}

void from_json(const json& j, PublicReadSummary& s)
{
  s.total_reads = j.at("total_reads").get<uint64_t>();
  s.total_bases = j.at("total_bases").get<uint64_t>();
  s.total_aligned_reads = j.at("total_aligned_reads").get<uint64_t>();
  s.total_aligned_bases = j.at("total_aligned_bases").get<uint64_t>();
  s.total_fraction_aligned_reads = get_double_or_default(j, "total_fraction_aligned_reads");
  s.total_fraction_aligned_bases = get_double_or_default(j, "total_fraction_aligned_bases");
  s.read_file = j.at("read_file").get<PublicReadFileSummaries>();
  s.constant_base_quality_files = j.count("constant_base_quality_files") ? j.at("constant_base_quality_files").get<map<string, uint32_t> >() : map<string, uint32_t>();
  s.constant_base_quality_replacement = j.count("constant_base_quality_replacement") ? j.at("constant_base_quality_replacement").get<uint32_t>() : 0;
  // Absent from summaries written before read types existed
  s.read_file_types = get_string_map_or_empty(j, "read_file_types");
  s.read_file_type_sources = get_string_map_or_empty(j, "read_file_type_sources");
}
  
// PublicReferenceFileSummary
void to_json(json& j, const PublicReferenceSummary& s)
{
  j = json{
    {"length", s.length},
    {"num_features", s.num_features},
    {"num_genes", s.num_genes},
    {"num_repeats", s.num_repeats},
    
    {"num_reads_mapped_to_reference", s.num_reads_mapped_to_reference},
    {"num_bases_mapped_to_reference", s.num_bases_mapped_to_reference},
    
    {"coverage_deletion_coverage_propagation_cutoff", s.coverage_deletion_coverage_propagation_cutoff},
    {"coverage_deletion_coverage_seed_cutoff", s.coverage_deletion_coverage_seed_cutoff},
    {"coverage_nbinom_size_parameter", s.coverage_nbinom_size_parameter},
    {"coverage_nbinom_mean_parameter", s.coverage_nbinom_mean_parameter},
    {"coverage_nbinom_prob_parameter", s.coverage_nbinom_prob_parameter},
    {"coverage_nbinom_variance", s.coverage_nbinom_variance},
    {"coverage_nbinom_relative_variance", s.coverage_nbinom_relative_variance},
    {"coverage_average", s.coverage_average},
    {"coverage_relative", s.coverage_relative},
    {"coverage_variance", s.coverage_variance},
    {"coverage_relative_variance", s.coverage_relative_variance},
    
    {"coverage_group", s.coverage_group},
    {"junction_only", s.junction_only},
  };
}
  
void from_json(const json& j, PublicReferenceSummary& s)
{
  s.length = j.at("length").get<uint64_t>();
  s.num_features = j.at("num_features").get<uint64_t>();
  s.num_genes = j.at("num_genes").get<uint64_t>();
  s.num_repeats = j.at("num_repeats").get<uint64_t>();
  
  s.num_reads_mapped_to_reference = get_double_or_default(j, "num_reads_mapped_to_reference");
  s.num_bases_mapped_to_reference = get_double_or_default(j, "num_bases_mapped_to_reference");
  
  s.coverage_deletion_coverage_propagation_cutoff = get_double_or_default(j, "coverage_deletion_coverage_propagation_cutoff");
  s.coverage_deletion_coverage_seed_cutoff = get_double_or_default(j, "coverage_deletion_coverage_seed_cutoff");
  s.coverage_nbinom_size_parameter = get_double_or_default(j, "coverage_nbinom_size_parameter");
  s.coverage_nbinom_mean_parameter = get_double_or_default(j, "coverage_nbinom_mean_parameter");
  s.coverage_nbinom_prob_parameter = get_double_or_default(j, "coverage_nbinom_prob_parameter");
  s.coverage_nbinom_variance = get_double_or_default(j, "coverage_nbinom_variance");
  s.coverage_nbinom_relative_variance = get_double_or_default(j, "coverage_nbinom_relative_variance");
  s.coverage_average = get_double_or_default(j, "coverage_average");
  // get_double_or_default, not j.at(): a summary.json written before this field existed must still
  // load, and 0.0 is already this field's "not measurable" value.
  s.coverage_relative = get_double_or_default(j, "coverage_relative");
  s.coverage_variance = get_double_or_default(j, "coverage_variance");
  s.coverage_relative_variance = get_double_or_default(j, "coverage_relative_variance");
  
  
  s.coverage_group = j.at("coverage_group").get<int32_t>();
  s.junction_only = j.at("junction_only").get<bool>();
}
  
// PublicReferenceSummaries
void to_json(json& j, const PublicReferenceSummaries& s)
{
  for (PublicReferenceSummaries::const_iterator it = s.begin(); it != s.end(); it++) {
    j[it->first] = it->second;
  }
}
  
void from_json(const json& j, PublicReferenceSummaries& s)
{
  for (json::const_iterator it = j.begin(); it != j.end(); ++it) {
    s[it.key()] = it.value();
  }
}

// PublicReferencesSummary
void to_json(json& j, const PublicReferencesSummary& s)
{
  j = json{
    {"total_length", s.total_length},
    {"total_features", s.total_features},
    {"total_genes", s.total_genes},
    {"total_repeats", s.total_repeats},
    
    {"reference", s.reference},
  };
}
  
void from_json(const json& j, PublicReferencesSummary& s)
{
  s.total_length = j.at("total_length").get<uint64_t>();
  s.total_features = j.at("total_features").get<uint64_t>();
  s.total_genes = j.at("total_genes").get<uint64_t>();
  s.total_repeats = j.at("total_repeats").get<uint64_t>();
  
  s.reference = j.at("reference").get<PublicReferenceSummaries>();
}


// PublicOptionsSummary
void to_json(json& j, const PublicOptionsSummary& s)
{
  
  j = json{
    //! Settings: Workflow
    {"workflow", json{
      {"custom_run_name", s.custom_run_name},
      {"sample_name", s.sample_name},
      {"genbank_field_for_seq_id", s.genbank_field_for_seq_id},
      {"num_processors", s.num_processors},
      {"filter_reads", s.filter_reads},
      {"predict_new_junctions", s.predict_new_junctions},
      {"predict_read_alignments", s.predict_read_alignments},
      {"predict_missing_coverage", s.predict_missing_coverage},
      {"no_evidence_html", s.no_evidence_html},
      }
    },
    
    //! Settings: Read File
    {"read_file", json{
      {"aligned_sam_mode", s.aligned_sam_mode},
      {"read_file_coverage_fold_limit", s.read_file_coverage_fold_limit},
      {"read_file_read_length_min", s.read_file_read_length_min},
      {"read_file_max_same_base_fraction", s.read_file_max_same_base_fraction},
      {"read_file_max_N_fraction", s.read_file_max_N_fraction},
      {"read_file_long_read_trigger_length", s.read_file_long_read_trigger_length},
      {"read_file_long_read_split_length", s.read_file_long_read_split_length},
      {"read_file_long_read_distribute_remainder", s.read_file_long_read_distribute_remainder},
      {"detect_constant_base_quality", s.detect_constant_base_quality},
      {"trim_mate_pair_junction_adapters", s.trim_mate_pair_junction_adapters},
      {"constant_base_quality_replacement", s.constant_base_quality_replacement},
      }
    },
    
    //! Settings: Read Alignment
    {"read_alignment", json{
      {"bowtie2_stage1", s.bowtie2_stage1},
      {"bowtie2_stage2", s.bowtie2_stage2},
      {"bowtie2_junction", s.bowtie2_junction},
      {"bowtie2_junction_maximum_alignments_to_consider_per_read", s.bowtie2_junction_maximum_alignments_to_consider_per_read},
      {"bowtie2_genome_maximum_alignments_to_consider_per_read", s.bowtie2_genome_maximum_alignments_to_consider_per_read},
      {"minimum_mapping_quality", s.minimum_mapping_quality},
      {"require_match_length", s.require_match_length},
      {"require_match_fraction", s.require_match_fraction},
      {"maximum_read_mismatches", s.maximum_read_mismatches},
      }
    },
    
    //! Settings: Candidate Junction
    {"candidate_junction", json{
      {"junction_indel_split_length", s.junction_indel_split_length},
      {"required_both_unique_length_per_side", s.required_both_unique_length_per_side},
      {"required_both_unique_length_per_side_fraction", s.required_both_unique_length_per_side_fraction},
      {"required_one_unique_length_per_side", s.required_one_unique_length_per_side},
      {"unmatched_end_minimum_read_length", s.unmatched_end_minimum_read_length},
      {"unmatched_end_length_factor", s.unmatched_end_length_factor},
      {"maximum_junction_sequence_insertion_length", s.maximum_junction_sequence_insertion_length},
      {"maximum_junction_sequence_overlap_length", s.maximum_junction_sequence_overlap_length},
      {"maximum_junction_sequence_negative_overlap_length_fraction", s.maximum_junction_sequence_negative_overlap_length_fraction},
      {"maximum_junction_sequence_negative_overlap_length_minimum", s.maximum_junction_sequence_negative_overlap_length_minimum},
      {"maximum_junction_sequence_positive_overlap_length_fraction", s.maximum_junction_sequence_positive_overlap_length_fraction},
      {"maximum_junction_sequence_positive_overlap_length_minimum", s.maximum_junction_sequence_positive_overlap_length_minimum},
      {"highly_redundant_junction_ignore_passed_pair_limit", s.highly_redundant_junction_ignore_passed_pair_limit},
      {"maximum_junction_sequence_passed_alignment_pairs_to_consider", s.maximum_junction_sequence_passed_alignment_pairs_to_consider},
      {"minimum_candidate_junction_pos_hash_score", s.minimum_candidate_junction_pos_hash_score},
      {"minimum_candidate_junctions", s.minimum_candidate_junctions},
      {"maximum_candidate_junctions", s.maximum_candidate_junctions},
      {"maximum_candidate_junction_length_factor", s.maximum_candidate_junction_length_factor},
      }
    },
    
    //! Settings: Alignment Resolution
    {"alignment_resolution", json{
      {"add_split_junction_sides", s.add_split_junction_sides},
      {"minimum_alignment_resolution_pos_hash_score", s.minimum_alignment_resolution_pos_hash_score},
      {"minimum_pr_no_read_start_per_position", s.minimum_pr_no_read_start_per_position},
      {"junction_allow_suboptimal_matches", s.junction_allow_suboptimal_matches},
      {"junction_minimum_side_match", s.junction_minimum_side_match},
      {"junction_pos_hash_neg_log10_p_value_cutoff", s.junction_pos_hash_neg_log10_p_value_cutoff},
      {"junction_side_quality_cutoff", s.junction_side_quality_cutoff},
      {"junction_low_quality_side_p_value_cutoff", s.junction_low_quality_side_p_value_cutoff},
      }
    },
    
    //! Settings: Mutation Identification
    {"mutation_identification", json{
      {"user_evidence_genome_diff_file_name", s.user_evidence_genome_diff_file_name},
      {"apply_check_genome_diff_file_name", s.apply_check_genome_diff_file_name},
      {"base_quality_cutoff", s.base_quality_cutoff},
      {"quality_score_trim", s.quality_score_trim},
      {"deletion_coverage_propagation_cutoff", s.deletion_coverage_propagation_cutoff},
      {"deletion_coverage_seed_cutoff", s.deletion_coverage_seed_cutoff},
      {"polymorphism_prediction", s.polymorphism_prediction},
      {"mixed_base_prediction", s.mixed_base_prediction},
      {"targeted_sequencing", s.targeted_sequencing},
      {"print_mutation_identification_per_position_file", s.print_mutation_identification_per_position_file},
      {"mutation_log10_e_value_cutoff", s.mutation_log10_e_value_cutoff},
      {"consensus_minimum_variant_coverage_each_strand", s.consensus_minimum_variant_coverage_each_strand},
      {"consensus_minimum_total_coverage_each_strand", s.consensus_minimum_total_coverage_each_strand},
      {"consensus_minimum_variant_coverage", s.consensus_minimum_variant_coverage},
      {"consensus_minimum_total_coverage", s.consensus_minimum_total_coverage},
      {"consensus_frequency_cutoff", s.consensus_frequency_cutoff},
      {"consensus_reject_indel_homopolymer_length", s.consensus_reject_indel_homopolymer_length},
      {"consensus_reject_surrounding_homopolymer_length", s.consensus_reject_surrounding_homopolymer_length},
      {"polymorphism_log10_e_value_cutoff", s.polymorphism_log10_e_value_cutoff},
      {"polymorphism_fisher_strand_p_value_cutoff", s.polymorphism_fisher_strand_p_value_cutoff},
      {"polymorphism_ks_quality_p_value_cutoff", s.polymorphism_ks_quality_p_value_cutoff},
      {"polymorphism_frequency_cutoff", s.polymorphism_frequency_cutoff},
      {"polymorphism_minimum_variant_coverage_each_strand", s.polymorphism_minimum_variant_coverage_each_strand},
      {"polymorphism_minimum_total_coverage_each_strand", s.polymorphism_minimum_total_coverage_each_strand},
      {"polymorphism_minimum_variant_coverage", s.polymorphism_minimum_variant_coverage},
      {"polymorphism_minimum_total_coverage", s.polymorphism_minimum_total_coverage},      
      {"polymorphism_reject_indel_homopolymer_length", s.polymorphism_reject_indel_homopolymer_length},
      {"polymorphism_reject_surrounding_homopolymer_length", s.polymorphism_reject_surrounding_homopolymer_length},
      {"no_indel_polymorphisms", s.no_indel_polymorphisms},
      }
    },
    
    //! Settings: Mutation Prediction
    {"mutation_prediction", json{
      {"size_cutoff_AMP_becomes_INS_DEL_mutation", s.size_cutoff_AMP_becomes_INS_DEL_mutation},
      {"ignore_within_this_multiple_of_average_read_length_of_contig_end", s.ignore_within_this_multiple_of_average_read_length_of_contig_end}
      }
    },
    
    //! Settings: Output
    {"output", json{
      {"max_flanking_bases", s.max_flanking_bases},
      {"max_displayed_reads", s.max_displayed_reads},
      {"no_javascript", s.no_javascript},
      {"header_genome_diff_file_name", s.header_genome_diff_file_name},
      {"max_nucleotides_to_show_in_tables", s.max_nucleotides_to_show_in_tables},
      {"max_rejected_read_alignment_evidence_to_show", s.max_rejected_read_alignment_evidence_to_show},
      {"max_rejected_junction_evidence_to_show", s.max_rejected_junction_evidence_to_show},
      {"hide_circular_genome_junctions", s.hide_circular_genome_junctions},
      }
    },
  };
}
  
void from_json(const json& j, PublicOptionsSummary& s)
{
  (void)j;
  (void)s;
  // Allow this through for bam2cov to be able to use this file for other information
  //ERROR("Not implemented");
}


// PublicSummary
void to_json(json& j, const PublicSummary& s)
{
  j = json{
    {"reads", s.reads},
    {"references", s.references},
    {"options", s.options},
    {"soft_clipping", s.soft_clipping},
    {"discordant_pair", s.discordant_pair},
    {"pair_distance", s.pair_distance},
    {"missing_pair", s.missing_pair},
    {"copy_number", s.copy_number},
    {"preliminary_paired_mapping_distance_distribution", s.preliminary_paired_mapping_distance_distribution},
    {"paired_mapping_distance_distribution", s.paired_mapping_distance_distribution},
  };
}


void from_json(const json& j, PublicSummary& s)
{
  s.reads = j.at("reads").get<PublicReadSummary>();
  s.references = j.at("references").get<PublicReferencesSummary>();
  s.options = j.at("options").get<PublicOptionsSummary>();
  if (j.count("soft_clipping"))
    s.soft_clipping = j.at("soft_clipping").get<SoftClippingSummary>();
  if (j.count("discordant_pair"))
    s.discordant_pair = j.at("discordant_pair").get<DiscordantPairSummary>();
  if (j.count("pair_distance"))
    s.pair_distance = j.at("pair_distance").get<PairDistanceSummary>();
  if (j.count("missing_pair"))
    s.missing_pair = j.at("missing_pair").get<MissingPairSummary>();
  if (j.count("copy_number"))
    s.copy_number = j.at("copy_number").get<CopyNumberSummaries>();
  if (j.count("preliminary_paired_mapping_distance_distribution"))
    s.preliminary_paired_mapping_distance_distribution = j.at("preliminary_paired_mapping_distance_distribution").get<PairedMappingDistanceDistributionSummaries>();
  if (j.count("paired_mapping_distance_distribution"))
    s.paired_mapping_distance_distribution = j.at("paired_mapping_distance_distribution").get<PairedMappingDistanceDistributionSummaries>();
}

// See summary.h for why callers must not index unique_coverage directly.
double seq_average_coverage(const Summary& summary, const string& seq_id)
{
  CoverageSummaries::const_iterator u = summary.unique_coverage.find(seq_id);
  if (u != summary.unique_coverage.end() && u->second.average > 0.0) return u->second.average;
  CoverageSummaries::const_iterator p = summary.preprocess_coverage.find(seq_id);
  if (p != summary.preprocess_coverage.end() && p->second.average > 0.0) return p->second.average;
  return 0.0;
}

double seq_relative_coverage(const Summary& summary, const cReferenceSequences& ref_seq_info,
                             const string& seq_id)
{
  double cov = seq_average_coverage(summary, seq_id);
  if (!(cov > 0.0)) return 0.0;

  // The longest sequence is the baseline, matching CopyNumberSummary::relative_copy_number's
  // convention. Longest rather than, say, highest-coverage because it is a property of the reference
  // alone: it does not move when a plasmid's copy number does, so the scale means the same thing
  // across samples that share a reference.
  const cAnnotatedSequence* longest = NULL;
  for (cReferenceSequences::const_iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); it++)
    if (!longest || (it->get_sequence_length() > longest->get_sequence_length())) longest = &(*it);
  if (!longest) return 0.0;

  double base = seq_average_coverage(summary, longest->m_seq_id);
  if (!(base > 0.0)) return 0.0;
  return cov / base;
}

}
