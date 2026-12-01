/*****************************************************************************

AUTHORS

  Jeffrey E. Barrick <jeffrey.e.barrick@gmail.com

LICENSE AND COPYRIGHT

  Copyright (c) 2008-2010 Michigan State University
  Copyright (c) 2011-2026 The University of Texas at Austin

  breseq is free software; you can redistribute it and/or modify it under the
  terms the GNU General Public License as published by the Free Software
  Foundation; either version 1, or (at your option) any later version.

*****************************************************************************/

#include "cn_evidence.h"

#include "genome_diff.h"

using namespace std;

namespace breseq {

void CNEvidence::predict(Settings& settings, Summary& summary, cReferenceSequences& ref_seq_info)
{
  if (settings.installed.count("cnery") == 0) {
    settings.installed["cnery"] = which("CNery");
  }
  if (settings.installed["cnery"].size() == 0) {
    // Reachable only when the user explicitly asked for CN: Settings::check_installed() has
    // already turned CN off with a warning for a default-on run without CNery, because by the
    // time we got here every other stage has been computed and aborting would throw it away.
    ERROR("Could not find 'CNery' command in $PATH.\n"
          "Install it (e.g. 'pip install CNery') to predict copy number (CN) evidence.\n"
          "See https://github.com/barricklab/CNery");
  }

  run_cnery(settings, summary, ref_seq_info, settings.cnery_output_path);

  const set<string> analyzed_seq_ids = settings.call_mutations_seq_id_set();

  // Before any sequence is ingested: a member's relative_coverage is quoted against its whole
  // reference group's single-copy level, which needs every member's windows.
  map<string, cn_plot_scale> group_scales = compute_group_plot_scales(settings);

  for (cReferenceSequences::iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); ++it) {

    cAnnotatedSequence& seq = *it;

    // Junction-only references are never pileup'd, so they have no coverage table and CNery was
    // never given one for them. See run_cnery().
    if (analyzed_seq_ids.count(seq.m_seq_id) == 0) continue;

    string cnv_file_name = settings.file_name(settings.cnery_cnv_csv_file_name, "@", seq.m_seq_id);
    string break_pts_file_name = settings.file_name(settings.cnery_break_points_file_name, "@", seq.m_seq_id);
    string gd_file_name = settings.file_name(settings.copy_number_evidence_genome_diff_file_name, "@", seq.m_seq_id);

    vector<cnery_window> windows;
    ASSERT(read_cnery_windows(cnv_file_name, windows),
           "Could not open CNery output file: " + cnv_file_name);

    // The read above succeeded, so the group pass read this file too and has an entry for it.
    ingest_csv_for_seq_id(seq.m_seq_id, windows, break_pts_file_name, gd_file_name,
                          static_cast<int32_t>(seq.m_length),
                          group_scales.count(seq.m_seq_id) ? group_scales[seq.m_seq_id].corrected
                                                          : compute_plot_scale(windows).corrected,
                          settings.polymorphism_prediction);

    // Recorded now because none of what it is derived from survives the run: this whole directory is
    // deleted once the pipeline completes, but Output still has to report how the analysis went.
    cnery_otr otr;
    read_cnery_otr(settings.file_name(settings.cnery_otr_results_file_name, "@", seq.m_seq_id), otr);
    summarize(otr, windows, summary.copy_number[seq.m_seq_id]);
  }
}

// Write the reference group table CNery is handed, and return its path.
//
// The table answers two questions at once, which is why it replaced a command line listing every
// coverage table. WHICH TABLES TO READ: CNery reads exactly the files the rows name when no
// positional input is given, so a junction-only reference (-s/--junction-only-reference) is kept
// out of the analysis simply by having no row -- it is excluded from mutation calling, so stage 08
// never pileups it and no coverage table exists to name. Naming one anyway used to make CNery raise
// FileNotFoundError before it read a single table, and SYSTEM() does not ignore errors, so one
// junction-only reference took the whole run down. Copy number on a reference used only to call
// junctions means nothing anyway.
//
// AND HOW THEY GROUP: contigs of one draft assembly (-c/--contig-reference) share one background
// coverage distribution in CNery, exactly as they already share one in breseq. Without that, CNery
// refits a baseline per contig, so every contig of an assembly comes out at copy number 1 however
// amplified it really is -- a plasmid at three times the chromosome's depth included.
//
// Rows are plain basenames, and CNery resolves them against the TABLE'S own directory, which is why
// this is written beside the coverage tables rather than in 09_copy_number_variation/. The match is
// by resolved path and is required to be exact in both directions -- every row naming a file read,
// every file read named by a row -- so a table that has drifted out of step with the run is an
// error rather than a silently ungrouped analysis. That is also the check the old explicit path
// list performed implicitly, so nothing is given up by no longer listing them.
string CNEvidence::write_reference_group_table(Settings& settings, cReferenceSequences& ref_seq_info)
{
  const string& group_table_file_name = settings.cnery_reference_groups_file_name;
  const set<string> analyzed_seq_ids = settings.call_mutations_seq_id_set();

  // breseq's own coverage grouping, which is already precisely "these sequences came from one -c
  // file": reuse it rather than re-deriving the grouping from the file names, so the two tools
  // cannot disagree about what a group is.
  //
  // A group is labelled only once it has two or more ANALYZED members. CNery treats a group of one
  // as ungrouped and writes a null group for it either way, so a label there would be noise; and
  // dropping junction-only members first is what keeps a group that is only nominally plural -- one
  // analyzed contig beside a junction-only one -- from being labelled as though it were pooled.
  map<string, string> group_label_by_seq_id;
  set<string> used_labels;
  const vector< vector<string> > coverage_groups = settings.seq_ids_by_coverage_group();
  for (size_t g = 0; g < coverage_groups.size(); g++) {

    vector<string> members;
    for (size_t m = 0; m < coverage_groups[g].size(); m++) {
      if (analyzed_seq_ids.count(coverage_groups[g][m]) != 0) members.push_back(coverage_groups[g][m]);
    }
    if (members.size() < 2) continue;

    // Named for the -c file the group came from, because that is what a person reading CNery's
    // "Reference group" in summary.html or its ori-ter JSON needs to recognize. The basename and not
    // the path: the label is reported in output the tests compare, and a path would differ between a
    // run started from the repository root and one started anywhere else. Two -c files in different
    // directories can therefore share a basename, and merging two of breseq's groups into one of
    // CNery's would be silent, so a repeat is suffixed rather than allowed to collide.
    string label = path_to_filename(ref_seq_info[members[0]].get_file_name());
    if (label.empty()) label = "reference_group";
    if (used_labels.count(label) != 0) {
      string unique_label;
      for (uint32_t n = 2; ; n++) {
        unique_label = label + "_" + to_string(n);
        if (used_labels.count(unique_label) == 0) break;
      }
      label = unique_label;
    }
    used_labels.insert(label);

    for (size_t m = 0; m < members.size(); m++) group_label_by_seq_id[members[m]] = label;
  }

  ofstream group_table(group_table_file_name.c_str());
  ASSERT(!group_table.fail(), "Could not open output file: " + group_table_file_name);

  // `file` and `group` are the two columns CNery reads; it ignores the rest, which are here because
  // this file is the only record of what breseq handed over once 08_mutation_identification/ is
  // deleted, and "which contigs did it think were one genome" is the first question asked of a
  // copy-number result that looks wrong.
  group_table << "file" << "\t" << "group" << "\t" << "length" << "\t" << "source" << endl;

  // In reference order, so the tables reach CNery in the order the old command line named them.
  for (cReferenceSequences::iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); ++it) {

    if (analyzed_seq_ids.count(it->m_seq_id) == 0) continue;

    const string coverage_file_name = settings.file_name(settings.complete_coverage_text_file_name, "@", it->m_seq_id);
    ASSERT(file_exists(coverage_file_name.c_str()),
           "Missing coverage table needed for copy number prediction: " + coverage_file_name);

    // A blank group means "this sequence stands alone", which is what an ordinary reference is.
    const string label = group_label_by_seq_id.count(it->m_seq_id)
                         ? group_label_by_seq_id[it->m_seq_id] : "";

    group_table << path_to_filename(coverage_file_name) << "\t"
                << label << "\t"
                << it->m_length << "\t"
                << path_to_filename(it->get_file_name()) << endl;
  }

  group_table.close();

  return group_table_file_name;
}

// CNery takes coverage tables and nothing else: no BAM, no reference FASTA, no breseq output
// folder. It reads the reference sequence out of the table's own ref_base column, and derives each
// sequence id from the table's file name (basename minus ".coverage.tsv") -- which is what makes its
// output land at the cnery_<seq_id>_* paths Settings already expects. The tables it reads, and how
// they group, both come from the reference group table written above.
void CNEvidence::run_cnery(Settings& settings, Summary& summary, cReferenceSequences& ref_seq_info, const string& cnery_output_prefix)
{
  (void)summary;
  // Example of how to use read length as the fragment length – but this is not appropriate
  // Use
  //uint32_t fragment_length(0);
  //float total_bases(0);
  //float total_reads(0);
  //for(auto& rf : settings.read_file_sets.flat_files())
  //{
  //  const AnalyzeFastqSummary& s = summary.sequence_conversion.reads[it->m_base_name];
  //  total_bases += static_cast<double>(s.num_bases);
  //  total_reads += static_cast<double>(s.num_reads);
  //}
  //fragment_length = trunc(total_bases/total_reads);

  // The reference group table is the whole handoff: it declares which coverage tables are contigs
  // of one molecule, and -- with no positional INPUT -- it also names the tables to read. So this
  // one argument replaces the list that named every coverage table on the command line, which on a
  // draft assembly was unreadable in a log at 137 contigs and long enough to approach the shell's
  // argument limit. Shortening it is the lesser half: that list could not say how the tables group.
  const string group_table_file_name = write_reference_group_table(settings, ref_seq_info);

  string command = double_quote(settings.installed["cnery"]);
  command += " --group-table " + double_quote(group_table_file_name);

  command += " -o " + double_quote(cnery_output_prefix);
  //command += " --frag-size " + to_string<uint32_t>(fragment_length);

  // A sample breseq is treating as non-clonal should not have its copy number rounded to the
  // integers on the way in. In polymorphism mode CNery decodes over a continuous grid instead, so a
  // region carried by part of the population is reported at the depth it was measured at (1.4
  // copies) rather than forced to the nearest whole genotype.
  //
  // The long spelling, not -p: this command line is also what a user reads out of the log, and it
  // is the short flag that a future CNery could reassign. --copy-number-resolution goes with it and
  // ONLY with it -- CNery rejects the option on its own, which is why Settings does too.
  //
  // The resolution is written out with an explicit stream rather than with to_string(), which for a
  // double is the non-template overload in common.h -- fixed at ONE decimal place. That would send
  // 0.05 to CNery as "0.1" and 0.025 as "0.0": not a formatting blemish but a different grid, or an
  // invalid one, with nothing in the log to say so.
  if (settings.polymorphism_prediction) {
    ostringstream resolution;
    resolution << setprecision(10) << settings.copy_number_resolution;
    command += " --polymorphism-mode";
    command += " --copy-number-resolution " + resolution.str();
  }

  SYSTEM(command, false, false, false);
}

// CNery's <prefix><seq_id>_CNV.csv has one row per sliding window. Columns are matched by NAME,
// not position: CNery builds the frame by successively adding columns across its GC- and
// ori-ter-correction stages, so the order is an implementation detail rather than a contract.
//
// Only win_st, win_len and otr_gc_corr_norm_cov are required -- those are what turning the
// segments into CN entries needs. The rest are what the plots want, and get a neutral value when
// absent (0 for coverage, -1 = "no call" for copy number, false for is_redundant) so a CNery that
// stopped emitting them degrades the plot instead of failing the run.

// pandas writes a bool column as the Python literals "True"/"False", and from_string<bool> cannot
// read those: it tries `>> boolalpha`, which in the default locale matches only lowercase "true",
// then falls back to reading an integer, which "True" is not either -- so BOTH parses fail and every
// value comes back false, silently. Changing the generic converter to suit one CSV column would be
// the wrong trade, so the column is read here instead.
static bool cnery_bool(const string& field)
{
  return (field == "True") || (field == "true") || (field == "TRUE") || (field == "1");
}

// A copy number out of CNery's break_pts.csv, with the parse actually checked.
//
// strtod with its end pointer inspected, rather than from_string<double>, which is
// `istringstream >> double` and does not report failure -- since C++11 a failed extraction leaves
// the value at 0. Zero is the one copy number that means something drastic: it is what attaches a
// CN to a deletion and what licenses merging missing-coverage fragments across an island. A State
// column breseq cannot read must therefore be an error, not silently a deletion.
//
// Returns false for empty input, trailing garbage, an out-of-range magnitude, and any non-finite
// value -- so "nan" and "inf", which CNery has no reason to write and every reason not to be
// believed about, are rejected here rather than propagated into a .gd.
static bool cnery_double(const string& field, double& value)
{
  if (field.empty()) return false;

  errno = 0;
  const char* begin = field.c_str();
  char* end = NULL;
  double parsed = strtod(begin, &end);

  if (end == begin) return false;                 // nothing numeric at all
  while ((*end == ' ') || (*end == '\t') || (*end == '\r')) end++;
  if (*end != '\0') return false;                 // trailing garbage
  if (errno == ERANGE) return false;
  if (!std::isfinite(parsed)) return false;

  value = parsed;
  return true;
}

// One numeric cell of a CNV.csv row, where AN EMPTY CELL MEANS THE SAME AS A COLUMN THAT IS NOT
// THERE. Both are "CNery did not tell us this", and the reader already had a neutral value ready for
// the second; there is no reason for the first to be more serious.
//
// It was, and fatally. pandas writes a NaN as an empty field, so a single NaN anywhere in a column
// breseq reads -- which CNery has reason to produce, and guards against internally with
// np.nan_to_num -- reached from_string<double>(""), whose ASSERT(!s.empty()) ends the run. A
// completed pipeline was thrown away over one missing number in one window of a diagnostic column,
// at the last stage, with everything it had computed still on disk and no way to use it.
//
// Built on cnery_double() rather than a second parser, so an empty cell, a truncated file and a
// "nan" written out literally are all one decision made in one place.
static double cnery_field(const vector<string>& fields, size_t col, double absent)
{
  if (col == string::npos) return absent;

  double value = absent;
  if (!cnery_double(fields[col], value)) return absent;
  return value;
}

bool CNEvidence::read_cnery_windows(const string& cnv_file_name, vector<cnery_window>& windows)
{
  windows.clear();

  ifstream cnv_file(cnv_file_name.c_str());
  if (!cnv_file.good()) return false;

  string header_line;
  getline(cnv_file, header_line);
  vector<string> header_fields = split(header_line, ",");

  size_t win_st_col = string::npos, win_len_col = string::npos, rel_cov_col = string::npos;
  size_t win_end_col = string::npos, raw_cov_col = string::npos, copy_number_col = string::npos;
  size_t otr_fit_col = string::npos;
  size_t gc_percent_col = string::npos, gc_cov_col = string::npos, gc_fit_col = string::npos;
  size_t redundant_col = string::npos;
  for (size_t i = 0; i < header_fields.size(); i++) {
    if (header_fields[i] == "win_st") win_st_col = i;
    else if (header_fields[i] == "win_len") win_len_col = i;
    else if (header_fields[i] == "otr_gc_corr_norm_cov") rel_cov_col = i;
    else if (header_fields[i] == "win_end") win_end_col = i;
    else if (header_fields[i] == "norm_raw_cov") raw_cov_col = i;
    else if (header_fields[i] == "prob_copy_number") copy_number_col = i;
    else if (header_fields[i] == "otr_gc_corr_fact") otr_fit_col = i;
    else if (header_fields[i] == "gc_percent") gc_percent_col = i;
    else if (header_fields[i] == "gc_corr_norm_cov") gc_cov_col = i;
    else if (header_fields[i] == "gc_corr_fact") gc_fit_col = i;
    else if (header_fields[i] == "is_redundant") redundant_col = i;
  }
  // The geometry is genuinely required -- a window with no start or length is not a window. The
  // corrected coverage is not: it is one of three coverage columns that say the same thing after
  // different corrections, and CNery itself falls back along exactly this chain, assigning
  // otr_gc_corr_norm_cov = gc_corr_norm_cov whenever it declines the ori-ter fit (a --bias mode that
  // excludes it, or a reference group, whose contigs have no coordinate for a replication ramp to
  // run along). Requiring the most-corrected one turned that ordinary situation into a dead run.
  ASSERT((win_st_col != string::npos) && (win_len_col != string::npos),
         "Unexpected column layout in CNery output file: " + cnv_file_name);
  ASSERT((rel_cov_col != string::npos) || (gc_cov_col != string::npos) || (raw_cov_col != string::npos),
         "No coverage column in CNery output file: " + cnv_file_name);

  // Highest column index actually read, so a truncated row can be skipped rather than indexed past.
  size_t max_needed_col = 0;
  const size_t used_cols[] = { win_st_col, win_len_col, rel_cov_col, win_end_col, raw_cov_col,
                               copy_number_col, otr_fit_col, gc_percent_col, gc_cov_col, gc_fit_col,
                               redundant_col };
  for (size_t i = 0; i < sizeof(used_cols) / sizeof(used_cols[0]); i++) {
    if ((used_cols[i] != string::npos) && (used_cols[i] > max_needed_col)) max_needed_col = used_cols[i];
  }

  string line;
  uint32_t unusable_rows = 0;
  while (getline(cnv_file, line)) {
    if (line.size() == 0) continue;
    vector<string> fields = split(line, ",");
    if (fields.size() <= max_needed_col) continue;

    cnery_window w;

    // No neutral value exists for these two, so a row missing either is dropped rather than given a
    // made-up geometry. Counted, because a file where that happens a lot is a file to look at.
    double start = 0, length = 0;
    if (!cnery_double(fields[win_st_col], start) || !cnery_double(fields[win_len_col], length)) {
      unusable_rows++;
      continue;
    }
    w.start = static_cast<int32_t>(start);
    w.length = static_cast<int32_t>(length);
    // CNery computes win_len as win_end - win_st, so the fallback needs no +/-1 correction.
    w.end = static_cast<int32_t>(cnery_field(fields, win_end_col, w.start + w.length));

    w.raw_cov = cnery_field(fields, raw_cov_col, 0.0);
    w.gc_corrected_cov = cnery_field(fields, gc_cov_col, 0.0);

    // Down the same chain CNery walks when it declines a correction: the ori-ter-corrected coverage,
    // else the GC-corrected one, else the raw one. This value is not only plotted -- it is what
    // relative_coverage on a CN entry is averaged from -- so the neutral 0.0 the other columns fall
    // back to would be actively wrong here, reading on the evidence page as a full deletion.
    //
    // Its own chain rather than gc_corrected_cov's value, because that field keeps 0.0 as its
    // "nothing here" sentinel: the GC-correction scatter plots test it to decide which windows to
    // draw, and handing them raw coverage under a corrected label would draw a plot that is wrong
    // rather than one that is empty.
    w.corrected_cov = cnery_field(fields, rel_cov_col, cnery_field(fields, gc_cov_col, w.raw_cov));

    w.otr_fit_cov = cnery_field(fields, otr_fit_col, 0.0);
    w.gc_percent = cnery_field(fields, gc_percent_col, 0.0);
    w.gc_corr_fact = cnery_field(fields, gc_fit_col, 0.0);
    // As a double: integral in consensus mode, a continuous level under --polymorphism-mode.
    // -1 is "no call", which is why it is the value an absent or empty cell lands on.
    w.copy_number = cnery_field(fields, copy_number_col, -1.0);
    w.is_redundant = (redundant_col != string::npos) ? cnery_bool(fields[redundant_col]) : false;
    windows.push_back(w);
  }
  cnv_file.close();

  if (unusable_rows != 0)
    WARN("Skipped " + to_string<uint32_t>(unusable_rows) + " window(s) with no readable start or "
         "length in CNery output file: " + cnv_file_name);

  return true;
}

// The headline ratio's key. CNery spelled it "Termius" from the day it was introduced until its
// 1.1.0 release (its commit 98aa6ba), and kept the misspelling on purpose because this reader looks
// the key up by name -- correcting it there would have silently cost breseq all of its ori-ter
// reporting. It is now spelled correctly, so read that first and fall back to the old spelling: a
// user with an older CNery on $PATH still gets their bias reported rather than a silent "none".
static const char* kOTRRatioKey       = "Origin-to-Terminus/Bias Ratio";
static const char* kOTRRatioLegacyKey = "Origin-to-Termius/Bias Ratio";

// CNery's <prefix><seq_id>_otr_results.json records the origin and terminus of replication it fit,
// which is what its ori-ter coverage correction is built from.
//
// Two traps in that file. The keys are named "Origin window"/"Terminus window" but hold 1-based
// GENOMIC COORDINATES, not window indices -- CNery converts them with `df["win_st"].iloc[ori_idx]`
// before writing (core.py, apply_otr_correction). And when it fits no ramp it still writes both
// keys -- with the first and last coordinate of the sequence, or 0 when the sequence has no windows
// at all -- plus a "Not detected" string for the ratio; those placeholders must not be drawn as if
// they were a real ori/ter, which is what the ratio's type is used to distinguish here.
//
// Returns false when there is no fit, but the diagnostic fields are filled in BEFORE that: they are
// exactly what says why there is none, and both callers keep the record either way.
bool CNEvidence::read_cnery_otr(const string& otr_file_name, cnery_otr& otr)
{
  otr.detected = false;
  otr.origin = 0;
  otr.terminus = 0;
  otr.origin_cov = 0.0;
  otr.terminus_cov = 0.0;
  otr.ratio = 0.0;
  otr.relative_copy_number = 0.0;
  otr.correction_type = "";
  otr.breakpoint_source = "";
  otr.no_coverage_reason = "";

  ifstream otr_file(otr_file_name.c_str());
  if (!otr_file.good()) return false;

  json j;
  try {
    otr_file >> j;
  } catch (...) {
    WARN("Could not parse CNery output file: " + otr_file_name);
    return false;
  }

  // Every one of these can be JSON null -- CNery maps its own non-finite values that way so the file
  // stays strict RFC JSON -- so each is guarded on actually having the type it is read as.
  if (j.count("Relative copy number") && j["Relative copy number"].is_number())
    otr.relative_copy_number = j["Relative copy number"].get<double>();
  if (j.count("Correction type") && j["Correction type"].is_string())
    otr.correction_type = j["Correction type"].get<string>();
  if (j.count("Breakpoint source") && j["Breakpoint source"].is_string())
    otr.breakpoint_source = j["Breakpoint source"].get<string>();
  // Written on every record as of CNery 1.1.0, null on a healthy one, so a reader never has to tell
  // "this sequence had coverage" from "this CNery predates the key".
  if (j.count("No usable coverage reason") && j["No usable coverage reason"].is_string())
    otr.no_coverage_reason = j["No usable coverage reason"].get<string>();

  if (!j.count("Origin window") || !j.count("Terminus window")) return false;

  // "Not detected" (a string) rather than a number means CNery found no bias to correct. A null is
  // possible too, when the terminus anchor came back at zero and CNery declined to invent a ratio.
  const char* ratio_key = j.count(kOTRRatioKey) ? kOTRRatioKey
                        : (j.count(kOTRRatioLegacyKey) ? kOTRRatioLegacyKey : NULL);
  if ((ratio_key == NULL) || !j[ratio_key].is_number()) return false;

  otr.origin = j["Origin window"].get<int32_t>();
  otr.terminus = j["Terminus window"].get<int32_t>();
  otr.ratio = j[ratio_key].get<double>();

  // The two ends of the fitted ramp. NaN in CNery becomes JSON null, so these are only usable when
  // they really are numbers -- the markers that use them are guarded on that separately.
  if (j.count("Origin coverage (normalized)") && j["Origin coverage (normalized)"].is_number())
    otr.origin_cov = j["Origin coverage (normalized)"].get<double>();
  if (j.count("Terminus coverage (normalized)") && j["Terminus coverage (normalized)"].is_number())
    otr.terminus_cov = j["Terminus coverage (normalized)"].get<double>();

  otr.detected = true;

  return true;
}

// CNery's <prefix><seq_id>_break_pts.csv already merges contiguous runs of the same predicted copy
// number into ranges for us (Startpos,State,Segment_Size), so nothing here has to re-implement that.
//
// Read positionally rather than by column name, unlike the per-window CSV: this file has exactly
// three columns and a fourth would mean CNery changed something we need to look at, so the assert is
// deliberately fatal. Returns false only when the file cannot be opened at all -- what that means
// differs by caller, so it is theirs to decide.
//
// This is the ONE place CNery's coordinates become breseq's, so it is also where they are checked,
// and nothing here corrects them -- a coordinate breseq cannot use is an error, not something to
// clamp. The alternative is what used to happen: a bad coordinate rides through
// ingest_csv_for_seq_id() into a .gd that breseq itself then refuses to parse, and the run dies in
// cGenomeDiff::read() at the Output stage with a stack trace five stages away from the file that
// actually caused it.
//
// sequence_length is this reference's length, used only to keep a segment from running off the end
// of it; pass 0 to skip that one check.
bool CNEvidence::read_cnery_segments(const string& break_pts_file_name, vector<cnery_segment>& segments, int32_t sequence_length)
{
  segments.clear();

  ifstream break_pts_file(break_pts_file_name.c_str());
  if (!break_pts_file.good()) return false;

  string line;
  getline(break_pts_file, line); // discard header

  bool warned_past_end = false;
  size_t row = 0;

  while (getline(break_pts_file, line)) {
    if (line.size() == 0) continue;
    vector<string> fields = split(line, ",");
    ASSERT(fields.size() == 3, "Unexpected number of columns in CNery output file: " + break_pts_file_name);
    row++;

    // Startpos is where the segment opens and Segment_Size is its length, so the last base it covers
    // is one before the next segment's start.
    int32_t raw_start = from_string<int32_t>(fields[0]);

    cnery_segment s;
    // A DOUBLE parse, and that is load-bearing rather than defensive. Under --polymorphism-mode
    // CNery writes this column as a float -- "1.0", "0.0", "1.05" -- and from_string<int32_t> would
    // read every one of those without complaint, because it is istringstream >> int, which stops at
    // the '.' and leaves failbit clear. The damage is not the lost fraction but the direction it is
    // lost in: a segment called 0.9 would arrive here as copy number 0, and copy number 0 is what
    // mutation prediction reads as a full deletion.
    //
    // Checked as it is read, for the same reason -- see cnery_double().
    ASSERT(cnery_double(fields[1], s.copy_number),
           "Unreadable copy number (\"" + fields[1] + "\") on row " + to_string<size_t>(row) +
           " of CNery output file: " + break_pts_file_name);
    s.start       = raw_start;
    s.end         = raw_start + from_string<int32_t>(fields[2]) - 1;

    // Reference coordinates are 1-based and inclusive. Both of these produce a CN entry that fails
    // GenomeDiff validation, so they are fatal here rather than at Output: START and END are
    // positive-integer fields, and an entry that ends before it starts is not a range.
    //
    // A start of 0 specifically is what CNery used to write on the first segment of every sequence
    // -- _segments_from_path() in its core.py seeded start_pos = 0 before it had looked at a window,
    // so it was unconditional and had nothing to do with what state that segment was in. breseq
    // passed it through, on the theory that the first segment is always copy number 1 and so always
    // dropped by the evidence ingest; a first window called CN != 1 wrote start = 0 into the .gd and
    // killed the run at Output. Fixed in CNery by its commit "Open the first segment of a sequence
    // at 1, not 0", and NOT worked around here: dev-environment.yml pins cnery-prerelease to an
    // exact commit build, so there is one CNery a given breseq tree is ever run against and a
    // tolerated 0 would only hide a pin that had slipped backwards. If this fires, that is what
    // happened -- check the pin rather than adding a clamp.
    ASSERT(s.start >= 1,
           "Segment starting before the first base of the sequence (" + to_string<int32_t>(s.start) +
           ") on row " + to_string<size_t>(row) + " of CNery output file: " + break_pts_file_name +
           "\nA start of 0 on row 1 means CNery predates its \"Open the first segment of a sequence\n"
           "at 1, not 0\" fix; check the cnery-prerelease pin in dev-environment.yml.");
    ASSERT(s.end >= s.start,
           "Segment ending (" + to_string<int32_t>(s.end) + ") before it starts (" +
           to_string<int32_t>(s.start) + ") on row " + to_string<size_t>(row) +
           " of CNery output file: " + break_pts_file_name);

    // Checked here for the same reason the coordinates are: this is where CNery's numbers become
    // breseq's, and a negative copy number is not something to clamp. It would also not announce
    // itself downstream -- the field is written into the .gd verbatim and COPY_NUMBER has no entry
    // in diff_entry_field_variable_types, so nothing validates it on load. Non-negative rather than
    // positive: 0 is a real and load-bearing value, it is what a deletion looks like.
    ASSERT(s.copy_number >= 0.0,
           "Segment with a negative copy number (" + fields[1] + ") on row " +
           to_string<size_t>(row) + " of CNery output file: " + break_pts_file_name);

    // Running past the end of the contig is recoverable in a way the two above are not -- the .gd
    // parses either way and every plot clamps to its own range -- so trim it and say so instead of
    // ending the run. CNery stops its last window short of the sequence end rather than overrunning
    // it, so this is not expected to fire; it is here so that if that ever changes, the CN evidence
    // stays inside the reference it describes. Warn once: only the last row can realistically trip.
    if ((sequence_length > 0) && (s.end > sequence_length)) {
      if (!warned_past_end) {
        WARN("Copy number segment ending at " + to_string<int32_t>(s.end) + " runs past the end of the " +
             to_string<int32_t>(sequence_length) + " bp reference sequence; trimming it.\n"
             "CNery output file: " + break_pts_file_name);
        warned_past_end = true;
      }
      s.end = sequence_length;
      if (s.start > s.end) continue;
    }

    segments.push_back(s);
  }
  break_pts_file.close();

  return true;
}

// A copy number as it is written into the .gd: a whole number with no decimal point when the call
// is integral, and the fraction CNery measured when it is not.
//
// The first half is what keeps every consensus result in the tree byte-identical -- copy_number has
// always read "0" and "2" there, and always will, because consensus mode calls nothing else.
//
// Fixed decimals with the trailing zeros stripped, NOT setprecision() in the default format, which
// counts SIGNIFICANT digits and so gets both ends wrong: three of them would render copy number
// 1265 as "1.26e+03", and enough of them to keep a large integer intact would render 1.05 as
// "1.0500000000000000444".
//
// Six decimals is a deliberate budget rather than a round number. CNery snaps the grid spacing to
// one that divides 1.0 exactly and refuses anything at or below the deletion coverage fraction, so
// the finest spacing it can be asked for is 1/49; its refinement bands only ever widen that above
// copy number 2. Six decimals separates every level the model can express with orders of magnitude
// to spare, and -- unlike relative_coverage two lines below, which is a scipy FIT whose trailing
// digits moved on nothing but a fresh conda env -- a level is a grid point chosen by a Viterbi
// decode, not a number that drifts. It either lands on the same level or on a different one, and a
// test noticing THAT is the test doing its job. So this field deliberately does not get
// relative_coverage's noise margin; do not "fix" the inconsistency.
// Six decimals also puts a floor under what can be distinguished from zero, and zero is not just
// another value here: mutation prediction reads copy_number == 0 as "absent from every cell" and
// lets it attach to a deletion and bridge missing-coverage islands. Nothing on CNery's grid lands in
// that gap -- snap_cn_resolution() forces a spacing of at least 1/49, and refine_step() only ever
// widens it -- so the smallest non-zero level expressible is about 0.02, four orders of magnitude
// clear. Worth knowing if the grid ever gains a level near zero.
static string cn_copy_number_string(double copy_number)
{
  // Also disposes of a negative zero, which would otherwise print as "-0".
  if (copy_number == 0.0) return "0";

  ostringstream ss;
  ss << fixed << setprecision(6) << copy_number;
  string s = ss.str();

  string::size_type last = s.find_last_not_of('0');
  if (s[last] == '.') last--;
  return s.substr(0, last + 1);
}

// Turn each merged range into a CN evidence entry, using the per-window file only to compute a
// representative relative coverage value to display for that range.
void CNEvidence::ingest_csv_for_seq_id(
                                       const string& seq_id,
                                       const vector<cnery_window>& windows,
                                       const string& break_pts_file_name,
                                       const string& gd_file_name,
                                       int32_t sequence_length,
                                       double single_copy_level,
                                       bool write_standard_error
                                       )
{
  uint32_t window_size = windows.size() ? static_cast<uint32_t>(windows[0].length) : 0;

  vector<cnery_segment> segments;
  ASSERT(read_cnery_segments(break_pts_file_name, segments, sequence_length),
         "Could not open CNery output file: " + break_pts_file_name);

  // single_copy_level is this sequence's REFERENCE GROUP's single-copy level, which is what every
  // relative_coverage below is divided by.
  //
  // CNery's coverage columns do not arrive on that scale: it normalizes against ONE pooled median
  // across every reference sequence it was handed, and refits single copy per group afterwards
  // for the HMM. Reported as they arrive, a CN entry's relative_coverage answers a question nobody
  // asked -- how this region compares to the run as a whole -- while the copy_number beside it
  // answers the one they did, so a region the HMM called 1.2 copies could report 1.02. The pooled
  // comparison still has a place, as each sequence's "relative copy number" in the summary table;
  // it has none on an entry describing one region of one sequence.
  //
  // The group's, not this sequence's own: the HMM called every contig of a -c assembly against one
  // shared baseline, so that is the only level its copy_number can be read against. Taken per
  // contig, a 214-bp contig called copy number 4 across both of its windows had no single-copy
  // windows, fell back to its own median, and reported relative_coverage 1 beside copy_number 4.
  //
  // The same divisor the plots of this sequence use (compute_group_plot_scales), so the number in
  // the .gd and the height of the trace on the evidence page are one statement rather than two.

  cGenomeDiff gd;

  for (size_t seg_i = 0; seg_i < segments.size(); seg_i++) {
    int32_t start_pos = segments[seg_i].start;
    int32_t end_pos = segments[seg_i].end;
    double copy_number = segments[seg_i].copy_number;

    // Copy number 1 is the baseline (haploid, single-copy) state -- only
    // regions CNery calls as different from that are evidence-worthy.
    //
    // An exact floating-point comparison, deliberately, and the only one in this file that decides
    // anything. 1.0 is exactly representable and CNery writes single copy as the literal "1" or
    // "1.0", so the decimal-to-binary conversion is exact and there is nothing here to be within a
    // tolerance OF. Nor should there be: in polymorphism mode the grid spacing
    // (--copy-number-resolution) is what keeps residual coverage bias from being called as a level
    // at all, because a level has to beat the cost of a state change before the HMM will call it. A
    // band applied here instead would be a threshold on numbers that already claim to be
    // measurements, and it would silently discard the small real events the mode exists to find.
    if (copy_number == 1.0) continue;

    // Repeat windows at a sequence end belong to no CN item. CNery leaves repeat windows out of its
    // decode, so its FIRST segment already starts at the first non-repeat window, but its LAST
    // segment is stretched to the end of the last full window, over any trailing repeat windows.
    // Trim it back to the last non-repeat window so both ends are treated alike; those windows then
    // show up in redundant_after, computed below from the trimmed end. Repeat windows BETWEEN
    // non-repeat windows stay inside the item. A segment made only of repeat windows is left as it is.
    const bool first_segment = (seg_i == 0);
    const bool last_segment = (seg_i + 1 == segments.size());
    if (last_segment) {
      for (size_t i = windows.size(); i-- > 0; ) {
        if ((windows[i].start < start_pos) || (windows[i].start > end_pos)) continue;
        if (windows[i].is_redundant) continue;
        end_pos = min(end_pos, windows[i].start + windows[i].length - 1);
        break;
      }
    }

    // Averaged over the segment's NON-redundant windows. A window overlapping repeat coverage
    // measures how many REFERENCE copies collapsed onto that locus, not how many this sample
    // carries there, which is why CNery censored those windows from every fit and from its HMM in
    // the first place -- so letting one into this mean puts a number in the .gd that contradicts
    // the copy_number beside it. One 18x repeat window (CNery records exactly that case, on zero
    // unique coverage) in a ten-window deletion reports relative_coverage 1.8 on a CN 0 call.
    //
    // The second pass is for the case where there is nothing clean to average. CNery's HMM softens
    // its own censoring when it would leave too few windows (min_called_windows), so a small
    // reference can have a segment called entirely from redundant windows; reporting 0 for it would
    // be indistinguishable on the evidence page from a real full deletion. Falling back to the
    // windows CNery actually used says what was measured, which is the honest answer when the only
    // alternative is inventing one.
    double coverage_sum = 0;
    double coverage_sum_sq = 0;
    uint32_t coverage_n = 0;
    for (int pass = 0; (pass < 2) && (coverage_n == 0); pass++) {
      const bool allow_redundant = (pass == 1);
      for (size_t i = 0; i < windows.size(); i++) {
        if (windows[i].is_redundant && !allow_redundant) continue;
        if ((windows[i].start >= start_pos) && (windows[i].start <= end_pos)) {
          // On this sequence's single-copy level, not CNery's pooled one -- see single_copy_level.
          // Dividing each window rather than the mean is the same arithmetic, and keeps it obvious
          // that every value entering the sum is already on the scale the result is quoted in.
          const double v = windows[i].corrected_cov / single_copy_level;
          coverage_sum += v;
          coverage_sum_sq += v * v;
          coverage_n++;
        }
      }
    }

    // How many bases of CENSORED (redundant) windows run on from each edge, outside the segment. CNery
    // cannot measure copy number over a repeat, so a segment stops where the repeat's windows begin
    // even when the event goes on through it; this says how far the edge could really reach. The
    // predictor uses it to decide whether a gain covers everything between two repeat copies
    // (predictCNbetweenRepeatsToAMP). Written only when there is such a run, as most edges have none.
    //
    // A window covers [start, start + length - 1]: CNery's win_end is one past it (win_len is
    // win_end - win_st), the next window's start.
    int32_t redundant_before = 0, redundant_after = 0;
    for (size_t i = windows.size(); i-- > 0; ) {
      const int32_t w_last = windows[i].start + windows[i].length - 1;
      if (w_last >= start_pos) continue;
      if ((w_last != start_pos - 1 - redundant_before) || !windows[i].is_redundant) break;
      redundant_before += windows[i].length;
    }
    for (size_t i = 0; i < windows.size(); i++) {
      if (windows[i].start <= end_pos) continue;
      if ((windows[i].start != end_pos + 1 + redundant_after) || !windows[i].is_redundant) break;
      redundant_after += windows[i].length;
    }

    cDiffEntry item(CN);
    item[SEQ_ID] = seq_id;
    item[START] = to_string<int32_t>(start_pos);
    item[END] = to_string<int32_t>(end_pos);
    item["tile_size"] = to_string<uint32_t>(window_size);
    if (redundant_before > 0) item["redundant_before"] = to_string<int32_t>(redundant_before);
    if (redundant_after > 0) item["redundant_after"] = to_string<int32_t>(redundant_after);
    // Which end of the sequence this item is the outermost call at -- every window between it and
    // that end is a repeat window or the partial window CNery drops. Recorded here because only here
    // are the CN 1 segments, which are never written, still known; the predictor uses it to find a
    // CN call in the coverage taper at the end of a linear sequence
    // (MutationPredictor::ignore_copy_number_taper_at_linear_end).
    if (first_segment && last_segment) item["sequence_end"] = "both";
    else if (first_segment) item["sequence_end"] = "start";
    else if (last_segment) item["sequence_end"] = "end";
    item["copy_number"] = cn_copy_number_string(copy_number);
    // Three significant figures, deliberately. This number is CNery's, fitted with scipy and
    // statsmodels (and now divided by a median of its values), and its trailing digits move whenever
    // that stack is re-resolved -- 0.035776 became
    // 0.0357757 on long_ltee_ara_m3_32k_mp2800 from nothing but a fresh conda env, failing the test on
    // a difference of 2e-7. Nothing consumes that precision: the CN evidence page renders this at
    // two decimal places (output.cpp), and polymorphism-mode AMP prediction, which reads this and
    // relative_coverage_se as the coverage estimate of a mean copy number, reports that at two.
    // Three digits leaves about a thousandfold margin over that drift.
    //
    // Default float format, not fixed or scientific: fixed(3) would crush the small values that
    // matter most here (0.00117571 -> 0.001), and scientific would turn the clean 0 that a fully
    // deleted region gets into 0.00e+00.
    ostringstream relative_coverage;
    relative_coverage << setprecision(3) << ((coverage_n > 0) ? (coverage_sum / coverage_n) : 0.0);
    item["relative_coverage"] = relative_coverage.str();

    // Standard error of that mean, from the window-to-window spread. Polymorphism mode only, where
    // it is the coverage term's weight in an AMP's inverse-variance mean copy number; consensus mode
    // never reads it, and leaving it out there keeps every consensus golden unchanged. Windows are
    // treated as independent, which CNery's non-overlapping tiles nearly are. "NA" with fewer than
    // two windows, where there is no spread to measure.
    if (write_standard_error) {
      if (coverage_n >= 2) {
        const double mean = coverage_sum / coverage_n;
        const double var = max(0.0, (coverage_sum_sq - coverage_n * mean * mean) / (coverage_n - 1));
        ostringstream se;
        se << setprecision(3) << sqrt(var / coverage_n);
        item["relative_coverage_se"] = se.str();
      } else {
        item["relative_coverage_se"] = "NA";
      }
    }

    gd.add(item);
  }

  gd.write(gd_file_name);
}

// ---------------------------------------------------------------------------------------------
// Distilling the run into the numbers reported in summary.html and summary.json
// ---------------------------------------------------------------------------------------------

// Sorts in place; the callers below have no use for the original order.
static double cnery_median(vector<double>& v)
{
  if (v.empty()) return 0.0;
  sort(v.begin(), v.end());
  size_t n = v.size();
  return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Robust coefficient of variation: 1.4826 * MAD / median. The constant makes the MAD a consistent
// estimator of the standard deviation for normally distributed data, so this reads on the same scale
// as an ordinary CV while ignoring the handful of extreme windows that CNery's coverage clipping and
// the ragged ends of a reference sequence leave behind. Takes its argument by value: it reorders it.
static double cnery_robust_cv(vector<double> v)
{
  double med = cnery_median(v);
  if (med <= 0.0) return 0.0;
  for (size_t i = 0; i < v.size(); i++) v[i] = fabs(v[i] - med);
  return 1.4826 * cnery_median(v) / med;
}

// The window set every per-sequence statistic below is measured over.
//
// The three coverage spreads are only meaningful against each other, so they must come from ONE set
// of windows. Requiring all three stages to be positive is what makes that possible: CNery leaves
// otr_gc_corr_norm_cov at 0 wherever raw coverage fell below 10% of the median, so scoring each
// stage over "its own" non-zero windows would compare different parts of the genome. The plot scales
// want the same set for the same reason -- three medians taken over three different subsets would
// not put the three traces on one axis.
//
// Restricting to single-copy windows is the point: a real amplification or deletion inflates the
// spread at every stage equally, which would hide exactly the improvement being measured, and it
// would move the plot scales off the single-copy level the copy-number line is drawn at. Fall back
// to all windows when there are too few calls to select on -- either because the HMM column was
// missing, or because so much of the sequence is non-single-copy that the subset is not
// representative -- and report which happened via single_copy_only, so the report can say so.
//
// Redundant windows are excluded before any of that. CNery censored them from every fit and from
// its HMM, so a spread measured over them describes something CNery never modelled, and their
// collapsed repeat depth -- 18x on zero unique coverage in one real case -- would drag the median
// the plot scales are built from off the single-copy level it is supposed to name.
void CNEvidence::select_measured_windows(const vector<cnery_window>& windows,
                                         vector<size_t>& selected,
                                         bool& single_copy_only)
{
  vector<size_t> usable, single_copy;
  for (size_t i = 0; i < windows.size(); i++) {
    const cnery_window& w = windows[i];
    if (w.is_redundant) continue;
    if ((w.raw_cov <= 0.0) || (w.gc_corrected_cov <= 0.0) || (w.corrected_cov <= 0.0)) continue;
    usable.push_back(i);
    // Exactly single copy, with no tolerance -- see the matching comment in ingest_csv_for_seq_id().
    // In polymorphism mode this subset is genuinely smaller, because a window called 1.1 is not
    // single copy and its spread would not describe single-copy coverage. That is what the fallback
    // below is for: under kMinimumSpreadWindows the statistic is measured over every usable window
    // instead, and single_copy_only says which happened so the report can too.
    if (w.copy_number == 1.0) single_copy.push_back(i);
  }

  const size_t kMinimumSpreadWindows = 100;
  single_copy_only = (single_copy.size() >= kMinimumSpreadWindows);
  selected = single_copy_only ? single_copy : usable;
}

void CNEvidence::summarize(const cnery_otr& otr, const vector<cnery_window>& windows, CopyNumberSummary& cns)
{
  cns.otr_detected = otr.detected;
  cns.origin = otr.origin;
  cns.terminus = otr.terminus;
  cns.origin_coverage = otr.origin_cov;
  cns.terminus_coverage = otr.terminus_cov;
  cns.otr_ratio = otr.ratio;
  cns.relative_copy_number = otr.relative_copy_number;
  cns.correction_type = otr.correction_type;
  cns.breakpoint_source = otr.breakpoint_source;
  cns.no_coverage_reason = otr.no_coverage_reason;

  if (windows.empty()) return;

  cns.window_size = windows[0].length;

  // The step, as the most common gap between consecutive window starts rather than the mean gap.
  // CNery tiles without holes, so the two agree today; the mode is kept because it costs nothing and
  // is right whatever the tiling turns out to be, and because a partial window at the end of the
  // sequence is dropped rather than shortened.
  {
    map<int32_t, uint32_t> step_counts;
    for (size_t i = 1; i < windows.size(); i++) {
      int32_t step = windows[i].start - windows[i - 1].start;
      if (step > 0) step_counts[step]++;
    }
    uint32_t best_count = 0;
    for (map<int32_t, uint32_t>::const_iterator it = step_counts.begin(); it != step_counts.end(); it++) {
      if (it->second > best_count) { best_count = it->second; cns.window_step = it->first; }
    }
  }

  // How large the GC correction was. A range that barely straddles 1.0 means there was almost no GC
  // bias to remove, so a dramatic-looking correction would deserve suspicion.
  bool have_gc_factor = false;
  for (size_t i = 0; i < windows.size(); i++) {
    double f = windows[i].gc_corr_fact;
    if (f <= 0.0) continue;
    if (!have_gc_factor) {
      cns.gc_correction_min = cns.gc_correction_max = f;
      have_gc_factor = true;
    } else {
      if (f < cns.gc_correction_min) cns.gc_correction_min = f;
      if (f > cns.gc_correction_max) cns.gc_correction_max = f;
    }
  }

  vector<size_t> selected;
  bool single_copy_only = false;
  select_measured_windows(windows, selected, single_copy_only);
  cns.spread_single_copy = single_copy_only;
  cns.spread_windows = selected.size();
  if (selected.empty()) return;

  vector<double> raw, gc, otr_gc;
  raw.reserve(selected.size());
  gc.reserve(selected.size());
  otr_gc.reserve(selected.size());
  for (size_t k = 0; k < selected.size(); k++) {
    const cnery_window& w = windows[selected[k]];
    raw.push_back(w.raw_cov);
    gc.push_back(w.gc_corrected_cov);
    otr_gc.push_back(w.corrected_cov);
  }

  cns.cv_uncorrected = cnery_robust_cv(raw);
  cns.cv_gc_corrected = cnery_robust_cv(gc);
  cns.cv_otr_gc_corrected = cnery_robust_cv(otr_gc);
}

// ---------------------------------------------------------------------------------------------
// Plots of CNery's corrected coverage
//
// These are deliberately styled to match coverage_output::plot -- same canvas, fonts, tics, grey
// shading, key placement, and the same meaning for blue and red -- because on a CN evidence page
// this plot is stacked directly above that one over the same interval. The two are meant to be read
// against each other, so the axes have to land in the same place.
// ---------------------------------------------------------------------------------------------

// The windows that define this sequence's SINGLE-COPY level: non-redundant, measurable at every
// correction stage, and called copy number 1.
//
// Deliberately not select_measured_windows(), even though that starts from the same set. That
// function is measuring a coverage SPREAD, and a spread taken over a couple of dozen windows is
// noisy enough to mislead, so it falls back to every usable window once the single-copy subset
// drops below a hundred. A scale is a different quantity: the fallback folds the sequence's
// amplified and deleted windows into the very level they are supposed to be measured against, and
// on a short or fragmented reference -- exactly where the fallback fires -- that is most of the
// sequence. On one 9.7 kb fragment with 37 usable windows it put the single-copy level at 1.01
// when the 23 windows the HMM actually called single copy sat at 0.85, which is why a region the
// HMM called 1.2 copies was reporting a relative coverage of 1.02.
//
// So: however few there are, the windows called single copy are what single copy means here.
void CNEvidence::select_single_copy_windows(const vector<cnery_window>& windows,
                                            vector<size_t>& selected)
{
  selected.clear();
  for (size_t i = 0; i < windows.size(); i++) {
    const cnery_window& w = windows[i];
    if (w.is_redundant) continue;
    if ((w.raw_cov <= 0.0) || (w.gc_corrected_cov <= 0.0) || (w.corrected_cov <= 0.0)) continue;
    if (w.copy_number != 1.0) continue;
    selected.push_back(i);
  }
}

// The scale each of this sequence's plotted coverage series is drawn on -- see cn_plot_scale for
// why the plots cannot use CNery's numbers as they arrive. One median per series, over ONE window
// set, so the traces land on the same axis as each other and as the copy-number line. A median that
// is not positive leaves its field at the neutral 1.0, which draws exactly what this function not
// existing would have drawn.
//
// The same scale divides the relative_coverage reported on every CN evidence entry of this sequence
// (see ingest_csv_for_seq_id), which is what stops the number in the .gd and the height on the plot
// being two different statements about the same region.
CNEvidence::cn_plot_scale CNEvidence::compute_plot_scale(const vector<cnery_window>& windows)
{
  cn_plot_scale scale;

  // Single copy where the HMM found any, and only otherwise the broader set -- which covers a
  // sequence with no copy-number column at all, and one called entirely non-single-copy, where
  // there is no single-copy level to be had and every window is the best available answer.
  vector<size_t> selected;
  select_single_copy_windows(windows, selected);
  if (selected.empty()) {
    bool single_copy_only = false;
    select_measured_windows(windows, selected, single_copy_only);
  }

  // No median of raw_cov: the uncorrected trace is deliberately drawn on the GC-corrected series'
  // scale, so that its distance from single copy IS the size of the GC correction.
  vector<double> gc, otr_gc;
  gc.reserve(selected.size());
  otr_gc.reserve(selected.size());
  for (size_t k = 0; k < selected.size(); k++) {
    const cnery_window& w = windows[selected[k]];
    gc.push_back(w.gc_corrected_cov);
    otr_gc.push_back(w.corrected_cov);
  }

  // cnery_median() returns 0 on an empty vector, so an empty selection -- a sequence with no usable
  // windows, or a CNery run with no GC columns at all -- falls through to the 1.0 defaults here
  // rather than needing its own branch.
  double m;
  m = cnery_median(gc);     if (m > 0.0) scale.gc = m;
  m = cnery_median(otr_gc); if (m > 0.0) scale.corrected = m;

  return scale;
}

// Pooling the windows is all it takes, because compute_plot_scale() selects by each window's own
// flags and HMM state and then takes medians, none of which depends on which member a window came
// from. A group of one pools one sequence's windows, so a single-reference run is unchanged.
map<string, CNEvidence::cn_plot_scale> CNEvidence::compute_group_plot_scales(const Settings& settings)
{
  map<string, cn_plot_scale> scales;
  const set<string> analyzed_seq_ids = settings.call_mutations_seq_id_set();
  const vector< vector<string> > coverage_groups = settings.seq_ids_by_coverage_group();

  for (size_t g = 0; g < coverage_groups.size(); g++) {

    vector<string> members;
    vector<cnery_window> pooled;
    for (size_t m = 0; m < coverage_groups[g].size(); m++) {
      const string& seq_id = coverage_groups[g][m];
      // Junction-only members were never handed to CNery -- see write_reference_group_table().
      if (analyzed_seq_ids.count(seq_id) == 0) continue;

      vector<cnery_window> windows;
      if (!read_cnery_windows(settings.file_name(settings.cnery_cnv_csv_file_name, "@", seq_id), windows))
        continue;
      members.push_back(seq_id);
      pooled.insert(pooled.end(), windows.begin(), windows.end());
    }
    if (members.empty()) continue;

    const cn_plot_scale scale = compute_plot_scale(pooled);
    for (size_t m = 0; m < members.size(); m++) scales[members[m]] = scale;
  }

  return scales;
}

// The one sentence saying what scale everything on these plots is drawn on. The relative copy number
// is appended only when it would not print as "1.00x": on a single-sequence run, and on the longest
// sequence of any run, it is 1.0 by construction and saying so is noise.
static string cn_scale_label(double relative_copy_number)
{
  // The single-copy median of this sequence's reference group -- its own, unless it is one of -c's
  // contigs. See compute_group_plot_scales().
  string label = "coverage normalized to the single-copy median of this sequence's reference group";
  if ((relative_copy_number > 0.0) && (fabs(relative_copy_number - 1.0) >= 0.005)) {
    label += " (" + to_string(relative_copy_number, 2, false) + "x the longest reference sequence)";
  }
  return label;
}

// The ori-ter ramp at one position, in GENOMIC coordinates.
//
// The ramp is two straight lines: one from the terminus up to the origin, and one from the origin
// back down to the terminus the other way around the chromosome. Both are evaluated here from the
// two endpoints CNery reports, rather than read out of its per-window otr_gc_corr_fact column.
//
// That column cannot be plotted against position as a line. CNery builds the ramp linear in WINDOW
// INDEX, and it drops every window overlapping repeat coverage -- on REL606 about 1,400 windows are
// missing, with holes up to 5.9 kb. Linear in index is therefore NOT linear in position: the measured
// slope wanders (0.0789 to 0.0827 per Mb on one test) and the line visibly bends and breaks at every
// hole, so the two arms never meet. Evaluating the ramp here restores what it actually is -- two
// straight segments that join at the origin, at the terminus, and across the end of the sequence.
double CNEvidence::otr_ramp_at(const cnery_otr& otr, int32_t position, int32_t seq_length)
{
  int32_t ori = otr.origin, ter = otr.terminus;
  double  yori = otr.origin_cov, yter = otr.terminus_cov;

  // Arm 1 runs directly between the two, arm 2 the other way round, through the sequence end.
  int32_t lo = min(ori, ter), hi = max(ori, ter);
  double  ylo = (lo == ori) ? yori : yter;
  double  yhi = (hi == ori) ? yori : yter;

  if ((position >= lo) && (position <= hi)) {
    if (hi == lo) return ylo;
    return ylo + (yhi - ylo) * static_cast<double>(position - lo) / static_cast<double>(hi - lo);
  }

  // Outside [lo, hi]: on the wrapping arm, measured from hi forward through the end and back to lo.
  int32_t span = seq_length - (hi - lo);
  if (span <= 0) return ylo;
  int32_t along = (position > hi) ? (position - hi) : (seq_length - hi + position);
  return yhi + (ylo - yhi) * static_cast<double>(along) / static_cast<double>(span);
}

// Reduce a window list to at most max_points bins, averaging the coverage over each.
//
// Nothing here rescales. The plot scales (see cn_plot_scale) divide by a constant, and averaging
// commutes with that, so they are applied once at the point of drawing rather than twice.
//
// Coverage only. A bin spans many windows and so has no single HMM state, and the copy-number line
// is no longer drawn from windows at all -- it comes from CNery's merged segments, at full precision
// whether or not the coverage under it was binned. This used to carry the copy number FURTHEST FROM
// 1 through each bin so that narrow events stayed visible on a whole-genome overview, which cost
// every event up to a bin of false width on each side; a segment drawn at its true extent is still
// visible, as the two vertical transitions of a spike.
vector<CNEvidence::cnery_window> CNEvidence::bin_cnery_windows(const vector<cnery_window>& in,
                                                               size_t max_points)
{
  if ((max_points == 0) || (in.size() <= max_points)) return in;

  vector<cnery_window> out;
  out.reserve(max_points);

  for (size_t bin = 0; bin < max_points; bin++) {
    size_t lo = (in.size() * bin) / max_points;
    size_t hi = (in.size() * (bin + 1)) / max_points;   // exclusive
    if (hi <= lo) continue;

    cnery_window w = in[lo];
    w.end = in[hi - 1].end;
    w.length = w.end - w.start;

    // Averaged over the bin's NON-redundant windows only. A repeat's depth counts collapsed
    // reference copies, so one 18x window inside a bin of eleven would lift that bin to 2.5x and
    // paint an amplification across the whole bin's width. A bin with nothing but redundant windows
    // has no clean value to report and is flagged redundant itself, which drops it from the traces
    // exactly as an unbinned redundant window is dropped.
    double raw_sum = 0, corrected_sum = 0, otr_fit_sum = 0;
    double gc_percent_sum = 0, gc_corrected_sum = 0, gc_fit_sum = 0;
    size_t n_clean = 0;
    for (size_t i = lo; i < hi; i++) {
      if (in[i].is_redundant) continue;
      raw_sum += in[i].raw_cov;
      corrected_sum += in[i].corrected_cov;
      otr_fit_sum += in[i].otr_fit_cov;
      gc_percent_sum += in[i].gc_percent;
      gc_corrected_sum += in[i].gc_corrected_cov;
      gc_fit_sum += in[i].gc_corr_fact;
      n_clean++;
    }
    w.is_redundant = (n_clean == 0);
    const double n = static_cast<double>(n_clean ? n_clean : 1);
    w.raw_cov = raw_sum / n;
    w.corrected_cov = corrected_sum / n;
    // Not drawn on the overview this binning feeds, but averaged rather than left at the first
    // window's value so a binned list stays a faithful summary of the windows it replaced.
    w.gc_percent = gc_percent_sum / n;
    w.gc_corrected_cov = gc_corrected_sum / n;
    w.gc_corr_fact = gc_fit_sum / n;
    // The ramp is piecewise linear, so a bin mean is its value at the bin centre -- averaging does
    // not distort it the way it smooths the coverage traces.
    w.otr_fit_cov = otr_fit_sum / n;
    // The struct's "no call" sentinel: a bin spans many windows and has no one HMM state, and
    // nothing reads a binned copy number now.
    w.copy_number = -1.0;

    out.push_back(w);
  }

  return out;
}

// The stretches of the sequence CNery had no usable measurement over, merged into runs.
//
// Half-open [start, end): a window's `end` is where the next one opens, so a run's end is the first
// base past it and two adjacent runs meet exactly. Consecutive windows are merged rather than kept
// one per window, because CNery flags a 100 bp window on a SINGLE redundant base: an IS element
// leaves a dozen or more consecutive flagged windows, a bacterial chromosome has hundreds of such
// stretches, and every one of them becomes a gnuplot `set object` and a pass of the copy-number
// clipping loop below. Merging turns that back into one per repeat.
vector<CNEvidence::cnery_region> CNEvidence::redundant_regions(const vector<cnery_window>& windows)
{
  vector<cnery_region> regions;

  for (size_t i = 0; i < windows.size(); i++) {
    if (!windows[i].is_redundant) continue;

    // Extends the open run when this window touches or overlaps it. CNery's windows arrive sorted
    // and non-overlapping, so this is the only merge case there is.
    if (regions.size() && (windows[i].start <= regions.back().second)) {
      if (windows[i].end > regions.back().second) regions.back().second = windows[i].end;
    } else {
      regions.push_back(make_pair(windows[i].start, windows[i].end));
    }
  }

  return regions;
}

// Write one horizontal run of the copy-number line, at height `y` across [from, to), as the pieces
// of it that lie OUTSIDE the redundant runs -- each piece its own gnuplot datablock, so the line is
// absent over a repeat rather than drawn through it. Both corners of every piece are emitted, which
// is what makes the line step (see the segment loop for why `with steps` cannot be used).
//
// The parameter is spelled as the pair type rather than as CNEvidence::cnery_region because that
// typedef is private to the class; it is the same type.
//
// `last_x` is the x the previous piece closed at and `have_any` whether there was one. Together they
// are what decides between a blank line and a join, and they are the whole reason this is not simply
// "separate every piece": two ADJACENT copy-number segments must stay in one datablock so that
// gnuplot draws the vertical between their levels. Separating them dropped every transition on the
// plot -- the line went from 1 to 0 with nothing connecting the two. So a separator is emitted only
// where a piece does not open exactly where the last one closed, which covers both a gap between
// segments and a repeat clipped out of the middle of one, and nothing else.
//
// `y` is a double rather than an integer copy number, because under --polymorphism-mode a segment's
// level need not be a whole number and the line has to step to 1.4 as readily as to 2.
//
// Returns true if anything was written, so the caller can tell whether the series exists at all.
static bool write_clipped_run(ostream& out,
                              int32_t from,
                              int32_t to,
                              double y,
                              const vector<pair<int32_t, int32_t> >& regions,
                              int32_t& last_x,
                              bool& have_any)
{
  bool wrote = false;
  int32_t cursor = from;

  // regions arrive sorted and disjoint from redundant_regions(), so one forward pass suffices.
  for (size_t i = 0; (i < regions.size()) && (cursor < to); i++) {
    if (regions[i].second <= cursor) continue;   // entirely before what is left to draw
    if (regions[i].first >= to) break;           // and the rest are entirely after it

    if (regions[i].first > cursor) {
      int32_t piece_end = min(regions[i].first, to);
      if (have_any && (cursor != last_x)) out << endl;
      out << cursor    << "\t" << y << endl;
      out << piece_end << "\t" << y << endl;
      last_x = piece_end;
      have_any = true;
      wrote = true;
    }
    if (regions[i].second > cursor) cursor = regions[i].second;
  }

  if (cursor < to) {
    if (have_any && (cursor != last_x)) out << endl;
    out << cursor << "\t" << y << endl;
    out << to     << "\t" << y << endl;
    last_x = to;
    have_any = true;
    wrote = true;
  }

  return wrote;
}

void CNEvidence::render_cn_plot(
                                const string& output_svg,
                                const string& seq_id,
                                const vector<cnery_window>& windows,
                                const vector<cnery_segment>& segments,
                                const vector<cnery_region>& redundant,
                                int32_t plot_start,
                                int32_t plot_end,
                                int32_t shaded_start,
                                int32_t shaded_end,
                                const cnery_otr& otr,
                                int32_t seq_length,
                                const cn_plot_scale& scale,
                                bool shade_redundant,
                                bool draw_otr_fit
                                )
{
  // Redundant windows are skipped rather than drawn, which is what puts the holes in this table:
  // the blank line below is then what stops gnuplot joining across one. CNery does NOT drop these
  // windows -- it writes a bias-corrected number for every one of them -- but that number is the
  // depth of however many reference copies collapsed onto the locus, not this sample's copy number
  // there, and CNery censored them from every fit and from its HMM for exactly that reason. There is
  // no honest y to put over a repeat, so nothing is put there -- and, where shade_redundant asks for
  // it, the region is banded instead so the hole reads as a statement rather than as missing data.
  string tab_file_name = output_svg + ".tab";
  ofstream tab(tab_file_name.c_str());
  ASSERT(tab.good(), "Could not write file: " + tab_file_name);
  tab << "position\traw\tcorrected" << endl;

  double max_y = 0;
  double otr_fit_sum = 0;
  size_t otr_fit_n = 0;
  size_t n_drawn = 0;
  int32_t previous_end = 0;

  for (size_t i = 0; i < windows.size(); i++) {
    const cnery_window& w = windows[i];
    if ((w.end < plot_start) || (w.start > plot_end)) continue;
    if (w.is_redundant) continue;

    if (n_drawn && (w.start > previous_end)) tab << endl;
    previous_end = w.end;

    // Both corners of the window, at the same height, so the coverage traces draw as the step
    // functions they are. A window's coverage is ONE statistic over the whole window, not a sample
    // at a point: joining consecutive midpoints slopes between two windows where the data says a
    // step, and puts values on the plot at positions nothing was measured at. CNery tiles without
    // overlapping, so w.end is exactly where the next window opens (win_len is win_end - win_st,
    // which makes w.end exclusive) and every join lands on a real window boundary.
    //
    // The copy-number line does NOT come from here -- see the segment file below.
    //
    // On this sequence's own single-copy level rather than the run's pooled one -- see
    // cn_plot_scale. The uncorrected trace is divided by the GC-corrected median, not by its own, so
    // that the gap between the two traces stays equal to the correction that was applied.
    const double raw_y = w.raw_cov / scale.gc;
    const double corrected_y = w.corrected_cov / scale.corrected;
    tab << w.start << "\t" << raw_y << "\t" << corrected_y << endl;
    tab << w.end   << "\t" << raw_y << "\t" << corrected_y << endl;

    // Presence tested on the value CNery wrote, which is what says whether there is a column at all;
    // everything after that is on the plot's scale. The ramp divides the GC-corrected series, so
    // that is the series whose median it is expressed in.
    if (w.otr_fit_cov > 0) {
      // Only kept to set the axis and to place a flat line when there is no ori-ter bias; the ramp
      // itself is drawn from its endpoints, not from these per-window values.
      const double otr_fit_y = w.otr_fit_cov / scale.gc;
      otr_fit_sum += otr_fit_y;
      otr_fit_n++;
      if (otr_fit_y > max_y) max_y = otr_fit_y;
    }

    if (raw_y > max_y) max_y = raw_y;
    if (corrected_y > max_y) max_y = corrected_y;
    n_drawn++;
  }
  tab.close();

  if (n_drawn == 0) {
    remove(tab_file_name.c_str());
    return;
  }

  // The copy-number calls, as their own file of explicit corner vertices.
  //
  // Drawn from CNery's merged segments rather than from the per-window HMM column, and with lines
  // rather than with steps. Both of those are deliberate. gnuplot's `steps` holds each y from its
  // own x to the NEXT point's x, so a series plotted at window centres -- which is where a coverage
  // measurement belongs -- puts every transition half a window late; on lambda a region called
  // 21701-27700 drew its edges at 21751 and 27751. `steps` also draws no horizontal at all for the
  // last point of a block, so the level before every dropped window went missing. Emitting both
  // corners of each segment and joining them with straight lines has neither problem, and it is the
  // same reasoning the ori-ter ramp file below is written on.
  //
  // Where consecutive segments touch, one's closing vertex and the next one's opening vertex share
  // an x, so the connecting line is exactly vertical and lands exactly on the boundary CNery called
  // -- the same boundary the CN evidence entry reports and the shading above is drawn at.
  //
  // They do NOT always touch. CNery decodes its Viterbi path over the CENSORED window sequence, so a
  // state change with redundant windows beside it leaves a real gap between Endpos and the next
  // Startpos, and joining across one drew a diagonal ramp through it -- the plot's most conspicuous
  // lie, since the whole point of this series is that copy number changes in steps. A blank line
  // between blocks is what breaks it there instead.
  //
  // The same goes for a repeat INSIDE a segment: the windows under it were censored from the
  // observation sequence and inherited the surrounding call rather than voting for it, so
  // write_clipped_run() lifts the line off them too. Between the two, every x the line is drawn over
  // is an x CNery actually had evidence at.
  string cn_file_name = output_svg + ".cn.tab";
  bool have_copy_number = false;
  {
    ofstream cn(cn_file_name.c_str());
    ASSERT(cn.good(), "Could not write file: " + cn_file_name);
    cn << "position\tcopy_number" << endl;

    int32_t last_x = 0;
    bool have_any = false;

    for (size_t i = 0; i < segments.size(); i++) {
      const cnery_segment& s = segments[i];
      if ((s.end < plot_start) || (s.start > plot_end)) continue;

      // Clipped to the plotted range. The closing vertex is one past the segment's last base, which
      // is where the next segment opens.
      int32_t from = max(s.start, plot_start);
      int32_t to   = min(s.end + 1, plot_end);
      if (to <= from) continue;

      if (write_clipped_run(cn, from, to, s.copy_number, redundant, last_x, have_any)) {
        have_copy_number = true;
        if (s.copy_number > max_y) max_y = s.copy_number;
      }
    }
    cn.close();
  }

  // The ori-ter ramp, as its own file with no gaps in it. Only the vertices are written -- the ends
  // of the plotted range plus whichever of the origin and terminus fall inside it -- because between
  // those the ramp IS a straight line, so gnuplot drawing straight between them is exact. Keeping it
  // out of the main table also keeps it clear of the blank lines that break the coverage traces at
  // unmeasured regions: those breaks are right for measurements and wrong for a model.
  //
  // Whole-reference plots only (draw_otr_fit). The ramp is a statement about the chromosome; across
  // the few kb of a per-CN-item zoom it is an uninformative straight line, and leaving it off there
  // is what frees the strongest ink on that plot for the copy-number call the page is about.
  string fit_file_name = output_svg + ".fit.tab";
  bool have_otr_fit = false;
  if (draw_otr_fit) {
    vector<int32_t> vertices;
    vertices.push_back(plot_start);
    if ((otr.terminus > plot_start) && (otr.terminus < plot_end)) vertices.push_back(otr.terminus);
    if ((otr.origin > plot_start) && (otr.origin < plot_end)) vertices.push_back(otr.origin);
    vertices.push_back(plot_end);
    sort(vertices.begin(), vertices.end());
    vertices.erase(unique(vertices.begin(), vertices.end()), vertices.end());

    ofstream fit(fit_file_name.c_str());
    ASSERT(fit.good(), "Could not write file: " + fit_file_name);
    fit << "position\totr_fit" << endl;
    if (otr.detected && (otr.origin_cov > 0) && (otr.terminus_cov > 0) && (seq_length > 0)) {
      for (size_t k = 0; k < vertices.size(); k++) {
        double y = otr_ramp_at(otr, vertices[k], seq_length) / scale.gc;
        fit << vertices[k] << "\t" << y << endl;
        if (y > max_y) max_y = y;
      }
      have_otr_fit = true;
    } else if (otr_fit_n > 0) {
      // No ori-ter bias found: CNery divides by a constant, so the honest picture is a flat line.
      double flat = otr_fit_sum / static_cast<double>(otr_fit_n);
      fit << plot_start << "\t" << flat << endl;
      fit << plot_end << "\t" << flat << endl;
      have_otr_fit = true;
    }
    fit.close();
  }

  // Floor the axis at 2.5 so that a region called at copy number 1 sits well inside the frame with
  // room around it, instead of gnuplot zooming into the noise about 1.0.
  //
  // Nothing from a redundant window reaches max_y -- those windows never got as far as the loop
  // above -- which is half the reason they are left off. A single repeat at 18x the single-copy
  // level (CNery records exactly that case, on zero unique coverage) used to set this axis and
  // squash every real feature on the plot into its bottom twentieth.
  max_y = max(2.5, max_y * 1.1);

  ostringstream s;
  s << "set datafile columnheaders" << endl;
  s << "set datafile missing 'NaN'" << endl;
  // noenhanced: reference sequence ids routinely contain underscores, which gnuplot's enhanced text
  // mode would otherwise render as subscripts ("NC_001416.1" -> "NC(0)01416.1").
  s << "set terminal svg size 2200,1200 font ',28' noenhanced" << endl;
  s << "set output " << double_quote(output_svg) << endl;
  s << "set tics out" << endl;
  s << "set border lw 2" << endl;
  s << "set xlabel 'Coordinate in " << seq_id << "'" << endl;
  s << "set ylabel 'Relative Coverage / Copy Number'" << endl;
  s << "set format x '%.0f'" << endl;
  s << "set xrange [" << plot_start << ":" << plot_end << "]" << endl;
  s << "set yrange [0:" << to_string<double>(max_y) << "]" << endl;

  // Grey out whatever lies outside the region this plot is about, matching coverage_output::plot.
  int obj_id = 1;
  if (plot_start < shaded_start) {
    s << "set object " << (obj_id++) << " rect from " << plot_start << ", graph 0 to " << shaded_start
      << ", graph 1 fc rgb 'grey85' fillstyle solid 1.0 noborder behind" << endl;
  }
  if (shaded_end < plot_end) {
    s << "set object " << (obj_id++) << " rect from " << shaded_end << ", graph 0 to " << plot_end
      << ", graph 1 fc rgb 'grey85' fillstyle solid 1.0 noborder behind" << endl;
  }

  // And band each stretch CNery had no usable measurement over, in the same red the raw coverage
  // plot above draws redundant coverage in (coverage_output::plot). This is what says why the
  // traces and the copy-number line stop: not "no coverage here" -- there is plenty -- but "the
  // coverage here does not measure this sample's copy number".
  //
  // After the grey85 rects, not before: both are `behind`, and among behind objects the later one
  // draws on top, so a repeat that happens to fall in a greyed flank still reads as a repeat.
  //
  // Whole-reference overviews pass shade_redundant false. A bacterial chromosome has hundreds of
  // these runs, and at 4.6 Mb across 2200 px each is a pixel or two wide -- the bands would read as
  // a red wash over the whole figure and bury the copy-number calls the plot exists to show. The
  // gaps are still there; only the explanation is dropped, at a scale where it cannot be legible.
  if (shade_redundant) {
    for (size_t i = 0; i < redundant.size(); i++) {
      int32_t from = max(redundant[i].first, plot_start);
      int32_t to   = min(redundant[i].second, plot_end);
      if (to <= from) continue;
      s << "set object " << (obj_id++) << " rect from " << from << ", graph 0 to " << to
        << ", graph 1 fc rgb '#FFDDDD' fillstyle solid 1.0 noborder behind" << endl;
    }
  }

  // The origin and terminus of replication CNery fit. These are what the "corrected" series is
  // corrected FOR -- the ramp between them is the bias being divided out -- so seeing where they
  // landed is how you judge whether that correction was reasonable. A terminus sitting exactly on a
  // deleted region, for instance, means the fit was pulled by the deletion rather than by
  // replication timing.
  if (otr.detected) {
    const int32_t markers[2] = { otr.origin, otr.terminus };
    const char* names[2] = { "ori", "ter" };
    const char* colors[2] = { "'dark-green'", "'dark-violet'" };
    for (int m = 0; m < 2; m++) {
      if ((markers[m] < plot_start) || (markers[m] > plot_end)) continue;
      s << "set arrow from " << markers[m] << ", graph 0 to " << markers[m]
        << ", graph 1 nohead lc rgb " << colors[m] << " lw 3 dt 4 front" << endl;
      s << "set label " << double_quote(names[m]) << " at " << markers[m] << ", graph 0.97"
        << " left offset 0.5,0 tc rgb " << colors[m] << " font ',24' front" << endl;
    }
    // Mark where the two straight segments of the ramp meet, i.e. the fitted coverage at each end.
    // Guarded on being real numbers: CNery writes NaN -> null for these when it found no bias, and
    // on the ramp actually being drawn -- a vertex marker for a line that is not on the plot is just
    // a large dot floating at an unexplained height.
    if (draw_otr_fit && (otr.origin_cov > 0) && (otr.terminus_cov > 0)) {
      const double marker_y[2] = { otr.origin_cov / scale.gc, otr.terminus_cov / scale.gc };
      for (int m = 0; m < 2; m++) {
        if ((markers[m] < plot_start) || (markers[m] > plot_end)) continue;
        s << "set label \"\" at " << markers[m] << "," << to_string<double>(marker_y[m])
          << " point pointtype 7 pointsize 2 lc rgb " << colors[m] << " front" << endl;
      }
    }

    // State the magnitude numerically as well as drawing it: a ratio near 1 means there was hardly
    // any bias to remove, so a dramatic-looking correction would deserve suspicion.
    //
    // The two coverage values are quoted on the PLOT's scale, so the text agrees with the two dots
    // it annotates. That is deliberately not the scale summary.html's "coverage at ori"/"at ter"
    // columns report, which are CNery's own values on the run-wide pooled scale: the two differ by
    // this sequence's relative copy number, and the ratio -- the number that carries the meaning --
    // is identical either way.
    //
    // Like the markers, only where the ramp itself is drawn: it quotes the two heights the dots sit
    // at, so on a plot without them it annotates nothing.
    if (draw_otr_fit) {
      ostringstream ratio_label;
      ratio_label << fixed << setprecision(2)
                  << "ori-ter bias: " << (otr.origin_cov / scale.gc) << " at ori to "
                  << (otr.terminus_cov / scale.gc)
                  << " at ter (" << otr.ratio << "x)";
      s << "set label " << double_quote(ratio_label.str()) << " at graph 0.01, graph 0.09"
        << " left tc rgb 'gray30' font ',20' front" << endl;
    }
  }

  // A y-axis that silently means something different on each reference sequence is the bug this
  // scaling exists to fix, wearing a different hat. Say what the axis is.
  s << "set label " << double_quote(cn_scale_label(otr.relative_copy_number))
    << " at graph 0.01, graph 0.04 left tc rgb 'gray30' font ',20' front" << endl;

  s << "set bmargin 6" << endl;
  s << "set key below horizontal Left reverse font ',20' width 4 samplen 1.5" << endl;

  // Colors follow the raw coverage plot this one is stacked with (coverage_output::plot): blue is
  // unique coverage there and the corrected trace here, red is redundant coverage there and the
  // redundant band here. Reading the two figures against each other is the point of the page, and
  // that only works if the same thing is the same color on both.
  string quoted_tab = double_quote(tab_file_name);
  vector<string> clauses;
  if (shade_redundant && redundant.size()) {
    // A key entry for the band. gnuplot has no way to put an `object` in the key, so this is the
    // same dummy-swatch trick coverage_output::plot uses: a clause whose data is a single NaN draws
    // nothing on the canvas and everything in the legend.
    clauses.push_back("NaN with boxes fc rgb '#FFDDDD' fillstyle solid 1.0 noborder title 'redundant (repeat) coverage - not used'");
  }
  clauses.push_back(quoted_tab + " using \"position\":\"raw\" with lines lc rgb 'grey60' lw 3 title 'uncorrected'");
  clauses.push_back(quoted_tab + " using \"position\":\"corrected\" with lines lc rgb 'blue' lw 4 title 'GC + ori-ter corrected'");
  if (have_otr_fit) {
    // The straight-line ramp itself, from its own gap-free file. Its distance from 1.0 IS the
    // correction applied at each position: corrected = GC-corrected / this. Drawing it against the
    // trace it was divided out of is what makes the size and direction of the correction readable
    // rather than inferred.
    //
    // Dashed grey, not black: it is a fitted model rather than a measurement or a call, and black
    // now belongs to the copy-number line.
    clauses.push_back(double_quote(fit_file_name) + " using \"position\":\"otr_fit\" with lines lc rgb 'gray30' lw 3 dt 2 title 'ori-ter bias fit (divided out)'");
  }
  if (have_copy_number) {
    // Piecewise-constant by nature, and drawn as the exact corners of each called segment -- see
    // where the file is written for why this is not `with steps`. Last in the list so it draws over
    // everything else, and the heaviest line on the plot: it is the answer the page is about.
    clauses.push_back(double_quote(cn_file_name) + " using \"position\":\"copy_number\" with lines lc rgb 'black' lw 5 title 'copy number (HMM)'");
  }
  s << "plot " << join(clauses, string(", \\\n     ")) << endl;

  string script_name = output_svg + ".gp";
  string log_name    = output_svg + ".gp.log";
  run_gnuplot_script(s.str(), script_name, log_name);

  make_svg_responsive(output_svg);

  remove(tab_file_name.c_str());
  remove(fit_file_name.c_str());
  remove(cn_file_name.c_str());
  remove(log_name.c_str());
}

void CNEvidence::render_gc_bias_plot(
                                     const string& output_svg,
                                     const string& seq_id,
                                     const vector<cnery_window>& windows,
                                     const cn_plot_scale& scale,
                                     double relative_copy_number
                                     )
{
  // The correction curve doubles as the check for whether there is anything to draw: CNery only
  // emits gc_corr_fact when it ran a GC correction at all.
  //
  // The curve is drawn exactly as CNery wrote it. Both clouds below go through the SAME divisor, and
  // CNery defines gc_corr_norm_cov = norm_raw_cov / gc_corr_fact, so
  //   raw/scale.gc == (gc/scale.gc) * gc_corr_fact
  // holds pointwise: the curve is literally the ratio between the grey and blue clouds, readable off
  // this axis. Dividing the grey cloud by its own median instead would have needed the curve
  // rescaled to compensate, and would have hidden how far the correction moved the sequence.
  vector<pair<double, double> > curve;   // (GC%, correction factor)
  for (size_t i = 0; i < windows.size(); i++) {
    if ((windows[i].gc_corr_fact <= 0.0) || (windows[i].gc_percent <= 0.0)) continue;
    curve.push_back(make_pair(windows[i].gc_percent * 100.0, windows[i].gc_corr_fact));
  }
  if (curve.empty()) return;

  // gc_corr_fact is a function of GC alone, so the tens of thousands of windows collapse to one
  // point per distinct GC value. Sorting by GC is what lets gnuplot join them into the curve.
  sort(curve.begin(), curve.end());
  curve.erase(unique(curve.begin(), curve.end()), curve.end());

  // A whole bacterial chromosome is ~46,000 windows, and two scatter series that size make an SVG
  // tens of megabytes. Striding preserves the shape of the cloud; the curve above is left intact
  // because it is small already and is the part that has to be read precisely.
  const size_t kMaximumScatterPoints = 5000;
  size_t stride = 1;
  {
    size_t n_scatter = 0;
    for (size_t i = 0; i < windows.size(); i++) {
      if (windows[i].is_redundant) continue;
      if ((windows[i].gc_percent > 0.0) && (windows[i].raw_cov > 0.0)) n_scatter++;
    }
    if (n_scatter > kMaximumScatterPoints) stride = (n_scatter / kMaximumScatterPoints) + 1;
  }

  string tab_file_name = output_svg + ".tab";
  ofstream tab(tab_file_name.c_str());
  ASSERT(tab.good(), "Could not write file: " + tab_file_name);
  tab << "gc\traw\tgc_corrected" << endl;

  double max_y = 0;
  size_t kept = 0, n_drawn = 0;
  for (size_t i = 0; i < windows.size(); i++) {
    const cnery_window& w = windows[i];
    // Redundant windows are left out of both clouds: CNery censored them from the LOWESS fit this
    // figure exists to display, so a point of theirs sitting off the curve would look like the fit
    // missing data it was actually never shown. Their inflated depth would set the y-axis too.
    if (w.is_redundant) continue;
    if ((w.gc_percent <= 0.0) || (w.raw_cov <= 0.0)) continue;
    if ((kept++ % stride) != 0) continue;

    // Both clouds through the same divisor -- see cn_plot_scale. Without any divisor a multi-copy
    // replicon's windows sit at several times single copy and fall off the top of the clipped axis
    // below; with one divisor each they would both sit at 1.0 and the correction would be invisible.
    const double raw_y = w.raw_cov / scale.gc;
    tab << (w.gc_percent * 100.0) << "\t" << raw_y << "\t";
    // Absent under --bias none: keep the window's raw value on the plot rather than dropping the row.
    if (w.gc_corrected_cov > 0.0) {
      const double gc_y = w.gc_corrected_cov / scale.gc;
      tab << gc_y;
      if (gc_y > max_y) max_y = gc_y;
    } else {
      tab << "NaN";
    }
    tab << endl;

    if (raw_y > max_y) max_y = raw_y;
    n_drawn++;
  }
  tab.close();

  if (n_drawn == 0) {
    remove(tab_file_name.c_str());
    return;
  }

  string curve_file_name = output_svg + ".fit.tab";
  {
    ofstream fit(curve_file_name.c_str());
    ASSERT(fit.good(), "Could not write file: " + curve_file_name);
    fit << "gc\tfactor" << endl;
    for (size_t i = 0; i < curve.size(); i++) {
      fit << curve[i].first << "\t" << curve[i].second << endl;
      if (curve[i].second > max_y) max_y = curve[i].second;
    }
  }

  // Clip the axis rather than fitting it to the tail: a handful of windows sit at many times the
  // median (rDNA, prophage), and letting them set the range flattens the bulk of the cloud into a
  // band too thin to read. 3.0 keeps the single-copy line at 1.0 comfortably mid-plot -- which is
  // only safe because the clouds above are on this sequence's own scale. On CNery's pooled scale a
  // plasmid at 5.11x had four fifths of its windows above 3.0, so the clip cut away the bulk of
  // both clouds and left only the deleted low tail on the figure -- which reads as the opposite
  // of what the sequence actually looks like.
  max_y = min(3.0, max(2.0, max_y * 1.1));

  ostringstream s;
  s << "set datafile columnheaders" << endl;
  s << "set datafile missing 'NaN'" << endl;
  // noenhanced, as in render_cn_plot: reference sequence ids routinely contain underscores.
  s << "set terminal svg size 2200,1200 font ',28' noenhanced" << endl;
  s << "set output " << double_quote(output_svg) << endl;
  s << "set tics out" << endl;
  s << "set border lw 2" << endl;
  s << "set xlabel 'GC content of " << seq_id << " window (%)'" << endl;
  s << "set ylabel 'Relative Coverage'" << endl;
  s << "set yrange [0:" << to_string<double>(max_y) << "]" << endl;
  s << "set bmargin 6" << endl;
  s << "set key below horizontal Left reverse font ',20' width 4 samplen 1.5" << endl;
  s << "set label " << double_quote(cn_scale_label(relative_copy_number))
    << " at graph 0.01, graph 0.04 left tc rgb 'gray30' font ',20' front" << endl;

  string quoted_tab = double_quote(tab_file_name);
  vector<string> clauses;
  clauses.push_back("1 with lines lc rgb 'dark-grey' lw 3 dt 2 title 'single copy'");
  clauses.push_back(quoted_tab + " using \"gc\":\"raw\" with points pt 7 ps 0.4 lc rgb 'grey60' title 'uncorrected'");
  clauses.push_back(quoted_tab + " using \"gc\":\"gc_corrected\" with points pt 7 ps 0.4 lc rgb 'blue' title 'GC corrected'");
  // The curve that was divided out. How far it departs from 1.0 IS the size of the correction, and
  // the blue cloud should sit flat about 1.0 exactly where the grey cloud follows this line.
  clauses.push_back(double_quote(curve_file_name) + " using \"gc\":\"factor\" with lines lc rgb 'black' lw 4 title 'GC bias fit (divided out)'");
  s << "plot " << join(clauses, string(", \\\n     ")) << endl;

  string script_name = output_svg + ".gp";
  string log_name    = output_svg + ".gp.log";
  run_gnuplot_script(s.str(), script_name, log_name);

  make_svg_responsive(output_svg);

  remove(tab_file_name.c_str());
  remove(curve_file_name.c_str());
  remove(log_name.c_str());
}

void CNEvidence::draw_evidence_plots(
                                     const Settings& settings,
                                     cReferenceSequences& ref_seq_info,
                                     cGenomeDiff& gd
                                     )
{
  // draw_coverage() creates this too, but it is called for its own reasons and the two are
  // independent; create_path is a no-op when the directory is already there.
  create_path(settings.evidence_path);

  diff_entry_list_t cn_items = gd.show_list(make_vector<gd_entry_type>(CN));

  // Same set predict() ingested: a junction-only reference was never analyzed, so skipping it here
  // is not a missing plot, and warning about one would be noise on every run that uses -s.
  const set<string> analyzed_seq_ids = settings.call_mutations_seq_id_set();

  // Every member of a reference group is drawn on the group's single-copy level -- the one its
  // copy-number line was called against. See compute_group_plot_scales().
  map<string, cn_plot_scale> group_scales = compute_group_plot_scales(settings);

  for (cReferenceSequences::iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); ++it) {

    cAnnotatedSequence& seq = *it;
    if (analyzed_seq_ids.count(seq.m_seq_id) == 0) continue;

    string cnv_file_name = settings.file_name(settings.cnery_cnv_csv_file_name, "@", seq.m_seq_id);

    vector<cnery_window> windows;
    if (!read_cnery_windows(cnv_file_name, windows) || windows.empty()) {
      // Expected whenever Output is re-run on its own: 09_copy_number_variation/ is deleted once
      // the pipeline completes, so the corrected coverage is simply no longer on disk.
      WARN("Skipping copy number coverage plots for " + seq.m_seq_id +
           ": could not read CNery output file " + cnv_file_name);
      continue;
    }

    cnery_otr otr;
    read_cnery_otr(settings.file_name(settings.cnery_otr_results_file_name, "@", seq.m_seq_id), otr);

    // Over the FULL window lists of the whole reference group, before binning and before any
    // per-item subsetting: every plot drawn for this sequence has to be on one scale or they cannot
    // be read against each other, and only the whole group can say where its single-copy level is.
    // bin_cnery_windows() below also drops the HMM state this selects on.
    const cn_plot_scale scale = group_scales.count(seq.m_seq_id) ? group_scales[seq.m_seq_id]
                                                                 : compute_plot_scale(windows);

    // The copy-number calls as CNery merged them. Drawn instead of the per-window HMM column, whose
    // boundaries are only known to a window and which goes missing wherever CNery dropped one.
    // Absent is survivable -- the plot then simply carries no copy-number line.
    vector<cnery_segment> segments;
    string break_pts_file_name = settings.file_name(settings.cnery_break_points_file_name, "@", seq.m_seq_id);
    if (!read_cnery_segments(break_pts_file_name, segments, static_cast<int32_t>(seq.m_length))) {
      WARN("Omitting the copy number line from the plots for " + seq.m_seq_id +
           ": could not read CNery output file " + break_pts_file_name);
    }

    // Where this sequence has no usable measurement, at full resolution. Built here rather than
    // inside render_cn_plot so that the overview -- whose windows are binned below -- still bands
    // and breaks at the repeats' true extent instead of at bin boundaries.
    const vector<cnery_region> redundant = redundant_regions(windows);

    // Whole-reference overview. Drawn even under --brief-html-mode, matching how draw_coverage
    // always produces its own per-reference overviews.
    {
      string overview_svg = settings.file_name(settings.cn_overview_coverage_plot_file_name, "@", seq.m_seq_id);
      // Only the coverage traces are binned; the copy-number line is drawn from the segments at full
      // precision, so a narrow event stays at its true width instead of being painted a bin wide.
      vector<cnery_window> overview_windows = bin_cnery_windows(windows, 4000);
      // No redundant banding at this scale (hundreds of runs, each a pixel or two wide), and the
      // ori-ter ramp is drawn HERE and only here -- this is the plot it is a statement about.
      render_cn_plot(overview_svg, seq.m_seq_id, overview_windows, segments, redundant,
                     1, static_cast<int32_t>(seq.m_length),
                     1, static_cast<int32_t>(seq.m_length), otr,
                     static_cast<int32_t>(seq.m_length), scale,
                     false, true);
    }

    // The GC correction the coverage above was corrected BY. Wants the unbinned windows: binning
    // averages together windows of unrelated GC content, which is exactly the axis this plots.
    render_gc_bias_plot(settings.file_name(settings.gc_bias_plot_file_name, "@", seq.m_seq_id),
                        seq.m_seq_id, windows, scale, otr.relative_copy_number);

    if (settings.no_evidence_html) continue;

    for (diff_entry_list_t::iterator item_it = cn_items.begin(); item_it != cn_items.end(); item_it++) {
      cDiffEntry& item = **item_it;
      if (item[SEQ_ID] != seq.m_seq_id) continue;

      int32_t start = from_string<int32_t>(item[START]);
      int32_t end = from_string<int32_t>(item[END]);

      // Same flanking rule as the raw coverage plot in draw_coverage(), so the two plots stacked
      // on the evidence page cover exactly the same interval.
      int32_t flanking = max(static_cast<int32_t>(100), (end - start + 1) / 10);
      int32_t plot_start = max(static_cast<int32_t>(1), start - flanking);
      int32_t plot_end = min(static_cast<int32_t>(seq.m_length), end + flanking);

      string svg = settings.evidence_path + "/CN_" + item._id + ".svg";
      render_cn_plot(svg, seq.m_seq_id, windows, segments, redundant,
                     plot_start, plot_end, start, end, otr,
                     static_cast<int32_t>(seq.m_length), scale,
                     true, false);

      if (file_exists(svg.c_str()))
        item["_cn_corrected_plot_file_name"] = Settings::relative_path(svg, settings.evidence_path);
    }
  }
}

} // namespace breseq
