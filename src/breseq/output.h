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

#ifndef _BRESEQ_OUTPUT_H_
#define _BRESEQ_OUTPUT_H_
#include "common.h"
#include "settings.h"
#include "reference_sequence.h"
#include "genome_diff.h"

namespace breseq
{

/*-----------------------------------------------------------------------------
 *  Diff_Entry Keywords - Specific to breseq output! 
 *  Others are defined in genome_diff.*
 *-----------------------------------------------------------------------------*/
  
extern const char* ALIGNMENT_EMPTY_CHANGE_LINE;
extern const char* ALIGNMENT_OVERLAP;
extern const char* BAM_PATH;
extern const char* DELETED;
extern const char* FASTA_PATH;
extern const char* FILE_NAME;
extern const char* FISHER_STRAND_P_VALUE;
extern const char* FLANKING_LEFT;
extern const char* GENES;
extern const char* HTML_SEQ_ID;
extern const char* GENE_NAME;
extern const char* HTML_GENE_NAME;
extern const char* GENE_STRAND;
extern const char* GENE_POSITION;
extern const char* HTML_POSITION;
extern const char* HTML_MUTATION;
extern const char* HTML_MUTATION_ANNOTATION;
extern const char* HTML_GENE_PRODUCT;
extern const char* GENE_PRODUCT;
extern const char* GHOST_END;
extern const char* GHOST_SEQ_ID_END;
extern const char* GHOST_SEQ_ID_START;
extern const char* GHOST_START;
extern const char* GHOST_STRAND_END;
extern const char* GHOST_STRAND_START;
extern const char* INSERT_END;
extern const char* INSERT_START;
extern const char* ITEM;
extern const char* KS_QUALITY_P_VALUE;
extern const char* MC_SIDE_1;
extern const char* MC_SIDE_2;
extern const char* NO_SHOW;
extern const char* PLOT;
extern const char* PLOT_MESSAGE;
// An evidence page shows PLOT and then, when set, a second image below it (PLOT_2). The captions
// are optional and only worth setting when there are two images to tell apart.
extern const char* PLOT_2;
extern const char* PLOT_CAPTION;
extern const char* PLOT_2_CAPTION;
extern const char* PREFIX;
extern const char* TRUNCATE_END;
extern const char* TRUNCATE_START;
extern const char* _COVERAGE_PLOT_FILE_NAME;
extern const char* _EVIDENCE_FILE_NAME;
extern const char* _NEW_JUNCTION_EVIDENCE_FILE_NAME;
extern const char* _SIDE_1_EVIDENCE_FILE_NAME; 
extern const char* _SIDE_2_EVIDENCE_FILE_NAME;
extern const char* SIDE_1_OVERLAP;
extern const char* SIDE_2_OVERLAP;
extern const char* SIDE_1_JC;
extern const char* SIDE_2_JC;

namespace output 
{

/*-----------------------------------------------------------------------------
 *  HTML Attribute Keywords
 *-----------------------------------------------------------------------------*/
extern const char* ALIGN_CENTER;
extern const char* ALIGN_RIGHT;
extern const char* ALIGN_LEFT;

/*-----------------------------------------------------------------------------
 *  Utilities for Encoding HTML
 *-----------------------------------------------------------------------------*/

  //! Wraps input in <i></i> tags which renders as italic text
  inline string i(const string& input) {return "<i>"+input+"</i>";}
  //! Wraps input in <b></b> tags which renders as bold text
  inline string b(const string& input) {return "<b>"+input+"</b>";}
  //! Wraps input in <a></a> tags which defines an anchor,
  //used to create a link to another target document.
  inline string a(const string& target, const string& input) 
    {return "<a href=\"" + target +"\">"+input+"</a>";} 
  //! Wraps input in <th></th> tags	which defines a header cell		
  inline string th(const string& input = "") { return "<th>"+input+"</th>";}
  inline string th(const string& attributes, const string& input) 
    {return "<th " + attributes + ">" + input + "</th>";}
  //! Wraps input in <td></td> tags	which defines a standar cell
  inline string start_td(const string& attributes = "")
    {return "<td " + attributes + ">";}  
  inline string end_td() 
    {return "</td>";}
  inline string td(const string& attributes, const string& input)
    {return "<td " + attributes + ">" + input + "</td>";}
  inline string td(const string& input ="")
  {return "<td>" + input + "</td>";}
  //! Wraps input in <tr></tr> tags which define a row in an HTML table	
  inline string start_tr(const string& attributes = "") 
    {return "<tr " + attributes + ">";}
  inline string end_tr() 
    {return "</tr>";}
  inline string tr(const string& input) {return "<tr>" + input + "</tr>";}
  inline string tr(const string& attributes, const string& input)
    {return start_tr(attributes) + input + "</tr>";}
  inline string start_table(const string& attributes)
    {return "<table " + attributes + ">";}
  inline string end_table()
    {return "</table>";}
  //! Wraps input in <font></font> tags
  inline string font(const string& attributes, const string& input) 
    {return "<font " + attributes + ">" + input + "</font>";}
  inline string html_footer()
    {return "</body></html>";}
  inline string div(const string& attributes, const string& input)
    {return "<div " + attributes + ">" + input + "</div>";}
  inline string img(const string& target)
    {return "<img src=\"" + target + "\" />";}
  inline string img(const string& attributes, const string& target)
    {return "<img src=\"" + target + "\" " + attributes + " />";}
  inline string h1(const string & input)
    {return "<h1>" + input + "</h1>";} 
  inline string h2(const string & input)
    {return "<h2>" + input + "</h2>";}
  inline string h3(const string & input)
    {return "<h3>" + input + "</h3>";}
  
  //! Encodes dash, en dash and spaces to HTML
  string nonbreaking(const string& input);
  //! Encodes en dash
  string htmlize(const string& input);
  //! Adds commas to large numbers (ex 1000 to 1,000)
  string commify(const string& input);

  
  //Specific to Breseq HTML Files
  string html_header(const string& title, const Settings& settings, bool sticky_table_headers = true);
  //! Escapes &, <, >, and " for safe inclusion in HTML text or attributes
  string html_escape(const string& input);
  //! path_prefix is prepended to every link/image target, so that pages living
  //! below settings.output_path (e.g. the evidence pages in output/evidence/)
  //! can reach them with a "../" prefix.
  string breseq_header_string(const Settings& settings, const string& path_prefix = "");
  //! Radio buttons + script that switch every html_coordinate() cell between mutant and original
  //! reference coordinates (--apply-check only)
  string breseq_coordinate_toggle_string();
  //! A position cell the coordinate toggle can switch; returns applied_html unchanged unless the
  //! entry has an original_<key> field
  string html_coordinate(const cDiffEntry& c, const string& key, const string& applied_html);
  string mutation_filter_input_string();

  
/*-----------------------------------------------------------------------------
 * HTML FILES 
 *-----------------------------------------------------------------------------*/

  
void html_index(const string& file_name, const Settings& settings, Summary& summary,
                cReferenceSequences& ref_seq_info, cGenomeDiff& gd);
void mark_gd_entries_no_show(const Settings& settings, cGenomeDiff& gd);
  
void html_marginal_predictions(const string& file_name, const Settings& settings, Summary& summary,
                               cReferenceSequences& ref_seq_info, cGenomeDiff& gd);
void html_summary(const string& file_name, const Settings& settings, Summary& summary, cReferenceSequences& ref_seq_info, cGenomeDiff& gd);
  
void html_compare(
                  const Settings& settings,
                  const string &file_name,
                  const string &title,
                  cGenomeDiff& gd,
                  MutationTableOptions& mt_options
                  );

void create_evidence_archive(const Settings& settings);
void create_evidence_page(const Settings& settings);

/*-----------------------------------------------------------------------------
 * HTML TABLE STRINGS
 *-----------------------------------------------------------------------------*/
  

  
struct Html_Mutation_Table_String : public string
{
  public:
    //!Constructors
    Html_Mutation_Table_String(
                               const Settings& settings,
                               const cGenomeDiff& gd,
                               const diff_entry_list_t& list_ref,
                               const MutationTableOptions& options
                               );
    
   
    //! Main Build Object
    //!Factory Methods
    void Header_Line(bool print_main_header = true);
    void Item_Lines();
    //!Helper Functions
    static string freq_to_string(const string& freq, bool multiple_columns = false);//!< Used in Item_Lines()
    //! A pair of confidence limits as "X.X-X.X%", for the evidence tables' range column.
    //! Formats each endpoint through freq_to_string so the decimals match the freq cell beside it.
    //! Returns "" when either bound is missing, which is what keeps an absent interval from
    //! rendering as a confident "100-100%".
    static string freq_range_to_string(const string& lower, const string& upper);
    //! mean_copy_numbers: the cells are a merged AMP row's per-sample mean copy numbers, shaded as
    //! fixed from fixed_list rather than from a value of 1.
    string freq_cols(vector<string> freq_list, bool mean_copy_numbers = false, const vector<bool>& fixed_list = vector<bool>());//!< Used in Item_Lines()
    size_t total_cols; //!< Shared between Factory Methods, set in Header_Line()

    //!Parameters
    Settings settings;
    cGenomeDiff gd;
    diff_entry_list_t list_ref;
    MutationTableOptions options;
};


string html_missing_coverage_table_string(
                                          diff_entry_list_t& list_ref,
                                          bool show_details,
                                          const string& title = "Missing coverage evidence...",
                                          const string& relative_link=""
                                          );

string possible_donors_list(cDiffEntry& item, size_t max_shown = 0);
string possible_donors_note(cDiffEntry& item);

string html_read_alignment_table_string(
                                        diff_entry_list_t& list_ref,
                                        bool show_details,
                                        const string& title = "Read alignment evidence...",
                                        const string& relative_link = ""
                                        );

string html_new_junction_table_string(diff_entry_list_t& jc,
                                      const Settings& settings,
                                      bool show_details,
                                      const string& title = "New junction evidence",
                                      const string& relative_link = ""
                                      );
  
string html_copy_number_table_string(
                                     diff_entry_list_t& list_ref,
                                     bool show_details,
                                     const string& title = "Copy number evidence",
                                     const string& relative_link = ""
                                     );

string html_soft_clipping_table_string(
                                       diff_entry_list_t& list_ref,
                                       bool show_details,
                                       const string& title = "Soft clipping evidence",
                                       const string& relative_link = ""
                                       );

string html_missing_pair_table_string(
                                      diff_entry_list_t& list_ref,
                                      bool show_details,
                                      const string& title = "Missing pair evidence",
                                      const string& relative_link = ""
                                      );

string html_pair_distance_table_string(
                                      diff_entry_list_t& list_ref,
                                      bool show_details,
                                      const string& title = "Pair distance evidence",
                                      const string& relative_link = ""
                                      );

string html_read_linkage_table_string(
                                      diff_entry_list_t& list_ref,
                                      bool show_details,
                                      const string& title = "Read linkage evidence",
                                      const string& relative_link = ""
                                      );

string html_discordant_pair_table_string(diff_entry_list_t& dp,
                                          const Settings& settings,
                                          bool show_details,
                                          const string& title = "Discordant pair evidence",
                                          const string& relative_link = ""
                                          );

// summary.html block listing the cutoffs actually in force for discordant-pair (DP) evidence, the
// library/background values they were derived from, and the resulting accept/reject tally.
string html_discordant_pair_gates_string(const Settings& settings, Summary& summary);
string html_pair_distance_gates_string(const Settings& settings, Summary& summary);
string html_missing_pair_gates_string(const Settings& settings, Summary& summary);
string html_soft_clipping_gates_string(const Settings& settings, Summary& summary, cGenomeDiff& gd);

// summary.html block reporting how CNery's copy number analysis went for each reference sequence:
// the replication bias it fit and divided out, how much flatter each correction stage made the
// coverage, and links to the two plots. Empty unless --predict-copy-number produced a summary.
string html_copy_number_string(const Settings& settings, Summary& summary, cReferenceSequences& ref_seq_info);

string html_genome_diff_item_table_string(const Settings& settings, const cGenomeDiff& gd, diff_entry_list_t& list_ref);
string html_deletion_coverage_values_table_string(const Settings& settings, cReferenceSequences& ref_seq_info, Summary& summary);
/*-----------------------------------------------------------------------------
 * Helper Functions For Tables 
 *-----------------------------------------------------------------------------*/
string text_formatted__mutation_annotation(const cDiffEntry& mut);
string html_formatted_mutation_annotation(const cDiffEntry& mut);
string html_format_repeat_name(const string& in_repeat_name);
string to_underline_red_codon(const string& _codon_ref_seq, const string& _codon_position);
string decode_reject_reason(const string & reject);

/*-----------------------------------------------------------------------------
 *  Output Utilities
 *-----------------------------------------------------------------------------*/

// sub draw_coverage
void draw_coverage(Settings& settings, cReferenceSequences& ref_seq_info, cGenomeDiff& gd);

// Whole-genome "discordant read pairs" density dotplot for summary.html, built by traversing the
// final data/reference.bam (a read pair is discordant iff paired + mapped + not proper-pair).
void draw_discordant_pairs_plot(Settings& settings, cReferenceSequences& ref_seq_info);

// Core discordant-plot builder used by both the pipeline and the bam2drp subcommand. Given 0, 1,
// or 2 "seq_id:start-end" regions: 0 -> X=Y=all refs; 1 -> Y=region, X=all; 2 -> Y=region1,
// X=region2. Returns 0 on success.
int draw_discordant_pairs_plot_from_bam(const string& bam_file_name, const string& fasta_file_name,
                                        const vector<string>& regions, const string& output_svg);
  
// add "PRINTABLE_*" entries to mutation (except PRINTABLE_GENE which is added in cReferenceSequence)
void add_text_fields_to_mutation(cDiffEntry& mut, const MutationTableOptions& options);

// add "HTML_*" entries to mutation (except HTML_GENE which is added in cReferenceSequence)
void add_html_fields_to_mutation(cDiffEntry& mut, const MutationTableOptions& options);



/*-----------------------------------------------------------------------------
 *  Create_Evidence_Files
 *-----------------------------------------------------------------------------*/  
  
class cOutputEvidenceItem : public cDiffEntry
{
public:
  cOutputEvidenceItem(diff_entry_map_t& _fields, diff_entry_ptr_t _item, diff_entry_ptr_t _parent_item)
  : cDiffEntry(_fields), item(_item), parent_item(_parent_item) {};
  
  diff_entry_ptr_t item;
  diff_entry_ptr_t parent_item;
};  
  
class cOutputEvidenceFiles
{
public:
  cOutputEvidenceFiles(const Settings& settings, const cGenomeDiff& gd);
  
  vector<cOutputEvidenceItem> evidence_list;
  
  static void html_evidence_file_thread_helper(int id, const cOutputEvidenceFiles& oef, const Settings& settings, const cGenomeDiff& gd, cOutputEvidenceItem& e) {
    (void) id;
    cerr << "Creating evidence file: " + e[FILE_NAME] << endl;
    oef.html_evidence_file(settings, gd, e);
  }
  
private:
  
    void add_evidence(const string& file_name, diff_entry_ptr_t item,
                      diff_entry_ptr_t parent_item, map<string,string>& fields);
    void html_evidence_file(const Settings& settings, const cGenomeDiff& gd, cOutputEvidenceItem& item) const;
};


  
}// end output namespace
}// end breseq namespace
#endif
