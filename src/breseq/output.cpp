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

#include "output.h"
#include "anyoption.h"
#include "alignment_output.h"
#include "coverage_output.h"
#include "coverage_distribution.h"
#include "dp_evidence.h"
#include "pd_evidence.h"
#include "pileup_base.h"
// MINIZ_NO_ZLIB_COMPATIBLE_NAMES is set via MINIZ_CFLAGS in AM_CPPFLAGS
// (configure.ac) to avoid clashing with the system libz that is also linked.
#include <miniz/miniz.h>
#include <miniz/miniz_zip.h>

using namespace std;
namespace breseq
{

/*-----------------------------------------------------------------------------
 *  Diff_Entry Keywords
 *-----------------------------------------------------------------------------*/
const char* ALIGNMENT_EMPTY_CHANGE_LINE="alignment_empty_change_line";
const char* ALIGNMENT_OVERLAP="alignment_overlap";
const char* BAM_PATH="bam_path";
const char* DELETED="deleted";
const char* FASTA_PATH="fasta_path";
const char* FILE_NAME="file_name";
const char* FISHER_STRAND_P_VALUE="fisher_strand_p_value";
const char* FLANKING_LEFT="flanking_left";
const char* GENES="genes";
const char* HTML_SEQ_ID="html_seq_id";
const char* GENE_NAME="gene_name";
const char* HTML_GENE_NAME="html_gene_name";
const char* GENE_STRAND="gene_strand";
const char* GENE_POSITION="gene_position";
const char* HTML_POSITION="html_position";
const char* HTML_MUTATION = "html_mutation";
const char* HTML_MUTATION_ANNOTATION = "html_mutation_annotation";
const char* HTML_GENE_PRODUCT = "html_gene_product";
const char* GENE_PRODUCT="gene_product";
const char* GENE_PRODUCT_HIDE="_gene_product_hide";
const char* GHOST_END="ghost_end";
const char* GHOST_SEQ_ID_END="ghost_seq_id_end";
const char* GHOST_SEQ_ID_START="ghost_seq_id_start";
const char* GHOST_START="ghost_start";
const char* GHOST_STRAND_END="ghost_strand_end";
const char* GHOST_STRAND_START="ghost_strand_start";
const char* INSERT_END="insert_end";
const char* INSERT_START="insert_start";
const char* ITEM="item";
const char* KS_QUALITY_P_VALUE="ks_quality_p_value";
const char* MC_SIDE_1="mc_side_1";
const char* MC_SIDE_2="mc_side_2";
const char* NO_SHOW="no_show";
const char* PLOT="plot";
const char* PLOT_MESSAGE="plot_message";
const char* PLOT_2="plot_2";
const char* PLOT_CAPTION="plot_caption";
const char* PLOT_2_CAPTION="plot_2_caption";
const char* PREFIX="prefix";
const char* TRUNCATE_END="truncate_end";
const char* TRUNCATE_START="truncate_start";
const char* _COVERAGE_PLOT_FILE_NAME="_coverage_plot_file_name";
const char* _EVIDENCE_FILE_NAME="_evidence_file_name";
const char* _NEW_JUNCTION_EVIDENCE_FILE_NAME="_new_junction_evidence_file_name";
const char* _SIDE_1_EVIDENCE_FILE_NAME="_side_1_evidence_file_name";
const char* _SIDE_2_EVIDENCE_FILE_NAME="_side_2_evidence_file_name";
const char* SIDE_1_OVERLAP="side_1_overlap";
const char* SIDE_2_OVERLAP="side_2_overlap";
const char* CORRECTED_KEY="corrected_key";
  
namespace output
{

/*
 * =====================================================================================
 *        Class:  HTML
 *  Description:
 * =====================================================================================
 */
/*-----------------------------------------------------------------------------
 *  HTML Attribute Keywords
 *-----------------------------------------------------------------------------*/
const char* ALIGN_CENTER="align=\"center\"";
const char* ALIGN_RIGHT="align=\"right\"";
const char* ALIGN_LEFT="align=\"left\"";
const char* CLASS_EVIDENCE="class=\"evidence\"";
const char* CLASS_SEQ_ID="class=\"seq_id\"";
const char* CLASS_POSITION="class=\"position\"";
const char* CLASS_MUTATION="class=\"mutation\"";
const char* CLASS_ANNOTATION="class=\"annotation\"";
const char* CLASS_GENE="class=\"gene\"";
const char* CLASS_DESCRIPTION="class=\"description\"";
const char* CLASS_FREQ="class=\"freq\"";
const char* POSITION_ATTR="data-position";

/*-----------------------------------------------------------------------------
 *  HTML Utility for printing numbers
 *-----------------------------------------------------------------------------*/
string commify(const string& input)
{
  string retval;
  string temp = input;
  reverse(temp.begin(), temp.end());
  for (size_t i = 0; i < input.size(); i++) {
    if ((i+1)%3 > 0) {
      retval.push_back(temp[i]);
    } else  {
      retval.push_back(temp[i]);
      if (i+1 != input.size()) {
        retval.push_back(',');
      }
    }
  }
  reverse(retval.begin(),retval.end());
  return retval;
}
/*-----------------------------------------------------------------------------
 *  HTML Utility for Encoding HTML
 *-----------------------------------------------------------------------------*/
string nonbreaking(const string& input)
{
  string retval = input;
  
  /* substitute nonbreaking en dash */
  retval = substitute(retval, "–", "&#8211;");
  
  /* substitute nonbreaking hyphen */
  retval = substitute(retval, "-", "&#8209;");

  /* substitute nonbreaking space */
  retval = substitute(retval, " ", "&nbsp;");
  
  return retval;
}
/*-----------------------------------------------------------------------------
 *  A coordinate cell that the coordinate toggle can switch between the mutated
 *  and the original reference (see breseq_coordinate_toggle_string). The text
 *  is wrapped only when the entry carries the original coordinate of 'key',
 *  which it does only under breseq --apply-check, so every other page is
 *  unchanged. applied_html must already be in its final (nonbreaking) form:
 *  it is copied into an attribute, and nonbreaking() would mangle the tag.
 *-----------------------------------------------------------------------------*/
string html_coordinate(const cDiffEntry& c, const string& key, const string& applied_html)
{
  string original_key = "original_" + key;
  if (!c.entry_exists(original_key)) return applied_html;
  string original = commify(c.get(original_key));
  if (c.entry_exists(original_key + "_offset")) original += "+" + c.get(original_key + "_offset");
  return "<span class=\"breseq-coord\" data-applied=\"" + applied_html + "\" data-original=\"" + original + "\">" + applied_html + "</span>";
}

/*-----------------------------------------------------------------------------
 *  HTML Utility for Encoding HTML
 *-----------------------------------------------------------------------------*/
string html_escape(const string& input)
{
  string retval = input;

  /* ampersand must be substituted first, or it would double-escape the others */
  retval = substitute(retval, "&", "&amp;");
  retval = substitute(retval, "<", "&lt;");
  retval = substitute(retval, ">", "&gt;");
  retval = substitute(retval, "\"", "&quot;");

  return retval;
}

string htmlize(const string& input)
{
  string retval = input;
    
  /* substitute nonbreaking en dash */
  retval = substitute(retval, "–", "&#8211;");
  
  /* substitute nonbreaking hyphen */
  retval = substitute(retval, "-", "&#8209;");

  /* Add a break opportunity after each comma that is not already followed by a space.
     Every caller of htmlize() passes a gene name or a gene product. A gene list is joined
     with a bare comma (cReferenceSequences::gene_list_separator) and the hyphens have just
     been made nonbreaking above, so a list like "[insB-6],insA-6,nmpC,ybcR,..." is a single
     unbreakable word as far as the layout engine is concerned. That one cell then sets its
     table's minimum width -- 2582px on a real LTEE report -- and, because body is
     min-width: min-content, the whole page with it. <wbr> is markup rather than a zero-width
     space character, so it creates the break opportunity without ending up in text copied
     out of the report. Commas inside prose product descriptions are already followed by a
     space, which is a break opportunity of its own, so those are left alone. */
  string retval_with_breaks;
  retval_with_breaks.reserve(retval.size());
  for (size_t i = 0; i < retval.size(); i++) {
    retval_with_breaks += retval[i];
    if ((retval[i] == ',') && ((i + 1 == retval.size()) || (retval[i+1] != ' ')))
      retval_with_breaks += "<wbr>";
  }

  return retval_with_breaks;
}

/*-----------------------------------------------------------------------------
 *  These style definitions are included between the HTML <head>
 *  tags of every genereated .html page.
 *-----------------------------------------------------------------------------*/
string header_style_string()
{
  stringstream ss;
  // No top padding: the page header supplies that 8px as its own padding-top, so the header
  // starts at viewport y=0 and its "position: sticky; top: 0" pin never has to move it.
  // Left/right/bottom stay at 8px (alignStickyColumns() reads paddingLeft and .sticky_left_mask
  // assumes 8px). See the .breseq-page-header rule below -- the two are coupled.
  //
  // "min-width: min-content" lets body grow to the document's scrollable width. width stays auto
  // (= the viewport), and min-width only ever clamps UPWARD, to the widest child's minimum content
  // width. Two things depend on it:
  //   (1) The sticky page header can never be wider than its containing block, which is body. With
  //       body pinned at the viewport width, a horizontally scrolled page slides the header left and
  //       exposes the band to its right, where table rows then show through. Letting body match the
  //       scroll extent makes the header's -8px side-margin bleed span the whole scrollable width
  //       instead, with no JS and no fixed-position mask.
  //   (2) "table.report_table {width: 100%}" below then resolves against that same width, so the
  //       report tables stay flush with each other even when one of them overflows the viewport.
  // Deliberately min-content, not max-content / fit-content: max-content of a paragraph is its full
  // unwrapped line, which would blow the page out sideways. min-content of prose is one word, so the
  // only real contributors are things that already overflow today -- wide tables, coverage-plot
  // images, alignment <pre> blocks. Engines that do not know min-content drop the declaration and
  // get exactly today's behavior.
  ss << "body {font-family: sans-serif; font-size: 11pt; margin: 0; padding: 0 8px 8px 8px; min-width: min-content;}" << endl;
  ss << "th {background-color: rgb(0,0,0); color: rgb(255,255,255);}"      << endl;
  ss << "table {background-color: rgb(1,0,0); color: rgb(0,0,0);}"         << endl;
  ss << "tr {background-color: rgb(255,255,255);}"                         << endl;
  
  ss << ".mutation_in_codon {color:red; text-decoration : underline;}"     << endl;
  
  ss << ".snp_type_synonymous{color:green;}" << endl;
  ss << ".snp_type_nonsynonymous{color:blue;}" << endl;
  ss << ".snp_type_nonsense{color:red;}" << endl;
  
  ss << ".mutation_header_row {background-color: rgb(0,130,0);}"           << endl;
  ss << ".read_alignment_header_row {background-color: rgb(255,0,0);}"     << endl;
  ss << ".missing_coverage_header_row {background-color: rgb(0,100,100);}" << endl;
  ss << ".new_junction_header_row {background-color: rgb(0,0,155);}"       << endl;
  ss << ".copy_number_header_row {background-color: rgb(153,102,0);}"      << endl;
  ss << ".soft_clipping_header_row {background-color: rgb(128,0,128);}"   << endl;
  ss << ".discordant_pair_header_row {background-color: rgb(200,0,120);}" << endl;
  ss << ".missing_pair_header_row {background-color: rgb(0,120,160);}"    << endl;
  ss << ".pair_distance_header_row {background-color: rgb(120,60,170);}"  << endl;
  ss << ".read_linkage_header_row {background-color: rgb(170,90,0);}"     << endl;
  ss << ".alternate_table_row_0 {background-color: rgb(255,255,255);}"     << endl;
  ss << ".alternate_table_row_1 {background-color: rgb(235,235,235);}"     << endl;
  ss << ".gray_table_row {background-color: rgb(230,230,245);}"            << endl;
  ss << ".polymorphism_table_row {background-color: rgb(160,255,160);}"    << endl;   // light green
  ss << ".highlight_table_row {background-color: rgb(192,255,255);}"       << endl;   // light cyan
  ss << ".gene_conversion_candidate_table_row {background-color: rgb(200,225,255);}" << endl;   // light blue
  ss << ".reject_table_row {background-color: rgb(255,200,165);}"          << endl;
  ss << ".user_defined_table_row {background-color: rgb(255,255,0);}"      << endl;   // yellow
  ss << ".information_table_row {background-color: rgb(200,255,255);}"     << endl;
  ss << ".junction_repeat {background-color: rgb(255,165,0)}"              << endl;
  ss << ".junction_gene {}"                                                << endl;
  ss << ".new_junction_entry_sep td {height: 0px; padding: 0; line-height: 0; font-size: 0;}" << endl;
  ss << ".hidden { display: none; }"                                       << endl;
  ss << ".unhidden { display: block; }"                                    << endl;
  // Box model is kept separate from the sticky positioning so that pages which
  // are not sticky (the evidence entry pages) can share the exact same header
  // geometry and the header does not shift when navigating between them.
  //
  // padding-top is 12px = the 8px removed from body's padding-top + the header's own 4px, so the
  // header's border box starts at viewport y=0 while its content still starts at y=12 exactly as
  // before (everything below the header also lands on the same pixels as before). That makes
  // "position: sticky; top: 0" a zero offset at every scroll position: the top material never
  // moves as the page scrolls, and it sits on the same pixels on the non-sticky evidence pages.
  // Do NOT express this as a negative margin-top instead: sticky clamps the MARGIN edge, not the
  // border edge, so a -8px top margin lets the border box ride 8px above the scrollport once
  // scrolled and the shift comes back at a different scroll threshold.
  //
  // The -8px left/right margins with matching 8px left/right padding bleed the white background
  // across the full window width while leaving the content box width unchanged (so nothing inside
  // reflows). That also seals body's side-padding strips, where content of a horizontally scrolled
  // table would otherwise show through beside the pinned header. Keep these in sync with body's
  // padding above. (Not "width: 100vw" -- 100vw includes the scrollbar and would add a horizontal
  // scrollbar.)
  //
  // No border-bottom: the first thing under the header is always a table whose own dark header row
  // is a hard edge already, and once the header is pinned the rule ends up squashed against it.
  ss << ".breseq-page-header { background-color: white; padding: 12px 8px 4px 8px; margin: 0 -8px; }" << endl;
  ss << ".breseq-page-header p { margin: 0.3em 0; }"                           << endl;
  // Reserve the logo's box before the PNG loads (breseq_icon.png is 54x32). Without this the
  // header is ~25px short at first layout and grows when the image paints -- a visible jump on
  // every page navigation, and alignStickyHeaders() measures the wrong height at DOMContentLoaded.
  ss << ".breseq-page-header img { width: 54px; height: 32px; }"               << endl;
  ss << ".breseq-sticky-header { position: sticky; top: 0; z-index: 100; }"    << endl;
  ss << ".sample_name { font-size: 14pt; font-weight: bold; text-align: left; margin: 0 0 4px 0; }" << endl;
  // Every top-level report table (predicted mutations + each unassigned-evidence table) carries
  // class="report_table" and is sized here rather than by an HTML width= attribute, so they all end
  // flush with each other. The tables also mark their last column <th width="100%"> -- keep that: it
  // is what makes description/product absorb the slack instead of spreading it over every column.
  // A percentage width on a CELL is the part of the auto table layout algorithm that CSS 2.1 leaves
  // explicitly non-normative, so on its own it sized these tables differently in each engine and
  // rescaled them differently on window resize. A specified width on the TABLE resolves against a
  // definite containing block and is interoperable. Do not promote this to a bare "table" rule --
  // the summary/gate/BAM2ALN tables and the header's own nav table must stay shrink-to-fit.
  ss << "table.report_table { width: 100%; }"                                  << endl;
  // Sticky column-header cells. The tables use cellspacing="1" over a near-black table
  // background, so a 1px gap surrounds every cell. The sticky th covers its own box but not
  // that gap, so rows scrolling up flash through the 1px band at the header's bottom edge.
  // A 1px box-shadow ring in the table-background color, painted at the sticky cell's own
  // stacking level (above the scrolling body), seals the gap on all sides. It coincides with
  // the existing cellspacing grid line, so it is invisible when the table is not scrolled.
  ss << "body.sticky_tables thead th { position: sticky; top: 0; z-index: 50; box-shadow: 0 0 0 1px rgb(1,0,0); }" << endl;
  // Sticky left columns for gdtools COMPARE/ANNOTATE multi-sample tables:
  // freeze every column up to and including "mutation" (evidence/seq id are optional).
  // Per-column left offsets are assigned at runtime by alignStickyColumns().
  ss << "#mutation_list.compare_table td.evidence, #mutation_list.compare_table td.seq_id, #mutation_list.compare_table td.position, #mutation_list.compare_table td.mutation { position: sticky; z-index: 5; background-color: inherit; }" << endl;
  ss << "#mutation_list.compare_table thead th.evidence, #mutation_list.compare_table thead th.seq_id, #mutation_list.compare_table thead th.position, #mutation_list.compare_table thead th.mutation { z-index: 60; }" << endl;
  // Grid line on the right of every frozen column. The table's own column separators are
  // just the 1px cellspacing gap showing the (near-black) table background; once a column
  // is pinned, scrolling cells slide underneath and show through that gap, so the line
  // vanishes. Painting it as an outset shadow on the pinned cell keeps it always visible.
  // A grid line on BOTH sides of every frozen column. The right line is the separator from
  // the scrolling columns; the leftmost column's left line becomes the table's own left
  // boundary (the 1px cell-spacing edge), pinned so it survives scrolling. On inner columns
  // the left line simply coincides with the previous column's right line (harmless).
  ss << "#mutation_list.compare_table .evidence, #mutation_list.compare_table .seq_id, #mutation_list.compare_table .position, #mutation_list.compare_table .mutation { box-shadow: -1px 0 0 0 rgb(1,0,0), 1px 0 0 0 rgb(1,0,0); }" << endl;
  // White mask over the page's left margin (body padding). Fixed, and above BOTH the
  // scrolling body cells and the sticky header cells (z-index 50/60) so neither leaks into
  // the margin -- but below the sticky page header (z-index 100). It stops at the table edge,
  // leaving the boundary line visible. Width is refined by alignStickyColumns().
  ss << "#mutation_list.compare_table .sticky_left_mask { position: fixed; top: 0; bottom: 0; left: 0; width: 8px; background-color: #fff; z-index: 70; pointer-events: none; }" << endl;
  // White mask over the top band (the search-header height). Fixed and full width, above the
  // scrolling cells but below the search header (z-index 100), so nothing bleeds in above the
  // frozen block or to the right of the header when scrolling. Height set by alignStickyHeaders().
  ss << "#mutation_list.compare_table .sticky_top_mask { position: fixed; top: 0; left: 0; right: 0; height: 0; background-color: #fff; z-index: 90; pointer-events: none; }" << endl;

return ss.str();
}
  
/*-----------------------------------------------------------------------------
 *  Javascript to include inside the header
 *-----------------------------------------------------------------------------*/
string javascript_string()
{
  stringstream ss;

  ss << "<script type=\"text/javascript\">"                                     << endl;
  ss << "  function hideTog(divID) {"                                           << endl;
  ss << "    var item = document.getElementById(divID);"                        << endl;
  ss << "    if (item) {"                                                       << endl;
  ss << "      item.className=(item.className=='hidden')?'unhidden':'hidden';"  << endl;
  ss << "    }"                                                                 << endl;
  ss << "  }"                                                                   << endl;
  ss << "  function showTog(butID) {"                                           << endl;
  ss << "    var button = document.getElementById(butID);"                      << endl;
  ss << "    if (button) {"                                                     << endl;
  ss << "      button.value=(button.value=='Show')?'Hide':'Show';"              << endl;
  ss << "    }"                                                                 << endl;
  ss << "  }"                                                                   << endl;
  ss << "  function alignStickyHeaders() {"                                    << endl;
  ss << "    var pageHeader = document.querySelector('.breseq-sticky-header');" << endl;
  ss << "    var baseTop = pageHeader ? pageHeader.offsetHeight : 0;"          << endl;
  ss << "    var topMask = document.querySelector('.sticky_top_mask');"       << endl;
  ss << "    if (topMask) topMask.style.height = baseTop + 'px';"             << endl;
  // Keep same-page anchor jumps ("Jump to: ...") from landing their target underneath the pinned
  // page header. Applied to every in-page link target, so new jump links need no bookkeeping; a
  // no-op where there is no sticky header (baseTop 0) or where the href is a bare "#".
  ss << "    document.querySelectorAll('a[href^=\"#\"]').forEach(function(a) {" << endl;
  ss << "      var t = document.getElementById(a.getAttribute('href').slice(1));" << endl;
  ss << "      if (t) t.style.scrollMarginTop = baseTop + 'px';"              << endl;
  ss << "    });"                                                             << endl;
  ss << "    document.querySelectorAll('thead').forEach(function(thead) {"     << endl;
  ss << "      var rows = thead.querySelectorAll('tr');"                       << endl;
  ss << "      var top = baseTop;"                                             << endl;
  ss << "      rows.forEach(function(row) {"                                   << endl;
  ss << "        row.querySelectorAll('th').forEach(function(th) {"            << endl;
  ss << "          th.style.top = top + 'px';"                                << endl;
  ss << "        });"                                                          << endl;
  ss << "        top += row.offsetHeight;"                                     << endl;
  ss << "      });"                                                            << endl;
  ss << "    });"                                                              << endl;
  ss << "  }"                                                                   << endl;
  ss << "  document.addEventListener('DOMContentLoaded', alignStickyHeaders);" << endl;
  ss << "  window.addEventListener('load', alignStickyHeaders);"              << endl;
  ss << "  window.addEventListener('resize', alignStickyHeaders);"           << endl;
  // Assign the sticky "left" offset for each frozen column. We accumulate stable column
  // WIDTHS (offsetWidth is unaffected by sticky positioning), starting from the page's
  // left padding, rather than reading the cells' offsetLeft -- a stuck sticky cell reports
  // offsetLeft relative to the scrolled table (natural + scroll), which would feed back on
  // itself every resize and march the columns across the page.
  ss << "  function alignStickyColumns() {"                                    << endl;
  ss << "    var frozen = ['evidence', 'seq_id', 'position', 'mutation'];"     << endl;
  ss << "    var pad = parseFloat(getComputedStyle(document.body).paddingLeft) || 0;" << endl;
  ss << "    document.querySelectorAll('#mutation_list.compare_table table').forEach(function(table) {" << endl;
  ss << "      var sp = parseFloat(getComputedStyle(table).borderSpacing) || 0;" << endl;
  ss << "      var mask = table.parentNode.querySelector('.sticky_left_mask');" << endl;
  ss << "      if (mask) mask.style.width = pad + 'px';"                       << endl;
  ss << "      var left = pad + sp;"                                           << endl;
  ss << "      frozen.forEach(function(cls) {"                                 << endl;
  ss << "        var h = table.querySelector('thead th.' + cls);"             << endl;
  ss << "        if (!h) return;"                                              << endl;
  ss << "        var l = Math.round(left);"                                    << endl;
  ss << "        table.querySelectorAll('th.' + cls + ', td.' + cls).forEach(function(c) { c.style.left = l + 'px'; });" << endl;
  ss << "        left += h.offsetWidth + sp;"                                  << endl;
  ss << "      });"                                                            << endl;
  ss << "    });"                                                              << endl;
  ss << "  }"                                                                   << endl;
  ss << "  document.addEventListener('DOMContentLoaded', alignStickyColumns);" << endl;
  ss << "  window.addEventListener('load', alignStickyColumns);"              << endl;
  ss << "  window.addEventListener('resize', alignStickyColumns);"           << endl;
  ss << "</script>"                                                             << endl;
  
  return ss.str();
}

/*-----------------------------------------------------------------------------
 *  Simple base64 encoder used to embed the evidence zip into evidence.html
 *  so JSZip can load it without a fetch() call (works for file:// URLs).
 *-----------------------------------------------------------------------------*/
static string base64_encode(const vector<unsigned char>& data)
{
  static const char table[] =
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  string out;
  out.reserve(((data.size() + 2) / 3) * 4);
  size_t i = 0;
  while (i + 2 < data.size()) {
    uint32_t v = ((uint32_t)data[i] << 16) | ((uint32_t)data[i+1] << 8) | data[i+2];
    out += table[(v >> 18) & 0x3F];
    out += table[(v >> 12) & 0x3F];
    out += table[(v >>  6) & 0x3F];
    out += table[(v >>  0) & 0x3F];
    i += 3;
  }
  if (i + 1 == data.size()) {
    uint32_t v = (uint32_t)data[i] << 16;
    out += table[(v >> 18) & 0x3F];
    out += table[(v >> 12) & 0x3F];
    out += "==";
  } else if (i + 2 == data.size()) {
    uint32_t v = ((uint32_t)data[i] << 16) | ((uint32_t)data[i+1] << 8);
    out += table[(v >> 18) & 0x3F];
    out += table[(v >> 12) & 0x3F];
    out += table[(v >>  6) & 0x3F];
    out += '=';
  }
  return out;
}

static string evidence_archive_viewer_string_UNUSED(const Settings& settings)
{
  (void)settings;
  if (!settings.zip_html) return "";
  if (settings.no_javascript) return "";

  // Load jszip.min.js from program data directory
  std::ifstream jszipfile(settings.program_data_path + "/jszip.min.js");
  if (!jszipfile) return "";
  std::ostringstream jszipbuf;
  jszipbuf << jszipfile.rdbuf();

  // Read the already-created zip archive and base64-encode it so it can be
  // embedded directly in the page — no fetch() needed at runtime.
  std::ifstream zf(settings.html_archive_file_name, std::ios::binary);
  if (!zf) return ""; // archive not yet created or unavailable
  vector<unsigned char> zip_bytes(
    (std::istreambuf_iterator<char>(zf)),
    std::istreambuf_iterator<char>());
  string zip_b64 = base64_encode(zip_bytes);

  stringstream ss;

  // Inline JSZip library
  ss << "<script type=\"text/javascript\">\n" << jszipbuf.str() << "\n</script>\n";

  // Evidence archive viewer script
  ss << "<script type=\"text/javascript\">\n";
  ss << "(function() {\n";
  // Embed the zip as a base64 literal — no network request required
  ss << "  var ZIP_B64 = \"" << zip_b64 << "\";\n";
  ss << "  var blobCache = {};\n";
  ss << "  var zipPromise = null;\n";
  ss << "\n";
  ss << "  function loadZip() {\n";
  ss << "    if (!zipPromise) {\n";
  ss << "      var binary = atob(ZIP_B64);\n";
  ss << "      var buf = new Uint8Array(binary.length);\n";
  ss << "      for (var i = 0; i < binary.length; i++) buf[i] = binary.charCodeAt(i);\n";
  ss << "      zipPromise = JSZip.loadAsync(buf.buffer);\n";
  ss << "    }\n";
  ss << "    return zipPromise;\n";
  ss << "  }\n";
  ss << "\n";
  // Resolve <img src> references to inline data URIs from the zip
  ss << "  function resolveImages(doc, zip) {\n";
  ss << "    var imgs = doc.querySelectorAll('img[src]');\n";
  ss << "    var promises = [];\n";
  ss << "    imgs.forEach(function(img) {\n";
  ss << "      var src = img.getAttribute('src');\n";
  ss << "      if (!src || src.startsWith('data:')) return;\n";
  ss << "      var fname = src.replace(/^.*\\//, '');\n";
  ss << "      var entry = zip.file(fname);\n";
  ss << "      if (!entry) return;\n";
  ss << "      promises.push(entry.async('base64').then(function(b64) {\n";
  ss << "        img.setAttribute('src', 'data:image/png;base64,' + b64);\n";
  ss << "      }));\n";
  ss << "    });\n";
  ss << "    return Promise.all(promises);\n";
  ss << "  }\n";
  ss << "\n";
  // Build a blob URL for one evidence HTML file (cached after first call)
  ss << "  function buildBlobUrl(fname, zip) {\n";
  ss << "    if (blobCache[fname]) return Promise.resolve(blobCache[fname]);\n";
  ss << "    var entry = zip.file(fname);\n";
  ss << "    if (!entry) return Promise.resolve(null);\n";
  ss << "    return entry.async('string').then(function(html) {\n";
  ss << "      var parser = new DOMParser();\n";
  ss << "      var doc = parser.parseFromString(html, 'text/html');\n";
  ss << "      return resolveImages(doc, zip).then(function() {\n";
  ss << "        var serialised = '<!DOCTYPE html>\\n' + doc.documentElement.outerHTML;\n";
  ss << "        var blob = new Blob([serialised], {type: 'text/html'});\n";
  ss << "        var url = URL.createObjectURL(blob);\n";
  ss << "        blobCache[fname] = url;\n";
  ss << "        return url;\n";
  ss << "      });\n";
  ss << "    });\n";
  ss << "  }\n";
  ss << "\n";
  // Rewrite all evidence link hrefs to blob URLs on page load
  ss << "  document.addEventListener('DOMContentLoaded', function() {\n";
  ss << "    loadZip().then(function(zip) {\n";
  ss << "      var links = document.querySelectorAll('a[href]');\n";
  ss << "      var promises = [];\n";
  ss << "      links.forEach(function(a) {\n";
  ss << "        var href = a.getAttribute('href');\n";
  ss << "        if (!href || !href.endsWith('.html')) return;\n";
  ss << "        if (href.indexOf('evidence/') === -1) return;\n";
  ss << "        var fname = href.replace(/^.*\\//, '');\n";
  ss << "        if (!zip.file(fname)) return;\n";
  ss << "        promises.push(buildBlobUrl(fname, zip).then(function(url) {\n";
  ss << "          if (url) a.setAttribute('href', url);\n";
  ss << "        }));\n";
  ss << "      });\n";
  ss << "      return Promise.all(promises);\n";
  ss << "    }).catch(function(e) {\n";
  ss << "      console.warn('breseq: could not load evidence archive:', e);\n";
  ss << "    });\n";
  ss << "  });\n";
  ss << "})();\n";
  ss << "</script>\n";

  return ss.str();
}

// Must be inserted before list within same div
string start_list_js(const Settings& settings)
{
  stringstream ss;
  
  ss << "<div id=\"list_container\">" << endl;

  std::ifstream file(settings.program_data_path + "/list.min.js");
  if (!file) {
    throw std::runtime_error("Could not open file");
  }
  std::ostringstream buffer;
  buffer << file.rdbuf();
  ss << "<script>" << buffer.str() << "</script>" << endl;

  return ss.str();
}

// Must be inserted after list within same div
string end_list_js()
{
  stringstream ss;
    
  ss << "<script type=\"text/javascript\">"                                                                 << endl;
  ss << "  var options = {"                                                                                 << endl;
  ss << "    valueNames: ['seq_id', { name: 'position', attr: 'data-position' }, 'gene', 'description'],"   << endl;
  ss << "    page: 10000000000" << endl;
  ss << "  };"                                                                                              << endl;
  
  ss << "  var mutation_list = new List('list_container', options);"                                        << endl;
  ss << "</script>"                                                                                         << endl;
    
  ss << "</div>" << endl;

  return ss.str();
}

string mutation_filter_input_string()
{
  stringstream ss;
  ss << "Filter Mutations: "
     << "<input type=\"text\" size=\"45\" class=\"search\" "
     << "placeholder=\"Match seq_id, position (no commas), gene, or description\" />"
     << "&nbsp;<button onclick=\""
     << "document.querySelector('#list_container .search').value='';"
     << "mutation_list.search();"
     << "\">Clear</button>";
  return ss.str();
}


void html_index(const string& file_name, const Settings& settings, Summary& summary,
                cReferenceSequences& ref_seq_info, cGenomeDiff& gd)
{
  (void)summary;

  // Create Stream and Confirm It's Open
  ofstream HTML(file_name.c_str());

  if (!HTML.good()) {
    cerr << "Could not open file: " << file_name << endl;
    assert(HTML.good());
  }

  // Build HTML Head
  HTML << html_header("BRESEQ :: Mutation Predictions", settings);

  // When zip_html is active, point evidence links at the standalone viewer
  // page (evidence.html#filename) instead of the raw files on disk.
  string relative_path;
  if (settings.zip_html) {
    relative_path = settings.local_html_evidence_file_name + "#";
  } else {
    relative_path = settings.local_evidence_path;
    if (!relative_path.empty()) relative_path += "/";
  }

  /////////////////////////
  // Compute all lists before emitting any HTML so jump links can be built
  /////////////////////////

  diff_entry_list_t muts = gd.show_list(make_vector<gd_entry_type>(SNP)(INS)(DEL)(SUB)(MOB)(AMP)(CON));
  muts.remove_if(cDiffEntry::field_exists(IGNORE));

  diff_entry_list_t mc = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(MC)));
  mc.remove_if(cDiffEntry::rejected_and_not_user_defined());
  mc.remove_if(cDiffEntry::field_exists(IGNORE));

  diff_entry_list_t jc = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(JC)));
  jc.remove_if(cDiffEntry::rejected_and_not_user_defined());
  if (settings.hide_circular_genome_junctions) {
    jc.remove_if(cDiffEntry::field_exists(IGNORE));
  } else {
    jc.remove_if(cDiffEntry::ignored_but_not_circular());
  }

  diff_entry_list_t cn = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(CN)));
  cn.remove_if(cDiffEntry::rejected_and_not_user_defined());
  cn.remove_if(cDiffEntry::field_exists(IGNORE));

  diff_entry_list_t sc = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(SC)));
  sc.remove_if(cDiffEntry::rejected_and_not_user_defined());
  sc.remove_if(cDiffEntry::field_exists(IGNORE));

  diff_entry_list_t dp = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(DP)));
  dp.remove_if(cDiffEntry::rejected_and_not_user_defined());
  if (settings.hide_circular_genome_junctions) {
    dp.remove_if(cDiffEntry::field_exists(IGNORE));
  } else {
    dp.remove_if(cDiffEntry::ignored_but_not_circular());   // keep circular-origin DP, drop other-ignored
  }

  // MP's only IGNORE reason is CONTIG_END, an artifact of a linear reference's shape rather than a
  // call, so it is always hidden.
  diff_entry_list_t mp = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(MP)));
  mp.remove_if(cDiffEntry::rejected_and_not_user_defined());
  mp.remove_if(cDiffEntry::field_exists(IGNORE));

  // PD, like DP, can be ignored for sitting at a circular origin as well as at a contig end.
  diff_entry_list_t pd = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(PD)));
  pd.remove_if(cDiffEntry::rejected_and_not_user_defined());
  if (settings.hide_circular_genome_junctions) {
    pd.remove_if(cDiffEntry::field_exists(IGNORE));
  } else {
    pd.remove_if(cDiffEntry::ignored_but_not_circular());
  }

  // Open list container before sticky header so the .search input is inside it
  if (!settings.no_javascript) {
    if (!settings.no_list_js) {
      HTML << start_list_js(settings);
    }
  }

  /////////////////////////
  // Sticky header: breseq nav + filter + jump links
  /////////////////////////

  HTML << "<div class=\"breseq-page-header breseq-sticky-header\">" << endl;
  HTML << breseq_header_string(settings) << endl;

  if (!settings.no_javascript && !settings.no_list_js) {
    HTML << "<p>" << mutation_filter_input_string() << endl;
  }

  if (mc.size() + jc.size() + cn.size() + sc.size() + dp.size() + mp.size() + pd.size() > 0) {
    HTML << "<p>Jump to: <a href=\"#mutation_list\">predicted mutations</a>";
    HTML << " | Unassigned evidence: ";
    vector<string> jump_link_list;
    if (mc.size() > 0)
      jump_link_list.push_back("<a href=\"#missing_coverage_list\">missing coverage</a>");
    if (jc.size() > 0)
      jump_link_list.push_back("<a href=\"#new_junction_list\">new junction</a>");
    if (cn.size() > 0)
      jump_link_list.push_back("<a href=\"#copy_number_list\">copy number</a>");
    if (sc.size() > 0)
      jump_link_list.push_back("<a href=\"#soft_clipping_list\">soft clipping</a>");
    if (dp.size() > 0)
      jump_link_list.push_back("<a href=\"#discordant_pair_list\">discordant pair</a>");
    if (mp.size() > 0)
      jump_link_list.push_back("<a href=\"#missing_pair_list\">missing pair</a>");
    if (pd.size() > 0)
      jump_link_list.push_back("<a href=\"#pair_distance_list\">pair distance</a>");
    HTML << join(jump_link_list, ", ");
    HTML << endl;
  }

  HTML << "</div>" << endl;

  /////////////////////////
  // Mutation Predictions table
  /////////////////////////

  HTML << "<!--Mutation Predictions -->" << endl;
  HTML << "<p>" << endl;
  MutationTableOptions mt_options(settings);
  mt_options.relative_link = relative_path;
  mt_options.one_ref_seq = (ref_seq_info.size() == 1);
  HTML << Html_Mutation_Table_String(settings, gd, muts, mt_options) << endl;

  /////////////////////////
  // Unassigned MC evidence
  /////////////////////////

  if (mc.size() > 0) {
    HTML << "<p>" << html_missing_coverage_table_string(mc, false, "Unassigned missing coverage evidence", relative_path);
  }

  /////////////////////////
  // Unassigned JC evidence
  /////////////////////////

  if (jc.size() > 0) {
    HTML << "<p>" << endl;
    HTML << html_new_junction_table_string(jc, settings, false, "Unassigned new junction evidence", relative_path);
  }

  /////////////////////////
  // Unassigned CN evidence
  /////////////////////////

  if (cn.size() > 0) {
    HTML << "<p>" << html_copy_number_table_string(cn, false, "Unassigned copy number evidence", relative_path);
  }

  /////////////////////////
  // Unassigned SC evidence
  /////////////////////////

  if (sc.size() > 0) {
    HTML << "<p>" << html_soft_clipping_table_string(sc, false, "Unassigned soft clipping evidence", relative_path);
  }

  /////////////////////////
  // Unassigned DP evidence
  /////////////////////////

  if (dp.size() > 0) {
    HTML << "<p>" << html_discordant_pair_table_string(dp, settings, false, "Discordant pair unassigned evidence", relative_path);
  }

  /////////////////////////
  // Unassigned MP evidence
  /////////////////////////

  if (mp.size() > 0) {
    HTML << "<p>" << html_missing_pair_table_string(mp, false, "Unassigned missing pair evidence", relative_path);
  }

  /////////////////////////
  // Unassigned PD evidence
  /////////////////////////

  if (pd.size() > 0) {
    HTML << "<p>" << html_pair_distance_table_string(pd, false, "Unassigned pair distance evidence", relative_path);
  }



  // This code prints out a message if there was nothing in the previous tables
  if (muts.size() + cn.size() + mc.size() + jc.size() + sc.size() + dp.size() + mp.size() + pd.size() == 0) {
    HTML << "<p>No mutations predicted." << endl;
  }

  if (!settings.no_javascript) {
    if (!settings.no_list_js) {
      HTML << end_list_js();
    }
  }
  HTML << html_footer();
  HTML.close();
}


  
// Helper function to mark all but the first _num_to_show entires as NO_SHOW
void mark_gd_entries_in_list_no_show(diff_entry_list_t& _list, size_t _num_to_show) {
  
  size_t i=0;
  for(diff_entry_list_t::iterator item = _list.begin(); item != _list.end(); item++)
  {
    cDiffEntry& _item = **item;

   if (++i > _num_to_show)
      _item[NO_SHOW] = "1";
  }
}
  
// Mark all but the top rejected entries with NO_SHOW flag, so that
// they are not shown in the HTML output
void mark_gd_entries_no_show(const Settings& settings, cGenomeDiff& gd)
{
  /////
  // RA evidence
  //////
  
  vector<gd_entry_type> ra_types = make_vector<gd_entry_type>(RA);
  list<counted_ptr<cDiffEntry> > ra_list = gd.filter_used_as_evidence(gd.get_list(ra_types));
  ra_list.remove_if(cDiffEntry::field_exists("deleted"));
  
  if (settings.polymorphism_prediction) {
    ra_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  } else { // consensus mode
    ra_list.remove_if(cDiffEntry::field_exists(REJECT));
  }
  
  ra_list.sort(cDiffEntry::descending_by_scores(make_vector<string>(FREQUENCY)));
  mark_gd_entries_in_list_no_show(ra_list, settings.max_rejected_read_alignment_evidence_to_show);
  
  
  /////
  // JC evidence
  //////
  
  vector<gd_entry_type> jc_types = make_vector<gd_entry_type>(JC);
  diff_entry_list_t jc_list = gd.filter_used_as_evidence(gd.get_list(jc_types));
  jc_list.remove_if(not1(cDiffEntry::field_exists("reject")));
  // Makes more sense to sort by score because some good junctions have frequency = "NA"
  jc_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>("neg_log10_pos_hash_p_value")));
  jc_list.reverse();
  //jc_list.sort(cDiffEntry::descending_by_scores(make_vector<string>(FREQUENCY)));
  mark_gd_entries_in_list_no_show(jc_list, settings.max_rejected_junction_evidence_to_show);

  /////
  // SC evidence
  //////

  // show_list() filters no_show, so this also keeps the evidence-file generator from
  // rendering a read-alignment page for every rejected soft-clipping position.
  vector<gd_entry_type> sc_types = make_vector<gd_entry_type>(SC);
  diff_entry_list_t sc_list = gd.filter_used_as_evidence(gd.get_list(sc_types));
  sc_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  sc_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(SC_LOG10_E_VALUE)));
  mark_gd_entries_in_list_no_show(sc_list, settings.max_rejected_soft_clipping_evidence_to_show);

  /////
  // DP evidence
  //////

  // As for SC: show_list() filters no_show, so this also stops the evidence-file generator from drawing a
  // read-pair plot for every rejected junction. Keep the ones that came closest to passing.
  vector<gd_entry_type> dp_types = make_vector<gd_entry_type>(DP);
  diff_entry_list_t dp_list = gd.filter_used_as_evidence(gd.get_list(dp_types));
  dp_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  dp_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(FREQUENCY)));
  mark_gd_entries_in_list_no_show(dp_list, settings.max_rejected_discordant_pair_evidence_to_show);

  /////
  // MP evidence
  //////

  // As for SC and DP: show_list() filters no_show, so this also stops the evidence-file generator
  // from rendering a read-alignment page for every rejected position. Keep the best-supported ones.
  vector<gd_entry_type> mp_types = make_vector<gd_entry_type>(MP);
  diff_entry_list_t mp_list = gd.filter_used_as_evidence(gd.get_list(mp_types));
  mp_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  mp_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(MP_SCORE)));
  mark_gd_entries_in_list_no_show(mp_list, settings.max_rejected_missing_pair_evidence_to_show);

  /////
  // PD evidence
  //////

  // As for the types above: show_list() filters no_show, so this also stops the evidence-file
  // generator from drawing a read-pair plot for every rejected candidate. Keep the best-supported.
  vector<gd_entry_type> pd_types = make_vector<gd_entry_type>(PD);
  diff_entry_list_t pd_list = gd.filter_used_as_evidence(gd.get_list(pd_types));
  pd_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  pd_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(PD_SUPPORTING_COUNT)));
  mark_gd_entries_in_list_no_show(pd_list, settings.max_rejected_pair_distance_evidence_to_show);

}

void html_marginal_predictions(const string& file_name, const Settings& settings,Summary& summary,
                               cReferenceSequences& ref_seq_info, cGenomeDiff& gd)
{
  (void)summary;
  (void)ref_seq_info;

  // Create Stream and Confirm It's Open
  ofstream HTML(file_name.c_str());

  if(!HTML.good()) {
    cerr << "Could not open file: " <<  file_name << endl;
    assert(HTML.good());
  }

  // Build HTML Head
  HTML << html_header("BRESEQ :: Marginal Predictions", settings);

  // When zip_html is active, point evidence links at the standalone viewer page.
  string relative_path;
  if (settings.zip_html) {
    relative_path = settings.local_html_evidence_file_name + "#";
  } else {
    relative_path = settings.local_evidence_path;
    if (!relative_path.empty()) relative_path += "/";
  }

  // ###
  // ## Compute all lists and titles before emitting HTML so jump links can be built
  // ###

  ////////////////////////////////////
  // Marginal RA evidence
  ///////////////////////////////////

  // CONSENSUS mode: this list includes only 'polymorphism' RA entries that do not have a 'reject' reason
  // POLYMORPHISM mode: this list includes only 'polymorphism' RA entries with a 'reject' reason
  list<counted_ptr<cDiffEntry> > ra_list = gd.filter_used_as_evidence(gd.get_list(make_vector<gd_entry_type>(RA)));
  ra_list.remove_if(cDiffEntry::field_exists("deleted"));
  if (settings.polymorphism_prediction) {
    ra_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  } else { // consensus mode
    ra_list.remove_if(cDiffEntry::field_exists(REJECT));
  }
  size_t full_marginal_ra_list_size = ra_list.size();
  ra_list.remove_if(cDiffEntry::field_exists(NO_SHOW));

  string marginal_ra_title = "Marginal read alignment evidence";
  if (ra_list.size() > 0) {
    // sort by frequency, rather than position in consensus mode
    if (!settings.polymorphism_prediction) {
      ra_list.sort(cDiffEntry::descending_by_scores(make_vector<string>(FREQUENCY)));
    } else {
      ra_list.sort(cDiffEntry::descending_by_scores(make_vector<string>(SCORE)));
    }
    if (full_marginal_ra_list_size > ra_list.size()) {
      if (!settings.polymorphism_prediction) {
        marginal_ra_title += " (highest frequency " + to_string(settings.max_rejected_read_alignment_evidence_to_show) + " of " + to_string(full_marginal_ra_list_size) + " shown, sorted by frequency from high to low)";
      } else {
        marginal_ra_title += " (highest score " + to_string(settings.max_rejected_read_alignment_evidence_to_show) + " of " + to_string(full_marginal_ra_list_size) + " shown, sorted by score from high to low)";
      }
    }
  }

  /////////////////////////
  // Marginal JC evidence
  /////////////////////////

  diff_entry_list_t jc_list = gd.filter_used_as_evidence(gd.get_list(make_vector<gd_entry_type>(JC)));
  jc_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  size_t full_marginal_jc_list_size = jc_list.size();
  jc_list.remove_if(cDiffEntry::field_exists(NO_SHOW));

  string marginal_jc_title = "Marginal new junction evidence";
  if (jc_list.size() > 0) {
    //Sort by score, not by position or frequency (the default order)...
    jc_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>("neg_log10_pos_hash_p_value")));
    jc_list.reverse();
    if (full_marginal_jc_list_size > jc_list.size()) {
      marginal_jc_title += " (lowest skew " + to_string(settings.max_rejected_junction_evidence_to_show) + " of " + to_string(full_marginal_jc_list_size) + " shown)";
    } else {
      marginal_jc_title += " (sorted from low to high skew)";
    }
  }

  /////////////////////////
  // Marginal DP evidence
  /////////////////////////

  // DP items rejected by any of the DP tests (local frequency, or concordant pair skew where it applies).
  diff_entry_list_t dp_list = gd.filter_used_as_evidence(gd.get_list(make_vector<gd_entry_type>(DP)));
  dp_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  dp_list.remove_if(cDiffEntry::field_exists(NO_SHOW));

  string marginal_dp_title = "Marginal discordant pair evidence";
  if (dp_list.size() > 0) {
    // Highest local frequency (the ones that came closest to passing) first -- the frequency test is the
    // operative gate now, so skew is no longer a meaningful ordering.
    dp_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(FREQUENCY)));
    marginal_dp_title += " (sorted from high to low frequency)";
  }

  /////////////////////////
  // Marginal SC evidence
  /////////////////////////

  diff_entry_list_t sc_list = gd.filter_used_as_evidence(gd.get_list(make_vector<gd_entry_type>(SC)));
  sc_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  sc_list.remove_if(cDiffEntry::field_exists(NO_SHOW));

  string marginal_sc_title = "Marginal soft clipping evidence";
  if (sc_list.size() > 0) {
    sc_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(SC_LOG10_E_VALUE)));
    marginal_sc_title += " (sorted from high to low score)";
  }

  /////////////////////////
  // Marginal MP evidence
  /////////////////////////

  diff_entry_list_t mp_list = gd.filter_used_as_evidence(gd.get_list(make_vector<gd_entry_type>(MP)));
  mp_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  mp_list.remove_if(cDiffEntry::field_exists(NO_SHOW));

  diff_entry_list_t pd_list = gd.filter_used_as_evidence(gd.get_list(make_vector<gd_entry_type>(PD)));
  pd_list.remove_if(not1(cDiffEntry::field_exists(REJECT)));
  pd_list.remove_if(cDiffEntry::field_exists(NO_SHOW));

  string marginal_pd_title = "Marginal pair distance evidence";
  if (pd_list.size() > 0) {
    pd_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(PD_SUPPORTING_COUNT)));
    marginal_pd_title += " (sorted from high to low supporting pair count)";
  }

  string marginal_mp_title = "Marginal missing pair evidence";
  if (mp_list.size() > 0) {
    mp_list.sort(cDiffEntry::descending_by_scores(make_vector<diff_entry_key_t>(MP_SCORE)));
    marginal_mp_title += " (sorted from high to low score)";
  }

  /////////////////////////
  // Sticky header: breseq nav + jump links
  /////////////////////////

  HTML << "<div class=\"breseq-page-header breseq-sticky-header\">" << endl;
  HTML << breseq_header_string(settings) << endl;

  if (ra_list.size() > 0 || jc_list.size() > 0 || dp_list.size() > 0 || sc_list.size() > 0 || mp_list.size() > 0 || pd_list.size() > 0) {
    bool first_link = true;
    vector<string> jump_link_list;

    HTML << "<p>Jump to Marginal evidence: ";
    if (ra_list.size() > 0) {
      jump_link_list.push_back("<a href=\"#read_alignment_list\">read alignment</a>");
    }
    if (jc_list.size() > 0) {
      jump_link_list.push_back("<a href=\"#new_junction_list\">new junction</a>");
    }
    if (dp_list.size() > 0) {
      jump_link_list.push_back("<a href=\"#discordant_pair_list\">discordant pair</a>");
    }
    if (sc_list.size() > 0) {
      jump_link_list.push_back("<a href=\"#soft_clipping_list\">soft clipping</a>");
    }
    if (mp_list.size() > 0) {
      jump_link_list.push_back("<a href=\"#missing_pair_list\">missing pair</a>");
    }
    if (pd_list.size() > 0) {
      jump_link_list.push_back("<a href=\"#pair_distance_list\">pair distance</a>");
    }
    HTML << join(jump_link_list, ", ");

    HTML << endl;
  }

  HTML << "</div>" << endl;
  HTML << "<p>" << endl;

  /////////////////////////
  // Emit tables
  /////////////////////////

  if (ra_list.size() > 0) {
    HTML << "<p>" << endl;
    HTML << html_read_alignment_table_string(ra_list, false, marginal_ra_title, relative_path) << endl;
  }

  if (jc_list.size() > 0) {
    HTML << "<p>" << endl;
    HTML << html_new_junction_table_string(jc_list, settings, false, marginal_jc_title, relative_path);
  }

  if (dp_list.size() > 0) {
    HTML << "<p>" << endl;
    // show_details = false: the reject reasons belong on the per-item evidence page,
    // not inline in the summary table -- same as the marginal RA, JC and SC tables.
    HTML << html_discordant_pair_table_string(dp_list, settings, false, marginal_dp_title, relative_path);
  }

  if (sc_list.size() > 0) {
    HTML << "<p>" << endl;
    // show_details = false: the reject reasons belong on the per-item evidence page,
    // not inline in the summary table -- same as the marginal RA and JC tables.
    HTML << html_soft_clipping_table_string(sc_list, false, marginal_sc_title, relative_path);
  }

  if (mp_list.size() > 0) {
    HTML << "<p>" << endl;
    // show_details = false: as for the marginal RA, JC, DP and SC tables.
    HTML << html_missing_pair_table_string(mp_list, false, marginal_mp_title, relative_path);
  }

  if (pd_list.size() > 0) {
    HTML << "<p>" << endl;
    // show_details = false: as for the marginal RA, JC, DP, SC and MP tables.
    HTML << html_pair_distance_table_string(pd_list, false, marginal_pd_title, relative_path);
  }

  // This code prints out a message if there was nothing in the previous tables
  if (ra_list.size() + jc_list.size() + dp_list.size() + sc_list.size() + mp_list.size() + pd_list.size() == 0) {
    HTML << "<p>No marginal predictions." << endl;
  }

  HTML << html_footer();
  HTML.close();
}

string html_header(const string& title, const Settings& settings, bool sticky_table_headers)
{
  stringstream ss(ios_base::out | ios_base::app);
  
  ss << "<!DOCTYPE html" << endl;
  ss << "PUBLIC \"-//W3C//DTD XHTML 1.0 Transitional//EN\"" << endl;
  ss << "\"http://www.w3.org/TR/xhtml1/DTD/xhtml1-transitional.dtd\">" << endl;
  ss << "<html xmlns=\"http://www.w3.org/1999/xhtml\" lang=\"en\" xml:lang=\"en\">" << endl;
  
  ss << "<html>" << endl;
  ss << "<head>" << endl;
  ss << "<title>";
  if (!settings.print_custom_run_name.empty()) {
    ss << settings.print_custom_run_name << " :: ";
  }
  ss << title;
  ss << "</title>" << endl;
  
  ss << "<style type = \"text/css\">" << endl;
  ss << header_style_string() << endl;
  ss << "</style>" << endl;
  ss << "<meta http-equiv=\"Content-Type\" content=\"text/html; charset=iso-8859-1\" />" << endl;
  if (!settings.no_javascript) {
    ss << javascript_string() << endl;
  }
  ss << "</head>" << endl;
  if (sticky_table_headers) {
    ss << "<body class=\"sticky_tables\">" << endl;
  } else {
    ss << "<body>" << endl;
  }
  return ss.str();
}



void html_compare(
                  const Settings& settings,
                  const string &file_name,
                  const string &title,
                  cGenomeDiff& gd,
                  MutationTableOptions& mt_options
                  )
{
  // Create stream and confirm it's open
  ofstream HTML(file_name.c_str());
  
  if(!HTML.good()) {
    cerr << "Could not open file: " <<  file_name << endl;
    assert(HTML.good());
  }

  diff_entry_list_t list_ref = gd.mutation_list();
  
  //Build html head
  HTML << html_header(title, settings);

  if (!settings.no_javascript) {
    if (!settings.no_list_js) {
      HTML << start_list_js(settings);
    }
  }

  if (!settings.no_javascript && !settings.no_list_js) {
    HTML << "<div class=\"breseq-page-header breseq-sticky-header\">" << endl;
    HTML << "<p>" << mutation_filter_input_string() << endl;
    HTML << "</div>" << endl;
  }

  HTML << Html_Mutation_Table_String(settings, gd, list_ref, mt_options);
  
  if (!settings.no_javascript) {
    if (!settings.no_list_js) {
      HTML << end_list_js();
    }
  }
  HTML << html_footer();
  HTML.close();
}
  

void html_summary(const string &file_name, const Settings& settings, Summary& summary, cReferenceSequences& ref_seq_info, cGenomeDiff& gd)
{
  // Create stream and confirm it's open
  ofstream HTML(file_name.c_str());
  ASSERT(HTML.good(), "Could not open file: " + file_name);

  //Build html head
  HTML << html_header("BRESEQ :: Summary Statistics", settings);

  // Sticky header with navigation
  HTML << "<div class=\"breseq-page-header breseq-sticky-header\">" << endl;
  HTML << breseq_header_string(settings) << endl;
  HTML << "</div>" << endl;
  HTML << "<p>" << endl;

  ////
  // Write read file information
  ////
  double overall_percent_reads_mapped = 0;
  bool show_read_split_legend = false;
  bool show_read_type_inferred_legend = false;

  HTML << h2("Read File Information") << endl;
  HTML << start_table("border=\"0\" cellspace=\"1\" cellpadding=\"5\"") << endl;
  HTML << start_tr() << th() << th("read file") << th("type") << th("reads") <<
                    th("bases") <<  th("passed&nbsp;filters") << th("average") << th("longest") << th("mapped") << "</tr>" << endl;
  for (const auto& rfs : settings.read_file_sets)
  {
    if (rfs.is_paired()) {
      // Group header row identifying the paired set
      HTML << start_tr("class=\"highlight_table_row\"");
      HTML << td();
      HTML << td(b("[paired] " + rfs.m_base_name));
      HTML << td() << td() << td() << td() << td() << td() << td();
      HTML << end_tr();
    }

    for (size_t fi = 0; fi < rfs.m_files.size(); fi++) {
      const cReadFile& rf_file = rfs.m_files[fi];
      const string& base_name = rf_file.m_base_name;
      const AnalyzeFastqSummary& s = summary.sequence_conversion.reads[base_name];
      const ReadFileSummary& rf = summary.alignment_resolution.read_file[base_name];
      HTML << start_tr();
      {
        string err_plot = settings.file_name(settings.error_rates_plot_file_name, "#", base_name);
        string err_basename = cString(err_plot).get_base_name();
        string err_href = settings.zip_html
          ? settings.local_html_evidence_file_name + "#" + err_basename
          : Settings::relative_path(err_plot, settings.output_path);
        HTML << td( a(err_href, "errors") );
      }
      show_read_split_legend = show_read_split_legend || s.reads_were_split;
      string name_label = rfs.is_paired() ? (fi == 0 ? "R1:&nbsp;" : "R2:&nbsp;") : "";
      HTML << td(name_label + base_name + (s.reads_were_split ? "<sup>&Dagger;</sup>" : ""));
      // Read type (see READ TYPES in fastq.h); blank for a run directory from before it was recorded
      // "(inferred)" unless it was given on the command line: breseq worked it out from the reads
      const bool read_type_inferred = !rf_file.m_read_type.empty() && (rf_file.m_read_type_source != kReadTypeSourceSpecified);
      show_read_type_inferred_legend = show_read_type_inferred_legend || read_type_inferred;
      HTML << td(ALIGN_CENTER, substitute(rf_file.m_read_type, "-", "&#8209;") + (read_type_inferred ? "&nbsp;(inferred)" : ""));

      double read_length_avg = static_cast<double>(s.num_bases) / static_cast<double>(s.num_reads);
      HTML << td(ALIGN_RIGHT, commify(to_string(s.num_reads)));
      HTML << td(ALIGN_RIGHT, commify(to_string(s.num_bases)));
      double percent_pass_filters = 100 * (static_cast<double>(s.num_bases) / static_cast<double>(s.num_original_bases));
      HTML << td(ALIGN_RIGHT, to_string(percent_pass_filters, 1) + "%");
      HTML << td(ALIGN_RIGHT, to_string(read_length_avg, 1) + "&nbsp;bases");
      HTML << td(ALIGN_RIGHT, to_string((s.read_length_max > 0) ? s.read_length_max : std::numeric_limits<double>::quiet_NaN(), 0) + "&nbsp;bases");
      double percent_mapped = 100 * (1.0 - static_cast<double>(rf.num_unmapped_reads) / static_cast<double>(rf.num_total_reads));
      HTML << td(ALIGN_RIGHT, to_string(percent_mapped, 1) + "%");
      HTML << end_tr();
    }
  }
  
  HTML << start_tr("class=\"highlight_table_row\"");
  HTML << td();
  HTML << td(b("total"));
  HTML << td();
  HTML << td(ALIGN_RIGHT , b(commify(to_string(summary.sequence_conversion.num_reads))) );
  HTML << td(ALIGN_RIGHT , b(commify(to_string(summary.sequence_conversion.num_bases))) );
  double total_percent_pass_filters = 100 * (static_cast<double>(summary.sequence_conversion.num_bases) / static_cast<double>(summary.sequence_conversion.num_original_bases));
  HTML << td(ALIGN_RIGHT, to_string(total_percent_pass_filters, 1) + "%");
  HTML << td(ALIGN_RIGHT, to_string(summary.sequence_conversion.read_length_avg, 1) + "&nbsp;bases");
  HTML << td(ALIGN_RIGHT, b(commify(to_string(summary.sequence_conversion.read_length_max))) + "&nbsp;bases");
  double total_percent_mapped = 100 * (1.0 - static_cast<double>(summary.alignment_resolution.total_unmapped_reads) / static_cast<double>(summary.alignment_resolution.total_reads));
  HTML << td(ALIGN_RIGHT, to_string(total_percent_mapped, 1) + "%");
  HTML << end_tr();
  HTML << end_table();
  
  if (show_read_split_legend) {
    HTML << "<p><sup>&Dagger;</sup> Read and base numbers are after long reads in this file were split to " << (settings.read_file_long_read_distribute_remainder ? "&le;": "exactly ");
    HTML << to_string(settings.read_file_long_read_split_length) << " bases" << (settings.read_file_long_read_distribute_remainder ? "" : " (extra bases discarded)");
    // (appended before the line ends, so that the sentence break is not preceded by whitespace; without
    // synthetic pairs the bytes written are exactly what they were)
    if (settings.have_long_read_pairs()) {
      HTML << ". Each piece was paired with the piece " << settings.read_file_long_read_pair_distance
           << " bases downstream on the same long read (--long-read-pair-distance). Both pieces keep the long"
           << " read's strand, so the pairs are FF. These synthetic pairs are the .LP1 / .LP2 files; pieces without a"
           << " partner stay in the file the long reads came from.";
    }
    HTML << endl;
  }

  if (show_read_type_inferred_legend) {
    HTML << "<p>An inferred read type was detected from the read names or, when they did not identify it, guessed from"
         << " the read lengths and base qualities. To set it, prefix the read file with its type on the command line"
         << " (for example, nanopore-hac:reads.fastq.gz). Whether nanopore reads are fast or high accuracy cannot be"
         << " told reliably from base qualities, and no setting is chosen from an inferred read type." << endl;
  }

  // Mate-pair libraries, whose reads were cut at the junction adapter (see fastq.h)
  {
    vector<string> file_descriptions;
    for (const auto& rfs : settings.read_file_sets) {
      for (const auto& rf_file : rfs.m_files) {
        map<string, AnalyzeFastqSummary>::const_iterator it = summary.sequence_conversion.reads.find(rf_file.m_base_name);
        if ((it == summary.sequence_conversion.reads.end()) || !it->second.junction_adapter_trimmed) continue;
        const AnalyzeFastqSummary& s = it->second;
        double percent_trimmed = (s.num_original_reads > 0) ? 100.0 * static_cast<double>(s.num_junction_adapter_trimmed_reads) / static_cast<double>(s.num_original_reads) : 0.0;
        file_descriptions.push_back(rf_file.m_base_name + " (" + s.junction_adapter_name + ", " + to_string(percent_trimmed, 1) + "% of reads cut)");
      }
    }
    if (!file_descriptions.empty()) {
      HTML << "<p><b>Warning:</b> " << (file_descriptions.size() == 1 ? "Read file " : "Read files ") << join(file_descriptions, ", ")
           << (file_descriptions.size() == 1 ? " looks" : " look") << " like a mate-pair library: many reads contain the junction adapter."
           << " A read through that adapter joins the two ends of a fragment several kb long, so breseq cut each such read at the adapter and kept the part before it."
           << " For better results, process the reads with a tool made for mate-pair libraries before running breseq." << endl;
    }
  }

  // Read files whose bases all had one quality score, which was replaced (see fastq.h)
  const map<string, uint32_t>& constant_base_quality_files = summary.sequence_conversion.constant_base_quality_files;
  if (!constant_base_quality_files.empty()) {
    vector<string> file_descriptions;
    for (map<string, uint32_t>::const_iterator it = constant_base_quality_files.begin(); it != constant_base_quality_files.end(); it++) {
      string original = (it->second == kMissingBamBaseQuality) ? "no quality scores" : "Q" + to_string(it->second);
      file_descriptions.push_back(it->first + " (" + original + ")");
    }
    HTML << "<p><b>Warning:</b> Every base in " << (file_descriptions.size() == 1 ? "read file " : "read files ") << join(file_descriptions, ", ")
         << " had the same base quality score. These scores carry no information, so every base in "
         << (file_descriptions.size() == 1 ? "this file" : "these files") << " was given quality score Q"
         << summary.sequence_conversion.constant_base_quality_replacement
         << " instead (--constant-base-quality-replacement). Its error rate was calibrated from the reads, as for any quality score." << endl;
  }

  ////
  // Write paired-end mapping distance information
  ////

  if (settings.read_file_sets.any_paired()) {
    HTML << h2("Paired-End Mapping Distance Information") << endl;
    HTML << start_table("border=\"0\" cellspace=\"1\" cellpadding=\"5\"") << endl;
    HTML << start_tr() << th() << th(ALIGN_LEFT, "paired read set") << th(ALIGN_CENTER, "mapped") << th(ALIGN_CENTER, "orientation") << th(ALIGN_CENTER, "median") << th(ALIGN_CENTER, "upper MAD") << th(ALIGN_CENTER, "distance cutoff") << th(ALIGN_CENTER, "concordant") << "</tr>" << endl;
    for (const auto& rfs : settings.read_file_sets) {
      if (!rfs.is_paired()) continue;
      HTML << start_tr();
      string distance_plot = Settings::file_name(settings.paired_mapping_distance_plot_file_name, "#", rfs.m_base_name);
      string distance_basename = cString(distance_plot).get_base_name();
      string distance_href = settings.zip_html
        ? settings.local_html_evidence_file_name + "#" + distance_basename
        : Settings::relative_path(distance_plot, settings.output_path);
      HTML << td( file_exists(distance_plot.c_str()) ? a(distance_href, "distribution") : "distribution");
      HTML << td(rfs.m_base_name);
      // Final-pass (data/reference.bam flag-assignment) pair counts + preliminary fit stats.
      const PairedMappingDistanceDistributionSummary& pmdd = summary.paired_mapping_distance_distribution[rfs.m_base_name];
      double mapped_pairs = pmdd.mapped_pairs;
      double concordant_pairs = pmdd.concordant_pairs;
      HTML << td(ALIGN_CENTER, to_string(static_cast<uint64_t>(mapped_pairs)));
      HTML << td(ALIGN_CENTER, pmdd.majority_orientation);   // breseq's chosen concordant orientation (FR/RF/FF)
      HTML << td(ALIGN_CENTER, to_string(pmdd.median, 1));
      HTML << td(ALIGN_CENTER, to_string(pmdd.mad, 1));       // upper (one-sided) MAD
      HTML << td(ALIGN_CENTER, to_string(pmdd.distance_cutoff, 1));
      double concordant_pct = (mapped_pairs > 0) ? (100.0 * concordant_pairs / mapped_pairs) : 0.0;
      HTML << td(ALIGN_CENTER, to_string(concordant_pct, 1) + "%");
      HTML << end_tr();
    }
    HTML << end_table() << endl;

    // Single combined, whole-genome discordant read-pair plot (built from the merged
    // data/reference.bam, so it spans all read sets and all reference sequences).
    string discordant_plot = settings.discordant_pairs_plot_file_name;
    if (file_exists(discordant_plot.c_str())) {
      string discordant_basename = cString(discordant_plot).get_base_name();
      string discordant_href = settings.zip_html
        ? settings.local_html_evidence_file_name + "#" + discordant_basename
        : Settings::relative_path(discordant_plot, settings.output_path);
      HTML << "<p>" << a(discordant_href, "Discordant read-pair plot") << "</p>" << endl;
    }

    // Single run-wide concordant-pair crossing distribution (the null distribution for DP-evidence
    // scoring; per-sequence versions are linked from the Reference Sequence Information table).
    string crossing_plot = settings.concordant_pair_crossing_plot_file_name;
    if (file_exists(crossing_plot.c_str())) {
      string crossing_basename = cString(crossing_plot).get_base_name();
      string crossing_href = settings.zip_html
        ? settings.local_html_evidence_file_name + "#" + crossing_basename
        : Settings::relative_path(crossing_plot, settings.output_path);
      HTML << "<p>" << a(crossing_href, "Concordant pair crossing distribution") << "</p>" << endl;
    }

    // Which model the DP skew score used: the empirical crossing distribution, or the negative-binomial
    // fallback when the run-wide reference has too few non-deletion positions (log10(N) < cutoff + 1).
    string dp_model = dp_crossing_model_description(settings, summary, ref_seq_info);
    if (!dp_model.empty()) {
      HTML << "<p>" << b("Discordant pair skew model") + ": " + dp_model
           << ". The DP skew p-value marginalizes over the empirical concordant-pair crossing distribution when its reference sequence has enough non-deletion positions (log<sub>10</sub>N &ge; discordant-pair-skew-cutoff + 1), otherwise a negative-binomial fit (conservative, but not capped near log<sub>10</sub>N)." << endl;
    }

    // The gates that actually decided which DP items were kept. Most are derived per run rather than
    // fixed by the command line (the shared-pair floor comes from a background fit to this run's own
    // edge-weight spectrum, and the skew test switches off where it has no power), so the options
    // alone do not tell a user why a run predicted few or many DP items.
    HTML << html_discordant_pair_gates_string(settings, summary);
    HTML << html_pair_distance_gates_string(settings, summary);
    HTML << html_missing_pair_gates_string(settings, summary);
  }

  // Same reasoning for SC, and more so: its null is fitted to the run, so identical command lines
  // give wildly different SC counts on different libraries. See the function for what the rows mean.
  HTML << html_soft_clipping_gates_string(settings, summary, gd);

  ////
  // Write reference sequence information
  ////

  HTML << h2("Reference Sequence Information") << endl;
  HTML << "<p>" << endl;
  HTML << "<table border=\"0\" cellspacing=\"1\" cellpadding=\"5\" >" << endl;

  // The "crossing pairs" plot-link column only exists if at least one of those plots was drawn.
  // None is for unpaired reads, --no-paired-mapping or --no-discordant-pair-prediction, and the
  // column has no heading, so it would otherwise show as an unexplained blank. Keyed on the files
  // rather than on those options so that it is right whatever the reason.
  bool show_crossing_pairs_column = false;
  for(cReferenceSequences::iterator it=ref_seq_info.begin(); it!=ref_seq_info.end(); it++) {
    if (file_exists(settings.file_name(settings.concordant_pair_crossing_seq_plot_file_name, "#", it->m_seq_id).c_str())) {
      show_crossing_pairs_column = true;
      break;
    }
  }

  // Leading plot-link columns: coverage, distribution, then the two optional ones. The junction-only
  // and total rows span or pad exactly this many.
  const size_t num_plot_link_columns = 2 + (show_crossing_pairs_column ? 1 : 0) + (settings.predict_copy_number ? 1 : 0);

  HTML << "<tr>" << th() <<
                    th() <<
                    (show_crossing_pairs_column ? th() : "") <<
                    // The extra plot-link column only exists under --predict-copy-number, so that
                    // every other run's summary.html is unchanged.
                    (settings.predict_copy_number ? th() : "") <<
                    th("seq id") <<
                    th("length") <<
                    th(ALIGN_CENTER, "fit mean") <<
                    th(ALIGN_CENTER, "fit relative_variance") <<
                    // The run's own copy-number scale: each sequence's depth against the LONGEST
                    // one, which therefore reads 1.00. Always present, unlike the ori-ter table's
                    // relative copy number, which needs --predict-copy-number -- and it is what the
                    // JC and DP relative coverages are normalized by, so a reader can check them.
                    th(ALIGN_CENTER, nonbreaking("rel cov")) <<
                    th(ALIGN_CENTER, "% mapped reads") <<
                    th(ALIGN_LEFT, "description") <<
          "</tr>" << endl;
             
  size_t total_length = 0;
  bool one_failed_fit = false;
  bool one_no_coverage = false;

  for(cReferenceSequences::iterator it=ref_seq_info.begin(); it!=ref_seq_info.end(); it++) {
    
    uint32_t tid = ref_seq_info.seq_id_to_index(it->m_seq_id);
    double this_reference_mapped_reads = summary.alignment_resolution.reference[tid].reads_mapped_to_reference;
    uint64_t total_mapped_reads = summary.alignment_resolution.total_reads_mapped_to_references;
    double this_reference_fraction_mapped_reads = 100 * this_reference_mapped_reads / total_mapped_reads;
    
    // Keep track of references that were special
    // If it had no coverage then it also failed fit, but track separately
    bool fragment_failed_fit = (summary.unique_coverage[it->m_seq_id].nbinom_mean_parameter == 0);
    bool fragment_no_coverage = (summary.unique_coverage[it->m_seq_id].deletion_coverage_propagation_cutoff <= 0);
    
    // Decide on row color
    if (fragment_no_coverage) {
      HTML << "<tr class=\"gray_table_row\">";
    } else if (fragment_failed_fit) {
      HTML << "<tr class=\"reject_table_row\">";
    } else {
      HTML << "<tr>";
    }

    // Normal reference sequence
    if (settings.call_mutations_seq_id_set().count(it->m_seq_id)) {
    
      // Only provide feeedback about sequences we are calling mutations for
      if (fragment_no_coverage) {
        one_no_coverage = true;
      } else if (fragment_failed_fit) {
        one_failed_fit = true;
      }
      
      total_length += it->m_length;
      {
        string overview_png = settings.file_name(settings.overview_coverage_plot_file_name, "@", it->m_seq_id);
        string overview_basename = cString(overview_png).get_base_name();
        string overview_href = settings.zip_html
          ? settings.local_html_evidence_file_name + "#" + overview_basename
          : Settings::relative_path(overview_png, settings.output_path);
        HTML << td( file_exists(overview_png.c_str()) ?
                      a(overview_href, "coverage") : "coverage" );
      }
      
      // There may be absolutely no coverage and no graph will exist...
      //if (!fragment_no_coverage) {
      {
        string dist_plot = settings.file_name(settings.unique_only_coverage_plot_file_name, "@", to_string<uint32_t>(settings.seq_id_to_coverage_group(it->m_seq_id)));
        string dist_basename = cString(dist_plot).get_base_name();
        string dist_href = settings.zip_html
          ? settings.local_html_evidence_file_name + "#" + dist_basename
          : Settings::relative_path(dist_plot, settings.output_path);
        HTML << td( a(dist_href, "distribution") );
      }

      // Per-sequence concordant-pair crossing plot: this sequence's empirical crossing distribution
      // overlaid with the run-wide reference projected to its coverage (the DP null actually used).
      if (show_crossing_pairs_column) {
        string cross_plot = settings.file_name(settings.concordant_pair_crossing_seq_plot_file_name, "#", it->m_seq_id);
        if (file_exists(cross_plot.c_str())) {
          string cross_basename = cString(cross_plot).get_base_name();
          string cross_href = settings.zip_html
            ? settings.local_html_evidence_file_name + "#" + cross_basename
            : Settings::relative_path(cross_plot, settings.output_path);
          HTML << td( a(cross_href, "crossing pairs") );
        } else {
          HTML << td("");
        }
      }
      //}
      //else {
      //  HTML << td("");
      //}

      // CNery's bias-corrected coverage across this whole reference sequence, with its HMM copy
      // number calls. Missing if CNery produced no usable output for this sequence.
      if (settings.predict_copy_number) {
        string cn_plot = settings.file_name(settings.cn_overview_coverage_plot_file_name, "@", it->m_seq_id);
        if (file_exists(cn_plot.c_str())) {
          string cn_basename = cString(cn_plot).get_base_name();
          string cn_href = settings.zip_html
            ? settings.local_html_evidence_file_name + "#" + cn_basename
            : Settings::relative_path(cn_plot, settings.output_path);
          HTML << td( a(cn_href, nonbreaking("copy number")) );
        } else {
          HTML << td("");
        }
      }
    }
    // Junction-Only reference sequence
    else {
      HTML << td("colspan=\"" + to_string(num_plot_link_columns) + "\" align=\"center\"", nonbreaking("junction-only"));
    }
        
    HTML << td(it->m_seq_id);
    HTML << td(ALIGN_RIGHT, commify(to_string(it->m_length)));
    
    if (fragment_no_coverage) {
      HTML << td(ALIGN_CENTER, "NA");
      HTML << td(ALIGN_CENTER, "NA");
    } else if (fragment_failed_fit) {
      HTML << td(ALIGN_CENTER, "[" + to_string(summary.unique_coverage[it->m_seq_id].average, 1) + "]");
      HTML << td(ALIGN_CENTER, "[" + to_string(summary.unique_coverage[it->m_seq_id].relative_variance, 1) + "]");
    } else {
      HTML << td(ALIGN_CENTER, to_string(summary.unique_coverage[it->m_seq_id].nbinom_mean_parameter, 1));
      HTML << td(ALIGN_CENTER, to_string(summary.unique_coverage[it->m_seq_id].nbinom_relative_variance));
    }
    
    // Relative to the longest sequence, which reads 1.00 by construction. "NA" when this sequence or
    // the baseline has no usable coverage -- a junction-only reference has none at all.
    {
      double rel = seq_relative_coverage(summary, ref_seq_info, it->m_seq_id);
      HTML << td(ALIGN_CENTER, (rel > 0.0) ? (to_string(rel, 2) + "&times;") : "NA");
    }

    HTML << td(ALIGN_CENTER, to_string(this_reference_fraction_mapped_reads) + "%");

    HTML << td(it->m_description);
    HTML << "</tr>";
  }

  HTML << "<tr class=\"highlight_table_row\">";
  for (size_t i = 0; i < num_plot_link_columns; i++) HTML << td();
  HTML << td(b("total"));
  HTML << td(ALIGN_RIGHT, b(commify(to_string(total_length))) );
  HTML << td();
  HTML << td();
  HTML << td();   // rel cov: no meaningful total
  HTML << td(ALIGN_CENTER, to_string(100.0) + "%");
  HTML << td();
  HTML << "</tr>" << endl;
  HTML << "</table>" << endl;

  if (!settings.apply_check_genome_diff_file_name.empty()) {
    HTML << "<p>" << b("Applied mutations: ") << "the mutations in "
         << html_escape(settings.apply_check_genome_diff_file_name)
         << " were applied to the reference sequences before the reads were aligned, so the lengths above and "
         << "every position in this report are those of the mutated reference. Use the coordinate toggle in the page "
         << "header to show positions in the original reference instead. A position inside newly inserted sequence "
         << "is then shown as the last original base before the insertion plus an offset (e.g. 14,000+1200). "
         << "The same information is in the original_* fields of the output Genome Diff files, and the block map "
         << "between the two coordinate systems is in data/original_coordinates.tsv." << endl;
  }

  HTML << "<p>" << "<b>fit relative_variance</b> is the ratio of the variance to the mean for the negative binomial fit. It is =1 for Poisson and >1 for over-dispersed data." << endl;
  
  if (one_failed_fit) {
    HTML << "<p>" << "<span class=\"reject_table_row\">Fit failed</span> Negative binomial fit failed for this reference sequence. It may have an unusual coverage depth distribution. JC and MC predictions may be less accurate." << endl;
  }
  if (one_no_coverage) {
    HTML << "<p>" << "<span class=\"gray_table_row\">Insufficient coverage</span> Reference sequence counted as entirely deleted due to low coverage. Try either the <code>-t,--targeted-sequencing</code> or the <code>-c,--contig-reference </code> option if you want mutations called for these reference sequences." << endl;
  }

  ////
  // Copy number variation
  ////

  // How CNery's analysis went: the replication bias it fit, and how much each correction stage
  // flattened the coverage the copy number calls are made from. Empty without --predict-copy-number.
  HTML << html_copy_number_string(settings, summary, ref_seq_info);

  ////
  // Junction evidence
  ////
  
  if (settings.predict_new_junctions) {

    HTML << h2("New Junction Evidence") << endl;
    HTML << "<p>" << endl;
    HTML << h3("Junction Candidates Tested") << endl;
    HTML << "<p>" << endl;
    HTML << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
    HTML << tr(th(ALIGN_CENTER, "option") + th(ALIGN_CENTER, "limit") + th(ALIGN_CENTER, "actual"));
    
    HTML << tr(td("Number of alignment pairs examined for constructing junction candidates")
               + td(ALIGN_CENTER, (settings.maximum_junction_sequence_passed_alignment_pairs_to_consider == 0) ? "NO&nbsp;LIMIT" : "&le;&nbsp;" + to_string<uint64_t>(settings.maximum_junction_sequence_passed_alignment_pairs_to_consider))
               + td(ALIGN_CENTER, to_string<uint64_t>(summary.candidate_junction.passed_alignment_pairs_considered))
               );
    HTML << tr(td("Coverage evenness (position-hash) score of junction candidates")
               + td(ALIGN_CENTER, "&ge;&nbsp;" + to_string<uint32_t>(settings.minimum_candidate_junction_pos_hash_score))
               + td(ALIGN_CENTER, "&ge;&nbsp;" + to_string<uint32_t>(summary.candidate_junction.accepted_pos_hash_score_cutoff))
               );
    HTML << tr(td("Test this many junction candidates (n). May be smaller if not enough passed the coverage evenness threshold")
               + td(ALIGN_CENTER, to_string<uint32_t>(settings.minimum_candidate_junctions) + "&nbsp;&le;&nbsp;n&nbsp;&le;&nbsp;" + ((settings.maximum_candidate_junctions == 0) ? "NO&nbsp;LIMIT" : to_string<uint32_t>(settings.maximum_candidate_junctions)))
               + td(ALIGN_CENTER, to_string<uint32_t>(summary.candidate_junction.accepted_number))
               );
    HTML << tr(td("Total length of all junction candidates (factor times the reference genome length)")
               + td(ALIGN_CENTER, (settings.maximum_candidate_junction_length_factor == 0.0) ? "NO&nbsp;LIMIT" : "&le;&nbsp;" + to_string<double>(settings.maximum_candidate_junction_length_factor))
               + td(ALIGN_CENTER, formatted_double(static_cast<double>(summary.candidate_junction.accepted_length)/static_cast<double>(total_length), 3, false).to_string())
               );
    HTML << end_table() << endl;

    HTML << h3("Junction Skew Score Calculation") << endl;
    HTML << "<p>" << endl;

    HTML << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
    HTML << start_tr() <<
    th("reference sequence") <<
    th("pr(no read start)") <<
    th("coverage model") <<
    end_tr() << endl;

    for(cReferenceSequences::iterator it=ref_seq_info.begin(); it!=ref_seq_info.end(); it++) {

      HTML << start_tr() << endl;
      HTML << td(it->m_seq_id);
      // this score is always an integer for now, even though it is typed as a double
      bool fragment_with_fit_coverage = (summary.unique_coverage[it->m_seq_id].nbinom_mean_parameter != 0);

      if (!fragment_with_fit_coverage) {
        HTML << td(ALIGN_CENTER, "NA");
        HTML << td(ALIGN_CENTER, "NA");
      } else {
        HTML << td(ALIGN_CENTER, to_string(summary.preprocess_error_count[it->m_seq_id].no_pos_hash_per_position_pr, 5));

        // Report which coverage null the pos_hash (skew) p-value used for this sequence's group. The
        // preprocess histogram is deleted by now, so recompute the decision from the persisted final
        // unique-coverage histogram -- N is a whole-genome count and is essentially identical to the
        // preprocess N that drove the actual decision.
        string model_cell = "negative binomial";
        uint32_t group = settings.seq_id_to_coverage_group(it->m_seq_id);
        string hist_file = settings.file_name(settings.unique_only_coverage_distribution_file_name, "@", to_string<uint32_t>(group));
        if (file_exists(hist_file.c_str())) {
          coverage_histogram_t hist = read_coverage_histogram(hist_file);
          double N = 0.0; int32_t deletion_floor = 0;
          bool use_emp = use_empirical_pos_hash_coverage(hist, summary.unique_coverage[it->m_seq_id].average,
                                                         settings.junction_pos_hash_neg_log10_p_value_cutoff,
                                                         N, deletion_floor);
          if (use_emp) model_cell = "empirical (" + to_string<uint64_t>(static_cast<uint64_t>(N)) + " positions)";
        }
        HTML << td(ALIGN_CENTER, model_cell);
      }
      HTML << end_tr();
    }
    HTML << end_table();

    HTML << "<p>" << b("pr(no read start)") + " is the probability that there will not be an aligned read whose first base matches a given position on a given strand." << endl;
    HTML << "<p>" << b("coverage model") + " is the coverage distribution over which the skew (position-hash) p-value is marginalized: the <i>empirical</i> per-position unique-coverage histogram when a sequence has enough non-deletion positions (log<sub>10</sub>N &ge; skew cutoff + 1), otherwise the fitted <i>negative binomial</i>. The empirical model faithfully captures the low-coverage shoulder, but because its p-value is bounded near 1/N its skew is capped near log<sub>10</sub>N, so small references fall back to the negative binomial." << endl;
    
    
    HTML << h3("Final Junction Predictions") << endl;
    HTML << "<p>" << endl;
    
    HTML << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
    HTML << tr(th(ALIGN_CENTER, "option") + th(ALIGN_CENTER, "value"));
    
    HTML << tr(td("Coverage evenness (position-hash) score of predicted junctions must be")
               + td(ALIGN_CENTER, (settings.minimum_alignment_resolution_pos_hash_score == 0) ? "NO&nbsp;LIMIT" : "&ge;&nbsp;" + to_string<uint32_t>(settings.minimum_alignment_resolution_pos_hash_score))
               );
    HTML << tr(td("Minimum probablilty assigned that no mapped read will start at a given position and strand for junction prediction")
               + td(ALIGN_CENTER, to_string<double>(settings.minimum_pr_no_read_start_per_position))
               );
    
    HTML << tr(td("Junction allow suboptimal matches")
               + td(ALIGN_CENTER, settings.junction_allow_suboptimal_matches ? "TRUE" : "FALSE")
               );
    
    HTML << tr(td("Skew score of predicted junction (&minus;log10 probability of unusual coverage evenness) must be")
               + td(ALIGN_CENTER, "&le;&nbsp;" + to_string<double>(settings.junction_pos_hash_neg_log10_p_value_cutoff))
               );
    HTML << tr(td("Number of bases that at least one read must overlap each uniquely aligned side of a predicted junction")
               + td(ALIGN_CENTER, "&ge;&nbsp;" + to_string<uint32_t>(settings.junction_minimum_side_match))
               );
    HTML << tr(td("Probability of the number of reads supporting a predicted junction that have a low-quality side (mean base quality on one side of the breakpoint below "
                  + to_string<uint32_t>(settings.junction_side_quality_cutoff) + " and at least 10 below the other side), given how often reads of the same library do when cut at the same positions, must be")
               + td(ALIGN_CENTER, (settings.junction_low_quality_side_p_value_cutoff == 0) ? "NO&nbsp;LIMIT" : "&ge;&nbsp;" + to_string<double>(settings.junction_low_quality_side_p_value_cutoff))
               );
    HTML << end_table() << endl;

  }
  
  //
  // Read alignment evidence options
  //

  {
    HTML << h2("Read Alignment Evidence") << endl;
    HTML << "<p>" << endl;
    HTML << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
    HTML << tr(th("option") + th("value"));

    string mode = "Consensus";
    if (settings.polymorphism_prediction) {
      mode = "Full Polymorphism";
    } else {
      mode = "Consensus/Mixed Base";
    }
    HTML << tr(td("Mode") + td(mode));
    HTML << tr(td("Ploidy") + td("1 (haploid)"));
    
    HTML << tr(td("Consensus mutation E-value cutoff") + td(s(settings.mutation_log10_e_value_cutoff)));

    HTML << tr(td("Consensus frequency cutoff")
               + td((settings.consensus_frequency_cutoff == 0) ? "OFF" : to_string<double>(settings.consensus_frequency_cutoff))
               );
    HTML << tr(td("Consensus minimum variant coverage each strand")
               + td((settings.consensus_minimum_variant_coverage_each_strand == 0) ? "OFF" : to_string<int32_t>(settings.consensus_minimum_variant_coverage_each_strand))
               );
    HTML << tr(td("Consensus minimum total coverage each strand")
               + td((settings.consensus_minimum_total_coverage_each_strand == 0) ? "OFF" : to_string<int32_t>(settings.consensus_minimum_total_coverage_each_strand))
               );
    HTML << tr(td("Consensus minimum variant coverage")
               + td((settings.consensus_minimum_variant_coverage == 0) ? "OFF" : to_string<int32_t>(settings.consensus_minimum_variant_coverage))
               );
    HTML << tr(td("Consensus minimum total coverage")
               + td((settings.consensus_minimum_total_coverage == 0) ? "OFF" : to_string<int32_t>(settings.consensus_minimum_total_coverage))
               );

    HTML << tr(td("Polymorphism E-value cutoff") + td(s(settings.polymorphism_log10_e_value_cutoff)));
    HTML << tr(td("Polymorphism frequency cutoff")
               + td((settings.polymorphism_frequency_cutoff == 0) ? "OFF" : to_string<double>(settings.polymorphism_frequency_cutoff))
               );
    HTML << tr(td("Polymorphism minimum variant coverage each strand")
               + td((settings.polymorphism_minimum_variant_coverage_each_strand == 0) ? "OFF" : to_string<int32_t>(settings.polymorphism_minimum_variant_coverage_each_strand))
               );
    HTML << tr(td("Polymorphism minimum total coverage each strand")
               + td((settings.polymorphism_minimum_total_coverage_each_strand == 0) ? "OFF" : to_string<int32_t>(settings.polymorphism_minimum_total_coverage_each_strand))
               );
    HTML << tr(td("Polymorphism minimum variant coverage")
               + td((settings.polymorphism_minimum_variant_coverage == 0) ? "OFF" : to_string<int32_t>(settings.polymorphism_minimum_variant_coverage))
               );
    HTML << tr(td("Polymorphism minimum total coverage")
               + td((settings.polymorphism_minimum_total_coverage == 0) ? "OFF" : to_string<int32_t>(settings.polymorphism_minimum_total_coverage))
               );
    HTML << tr(td("Polymorphism strand bias cutoff (Fisher)")
               + td((settings.polymorphism_fisher_strand_p_value_cutoff == 0) ? "OFF" : to_string<double>(settings.polymorphism_fisher_strand_p_value_cutoff))
               );
    HTML << tr(td("Polymorphism quality bias cutoff (K-S)")
               + td((settings.polymorphism_ks_quality_p_value_cutoff == 0) ? "OFF" : to_string<double>(settings.polymorphism_ks_quality_p_value_cutoff))
               );
    HTML << tr(td("Predict indel polymorphisms") 
               + td((settings.polymorphism_no_indels) ? "NO" : "YES")
               );
    // Rejects if >= this length
    HTML << tr(td("Skip indel polymorphisms in homopolymers runs of")
               + td((settings.polymorphism_reject_indel_homopolymer_length == 0) ? "OFF" : " &ge;" + s(settings.polymorphism_reject_indel_homopolymer_length) + " bases")
               );
    
    HTML << tr(td("Skip base substitutions when they create a homopolymer flanked on each side by")
               + td((settings.polymorphism_reject_surrounding_homopolymer_length == 0) ? "OFF" : " &ge;" + s(settings.polymorphism_reject_surrounding_homopolymer_length) + " bases")
               );


    HTML << end_table();
  }
  
  ////
  // Custom deletion coverage cutoffs
  ////
  
  if (settings.deletion_coverage_propagation_cutoff || settings.deletion_coverage_seed_cutoff)
    HTML << html_deletion_coverage_values_table_string(settings, ref_seq_info, summary);
  
  
  ////
  // Write command line
  ////
  
  //HTML << "<p>"<< endl;
  //HTML << h2("Command Line") << endl;
  //HTML << "<code>" << settings.full_command_line << "</code>" << endl;
  
  
  ////
  // Write software versions
  ////
  
  HTML << "<p>"<< endl;
  HTML << h2("Software Versions") << endl;
  HTML << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
  HTML << "<tr>" << th("program") << th("version") << "</tr>" << endl;
  HTML << "<tr>" << td("bowtie2") << td(settings.installed.find("bowtie2_version_string")->second) << "</tr>" << endl;
  HTML << "<tr>" << td("gnuplot") << td(settings.installed.find("gnuplot_version_string")->second) << "</tr>" << endl;
  HTML << "</table>";
  
  ////
  // Write Execution Times
  ////
  
  const vector<ExecutionTime>& times = settings.execution_times;
  // HTML << "<!-- Write Times -->" << endl;
  HTML << "<p>"<< endl;
  HTML << h2("Execution Times") << endl;
  HTML << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
  HTML << "<tr>" << th("step") << th("start") << th("end") << th("elapsed") << "</tr>" << endl;
  double total_time_elapsed = 0;

  for (vector<ExecutionTime>::const_iterator itr = times.begin(); itr != times.end(); itr ++) {
    const ExecutionTime& t = (*itr);
    
    if (t._message.empty()) continue;

    HTML << "<tr>";
    HTML << td(t._message);
    HTML << td(nonbreaking(t._formatted_time_start));
    HTML << td(nonbreaking(t._formatted_time_end));
    HTML << td(nonbreaking(t._formatted_time_elapsed));
    HTML << "</tr>" << endl;

    total_time_elapsed += t._time_elapsed;
  }

  HTML << "<tr class=\"highlight_table_row\">"<< endl;
  HTML << "<td colspan=\"3\" >" << b("Total") << "</td>" << endl;
  HTML << "<td>" << (b(nonbreaking(Settings::elapsedtime2string(total_time_elapsed)))) << "</td>" << endl;
  HTML << "</tr>" << endl;
  HTML << "</table>";
  
  HTML << html_footer();
  HTML.close();
}

string html_deletion_coverage_values_table_string(const Settings& settings, cReferenceSequences& ref_seq_info, Summary& summary)
{
  stringstream ss; //!< Main Build Object in Function

  ss << "<p>";
  ss << h2("Coverage Values");
  ss << start_table("border=\"1\" cellspacing=\"0\" cellpadding=\"3\"");
  // Table Header
  ss << "<tr>";
  ss << th("Parameter");

  cReferenceSequences::iterator it;
  for(it = ref_seq_info.begin(); it != ref_seq_info.end(); it++)
      ss << th(it->m_seq_id);

  ss << "</tr>";

  // Table Rows  s
  ss << "<tr>";
  ss << td("Calculated average");
  for(it = ref_seq_info.begin(); it != ref_seq_info.end(); it++)
    ss << td(to_string(summary.unique_coverage[it->m_seq_id].average));
  ss << "</tr>";

  ss << "<tr>";
  ss << td("Calculated propagation cutoff");
  for(it = ref_seq_info.begin(); it != ref_seq_info.end(); it++)
    ss << td(to_string(summary.unique_coverage[it->m_seq_id].deletion_coverage_propagation_cutoff));
  ss << "</tr>";

  ss << "<tr>";
  ss << td("Calculated seed cutoff");
  for(it = ref_seq_info.begin(); it != ref_seq_info.end(); it++)
    ss << td(to_string(summary.unique_coverage[it->m_seq_id].deletion_coverage_seed_cutoff));
  ss << "</tr>";


  ss << "<tr>";
  ss << td("User defined propagation cutoff");
  if (settings.deletion_coverage_propagation_cutoff < 1)
    ss << td(to_string(settings.deletion_coverage_propagation_cutoff) + "%");
  else
    ss << td(to_string(settings.deletion_coverage_propagation_cutoff));

  for(size_t i = 0; i < ref_seq_info.size() - 1; i++)
    ss << td();
  ss << "</tr>";

  ss << "<tr>";
  ss << td("User defined seed cutoff");
  if (settings.deletion_coverage_seed_cutoff < 1)
    ss << td(to_string(settings.deletion_coverage_seed_cutoff) + "%");
  else
    ss << td(to_string(settings.deletion_coverage_seed_cutoff));

  for(size_t i = 0; i < ref_seq_info.size() - 1; i++)
    ss << td();
  ss << "</tr>";



  ss << "</table>";

  return ss.str();
}

string breseq_header_string(const Settings& settings, const string& path_prefix)
{
  stringstream ss(ios_base::out | ios_base::app);

  //copy over the breseq_graphic which we need if it doesn't exist - don't show command
  if (!file_exists(settings.breseq_icon_graphic_to_file_name.c_str())) {
    copy_file(settings.breseq_icon_graphic_from_file_name, settings.breseq_icon_graphic_to_file_name);
  }

  // Name of the sample being reported on, shown above the graphic/version table.
  if (!settings.sample_name.empty()) {
    ss << "<div class=\"sample_name\">" << html_escape(settings.sample_name) << "</div>" << endl;
  }

  ss << "<table width=\"100%\" border=\"0\" cellspacing=\"0\" cellpadding=\"3\">" << endl;
  ss << "<tr>" << endl;
  ss << td(a(settings.website, img(path_prefix + Settings::relative_path(settings.breseq_icon_graphic_to_file_name, settings.output_path))));
  ss << endl;
  ss << start_td("width=\"100%\"") << endl;
  ss << settings.byline << endl;
  ss << "<br>";
  ss << a(path_prefix + Settings::relative_path(settings.index_html_file_name, settings.output_path), "mutation predictions");
  ss << " | " << endl;
  ss << a(path_prefix + Settings::relative_path(settings.marginal_html_file_name, settings.output_path), "marginal predictions");
  ss << " | " << endl;
  ss << a(path_prefix + Settings::relative_path(settings.summary_html_file_name, settings.output_path), "summary statistics");
  ss << " | " << endl;
  ss << a(path_prefix + Settings::relative_path(settings.final_genome_diff_file_name, settings.output_path), "genome diff");
  ss << " | " << endl;
  ss << a(path_prefix + Settings::relative_path(settings.log_file_name, settings.output_path), "command line log");
  ss << endl;
  if (!settings.apply_check_genome_diff_file_name.empty() && !settings.no_javascript) {
    ss << "<br>" << breseq_coordinate_toggle_string() << endl;
  }
  ss << "</td></tr></table>" << endl;
  return ss.str();
}

/*-----------------------------------------------------------------------------
 *  Under --apply-check, positions are in the coordinates of the mutated
 *  reference. This control switches every html_coordinate() cell on the page
 *  to the original reference's coordinates and back. The choice is remembered
 *  in localStorage so it carries across the report's pages (and is simply not
 *  remembered where storage is unavailable, e.g. some file:// sandboxes).
 *  Emitted inline here rather than in header_style_string()/javascript_string()
 *  so that pages without --apply-check are byte-identical to before.
 *-----------------------------------------------------------------------------*/
string breseq_coordinate_toggle_string()
{
  stringstream ss;
  ss << "<span class=\"breseq-coordinate-toggle\">Show positions in: "
     << "<label><input type=\"radio\" name=\"breseq_coordinates\" value=\"applied\" checked=\"checked\" onclick=\"breseqSetCoordinates('applied')\" /> mutant coordinates</label> "
     << "<label><input type=\"radio\" name=\"breseq_coordinates\" value=\"original\" onclick=\"breseqSetCoordinates('original')\" /> original coordinates</label>"
     << "</span>" << endl;
  ss << "<script type=\"text/javascript\">\n"
        "function breseqSetCoordinates(mode) {\n"
        "  var attr = (mode == 'original') ? 'data-original' : 'data-applied';\n"
        "  var spans = document.getElementsByClassName('breseq-coord');\n"
        "  for (var i = 0; i < spans.length; i++) spans[i].textContent = spans[i].getAttribute(attr);\n"
        "  var radios = document.getElementsByName('breseq_coordinates');\n"
        "  for (var j = 0; j < radios.length; j++) radios[j].checked = (radios[j].value == mode);\n"
        "  try { localStorage.setItem('breseq_coordinates', mode); } catch (e) {}\n"
        "}\n"
        "document.addEventListener('DOMContentLoaded', function() {\n"
        "  var mode = 'applied';\n"
        "  try { mode = localStorage.getItem('breseq_coordinates') || 'applied'; } catch (e) {}\n"
        "  if (mode == 'original') breseqSetCoordinates('original');\n"
        "});\n"
        "</script>" << endl;
  return ss.str();
}


string html_genome_diff_item_table_string(const Settings& settings, const cGenomeDiff& gd, diff_entry_list_t& list_ref)
{
  if(list_ref.empty()) return "";

  // When zip_html is active, point evidence links at the standalone viewer
  // page (evidence.html#filename) instead of bare sibling filenames -- these
  // pages are only ever displayed via evidence.html's iframe once the loose
  // evidence/ directory has been archived and removed.
  string relative_link;
  if (settings.zip_html) {
    relative_link = settings.local_html_evidence_file_name + "#";
  }

  cDiffEntry& first_item = *list_ref.front();
  //mutation
  if(first_item.is_mutation())
  {
    MutationTableOptions mt_options(settings);
    mt_options.detailed=true;
    mt_options.relative_link = relative_link;
    return Html_Mutation_Table_String(settings, gd, list_ref, mt_options);
  }
  //evidence
  else
  {
    if(first_item._type == MC)
    {
      return html_missing_coverage_table_string(list_ref, true, "Missing coverage evidence...", relative_link);
    }
    else if(first_item._type == RA)
    {
      return html_read_alignment_table_string(list_ref, true, "Read alignment evidence...", relative_link);
    }
    else if(first_item._type == JC)
    {
      return html_new_junction_table_string(list_ref,settings,true, "New junction evidence", relative_link);
    }
    else if(first_item._type == CN)
    {
      return html_copy_number_table_string(list_ref,true, "Copy number evidence", relative_link);
    }
    else if(first_item._type == SC)
    {
      return html_soft_clipping_table_string(list_ref,true, "Soft clipping evidence", relative_link);
    }
    else if(first_item._type == MP)
    {
      return html_missing_pair_table_string(list_ref,true, "Missing pair evidence", relative_link);
    }
    else if(first_item._type == DP)
    {
      return html_discordant_pair_table_string(list_ref, settings, true, "Discordant pair evidence", relative_link);
    }
    else if(first_item._type == PD)
    {
      return html_pair_distance_table_string(list_ref, true, "Pair distance evidence", relative_link);
    }
    else if(first_item._type == LN)
    {
      return html_read_linkage_table_string(list_ref, true, "Read linkage evidence", relative_link);
    }
  }
  return "";
}

/*-----------------------------------------------------------------------------
 *  FORMATTED_MUTATION_ANNOTATION
 *-----------------------------------------------------------------------------*/

// Builds the content of the annotation column in the output table.
// => as unicode text
string text_formatted_mutation_annotation(const cDiffEntry& mut)
{
  string s;

  // Determine if it is coding SNP
  bool coding_SNP = false;
  
  vector<string> snp_type_list;
  if (mut.entry_exists("snp_type")) {
    snp_type_list = split(mut.get("snp_type"), cReferenceSequences::multiple_separator);
    for (vector<string>::iterator i=snp_type_list.begin(); i!=snp_type_list.end(); i++) {
      coding_SNP = coding_SNP || (*i == "nonsynonymous") || (*i== "synonymous") || (*i== "nonsense");
    }
  }
  
  if (coding_SNP) {
    
    // These are guaranteed to exist - but double check
    ASSERT(mut.entry_exists("codon_ref_seq"), "Missing codon_ref_seq");
    vector<string> codon_ref_seq_list = split(mut.get("codon_ref_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("codon_new_seq"), "Missing codon_new_seq");
    vector<string> codon_new_seq_list = split(mut.get("codon_new_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("aa_ref_seq"), "Missing aa_ref_seq");
    vector<string> aa_ref_seq_list = split(mut.get("aa_ref_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("aa_new_seq"), "Missing aa_new_seq");
    vector<string> aa_new_seq_list = split(mut.get("aa_new_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("aa_position"), "Missing aa_position");
    vector<string> aa_position_list = split(mut.get("aa_position"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("codon_number"), "Missing codon_number");
    vector<string> codon_number_list = split(mut.get("codon_number"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("codon_position"), "Missing codon_position");
    vector<string> codon_position_list = split(mut.get("codon_position"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("gene_position"), "Missing gene_position");
    vector<string> gene_position_list = split(mut.get("gene_position"), cReferenceSequences::multiple_separator);
    
    // These may or may not exist... only added if there was a nonzero value
    vector<string> multiple_polymorphic_SNPs_in_same_codon_list;
    if(mut.entry_exists("multiple_polymorphic_SNPs_in_same_codon")) {
      multiple_polymorphic_SNPs_in_same_codon_list = split(mut.get("multiple_polymorphic_SNPs_in_same_codon"), cReferenceSequences::multiple_separator);
    }
    
    vector<string> codon_position_is_indeterminate_list;
    if(mut.entry_exists("codon_position_is_indeterminate")) {
      codon_position_is_indeterminate_list = split(mut.get("codon_position_is_indeterminate"), cReferenceSequences::multiple_separator);
    }
    
    
    // One among these can still be noncoding - we are just guaranteed that at least one is coding
    for (size_t i=0; i<snp_type_list.size(); i++) {
      
      if (i>0) s+= cReferenceSequences::text_multiple_separator;
      
      if  ( (snp_type_list[i] == "nonsynonymous") || (snp_type_list[i] == "synonymous") || (snp_type_list[i] == "nonsense") ) {
      
      s += aa_ref_seq_list[i] + aa_position_list[i] + aa_new_seq_list[i];
      
      string codon_ref_seq = codon_ref_seq_list[i];
      string codon_new_seq = codon_new_seq_list[i];
      s+= " (" + codon_ref_seq + "\u2192" + codon_new_seq + ")";
      
      // Dagger for initiation codons
      if (codon_number_list[i] == "1")
        s+= "\u2020";
      
      // Double dagger for multiple SNPs in same codon
      if (multiple_polymorphic_SNPs_in_same_codon_list.size() && (multiple_polymorphic_SNPs_in_same_codon_list[i] == "1"))
        s+= "\u2021";
      
      if (codon_position_is_indeterminate_list.size() && (codon_position_is_indeterminate_list[i] == "1"))
        s+= "\u0186";
      } else {
        // Noncoding
        s+= gene_position_list[i];
      }
    }
  }
  else // other SNP/mutation types that don't give amino acid change or no snp change
  {
    if(mut.entry_exists(GENE_POSITION)){
      
      s += join(split(mut.get(GENE_POSITION), cReferenceSequences::multiple_separator), cReferenceSequences::text_multiple_separator);
    }
  }
  
  return s;
}

/*-----------------------------------------------------------------------------
 *  FORMATTED_MUTATION_ANNOTATION
 *-----------------------------------------------------------------------------*/

// Builds the content of the annotation column in the output table.
// => as HTML
string html_formatted_mutation_annotation(const cDiffEntry& mut)
{
  string s;

  // Determine if it is coding SNP
  bool coding_SNP = false;
  
  vector<string> snp_type_list;
  if (mut.entry_exists("snp_type")) {
    snp_type_list = split(mut.get("snp_type"), cReferenceSequences::multiple_separator);
    for (vector<string>::iterator i=snp_type_list.begin(); i!=snp_type_list.end(); i++) {
      coding_SNP = coding_SNP || (*i == "nonsynonymous") || (*i== "synonymous") || (*i== "nonsense");
    }
  }
  
  if (coding_SNP) {
    
    // These are guaranteed to exist - but double check
    ASSERT(mut.entry_exists("codon_ref_seq"), "Missing codon_ref_seq");
    vector<string> codon_ref_seq_list = split(mut.get("codon_ref_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("codon_new_seq"), "Missing codon_new_seq");
    vector<string> codon_new_seq_list = split(mut.get("codon_new_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("aa_ref_seq"), "Missing aa_ref_seq");
    vector<string> aa_ref_seq_list = split(mut.get("aa_ref_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("aa_new_seq"), "Missing aa_new_seq");
    vector<string> aa_new_seq_list = split(mut.get("aa_new_seq"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("aa_position"), "Missing aa_position");
    vector<string> aa_position_list = split(mut.get("aa_position"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("codon_number"), "Missing codon_number");
    vector<string> codon_number_list = split(mut.get("codon_number"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("codon_position"), "Missing codon_position");
    vector<string> codon_position_list = split(mut.get("codon_position"), cReferenceSequences::multiple_separator);
    ASSERT(mut.entry_exists("gene_position"), "Missing gene_position");
    vector<string> gene_position_list = split(mut.get("gene_position"), cReferenceSequences::multiple_separator);
    
    // These may or may not exist... only added if there was a nonzero value
    vector<string> multiple_polymorphic_SNPs_in_same_codon_list;
    if(mut.entry_exists("multiple_polymorphic_SNPs_in_same_codon")) {
      multiple_polymorphic_SNPs_in_same_codon_list = split(mut.get("multiple_polymorphic_SNPs_in_same_codon"), cReferenceSequences::multiple_separator);
    }
    
    vector<string> codon_position_is_indeterminate_list;
    if(mut.entry_exists("codon_position_is_indeterminate")) {
      codon_position_is_indeterminate_list = split(mut.get("codon_position_is_indeterminate"), cReferenceSequences::multiple_separator);
    }
    
    
    // One among these can still be noncoding - we are just guaranteed that at least one is coding
    for (size_t i=0; i<snp_type_list.size(); i++) {
      
      if (i>0) s+= cReferenceSequences::html_multiple_separator;
      
      if  ( (snp_type_list[i] == "nonsynonymous") || (snp_type_list[i] == "synonymous") || (snp_type_list[i] == "nonsense") ) {
      
      s += font("class=\"snp_type_" + snp_type_list[i] + "\"", aa_ref_seq_list[i] + aa_position_list[i] + aa_new_seq_list[i]);
      
      
      string codon_ref_seq = to_underline_red_codon(codon_ref_seq_list[i], codon_position_list[i]);
      string codon_new_seq = to_underline_red_codon(codon_new_seq_list[i], codon_position_list[i]);
      s+= "&nbsp;(" + codon_ref_seq + "&rarr;" + codon_new_seq + ")&nbsp;";
      
      // Dagger for initiation codons
      if (codon_number_list[i] == "1")
        s+= "&dagger;";
      
      // Double dagger for multiple SNPs in same codon
      if (multiple_polymorphic_SNPs_in_same_codon_list.size() && (multiple_polymorphic_SNPs_in_same_codon_list[i] == "1"))
        s+= "&Dagger;";
      
      if (codon_position_is_indeterminate_list.size() && (codon_position_is_indeterminate_list[i] == "1"))
        s+= "&ordm;";
      } else {
        // Noncoding
        s+= nonbreaking(gene_position_list[i]);
      }
    }
  }
  else // other SNP/mutation types that don't give amino acid change or no snp change
  {
    if(mut.entry_exists(GENE_POSITION)){
      
      s += nonbreaking(
                       join(
                            split(
                                  mut.get(GENE_POSITION),
                                  cReferenceSequences::multiple_separator
                                  ),
                            cReferenceSequences::html_multiple_separator
                            )
                       );
    }
  }
  
  // Special syntax for question marks
  if (s.find("?") != string::npos)
    s = "<span style=\"white-space: nowrap\">" + s + "</span>";
  
  return s;
}

// Puts correct italics in IS150 etc.
string html_format_repeat_name(const string& in_repeat_name)
{
  // This should check if the rest of the string is completely numeric
  if (in_repeat_name.substr(0,2) == "IS")
    return "IS" + i(in_repeat_name.substr(2));
    
  return in_repeat_name;
}

// " between <repeat>" for an AMP whose units are separated by copies of a repeat (between=), or
// nothing. An unannotated repeat is written between=repeat with its length in repeat_length.
static string amp_between_description(cDiffEntry& mut)
{
  if (!mut.entry_exists("between")) return "";
  if ((mut["between"] == "repeat") && mut.entry_exists("repeat_length"))
    return " between " + mut["repeat_length"] + "-bp repeats";
  return " between " + html_format_repeat_name(mut["between"]);
}

/*-----------------------------------------------------------------------------
 *  Helper function for formatted_mutation_annotation
 *-----------------------------------------------------------------------------*/
string to_underline_red_codon(const string& _codon_ref_seq, const string& _codon_position)
{
  stringstream ss; //!< codon_string
  
  string codon_ref_seq = _codon_ref_seq;
  // codon_position is 1-indexed
  uint32_t codon_position = from_string<int32_t>(_codon_position);
  for (size_t i = 0; i < codon_ref_seq.size(); i++) {
    if (i+1 == codon_position) {
      ss << font("class=\"mutation_in_codon\"", codon_ref_seq.substr(i,1));
    }
    else
    {
      ss << codon_ref_seq[i];
    }
  }
  return ss.str();
}

// The POSSIBLE_DONORS of an item as text for a reader: "coordinate (+)", "coordinate (–)" or
// "coordinate1–coordinate2 (+)", separated by commas, with the sequence id in front of a donor
// that is on another reference sequence than the item. At most max_shown are written out when
// that is not zero, followed by how many more there are.
string possible_donors_list(cDiffEntry& item, size_t max_shown)
{
  vector<string> donors = split(item[POSSIBLE_DONORS], ",");
  string result;
  for (size_t i = 0; i < donors.size(); i++) {
    if (max_shown && (i == max_shown)) {
      result += " and " + to_string(donors.size() - max_shown) + " more";
      break;
    }
    string d = donors[i];
    // seq_id:low[-high](strand)
    if ((d.size() < 5) || (d[d.size() - 1] != ')') || (d[d.size() - 3] != '(')) { result += (i ? ", " : "") + d; continue; }
    const string strand = (d[d.size() - 2] == '-') ? "–" : "+";
    d = d.substr(0, d.size() - 3);
    const size_t colon = d.rfind(':');
    string seq_id = (colon == string::npos) ? "" : d.substr(0, colon);
    string coords = (colon == string::npos) ? d : d.substr(colon + 1);
    coords = substitute(coords, "-", "–");
    if (i) result += ", ";
    if (!seq_id.empty() && (!item.entry_exists(SEQ_ID) || (seq_id != item[SEQ_ID]))) result += seq_id + ":";
    result += coords + " (" + strand + ")";
  }
  return result;
}

// The tooltip of a row marked as a possible gene conversion (POSSIBLE_DONORS).
string possible_donors_note(cDiffEntry& item)
{
  return "Possible gene conversion from " + possible_donors_list(item, 5);
}

// The line of a detailed evidence table that lists every possible donor.
static string possible_donors_detail_row(cDiffEntry& item, size_t total_cols)
{
  return tr("class=\"gene_conversion_candidate_table_row\"",
            td("colspan=\"" + to_string(total_cols) + "\"",
               "Possible gene conversion donors (coordinate and strand of every place in the reference that matches): "
               + possible_donors_list(item)));
}

string html_read_alignment_table_string(diff_entry_list_t& list_ref, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size()==0) return "";
  
  stringstream ss; //!< Main build object for function
  stringstream ssf; //!< Used for formatting strings
  
  ss << "<div id=\"read_alignment_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  
  // Evidence hyperlinks will be the first column if they exist
  bool link;
  if (list_ref.front().get() != 0 && (*list_ref.front()).entry_exists(_EVIDENCE_FILE_NAME)) {
    link = true;
  } else {
    link = false;
  }

  //Determine Number of Columns in Table
  size_t total_cols = link ? 13 : 12;

  //Create Column Titles
  //seq_id/position/change/freq/range/score/cov/annotation/genes/product
  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) +
                "\" align=\"left\" class=\"read_alignment_header_row\"", title)) << endl;
    ss << "<tr>" << endl;
  }

  if (link) {
    ss << th("&nbsp;") << endl;
  }
  ss << th("seq&nbsp;id") << endl;
  ss << th("colspan=\"2\"", "position") << endl;
  ss << th("ref")        << endl <<
        th("new")        << endl <<
        th("freq")       << endl <<
        th("range")      << endl <<
        th("score&nbsp;(cons/poly)")      << endl <<
        th("reads")      << endl <<
        th("annotation") << endl <<
        th("genes")      << endl;

  ss << th("width=\"100%\"", "product") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;

  ss << "<tbody class=\"list\">" << endl;
  
  //Loop through list_ref to build table rows
  for (diff_entry_list_t::iterator itr = list_ref.begin();
       itr != list_ref.end(); itr ++) {
    cDiffEntry& c = **itr;
    
    // From [prediction], not from testing [frequency] against 1: the entry reports its fitted
    // estimate, so a fixed call sits at 0.982 rather than 1 and a frequency test would shade
    // every consensus row green.
    bool is_polymorphism = (c[PREDICTION] == "polymorphism");
    
    string row_class = "normal_table_row";
    
    if (is_polymorphism) {
      row_class = "polymorphism_table_row";
    }
    string row_title;
    if (c.entry_exists(POSSIBLE_DONORS)) {
      if (!is_polymorphism) row_class = "gene_conversion_candidate_table_row";
      row_title = " title=\"" + possible_donors_note(c) + "\"";
    }
    
    // Start building a single table row
    ss << start_tr("class=\"" + row_class + "\"" + row_title);
    if (link) {
      ss << td(a(relative_link + c[_EVIDENCE_FILE_NAME], "*"));
    }

    string fisher_p_value;
    if (c.entry_exists("fisher_strand_p_value") &&
       (c["fisher_strand_p_value"] != "ND"))
    {
      ssf.str("");
      ssf.clear();
      ssf.precision(1);
      ssf << scientific << from_string<double>(c["fisher_strand_p_value"]);
      fisher_p_value = nonbreaking("&nbsp;(" + ssf.str() + ")");
      //Clear Formated String Stream
     }

    ss << td(ALIGN_CENTER, nonbreaking(c[SEQ_ID]));
    ss << td(ALIGN_RIGHT, html_coordinate(c, POSITION, commify(c[POSITION])));
    ss << td(ALIGN_RIGHT, c[INSERT_POSITION]);
    ss << td(ALIGN_CENTER, c[REF_BASE]);
    ss << td(ALIGN_CENTER, c[NEW_BASE]);
    
    ssf.str("");
    ssf.clear();
    ssf.width(4);
    ssf.precision(1);
    if (c.entry_exists(FREQUENCY))
      ssf << fixed << from_string<double>(c[FREQUENCY]) * 100 << "%" << endl; // "frequency" column
    ss << td(ALIGN_RIGHT, ssf.str());

    // "range" column: the confidence limits the frequency cutoffs are actually applied to.
    ss << td(ALIGN_RIGHT,
             Html_Mutation_Table_String::freq_range_to_string(c[FREQUENCY_LOWER], c[FREQUENCY_UPPER]));


    ssf.str("");
    ssf.clear();
    ssf.precision(1);
    
    if (c.entry_exists(SCORE)) {
      ssf << fixed << c[SCORE] << endl;
    } else if (c.entry_exists(CONSENSUS_SCORE) || c.entry_exists(POLYMORPHISM_SCORE)) {
      // Evidence written before the scores were merged: show whichever admitted the prediction.
      const char* legacy = (c[PREDICTION] == "consensus") ? CONSENSUS_SCORE : POLYMORPHISM_SCORE;
      if (c.entry_exists(legacy)) ssf << fixed << c[legacy] << endl;
      else                        ssf << "NA";
    } else {
      ssf << "NA";
    }
    
    
#ifdef SHOW_STRAND_QUALITY_BIAS

    if (is_polymorphism) {
      // display extra score data for polymorphisms...
      
//#define SHOW_STRAND_QUALITY_BIAS
      string log_fisher = "";
      string log_ks = "";
      
      if (c.entry_exists(FISHER_STRAND_P_VALUE) &&
          from_string<double>(c[FISHER_STRAND_P_VALUE]) > 0 )
        log_fisher = to_string(log(from_string<double>(c[FISHER_STRAND_P_VALUE])));
      
      if (c.entry_exists(KS_QUALITY_P_VALUE) &&
          from_string<double>(c[KS_QUALITY_P_VALUE]) > 0 )
        log_ks = to_string(log(from_string<double>(c[KS_QUALITY_P_VALUE]))/log(10));
      if (log_fisher != "") ssf << " " << log_fisher;
      if (log_ks != "") ssf << " " << log_ks;
      
      //Clear formated string stream
      ssf.str("");
      ssf.clear();
    }
#endif
    
    ss << td(ALIGN_CENTER, nonbreaking(ssf.str()));

    // Build "cov" column value
    vector<string> temp_cov = split(c[TOTAL_COV], "/");
    string top_cov = temp_cov[0];
    string bot_cov = temp_cov[1];
    string total_cov = to_string(from_string<uint32_t>(top_cov) +
                                 from_string<uint32_t>(bot_cov));
    ss << td(ALIGN_CENTER, total_cov);// "Cov" Column
    ss << td(ALIGN_CENTER, html_formatted_mutation_annotation(c)); //"Annotation" Column DON'T call nonbreaking on the whole thing
    ss << td(ALIGN_CENTER, i(nonbreaking(substitute(c[GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))));
    ss << td(ALIGN_LEFT, htmlize(substitute(c[GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)));
    ss << "</tr>" << endl;

    if (show_details)
    {
      
      if (c.entry_exists(POSSIBLE_DONORS)) ss << possible_donors_detail_row(c, total_cols);

      // Show information about the strands supporting the change
      
      if ( (c[MAJOR_BASE] == c[REF_BASE]) || (c[MINOR_BASE] == c[REF_BASE]) || (c[MINOR_BASE] == "N") ) {
      
      ss << tr("class=\"information_table_row\"",
               td("colspan=\"" + to_string(total_cols) + "\"",
                  "Reads supporting (aligned to +/- strand):&nbsp;&nbsp;" +
                  b("ref") + " base " + c[REF_BASE] + " (" + c[REF_COV] + ")" + ";&nbsp;&nbsp;" +
                  b("new") + " base " + c[NEW_BASE] + " (" + c[NEW_COV] + ")" + ";&nbsp;&nbsp;" +
                  b("total") + " (" + c[TOTAL_COV] + ")"));
        
      } else {
        
        ss << tr("class=\"information_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Reads supporting (aligned to +/- strand):&nbsp;&nbsp;" +
                    b("ref") + " base " + c[REF_BASE] + " (" + c[REF_COV] + ")" + ";&nbsp;&nbsp;" +
                    b("major") + " base " + c[MAJOR_BASE] + " (" + c[MAJOR_COV] + ")" + ";&nbsp;&nbsp;" +
                    b("minor") + " base " + c[MINOR_BASE] + " (" + c[MINOR_COV] + ")" + ";&nbsp;&nbsp;" +
                    b("total") + " (" + c[TOTAL_COV] + ")"));
        
      }
        
      /* Fisher Strand Test */
      if (c.entry_exists("fisher_strand_p_value"))
      {
        ssf.clear();
        ssf.str("");
        ssf.precision(2);
        ssf << scientific << from_string<float>(c["fisher_strand_p_value"]);
        string fisher_strand_p_value = ssf.str();

        ss << tr("class=\"information_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Fisher's exact test for biased strand distribution " +
                    i("p") + "-value = " +fisher_strand_p_value));
      } //end fisher_strand_p_value

      /* Kolmogorov-Smirnov Test */
      if (c.entry_exists("ks_quality_p_value")) {
        ssf.str("");
        ssf.clear();
        ssf.precision(2);
        ssf << scientific << (c.entry_exists(KS_QUALITY_P_VALUE) ?
          from_string<float>(c["ks_quality_p_value"]) :
          0);
        string ks_quality_p_value = ssf.str();

        ss << tr("class=\"information_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    " Kolmogorov-Smirnov test that lower quality scores support variant " +
                    i("p") + "-value = " +ks_quality_p_value));
      } //end ks_quality_p_value
      
      /* Reject Reasons */
      vector<string> reject_reasons = c.get_reject_reasons();
      for (vector<string>::iterator itr = reject_reasons.begin(); itr != reject_reasons.end(); itr ++)
      {
        string& reject = (*itr);
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + decode_reject_reason(reject)));
      }
      
      vector<string> consensus_reject_reasons = c.get_reject_reasons(CONSENSUS_REJECT);
      for (vector<string>::iterator itr = consensus_reject_reasons.begin(); itr != consensus_reject_reasons.end(); itr ++)
      {
        string& reject = (*itr);
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected as consensus: " + decode_reject_reason(reject)));
      }
      
      vector<string> polymorphism_reject_reasons = c.get_reject_reasons(POLYMORPHISM_REJECT);
      for (vector<string>::iterator itr = polymorphism_reject_reasons.begin(); itr != polymorphism_reject_reasons.end(); itr ++)
      {
        string& reject = (*itr);
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected as polymorphism: " + decode_reject_reason(reject)));
      }
      
      /* User Defined Evidence */
      if (c.entry_exists(USER_DEFINED))
      {
        ss << tr("class=\"user_defined_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "User defined evidence"));
      }
    } // end show_details
  } // end list_ref loop

  ss << "</tbody>" << endl;
  ss << "</table>" << endl;
  ss << "</div>" << endl;
  return ss.str();
}

string html_missing_coverage_table_string(diff_entry_list_t& list_ref, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size()==0) return "";

  stringstream ss; //!< Main Build Object in Function
  
  ss << endl;
  ss << "<div id=\"missing_coverage_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  
  bool coverage_plots = list_ref.front()->entry_exists(_EVIDENCE_FILE_NAME);
    
  bool link = ( list_ref.front()->entry_exists(_SIDE_1_EVIDENCE_FILE_NAME) &&
                list_ref.front()->entry_exists(_SIDE_2_EVIDENCE_FILE_NAME) );
  
  size_t total_cols = link ? 11 : 8;

  ss << "<thead>" << endl;
  if (title != "") {
    ss << "<tr>" << th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"missing_coverage_header_row\"", title) << "</tr>" << endl;
  }

  ss << "<tr>";

  if (link)
  {
    ss << th("&nbsp;") <<  th("&nbsp;");
    if (coverage_plots)
    {
      ss << th("&nbsp;");
    }
  }

  ss << th("seq&nbsp;id") << endl <<
        th("start")       << endl <<
        th("end")         << endl <<
        th("size")        << endl <<
        th("&larr;reads")   << endl <<
        th("reads&rarr;")   << endl <<
        th("gene")        << endl;

  ss << th("width=\"100%\"", "description") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << "<tbody class=\"list\">" << endl;

  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr ++)
  {
    cDiffEntry& c =  **itr;

    if (c.entry_exists(POSSIBLE_DONORS))
      ss << "<tr class=\"gene_conversion_candidate_table_row\" title=\"" << possible_donors_note(c) << "\">" << endl;
    else
      ss << "<tr>" << endl;
    if (link)
    {
      ss << td(a(relative_link + c[_SIDE_1_EVIDENCE_FILE_NAME], "*")) << endl;
      ss << td(a(relative_link + c[_SIDE_2_EVIDENCE_FILE_NAME], "*")) << endl;
      
      if (coverage_plots)
        ss << td(a(relative_link + c[_EVIDENCE_FILE_NAME], "&divide;")) << endl;
    }

    string start = html_coordinate(c, START, c[START]);
    if (from_string<uint32_t>(c[START_RANGE]) > 0)
    {
      start += nonbreaking("–" +
        to_string(from_string<uint32_t>(c[START]) +
                  from_string<uint32_t>(c[START_RANGE])));
    }
    string end = html_coordinate(c, END, c[END]);
    if (from_string<uint32_t>(c[END_RANGE]) > 0)
    {
       end += nonbreaking("–" +
         to_string(from_string<uint32_t>(c[END]) -
                   from_string<uint32_t>(c[END_RANGE])));
    }

    string size = to_string(from_string<uint32_t>(c[END]) - from_string<uint32_t>(c[START]) + 1);
      
    if (
        (from_string<uint32_t>(c[END_RANGE]) > 0)
        || (from_string<uint32_t>(c[START_RANGE]) > 0)
        )
    {
     
      uint32_t size_value =
      from_string<uint32_t>(c[END]) -
      from_string<uint32_t>(c[START]) + 1 -
      from_string<uint32_t>(c[END_RANGE]) -
      from_string<uint32_t>(c[START_RANGE]);
     
      size = to_string(size_value) + "–" + size;
    }
     
    ss << td(nonbreaking(c[SEQ_ID])) << endl;
    ss << td(ALIGN_RIGHT, start) << endl;
    ss << td(ALIGN_RIGHT, end) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(size)) << endl;
    ss << td(ALIGN_CENTER, nonbreaking(c[LEFT_OUTSIDE_COV] + " [" + c[LEFT_INSIDE_COV] + "]")) <<endl;
    ss << td(ALIGN_CENTER, nonbreaking( "[" + c[RIGHT_INSIDE_COV] + "] " + c[RIGHT_OUTSIDE_COV])) << endl;
    ss << td(ALIGN_CENTER, i(nonbreaking(substitute(c[GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)))) << endl;
    ss << td(ALIGN_LEFT, htmlize(substitute(c[GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
    ss << "</tr>" << endl;

    if (show_details && c.entry_exists(POSSIBLE_DONORS)) ss << possible_donors_detail_row(c, total_cols);

    if (show_details && c.entry_exists(REJECT))
    {
      vector<string> reject_reasons = c.get_reject_reasons();
      for (vector<string>::iterator itr = reject_reasons.begin(); itr != reject_reasons.end(); itr ++)
      {
        string& reject = (*itr);
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + decode_reject_reason(reject)));
      }
    }
  }
  ss << "</tbody>" << endl;
  ss << "</table>" << endl;
  ss << "</div>" << endl;
  return ss.str();
}
  
// helper function

string string_to_fixed_digit_string(string s, uint32_t precision = 2)
{
  if (s == "NA")
    return "NA";
  double value = from_string<double>(s);
  stringstream ss;
  ss << fixed << setprecision(precision) << value;
  return ss.str();
}
  
string html_new_junction_table_string(diff_entry_list_t& list_ref, const Settings& settings, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size()==0) return "";

  
  stringstream ss; //!<< Main Build Object for Function
  cDiffEntry& test_item = *list_ref.front();

  bool link = (test_item.entry_exists(_SIDE_1_EVIDENCE_FILE_NAME) &&
               test_item.entry_exists(_SIDE_2_EVIDENCE_FILE_NAME) &&
               test_item.entry_exists(_NEW_JUNCTION_EVIDENCE_FILE_NAME));

  ss << "<div id=\"new_junction_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  size_t total_cols = link ? 13 : 11; //@ded 12/10 instead of 11/9 for frequency addition, +1 more for its range. SNPS set up to only do so if frequency is != 1 should this be done here as well?
  
  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"new_junction_header_row\"", title)) << endl;
  }
// #
// #   #####################
// #   #### HEADER LINE ####
// #   #####################
  ss << "<!-- Header Lines for New Junction -->" << endl;
  ss << "<tr>" << endl;

  if (link) {
    ss << th("colspan=\"2\"", "&nbsp;") << endl;
  }

  ss << th("seq&nbsp;id") << endl <<
        th("position")    << endl <<
        th("reads&nbsp;(cov)") << endl <<
        th("reads&nbsp;(cov)") << endl <<
        th("score")       << endl <<
        th("skew")        << endl <<
        th("freq")        << endl <<//@ded frequency added as 9th column.
        th("range")       << endl <<
        th("annotation")  << endl <<
        th("gene")        << endl;

  ss << th("width=\"100%\"","product") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << endl;
  ss << "<tbody class=\"list\">" << endl;
// #
// #   ####################
// #   #### ITEM LINES ####
// #   ####################
  ss << "<!-- Item Lines for New Junction -->" << endl;
// #
// #   ## the rows in this table are linked (same background color for every two)
  uint32_t row_bg_color_index = 0;
  
  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr ++)
  {
    cDiffEntry& c = **itr;
// #     ##############
// #     ### Side 1 ###
// #     ##############
    ss << "<!-- Side 1 Item Lines for New Junction -->" << endl;

    if (itr != list_ref.begin()) {
      ss << tr("class=\"new_junction_entry_sep\"", td("colspan=\"" + to_string(total_cols) + "\"", "")) << endl;
    }

    string key = "side_1";
    string annotate_key = "junction_" + c[key + "_annotate_key"];
    ss << start_tr("class=\"mutation_table_row_" + to_string(row_bg_color_index) + "\"") << endl;

     if (link) {
      ss << td("rowspan=\"2\"",
              a(relative_link + c[_NEW_JUNCTION_EVIDENCE_FILE_NAME], "*" )) << endl;
     }

     { // Begin hiding data for side 1

      if (link) {
        ss << td("rowspan=\"1\"",
                a(relative_link + c[_SIDE_1_EVIDENCE_FILE_NAME], "?")) << endl;
      }
      ss << td("rowspan=\"1\" class=\"" + annotate_key + "\"",
            nonbreaking(c[key + "_seq_id"])) << endl;
       
      if (from_string<int32_t>(c[key + "_strand"]) == 1) {
        ss << td("align=\"center\" class=\"" + annotate_key +"\"",
                html_coordinate(c, key + "_position", c[key + "_position"]) + "&nbsp;=");
      } else {
        ss << td("align=\"center\" class=\"" + annotate_key +"\"",
                "=&nbsp;" + html_coordinate(c, key + "_position", c[key + "_position"]));
      }
      
      ss << td("align=\"center\" class=\"" + annotate_key +"\"",
                c[key + "_read_count"] + " (" + string_to_fixed_digit_string(c[key + "_coverage"], 3) + ")" );
            
      //no longer print overlap
      //ss << td("rowspan=\"2\" align=\"center\"", c["overlap"]) << endl;
       
       // Show unique read sequence now!
      string unique_read_sequence_string;
      if (c.entry_exists("unique_read_sequence")) {
        unique_read_sequence_string = "<br>";
        if (show_details || (c["unique_read_sequence"].size() <= settings.max_nucleotides_to_show_in_tables)) {
          unique_read_sequence_string += "+" + c["unique_read_sequence"];
        } else {
          unique_read_sequence_string += "+" + to_string<uint32_t>(c["unique_read_sequence"].size()) + " bp";
        }
      }
      ss << td("rowspan=\"2\" align=\"center\"",
               c["new_junction_read_count"] + " (" + string_to_fixed_digit_string(c["new_junction_coverage"], 3) + ")" +
               unique_read_sequence_string  ) << endl;
      ss << td("rowspan=\"2\" align=\"center\"",
               c["pos_hash_score"] + "/" +  c["max_pos_hash_score"]) << endl;
      ss << td("rowspan=\"2\" align=\"center\"",
              c["neg_log10_pos_hash_p_value"]) << endl;

      ss << td("rowspan=\"2\" align=\"center\"", Html_Mutation_Table_String::freq_to_string(c[FREQUENCY])) << endl;
      // "range" column: the confidence limits the frequency cutoffs are actually applied to.
      ss << td("rowspan=\"2\" align=\"center\"",
               Html_Mutation_Table_String::freq_range_to_string(c[FREQUENCY_LOWER], c[FREQUENCY_UPPER])) << endl;


               //" (" + c["max_left"] + "/" + c["max_right"] + ")") << endl;
      ss << td("align=\"center\" class=\"" + annotate_key + "\"", 
              nonbreaking(substitute(c[key + "_" + GENE_POSITION], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
      ss << td("align=\"center\" class=\"" + annotate_key + "\"",
              i(nonbreaking(substitute(c[key + "_" + GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)))) << endl;
      ss << td("class=\"" + annotate_key + "\"",
              htmlize(substitute(c[key + "_" + GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
    } // End hiding data for side 1
    ss << end_tr() << endl;


// #     ##############
// #     ### Side 2 ###
// #     ##############
    ss << "<!-- Side 2 Item Lines for New Junction -->" << endl;
    key = "side_2";
    annotate_key = "junction_" + c[key + "_annotate_key"];
    ss << start_tr("class=\"mutation_table_row_" +
                  to_string(row_bg_color_index) + "\"") << endl;

    { //Begin hiding data for side 2
      if (link) {
        ss << td("rowspan=\"1\"",
                a(relative_link +  c[_SIDE_2_EVIDENCE_FILE_NAME], "?"));
      }
      ss << td("rowspan=\"1\" class=\"" + annotate_key + "\"",
              nonbreaking(c[key + "_seq_id"])) << endl;

      if (from_string<int32_t>(c[key + "_strand"]) == 1) {
        ss << td("align=\"center\" class=\"" + annotate_key +"\"",
                html_coordinate(c, key + "_position", c[key + "_position"]) + "&nbsp;=") << endl;
      } else {
        ss << td("align=\"center\" class=\"" + annotate_key +"\"",
                "=&nbsp;" + html_coordinate(c, key + "_position", c[key + "_position"])) << endl;
      }
      
      ss << td("align=\"center\" class=\"" + annotate_key +"\"",
               c[key + "_read_count"] + " (" + string_to_fixed_digit_string(c[key + "_coverage"], 3) + ")" );
      
      ss << td("align=\"center\" class=\"" + annotate_key + "\"",
              nonbreaking(substitute(c[key + "_" + GENE_POSITION], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
      ss << td("align=\"center\" class=\"" + annotate_key + "\"",
              i(nonbreaking(substitute(c[key + "_" + GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)))) << endl;
      ss << td("class=\"" + annotate_key + "\"",
              htmlize(substitute(c[key + "_" + GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
    } //end hiding data for side 2
    
  ss << end_tr() << endl;

  /* Extra debug output
  if (show_details) {
    ss << tr(   td("colspan=\"" + to_string(total_cols) + "\"",
                "Side 1 Continuation (from left to right): " + c["side_1_continuation"] + "&nbsp;&nbsp;Side 2 Continuation (from right to left): " + c["side_2_continuation"] )) << endl;
  }
  */
    
  if (show_details) {
    
    /* Reject Reasons */
    if (c.entry_exists("reject")) {
      cGenomeDiff gd;

      vector<string> reject_reasons = c.get_reject_reasons();
      
      for (vector<string>::iterator itr = reject_reasons.begin();
           itr != reject_reasons.end(); itr++) {
        string& reject(*itr);
      
        ss << tr("class=\"reject_table_row\"",
                td("colspan=\"" + to_string(total_cols) + "\"",
                  "Rejected: " + decode_reject_reason(reject))) << endl;
      }
    }

    /* User Defined Evidence */
    if (c.entry_exists(USER_DEFINED))
    {
      ss << tr("class=\"user_defined_table_row\"",
               td("colspan=\"" + to_string(total_cols) + "\"",
                  "User defined evidence"));
    }
  }
    

    
  row_bg_color_index = (row_bg_color_index+1) % 2;//(row_bg_color_index) % 2;

  }// End list_ref Loop
  ss << "</tbody>" << endl;
  ss << "</table>" << endl;
  ss << "</div>" << endl;

  return ss.str();
}

// Modeled on html_new_junction_table_string. Each DP entry produces two rows
// (side 1 and side 2), like a JC entry. Read-pair counts and a discordance
// p-value stand in for the junction read counts and pos-hash p-value.
// Two-column "gate / value" table for summary.html. Each row names a cutoff, what it is derived from,
// and whether it is active -- the goal is that a user can tell WHY a run kept the DP items it did
// without re-reading the source or the stderr log.
string html_discordant_pair_gates_string(const Settings& settings, Summary& summary)
{
  const DiscordantPairSummary& d = summary.discordant_pair;
  // Nothing was fit (DP not run, or it bailed before the background step).
  if (d.candidate_junctions == 0 && d.items_tested == 0) return "";

  stringstream ss;
  ss << "<p>" << endl;
  ss << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  ss << tr(th("colspan=\"3\" align=\"left\" class=\"discordant_pair_header_row\"",
              "Discordant pair (DP) evidence gates")) << endl;
  ss << tr(th("gate") + th("value") + th("width=\"100%\"", "basis")) << endl;

  // Library shape: what every DP test is ultimately derived from.
  ss << tr(td("paired-mapping distance")
           + td(to_string(d.pair_distance_median, 0, false) + " median, "
                + to_string(d.pair_distance_mad, 0, false) + " MAD, "
                + to_string(d.pair_distance_cutoff, 0, false) + " cutoff"
                + (d.pair_orientation.empty() ? "" : ", " + d.pair_orientation))
           + td("read length " + to_string(d.read_length_avg, 0, false)
                + (d.pair_distance_median < 2.0 * d.read_length_avg
                   ? " &mdash; fragments are shorter than two reads, so most pairs have no gap for a breakpoint to fall in"
                   : ""))) << endl;

  // What a count IS, when the pairs are synthetic. Without this row every number in the DP tables
  // reads as a count of pairs, and for long reads none of them is except discordant_count.
  if (settings.have_long_read_pairs()) {
    ss << tr(td("counting unit")
             + td("source long reads")
             + td("the synthetic pairs cut from one long read are one molecule, not independent observations"
                  " &mdash; a single chimeric read would otherwise pass the minimum below by itself. Shared pairs,"
                  " distinct bridging support, concordant and unpaired counts and the expected crossing are all per"
                  " source read; only the raw <i>discordant_count</i> is still in pairs")) << endl;
  }

  // Gate 1: minimum shared pairs, derived from the background fit.
  string bg = (d.background_mean > 0.0)
    ? ((d.background_size > 0.0)
        ? ("negative binomial mean " + to_string(d.background_mean, 4, true) + ", size " + to_string(d.background_size, 3, false))
        : ("Poisson mean " + to_string(d.background_mean, 4, true)))
    : string("not fit");
  ss << tr(td("minimum shared read pairs")
           + td(to_string(d.minimum_pairs_used)
                + (d.minimum_pairs_used > d.minimum_pairs_option
                   ? (" (raised from " + to_string(d.minimum_pairs_option) + ")") : ""))
           + td("spurious-pair background fit to " + to_string(d.candidate_junctions)
                + " candidate junctions: " + bg
                + "; E-value cutoff " + to_string(d.background_e_value_cutoff, 3, false))) << endl;

  // Gate 1b: the insert-size tail, the null for deletion-type items in the library's orientation.
  if (d.insert_tail_pairs > 0) {
    ss << tr(td("insert-size tail")
             + td(to_string(d.insert_tail_pairs) + " pairs")
             + td("pairs in the library orientation that are discordant only because the fragment is longer than the"
                  " cutoff; uniformly placed, they would form " + to_string(d.insert_tail_expected_3, 3, true)
                  + " chance clusters of &ge; 3 pairs and " + to_string(d.insert_tail_expected_4, 3, true)
                  + " of &ge; 4. A deletion-type item is tested against the clusters expected at its own fragment size"
                  " with the E-value cutoff above")) << endl;
  }

  // Gate 2: the local frequency test -- the operative accept/reject rule.
  ss << tr(td("local frequency")
           + td(d.frequency_cutoff > 0.0
                ? ("&ge; " + Html_Mutation_Table_String::freq_to_string(to_string(d.frequency_cutoff, 4, false)))
                : string("OFF"))
           + td("exact lower confidence bound on discordant / (discordant + concordant) pairs spanning "
                "the breakpoint; tracks the prediction mode")) << endl;

  // Gate 3: the skew test and its power gate.
  ss << tr(td("concordant pair skew")
           + td(d.skew_cutoff > 0.0
                ? (to_string(d.skew_cutoff, 1, false) + (d.skew_in_force ? "" : " (not applied)"))
                : string("OFF"))
           + td("expected concordant pairs spanning a normal position: "
                + to_string(d.expected_concordant_crossing, 1, false)
                + (d.crossing_reference_seq_id.empty() ? "" : " in " + d.crossing_reference_seq_id)
                + (d.minimum_crossing > 0.0
                   ? (d.skew_in_force
                        ? (" &ge; " + to_string(d.minimum_crossing, 1, false) + ", so the test can discriminate")
                        : (" &lt; " + to_string(d.minimum_crossing, 1, false)
                           + ", too few for the test to reject on merit &mdash; reported only"))
                   : string())
                + "; null = " + (d.crossing_use_empirical
                                 ? ("empirical over " + to_string(d.crossing_normal_positions) + " positions")
                                 : string("negative binomial fit")))) << endl;

  // Outcome.
  string tally = to_string(d.items_accepted) + " accepted";
  if (d.items_rejected_frequency) tally += ", " + to_string(d.items_rejected_frequency) + " rejected (frequency)";
  if (d.items_rejected_skew)      tally += ", " + to_string(d.items_rejected_skew) + " rejected (skew)";
  if (d.items_rejected_support)   tally += ", " + to_string(d.items_rejected_support) + " rejected (too few bridging pairs"
                                         + (d.items_rejected_insert_tail
                                            ? (", " + to_string(d.items_rejected_insert_tail) + " explained by the insert-size tail")
                                            : string()) + ")";
  if (d.items_ignored_circular)   tally += ", " + to_string(d.items_ignored_circular) + " circular-origin artifact";
  if (d.items_dropped_unsupported)
    tally += ", " + to_string(d.items_dropped_unsupported)
           + " dropped with no read pair bridging the placed breakpoints";
  if (d.items_merged_duplicate)
    tally += ", " + to_string(d.items_merged_duplicate)
           + " folded into another candidate placed at the same breakpoint";
  ss << tr(td("outcome")
           + td(to_string(d.items_tested + d.items_dropped_unsupported + d.items_merged_duplicate) + " examined")
           + td(tally)) << endl;

  ss << "</table>" << endl;
  return ss.str();
}

// The PD counterpart of the DP gates table. It matters more here than for DP, because PD's decisive
// threshold is not a number anyone typed: it is an e-value against a null fitted to this run's own
// candidate regions. Without this table there is nowhere a user could see what that null was.
string html_pair_distance_gates_string(const Settings& settings, Summary& summary)
{
  const PairDistanceSummary& d = summary.pair_distance;
  if (!settings.predict_pair_distance) return "";
  if ((d.regions_seeded == 0) && (d.items_tested == 0)) return "";

  stringstream ss;
  ss << "<p>" << endl;
  ss << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  ss << tr(th("colspan=\"3\" align=\"left\" class=\"pair_distance_header_row\"",
              "Pair distance (PD) evidence gates")) << endl;
  ss << tr(th("gate") + th("value") + th("width=\"100%\"", "basis")) << endl;

  // Library shape. The mean covering gap is the load-bearing number: it is the correlation length of
  // the seed statistic, so it sets how many independent chances to seed the reference offers. The
  // short-fragment warning is the same one the DP table carries, and it is the geometry that made an
  // earlier version of this correction silently evaluate to nothing at all.
  ss << tr(td("paired-mapping distance")
           + td(to_string(d.pair_distance_median, 0, false) + " median"
                + (d.pair_orientation.empty() ? "" : ", " + d.pair_orientation))
           + td("read length " + to_string(d.read_length_avg, 0, false)
                + (d.pair_distance_median < 2.0 * d.read_length_avg
                   ? " &mdash; fragments are shorter than two reads, so only the minority of pairs with a gap can carry PD evidence"
                   : ""))) << endl;

  if (settings.have_long_read_pairs()) {
    int32_t floor_shift = pd_minimum_shift(settings, d.pair_distance_median);
    ss << tr(td("counting unit")
             + td("source long reads")
             + td("sibling pairs cut from one long read share its indel noise, so each source read gives ONE"
                  " observation per column (the mean quantile of its covering pairs). The seed, the score, the"
                  " shifted / normal / distinct counts and the size range are all per source read"
                  + (floor_shift > 0
                     ? ("; the seed tests for a shift beyond the minimum of " + to_string(floor_shift)
                        + " bases rather than beyond zero, so small regional shifts cannot seed")
                     : string("")))) << endl;
  }

  ss << tr(td("effective tests")
           + td(to_string(d.n_effective_tests, 0, false))
           + td("reference length / mean covering gap ("
                + to_string(d.mean_covering_gap, 0, false)
                + " bases), which is the distance over which the set of pairs covering a position turns over")) << endl;

  // How much the chosen-placement filter actually costs on THIS library. The argument that refusing
  // those pairs is free rests on this being a small fraction, so it is stated rather than assumed.
  if (d.pairs_considered) {
    ss << tr(td("chosen placements refused")
             + td(to_string(100.0 * static_cast<double>(d.pairs_ambiguous_placement)
                            / static_cast<double>(d.pairs_considered), 2, false) + "%")
             + td(to_string(d.pairs_ambiguous_placement) + " of " + to_string(d.pairs_considered)
                  + " pairs had at least one mate with more than one placement when the pair was"
                  " classified, so their distance was selected rather than measured &mdash; a choice"
                  " made once per locus, which makes the error coherent across every pair there"
                  " rather than averaging out")) << endl;
  }

  // The seed is deliberately loose; say so, so nobody reads it as the acceptance threshold.
  ss << tr(td("candidate seed")
           + td("|z| &ge; " + to_string(d.seed_z_used, 2, false))
           + td(to_string(d.regions_seeded) + " regions seeded &mdash; a sensitivity filter only, set low"
                " so that these regions are almost all noise and can serve as the null the score below"
                " is measured against")) << endl;

  if (d.region_tail_fit_ok) {
    ss << tr(td("seed null tail")
             + td("&sigma; = " + to_string(d.region_tail_sigma, 2, false))
             + td("fitted to the number of independent regions over |z| = "
                  + to_string(d.region_tail_fit_lo, 2, false) + " to "
                  + to_string(d.region_tail_fit_hi, 2, false)
                  + "; the interquartile spread of z reads "
                  + to_string(d.z_iqr_inflation, 2, false)
                  + "x, which describes the bulk and not the tail")) << endl;
  }

  ss << tr(td("score cutoff")
           + td(d.score_cutoff > 0.0 ? to_string(d.score_cutoff, 1, false) : string("OFF"))
           + td(string("&minus;log10 of the expected number of PD regions in this reference reaching this"
                " seed |z| by chance, read off the region counts measured above; a score of 0 means one"
                " such region is expected per genome. This is the test that decides a call &mdash; every"
                " other gate is a local sanity check."))) << endl;

  if (d.items_censoring_corrected > 0) {
    ss << tr(td("repeat censoring")
             + td(to_string(d.items_censoring_corrected) + " corrected")
             + td(string("candidates next to a repeat, where pairs with a mate inside it cannot be placed uniquely."
                  " Those are the long fragments, so the pairs that remain look shorter; these candidates were"
                  " scored, sized and counted against the distance distribution of the pairs that could have been"
                  " placed there (censoring_corrected_z_score)"))) << endl;
  }

  string tally = to_string(d.items_accepted) + " accepted";
  if (d.items_rejected_score) tally += ", " + to_string(d.items_rejected_score) + " rejected (score)";
  if (d.items_rejected_other) tally += ", " + to_string(d.items_rejected_other) + " rejected (other gates)";
  if (d.items_dropped_score)
    tally += ", " + to_string(d.items_dropped_score)
           + " dropped as expected by chance somewhere in this genome";
  ss << tr(td("outcome")
           + td(to_string(d.items_tested) + " examined")
           + td(tally)) << endl;

  ss << "</table>" << endl;
  return ss.str();
}

/* The SC counterpart of the DP/PD/MP gates tables.
 *
 * SC needs one more than they do. Its null is fitted to the run, so the same command line gives
 * wildly different SC counts on different libraries -- across 29 clones of one LTEE population the
 * accepted count ranged from 5 to 1708 with no visible reason. The reason is almost always the
 * strand-purity row below: an end-of-read artifact (dark-cycle poly-G, adapter read-through) is
 * always the read's 3' end, so for a given clip direction it comes from exactly one strand. A run
 * whose clip population is mostly strand-pure is a run whose SC evidence is mostly artifact, and
 * that is not otherwise visible anywhere in the report.
 *
 * The outcome tally is counted from the genome diff rather than carried in the summary, because
 * add_sc_evidence() runs against a const Summary and this cannot then drift from what the tables
 * on the other pages actually show.
 */
string html_soft_clipping_gates_string(const Settings& settings, Summary& summary, cGenomeDiff& gd)
{
  const SoftClippingSummary& d = summary.soft_clipping;
  if (!settings.predict_soft_clipping) return "";
  if ((d.total_clipped_read_ends == 0) && (d.total_spanning_read_bases == 0)) return "";

  uint32_t accepted = 0, rejected_score = 0, rejected_strand = 0,
           rejected_low_complexity = 0, rejected_other = 0;
  // get_list, not show_list: the point of this tally is to say how many were rejected, and
  // show_list has already dropped the rejected ones.
  diff_entry_list_t sc_list = gd.get_list(make_vector<gd_entry_type>(SC));
  for (diff_entry_list_t::iterator it = sc_list.begin(); it != sc_list.end(); it++) {
    cDiffEntry& e = **it;
    if (!e.entry_exists(REJECT)) { accepted++; continue; }
    vector<string> reasons = e.get_reject_reasons();
    bool score = false, strand = false, low_complexity = false, other = false;
    for (vector<string>::const_iterator r = reasons.begin(); r != reasons.end(); r++) {
      if      (*r == "SCORE_CUTOFF")        score = true;
      else if (*r == "FISHER_STRAND")       strand = true;
      else if (*r == "LOW_COMPLEXITY_TAIL") low_complexity = true;
      else                                  other = true;
    }
    // An item can fail several gates at once; count it under the most specific one so the
    // columns add up to the number of rejected items.
    if      (strand)         rejected_strand++;
    else if (low_complexity) rejected_low_complexity++;
    else if (score)          rejected_score++;
    else if (other)          rejected_other++;
  }

  stringstream ss;
  ss << "<p>" << endl;
  ss << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  ss << tr(th("colspan=\"3\" align=\"left\" class=\"soft_clipping_header_row\"",
              "Soft clipping (SC) evidence gates")) << endl;
  ss << tr(th("gate") + th("value") + th("width=\"100%\"", "basis")) << endl;

  ss << tr(td("clipped bases required")
           + td(to_string(settings.soft_clipping_minimum_bases) + " bases")
           + td("also how much aligned reference a read must have on BOTH sides of a position to"
                " count as reading through it")) << endl;

  {
    string basis = "agreeing clip events over read opportunities, measured across the whole"
                   " reference rather than assumed";
    ss << tr(td("clipping background")
             + td(to_string(100.0 * d.soft_clipping_null_rate, 4, false) + "%")
             + td(basis)) << endl;
  }

  {
    string basis = "Pearson &phi; = " + to_string(d.soft_clipping_pearson_phi, 2, false)
                 + " over " + to_string(d.soft_clipping_tested_positions) + " (position, direction)"
                 + " pairs (mean " + to_string(d.soft_clipping_mean_tested_reads, 0, false)
                 + " reads), " + to_string(d.soft_clipping_trimmed_positions)
                 + " trimmed at a clipped fraction of "
                 + to_string(settings.soft_clipping_dispersion_trim_frequency, 2, false)
                 + " or above so that real breakpoints cannot define their own background";
    ss << tr(td("background unevenness")
             + td(d.soft_clipping_dispersion > 0.0
                    ? "&rho; = " + to_string(d.soft_clipping_dispersion, 5, false)
                    : string("none (binomial)"))
             + td(basis)) << endl;
  }

  // The row that explains an artifact-dominated run.
  if (d.total_agreeing_clipped_read_ends > 0) {
    double pure_fraction = static_cast<double>(d.total_strand_pure_agreeing_clipped_read_ends)
                         / static_cast<double>(d.total_agreeing_clipped_read_ends);
    ss << tr(td("one-strand clip events")
             + td(to_string(100.0 * pure_fraction, 1, false) + "%")
             + td(to_string(d.total_strand_pure_agreeing_clipped_read_ends) + " of "
                  + to_string(d.total_agreeing_clipped_read_ends) + " agreeing clip events sit at"
                  " positions that saw only one read strand. Reads clipped at a real breakpoint"
                  " come from both strands; an end-of-read artifact (dark-cycle poly-G, adapter"
                  " read-through) can only come from one. A high value here means most of this"
                  " run's clipping is artifact &mdash; the strand gate below is what removes it.")) << endl;
  }

  ss << tr(td("strand gate")
           + td(settings.soft_clipping_fisher_strand_p_value_cutoff > 0.0
                  ? "p &ge; " + to_string(settings.soft_clipping_fisher_strand_p_value_cutoff, 3, false)
                  : string("OFF"))
           + td("Fisher's exact test of the clipped reads' strand split against the strand split"
                " of the reads that read through the same position, so a genuinely strand-skewed"
                " pileup is not mistaken for a strand-skewed clip")) << endl;

  ss << tr(td("clipped tail complexity")
           + td(settings.soft_clipping_maximum_tail_homopolymer_fraction > 0.0
                  ? "run &lt; " + to_string(settings.soft_clipping_maximum_tail_homopolymer_fraction, 3, false)
                    + ", one base &lt; " + to_string(settings.soft_clipping_maximum_tail_base_fraction, 2, false)
                  : string("OFF"))
           + td("as fractions of the compared clipped bases. Homopolymer tails agree with each"
                " other perfectly, so the consensus test cannot see them.")) << endl;

  ss << tr(td("score cutoff")
           + td(settings.soft_clipping_log10_e_value_cutoff > 0.0
                  ? to_string(settings.soft_clipping_log10_e_value_cutoff, 1, false)
                  : string("OFF"))
           + td("&minus;log10 of the expected number of positions in this reference where this many"
                " reads would be clipped with the same tail by chance, given the background rate"
                " and its unevenness")) << endl;

  {
    string tally = to_string(accepted) + " accepted";
    if (rejected_strand) tally += ", " + to_string(rejected_strand) + " rejected (strand)";
    if (rejected_low_complexity)
      tally += ", " + to_string(rejected_low_complexity) + " rejected (clipped tail complexity)";
    if (rejected_score) tally += ", " + to_string(rejected_score) + " rejected (score)";
    if (rejected_other) tally += ", " + to_string(rejected_other) + " rejected (other gates)";
    ss << tr(td("outcome")
             + td(to_string(sc_list.size()) + " reported")
             + td(tally)) << endl;
  }

  ss << "</table>" << endl;
  return ss.str();
}

string html_missing_pair_gates_string(const Settings& settings, Summary& summary)
{
  const MissingPairSummary& d = summary.missing_pair;
  if (!settings.predict_missing_pairs) return "";
  if ((d.regions_seeded == 0) && (d.items_tested == 0)) return "";

  stringstream ss;
  ss << "<p>" << endl;
  ss << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  ss << tr(th("colspan=\"3\" align=\"left\" class=\"missing_pair_header_row\"",
              "Missing pair (MP) evidence gates")) << endl;
  ss << tr(th("gate") + th("value") + th("width=\"100%\"", "basis")) << endl;

  ss << tr(td("counting window")
           + td(to_string(d.window_width, 0, false) + " bases")
           + td("one median fragment length &mdash; beyond that a read has no mate that could have"
                " reached the breakpoint, so it says nothing about it either way")) << endl;

  // MP is the one pair-based type that does NOT count source reads throughout, so say exactly where
  // it does -- an MP item otherwise looks like it mixes units by accident.
  if (settings.have_long_read_pairs()) {
    ss << tr(td("counting unit")
             + td("pieces; source reads for <i>distinct</i>")
             + td("unpaired, spanning, total and window counts, the score and the background below are in the pieces"
                  " long reads were split into &mdash; that background is fitted to this run in pieces, over-dispersion"
                  " included, so it already accounts for several pieces coming from one read. The distinct count is of"
                  " source long reads, and the frequency range is taken at that effective sample size")) << endl;
  }

  // Mates that never aligned because they are sequencing artifacts, not missing DNA: set aside before
  // anything below is counted (resolve_alignments.cpp, unaligned_mate_is_sequencing_artifact).
  if ((settings.missing_pair_maximum_mate_base_fraction > 0) || (settings.missing_pair_maximum_mate_run_fraction > 0)) {
    ss << tr(td("artifact mates set aside")
             + td(to_string(summary.alignment_resolution.artifact_unaligned_mates))
             + td("never-aligned mates whose most common base is at least "
                  + to_string(settings.missing_pair_maximum_mate_base_fraction, 2, false)
                  + " of the read, or with at least "
                  + to_string(settings.missing_pair_maximum_mate_run_fraction, 2, false)
                  + " of it in homopolymer runs of 5 or more: poly-G or low-complexity read-through, as two-colour"
                    " chemistry produces at long homopolymers and strong hairpins. Their reads are not counted as"
                    " unpaired, here or in the background")) << endl;
  }

  // The load-bearing number, and the one that did not exist before: what fraction of reads lose
  // their mate ANYWHERE in this sample. Every MP decision is relative to it.
  {
    string basis = "measured over every reference column, not assumed";
    if (d.null_rate != d.null_rate_raw)
      basis += "; raised from " + to_string(d.null_rate_raw, 6, false)
             + " by --missing-pair-minimum-rate";
    ss << tr(td("mate-unmapped background")
             + td(to_string(100.0 * d.null_rate, 3, false) + "%")
             + td(basis)) << endl;
  }

  {
    string basis = "Pearson &phi; = " + to_string(d.pearson_phi, 2, false)
                 + " over " + to_string(d.tested_columns) + " columns (mean "
                 + to_string(d.mean_tested_reads, 0, false) + " reads), "
                 + to_string(d.trimmed_columns) + " trimmed at a local fraction of "
                 + to_string(settings.missing_pair_dispersion_trim_frequency, 2, false)
                 + " or above so that real insertions cannot define their own background";
    if (d.dispersion != d.dispersion_raw)
      basis += "; clamped from " + to_string(d.dispersion_raw, 5, false)
             + " by --missing-pair-maximum-dispersion";
    basis += ". Columns overlap, so the column count is not an independent sample size.";
    ss << tr(td("background unevenness")
             + td(d.dispersion > 0.0 ? "&rho; = " + to_string(d.dispersion, 5, false)
                                     : string("none (binomial)"))
             + td(basis)) << endl;
  }

  ss << tr(td("effective tests")
           + td(to_string(d.n_effective_tests, 0, false))
           + td("2 strands x reference length / counting window &mdash; the window turns over"
                " completely every " + to_string(d.window_width, 0, false)
                + " bases, so that is how many independent chances the reference offers, not one per base")) << endl;

  ss << tr(td("candidate seed")
           + td("fraction &ge; " + to_string(d.seed_fraction_used, 2, false))
           + td(to_string(d.regions_seeded) + " regions seeded &mdash; a sensitivity filter only."
                " A fixed fraction has no fixed relationship to the background measured above,"
                " which is why it no longer decides anything.")) << endl;

  ss << tr(td("score cutoff")
           + td(d.score_cutoff > 0.0 ? to_string(d.score_cutoff, 1, false) : string("OFF"))
           + td(string("&minus;log10 of the expected number of positions in this reference where this"
                " many reads would lose their mates by chance, given the background rate and its"
                " unevenness; a score of 0 means one such position is expected per genome. This is"
                " the test that decides a call &mdash; every other gate is a local sanity check."))) << endl;

  string tally = to_string(d.items_accepted) + " accepted";
  if (d.items_rejected_score) tally += ", " + to_string(d.items_rejected_score) + " rejected (score)";
  if (d.items_rejected_other) tally += ", " + to_string(d.items_rejected_other) + " rejected (other gates)";
  if (d.items_dropped_score)
    tally += ", " + to_string(d.items_dropped_score)
           + " dropped as expected by chance somewhere in this genome";
  if (d.items_dropped_unplaced)
    tally += ", " + to_string(d.items_dropped_unplaced)
           + " dropped with no supporting read left in the rescan window";
  ss << tr(td("outcome")
           + td(to_string(d.items_tested) + " examined")
           + td(tally)) << endl;

  ss << "</table>" << endl;
  return ss.str();
}

// The zip-aware href every plot link in summary.html is built from: inside the evidence archive the
// pages are addressed by fragment, outside it by relative path.
static string cn_plot_href(const Settings& settings, const string& plot_file_name)
{
  return settings.zip_html
    ? settings.local_html_evidence_file_name + "#" + cString(plot_file_name).get_base_name()
    : Settings::relative_path(plot_file_name, settings.output_path);
}

// A corrected spread, followed by how far it moved from the previous stage. The change is the point
// of the column -- an absolute CV means little on its own, but "-44%" says the correction worked.
static string cn_cv_cell(double cv, double previous_cv)
{
  string s = to_string(cv, 3, false);
  if ((previous_cv > 0.0) && (cv > 0.0)) {
    double percent = 100.0 * (cv - previous_cv) / previous_cv;
    s += " " + nonbreaking("(" + (percent > 0.0 ? string("+") : string(""))
                           + to_string(percent, 0, false) + "%)");
  }
  return s;
}

string html_copy_number_string(const Settings& settings, Summary& summary, cReferenceSequences& ref_seq_info)
{
  if (!settings.predict_copy_number) return "";
  if (summary.copy_number.empty()) return "";

  stringstream ss;
  ss << "<p>" << endl;
  ss << h2("Copy Number Variation") << endl;

  ////
  // The replication bias CNery fit and divided out
  ////

  ss << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
  ss << tr(th("colspan=\"10\" align=\"left\" class=\"discordant_pair_header_row\"",
              "Ori-ter replication bias fit")) << endl;
  ss << "<tr>" << th() << th() << th(ALIGN_LEFT, "reference sequence")
     << th(ALIGN_CENTER, nonbreaking("relative copy number"))
     << th(ALIGN_CENTER, "origin") << th(ALIGN_CENTER, "terminus")
     << th(ALIGN_CENTER, nonbreaking("coverage at ori")) << th(ALIGN_CENTER, nonbreaking("coverage at ter"))
     << th(ALIGN_CENTER, nonbreaking("peak-to-trough"))
     << th(ALIGN_CENTER, nonbreaking("ori-ter from")) << "</tr>" << endl;

  bool one_no_bias = false;
  bool one_all_windows = false;
  bool one_no_coverage = false;
  bool one_relative_copy_number = false;

  for (cReferenceSequences::iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); it++) {

    CopyNumberSummaries::const_iterator cn_it = summary.copy_number.find(it->m_seq_id);
    if (cn_it == summary.copy_number.end()) continue;
    const CopyNumberSummary& cn = cn_it->second;

    ss << start_tr();

    // The two plots for this reference. Both are absent when Output is re-run on its own, since
    // 09_copy_number_variation/ -- which they are drawn from -- is gone by then.
    string cn_plot = settings.file_name(settings.cn_overview_coverage_plot_file_name, "@", it->m_seq_id);
    ss << td(file_exists(cn_plot.c_str())
             ? a(cn_plot_href(settings, cn_plot), nonbreaking("copy number")) : "");
    string gc_plot = settings.file_name(settings.gc_bias_plot_file_name, "@", it->m_seq_id);
    ss << td(file_exists(gc_plot.c_str())
             ? a(cn_plot_href(settings, gc_plot), nonbreaking("GC bias")) : "");

    ss << td(it->m_seq_id);

    // Coverage relative to the longest reference sequence, which reads exactly 1.0 by construction.
    // This is where a multi-copy plasmid shows up as one: CNery reports it un-rounded, so a plasmid
    // at 2.96x reads 2.96 rather than being called copy number 3.
    if (cn.relative_copy_number > 0.0) {
      ss << td(ALIGN_CENTER, to_string(cn.relative_copy_number, 2, false) + "&times;");
      one_relative_copy_number = true;
    } else {
      ss << td(ALIGN_CENTER, "NA");
    }

    if (cn.otr_detected) {
      ss << td(ALIGN_RIGHT, commify(to_string(cn.origin)));
      ss << td(ALIGN_RIGHT, commify(to_string(cn.terminus)));
      ss << td(ALIGN_CENTER, to_string(cn.origin_coverage, 3, false));
      ss << td(ALIGN_CENTER, to_string(cn.terminus_coverage, 3, false));
      ss << td(ALIGN_CENTER, to_string(cn.otr_ratio, 2, false) + "&times;");
      // Which of CNery's two candidate breakpoint sources won. A ramp hinged on the reference's own
      // GC skew is a different kind of claim from one fit to this sample's coverage, and the
      // coordinates alone do not say which you are looking at.
      ss << td(ALIGN_CENTER, cn.breakpoint_source.size() ? nonbreaking(cn.breakpoint_source) : "NA");
    } else {
      // CNery still writes coordinates in this case -- the first and last position of the sequence,
      // or 0 when it had no windows at all -- but they are placeholders, not a fit, so printing them
      // would invent a result. What DID happen goes in their place, because "no bias" and "no reads
      // landed here" are entirely different findings and used to render identically.
      string why;
      if (cn.no_coverage_reason.size()) {
        why = "no usable coverage: " + cn.no_coverage_reason;
        one_no_coverage = true;
      } else if (cn.correction_type.compare(0, 17, "No OTR correction") == 0) {
        // Names the --bias mode that skipped the fit, so this does not read as a rejected one.
        why = cn.correction_type;
      } else {
        why = "no ori-ter bias detected";
        one_no_bias = true;
      }
      ss << td("colspan=\"6\" align=\"center\"", nonbreaking(why));
    }

    ss << end_tr();
  }
  ss << "</table>" << endl;

  ////
  // What each correction stage actually accomplished
  ////

  ss << "<p>" << endl;
  ss << start_table("border=\"0\" cellspacing=\"1\" cellpadding=\"5\"") << endl;
  ss << tr(th("colspan=\"6\" align=\"left\" class=\"discordant_pair_header_row\"",
              "Coverage spread after each correction")) << endl;
  ss << "<tr>" << th(ALIGN_LEFT, "reference sequence") << th(ALIGN_CENTER, "window")
     << th(ALIGN_CENTER, nonbreaking("GC correction"))
     << th(ALIGN_CENTER, "uncorrected") << th(ALIGN_CENTER, nonbreaking("GC corrected"))
     << th(ALIGN_CENTER, nonbreaking("GC + ori-ter corrected")) << "</tr>" << endl;

  for (cReferenceSequences::iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); it++) {

    CopyNumberSummaries::const_iterator cn_it = summary.copy_number.find(it->m_seq_id);
    if (cn_it == summary.copy_number.end()) continue;
    const CopyNumberSummary& cn = cn_it->second;

    ss << start_tr();
    ss << td(it->m_seq_id);
    // One number when the windows tile without overlapping, which is what CNery does by default and
    // what everything downstream now assumes -- printing "100 bp / 100 bp step" says the same thing
    // twice. The two-number form is kept for a run whose windows really do overlap, where the step
    // and the width are genuinely different facts.
    ss << td(ALIGN_CENTER, cn.window_size
             ? nonbreaking(cn.window_step && (cn.window_step != cn.window_size)
                           ? to_string(cn.window_size) + " bp / " + to_string(cn.window_step) + " bp step"
                           : to_string(cn.window_size) + " bp")
             : "NA");

    // The span of the factor divided out. A range hugging 1.0 means there was almost no GC bias, so
    // the GC-corrected column beside it has little room to improve on the uncorrected one.
    ss << td(ALIGN_CENTER, (cn.gc_correction_max > 0.0)
             ? nonbreaking(to_string(cn.gc_correction_min, 2, false) + "-"
                           + to_string(cn.gc_correction_max, 2, false) + "&times;")
             : "NA");

    if (cn.cv_uncorrected > 0.0) {
      ss << td(ALIGN_CENTER, to_string(cn.cv_uncorrected, 3, false));
      ss << td(ALIGN_CENTER, cn_cv_cell(cn.cv_gc_corrected, cn.cv_uncorrected));
      ss << td(ALIGN_CENTER, cn_cv_cell(cn.cv_otr_gc_corrected, cn.cv_gc_corrected));
      if (!cn.spread_single_copy) one_all_windows = true;
    } else {
      ss << td("colspan=\"3\" align=\"center\"", "NA");
    }

    ss << end_tr();
  }
  ss << "</table>" << endl;

  ss << "<p>" << b("Coverage spread") << " is a robust coefficient of variation "
     << "(1.4826 &times; MAD / median) of the relative coverage across windows, measured over the same "
     << "windows at each stage so the three are comparable. It should fall from left to right: that "
     << "drop is how much the GC and ori-ter corrections actually flattened the coverage the copy "
     << "number calls are made from." << endl;

  // Unconditional: the plots are normalized this way on every run, including the single-sequence
  // ones where the factor happens to be 1.
  ss << "<p>" << b("Coverage plots") << " are each normalized to their own reference sequence's "
     << "median coverage, so every trace reads in copies of that sequence's single-copy level and "
     << "can be compared against the copy number line on the same axis. CNery normalizes its output "
     << "against a single median pooled across all reference sequences, which leaves a multi-copy "
     << "plasmid's coverage at a multiple of single copy while its copy number is still called 1. "
     << "The uncorrected trace goes through the same divisor as the corrected one rather than its "
     << "own, so how far it sits from single copy is how far the GC and ori-ter corrections moved "
     << "that sequence -- on a plasmid whose base composition differs from the chromosome that can "
     << "be tens of percent. "
     << "The coverage at ori and at ter reported above are CNery's own values on that pooled scale; "
     << "the plots show the same fit on the per-sequence scale, so the two differ by the relative "
     << "copy number while the peak-to-trough ratio is identical." << endl;

  if (one_all_windows) {
    ss << "<p>" << "Spread is normally measured over single-copy windows only, so that a real "
       << "amplification or deletion cannot mask the improvement. For at least one reference "
       << "sequence above there were too few single-copy windows to do that, and all windows were "
       << "used instead." << endl;
  }
  if (one_relative_copy_number) {
    ss << "<p>" << b("Relative copy number") << " is each reference sequence's median coverage "
       << "against that of the longest one, which therefore reads exactly 1.0&times;. It is "
       << "measured before the ori-ter correction, so it is comparable across sequences, and it is "
       << "deliberately not rounded to a whole number: a plasmid at 2.96&times; is a measurement, "
       << "and calling it copy number 3 would discard what makes it worth reporting." << endl;
  }
  if (one_no_bias) {
    ss << "<p>" << b("No ori-ter bias detected") << " CNery found no replication-associated coverage "
       << "gradient to correct for this reference sequence, so it divided out a constant instead of "
       << "a ramp. This is expected for plasmids and for cultures sequenced at stationary phase." << endl;
  }
  if (one_no_coverage) {
    ss << "<p>" << b("No usable coverage") << " is a different finding from the one above: there "
       << "was nothing to fit at all, because no reads mapped to that reference sequence. No copy "
       << "number is called along it -- there is no coverage to call one from -- so it appears in "
       << "the missing coverage evidence rather than here." << endl;
  }

  return ss.str();
}

string html_discordant_pair_table_string(diff_entry_list_t& list_ref, const Settings& settings, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size()==0) return "";

  stringstream ss; //!<< Main Build Object for Function
  cDiffEntry& test_item = *list_ref.front();

  // '*' flagship link (empty-table page) + per-side '?' links (read-pair plots), when
  // cOutputEvidenceFiles has assigned them.
  bool link = test_item.entry_exists(_EVIDENCE_FILE_NAME);
  bool side_link = test_item.entry_exists(_SIDE_1_EVIDENCE_FILE_NAME) &&
                   test_item.entry_exists(_SIDE_2_EVIDENCE_FILE_NAME);
  int link_cols = (link ? 1 : 0) + (side_link ? 1 : 0);

  ss << "<div id=\"discordant_pair_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  size_t total_cols = 10 + link_cols;

  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"discordant_pair_header_row\"", title)) << endl;
  }
// #
// #   #####################
// #   #### HEADER LINE ####
// #   #####################
  ss << "<!-- Header Lines for Discordant Pair -->" << endl;
  ss << "<tr>" << endl;
  if (link_cols > 0) {
    ss << th("colspan=\"" + to_string(link_cols) + "\"", "&nbsp;") << endl;
  }
  ss << th("seq&nbsp;id")   << endl <<
        th("position")      << endl <<
        th("pairs&nbsp;(cov)")      << endl <<   // side_N_concordant_count (side_N_coverage)
        th("disc&nbsp;pairs&nbsp;(cov)") << endl <<  // discordant_count (new_junction_coverage)
        th("freq")          << endl <<   // frequency (the operative accept/reject gate)
        th("range")         << endl <<   // frequency_lower / frequency_upper
        th("skew")          << endl <<   // neg_log10_discordance_p_value
        th("annotation")    << endl <<
        th("gene")          << endl;
  ss << th("width=\"100%\"","product") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << endl;
  ss << "<tbody class=\"list\">" << endl;
// #
// #   ####################
// #   #### ITEM LINES ####
// #   ####################
  ss << "<!-- Item Lines for Discordant Pair -->" << endl;
  uint32_t row_bg_color_index = 0;

  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr ++)
  {
    cDiffEntry& c = **itr;
// #     ##############
// #     ### Side 1 ###
// #     ##############
    ss << "<!-- Side 1 Item Lines for Discordant Pair -->" << endl;

    if (itr != list_ref.begin()) {
      ss << tr("class=\"new_junction_entry_sep\"", td("colspan=\"" + to_string(total_cols) + "\"", "")) << endl;
    }

    string key = "side_1";
    // Orange highlight for a repeat/IS-element side, keyed on side_N_annotate_key exactly as the JC
    // table (class .junction_repeat / .junction_gene already defined in header_style_string()).
    string ak1 = c.entry_exists(key + "_annotate_key") ? (" class=\"junction_" + c[key + "_annotate_key"] + "\"") : "";
    ss << start_tr("class=\"mutation_table_row_" + to_string(row_bg_color_index) + "\"") << endl;

      if (link) {
        ss << td("rowspan=\"2\"", a(relative_link + c[_EVIDENCE_FILE_NAME], "*")) << endl;
      }
      if (side_link) {
        ss << td("rowspan=\"1\"", a(relative_link + c[_SIDE_1_EVIDENCE_FILE_NAME], "?")) << endl;
      }

      ss << td("rowspan=\"1\"" + ak1, nonbreaking(c[key + "_seq_id"])) << endl;

      if (from_string<int32_t>(c[key + "_strand"]) == 1) {
        ss << td("align=\"center\"" + ak1, html_coordinate(c, key + "_position", c[key + "_position"]) + "&nbsp;=");
      } else {
        ss << td("align=\"center\"" + ak1, "=&nbsp;" + html_coordinate(c, key + "_position", c[key + "_position"]));
      }

      // "<pairs> (<relative coverage>)", the same shape as the JC table's per-side "reads (cov)" cell,
      // and in the same units: 1.00 means one copy's worth of INTACT REFERENCE still spans this side.
      // Reading it beside the count is the point -- 0 pairs at a 1.00-coverage sequence is a fully
      // rearranged locus, whereas 0 pairs where the coverage is unknown says nothing.
      ss << td("align=\"center\"", c[key + "_concordant_count"]
               + (c.entry_exists(key + "_coverage")
                  ? ("&nbsp;(" + string_to_fixed_digit_string(c[key + "_coverage"], 2) + ")") : ""));

      // Same shape again for the junction itself, mirroring JC's rowspan=2 "reads (cov)" cell:
      // new_junction_coverage is how many copies of the VARIANT junction there are, counted against
      // the lower-coverage side so it reads as a per-cell copy number.
      ss << td("rowspan=\"2\" align=\"center\"", c["discordant_count"]
               + (c.entry_exists(NEW_JUNCTION_COVERAGE)
                  ? ("&nbsp;(" + string_to_fixed_digit_string(c[NEW_JUNCTION_COVERAGE], 2) + ")") : "")) << endl;
      // Rendered as a percentage through the shared helper, matching the JC/RA/SC freq columns.
      // Guarded on the field existing: freq_to_string maps an empty string to "100%", and a DP item
      // that never got a BAM rescan has no frequency at all.
      ss << td("rowspan=\"2\" align=\"center\"",
               c.entry_exists(FREQUENCY) && !c[FREQUENCY].empty()
                 ? Html_Mutation_Table_String::freq_to_string(c[FREQUENCY])
                 : string("")) << endl;
      // "range" column. No existence guard needed -- freq_range_to_string() blanks a missing pair,
      // which is exactly the same never-rescanned case the freq cell guards for above.
      ss << td("rowspan=\"2\" align=\"center\"",
               Html_Mutation_Table_String::freq_range_to_string(c[FREQUENCY_LOWER], c[FREQUENCY_UPPER])) << endl;
      ss << td("rowspan=\"2\" align=\"center\"", c["neg_log10_discordance_p_value"]) << endl;

      ss << td("align=\"center\"" + ak1,
              nonbreaking(substitute(c[key + "_" + GENE_POSITION], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
      ss << td("align=\"center\"" + ak1,
              i(nonbreaking(substitute(c[key + "_" + GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)))) << endl;
      ss << td("class=\"" + (c.entry_exists(key + "_annotate_key") ? ("junction_" + c[key + "_annotate_key"]) : string("")) + "\"",
              htmlize(substitute(c[key + "_" + GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
    ss << end_tr() << endl;

// #     ##############
// #     ### Side 2 ###
// #     ##############
    ss << "<!-- Side 2 Item Lines for Discordant Pair -->" << endl;
    key = "side_2";
    string ak2 = c.entry_exists(key + "_annotate_key") ? (" class=\"junction_" + c[key + "_annotate_key"] + "\"") : "";
    ss << start_tr("class=\"mutation_table_row_" + to_string(row_bg_color_index) + "\"") << endl;

      // (the '*' flagship column is covered by side 1's rowspan=2 cell)
      if (side_link) {
        ss << td("rowspan=\"1\"", a(relative_link + c[_SIDE_2_EVIDENCE_FILE_NAME], "?")) << endl;
      }

      ss << td("rowspan=\"1\"" + ak2, nonbreaking(c[key + "_seq_id"])) << endl;

      if (from_string<int32_t>(c[key + "_strand"]) == 1) {
        ss << td("align=\"center\"" + ak2, html_coordinate(c, key + "_position", c[key + "_position"]) + "&nbsp;=") << endl;
      } else {
        ss << td("align=\"center\"" + ak2, "=&nbsp;" + html_coordinate(c, key + "_position", c[key + "_position"])) << endl;
      }

      // "<pairs> (<relative coverage>)", the same shape as the JC table's per-side "reads (cov)" cell,
      // and in the same units: 1.00 means one copy's worth of INTACT REFERENCE still spans this side.
      // Reading it beside the count is the point -- 0 pairs at a 1.00-coverage sequence is a fully
      // rearranged locus, whereas 0 pairs where the coverage is unknown says nothing.
      ss << td("align=\"center\"", c[key + "_concordant_count"]
               + (c.entry_exists(key + "_coverage")
                  ? ("&nbsp;(" + string_to_fixed_digit_string(c[key + "_coverage"], 2) + ")") : ""));

      ss << td("align=\"center\"" + ak2,
              nonbreaking(substitute(c[key + "_" + GENE_POSITION], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
      ss << td("align=\"center\"" + ak2,
              i(nonbreaking(substitute(c[key + "_" + GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)))) << endl;
      ss << td("class=\"" + (c.entry_exists(key + "_annotate_key") ? ("junction_" + c[key + "_annotate_key"]) : string("")) + "\"",
              htmlize(substitute(c[key + "_" + GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))) << endl;
    ss << end_tr() << endl;

    if (show_details && c.entry_exists(REJECT)) {
      vector<string> reject_reasons = c.get_reject_reasons();
      for (vector<string>::iterator it = reject_reasons.begin(); it != reject_reasons.end(); it++) {
        string reason = decode_reject_reason(*it);
        // Spell out the frequency comparison. The freq column shows the point estimate, but the test
        // uses its lower confidence bound, so without the two numbers side by side a 25.3% item
        // rejected against a 20% cutoff reads as a contradiction.
        if ((*it == "DISCORDANT_PAIR_FREQUENCY") && c.entry_exists(FREQUENCY_LOWER)) {
          reason = "Discordant pair frequency "
                 + Html_Mutation_Table_String::freq_to_string(c[FREQUENCY])
                 + " has a 95% lower confidence bound of "
                 + Html_Mutation_Table_String::freq_to_string(c[FREQUENCY_LOWER])
                 + ", below the "
                 + Html_Mutation_Table_String::freq_to_string(to_string(settings.discordant_pair_frequency_cutoff, 4, false))
                 + " cutoff.";
        }
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + reason)) << endl;
      }
    }

    row_bg_color_index = (row_bg_color_index+1) % 2;

  }// End list_ref Loop
  ss << "</tbody>" << endl;
  ss << "</table>" << endl;
  ss << "</div>" << endl;

  return ss.str();
}

string html_copy_number_table_string(diff_entry_list_t& list_ref, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size()==0) return "";
  
  stringstream ss; //!<< Main Build Object for Function
  cDiffEntry& test_item = *list_ref.front();
  
  bool link = test_item.entry_exists(_EVIDENCE_FILE_NAME);
  
  ss << "<div id=\"copy_number_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  size_t total_cols = link ? 10 : 9;
  
  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"copy_number_header_row\"", title)) << endl;
  }
  // #   #####################
  // #   #### HEADER LINE ####
  // #   #####################
  ss << "<tr>" << endl;

  if (link) {
    ss << th("&nbsp;") << endl;
  }
  ss << th(nonbreaking("seq id")) << endl;
  ss << th("start") << endl;
  ss << th("end") << endl;
  ss << th(nonbreaking("tile size")) << endl;
  ss << th(nonbreaking("copy number")) << endl;
  ss << th(nonbreaking("rel cov")) << endl;
  ss << th("gene") << endl;
  ss << th("width=\"100%\"","product") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << endl;
  ss << "<tbody class=\"list\">" << endl;

  // #   ####################
  // #   #### ITEM LINES ####
  // #   ####################
  
  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr ++)
  {
    cDiffEntry& c = **itr;
    
    ss << start_tr("class=\"normal_table_row\"") << endl;
    
    if (link)
      ss << td(a(relative_link + c[_EVIDENCE_FILE_NAME], "*" )) << endl;
    
    ss << td(ALIGN_LEFT, nonbreaking(c[SEQ_ID])) << endl;
    ss << td(ALIGN_LEFT, html_coordinate(c, START, nonbreaking(c[START]))) << endl;
    ss << td(ALIGN_LEFT, html_coordinate(c, END, nonbreaking(c[END]))) << endl;

    ss << td(ALIGN_CENTER, nonbreaking(c["tile_size"])) << endl;
    ss << td(ALIGN_CENTER, nonbreaking(c["copy_number"])) << endl;
        
    stringstream num;
    num << fixed << setprecision(2) << from_string<double>(c["relative_coverage"]);
    ss << td(ALIGN_CENTER, num.str()) << endl;
    
    ss << td(ALIGN_CENTER, i(nonbreaking(substitute(c[GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))));
    ss << td(ALIGN_LEFT, htmlize(substitute(c[GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)));
    
    
    if (show_details && c.entry_exists("reject")) {
      cGenomeDiff gd;
      
      vector<string> reject_reasons = c.get_reject_reasons();
      
      for (vector<string>::iterator itr = reject_reasons.begin();
           itr != reject_reasons.end(); itr++) {
        string& reject(*itr);
        
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + decode_reject_reason(reject))) << endl;
      }
    }
    ss << end_tr();
  }// End list_ref Loop
  
  ss << "</tbody>" << endl;
  ss << end_table() << endl;
  ss << "</div>" << endl;

  return ss.str();
}


string html_soft_clipping_table_string(diff_entry_list_t& list_ref, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size() == 0) return "";

  stringstream ss;
  cDiffEntry& test_item = *list_ref.front();

  bool link = test_item.entry_exists(_EVIDENCE_FILE_NAME);

  ss << "<div id=\"soft_clipping_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  size_t total_cols = link ? 16 : 15;

  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"soft_clipping_header_row\"", title)) << endl;
  }

  ss << "<tr>" << endl;
  if (link) ss << th("&nbsp;") << endl;
  ss << th(nonbreaking("seq id")) << endl;
  ss << th("position") << endl;
  ss << th("direction") << endl;
  ss << th("clipped") << endl;
  ss << th("agree") << endl;
  // Strand split of the agreeing clipped reads. An end-of-read artifact (dark-cycle poly-G,
  // adapter read-through) can only produce one of these for a given direction, so a zero here
  // is the fastest way to spot one by eye.
  ss << th(nonbreaking("agree +/-")) << endl;
  ss << th("total") << endl;
  ss << th("freq") << endl;
  ss << th("range") << endl;
  ss << th("score") << endl;
  ss << th(nonbreaking("strand p")) << endl;
  ss << th(nonbreaking("clipped seq")) << endl;
  ss << th("annotation") << endl;
  ss << th("gene") << endl;
  ss << th("width=\"100%\"", "product") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << endl;
  ss << "<tbody class=\"list\">" << endl;

  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr++) {
    cDiffEntry& c = **itr;

    ss << start_tr("class=\"normal_table_row\"") << endl;

    if (link)
      ss << td(a(relative_link + c[_EVIDENCE_FILE_NAME], "*")) << endl;

    ss << td(ALIGN_LEFT, nonbreaking(c[SEQ_ID])) << endl;
    ss << td(ALIGN_RIGHT, html_coordinate(c, POSITION, nonbreaking(c[POSITION]))) << endl;

    string dir_str = (c[STRAND] == "-1") ? "&larr;" : "&rarr;";
    ss << td(ALIGN_CENTER, dir_str) << endl;

    ss << td(ALIGN_RIGHT, nonbreaking(c[SC_READ_COUNT])) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c.entry_exists(SC_AGREE_COUNT) ? c[SC_AGREE_COUNT] : "&nbsp;")) << endl;
    if (c.entry_exists(SC_AGREE_COUNT_FORWARD) && c.entry_exists(SC_AGREE_COUNT_REVERSE))
      ss << td(ALIGN_CENTER, nonbreaking(c[SC_AGREE_COUNT_FORWARD] + "/" + c[SC_AGREE_COUNT_REVERSE])) << endl;
    else
      ss << td("&nbsp;") << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c[SC_TOTAL_COUNT])) << endl;
    ss << td(string(CLASS_FREQ) + " " + string(ALIGN_RIGHT), Html_Mutation_Table_String::freq_to_string(c[FREQUENCY])) << endl;
    // "range" column: the confidence limits the frequency cutoff is actually applied to, which is
    // why an item here can be rejected at a frequency that reads as above the cutoff.
    ss << td(ALIGN_RIGHT,
             Html_Mutation_Table_String::freq_range_to_string(c[FREQUENCY_LOWER], c[FREQUENCY_UPPER])) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c[SC_LOG10_E_VALUE])) << endl;
    // Fisher's exact p for the clipped reads' strand split against the read-through population's.
    if (c.entry_exists(FISHER_STRAND_P_VALUE)) {
      stringstream ssf;
      ssf << scientific << setprecision(1) << from_string<double>(c[FISHER_STRAND_P_VALUE]);
      ss << td(ALIGN_RIGHT, nonbreaking(ssf.str())) << endl;
    } else {
      ss << td("&nbsp;") << endl;
    }
    // The consensus of the clipped read tails: the sequence that would have continued
    // the reference here. Always stored reference-forward regardless of clip direction.
    if (c.entry_exists(SC_CONSENSUS_TAIL))
      ss << td(ALIGN_LEFT, nonbreaking(c[SC_CONSENSUS_TAIL])) << endl;
    else
      ss << td("&nbsp;") << endl;

    ss << td(ALIGN_CENTER, html_formatted_mutation_annotation(c)); // "Annotation" column; do NOT call nonbreaking on the whole thing

    if (c.entry_exists(GENE_NAME))
      ss << td(ALIGN_CENTER, i(nonbreaking(substitute(c[GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))));
    else
      ss << td("&nbsp;");
    if (c.entry_exists(GENE_PRODUCT))
      ss << td(ALIGN_LEFT, htmlize(substitute(c[GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)));
    else
      ss << td("&nbsp;");

    ss << end_tr();

    if (show_details && c.entry_exists(REJECT)) {
      vector<string> reject_reasons = c.get_reject_reasons();
      for (vector<string>::iterator it = reject_reasons.begin(); it != reject_reasons.end(); it++) {
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + decode_reject_reason(*it)));
      }
    }
  }

  ss << "</tbody>" << endl;
  ss << end_table() << endl;
  ss << "</div>" << endl;

  return ss.str();
}


string html_missing_pair_table_string(diff_entry_list_t& list_ref, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size() == 0) return "";

  stringstream ss;
  cDiffEntry& test_item = *list_ref.front();

  bool link = test_item.entry_exists(_EVIDENCE_FILE_NAME);

  ss << "<div id=\"missing_pair_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  size_t total_cols = link ? 14 : 13;

  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"missing_pair_header_row\"", title)) << endl;
  }

  ss << "<tr>" << endl;
  if (link) ss << th("&nbsp;") << endl;
  ss << th(nonbreaking("seq id")) << endl;
  ss << th("position") << endl;
  ss << th("direction") << endl;
  ss << th("unpaired") << endl;
  // Source long reads, not distinct outer ends, when the reads are synthetic pairs -- the item says so
  // by which key it carries (MP_DISTINCT_SOURCE_READ_COUNT), and the other columns are still pieces.
  ss << th(test_item.entry_exists(MP_DISTINCT_SOURCE_READ_COUNT) ? nonbreaking("source reads") : string("distinct")) << endl;
  ss << th("spanning") << endl;
  ss << th("total") << endl;
  ss << th("window") << endl;
  ss << th("freq") << endl;
  ss << th("range") << endl;
  ss << th("score") << endl;
  ss << th("gene") << endl;
  ss << th("width=\"100%\"", "product") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << endl;
  ss << "<tbody class=\"list\">" << endl;

  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr++) {
    cDiffEntry& c = **itr;

    ss << start_tr("class=\"normal_table_row\"") << endl;

    if (link)
      ss << td(a(relative_link + c[_EVIDENCE_FILE_NAME], "*")) << endl;

    ss << td(ALIGN_LEFT, nonbreaking(c[SEQ_ID])) << endl;
    ss << td(ALIGN_RIGHT, html_coordinate(c, POSITION, nonbreaking(c[POSITION]))) << endl;

    // The direction the supporting reads point: toward the missing sequence. A strand of -1 keeps
    // the flank to the LEFT of the position, so the insert lies to the right.
    string dir_str = (c[STRAND] == "-1") ? "&rarr;" : "&larr;";
    ss << td(ALIGN_CENTER, dir_str) << endl;

    ss << td(ALIGN_RIGHT, nonbreaking(c[MP_READ_COUNT])) << endl;
    // Source long reads rather than distinct outer ends for synthetic pairs: see MP_DISTINCT_SOURCE_READ_COUNT
    ss << td(ALIGN_RIGHT, nonbreaking(c.entry_exists(MP_DISTINCT_SOURCE_READ_COUNT) ? c[MP_DISTINCT_SOURCE_READ_COUNT] : c[MP_DISTINCT_COUNT])) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c[MP_CONCORDANT_COUNT])) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c[MP_TOTAL_COUNT])) << endl;
    // "window" column: the denominator the SCORE uses -- every crossing-strand read on the kept
    // flank. "total" above is the denominator the FREQUENCY uses, and they are not the same set.
    ss << td(ALIGN_RIGHT, nonbreaking(c.entry_exists(MP_WINDOW_COUNT) ? c[MP_WINDOW_COUNT] : "&nbsp;")) << endl;
    ss << td(string(CLASS_FREQ) + " " + string(ALIGN_RIGHT), Html_Mutation_Table_String::freq_to_string(c[FREQUENCY])) << endl;
    // "range" column: the confidence limits the frequency cutoff is actually applied to, which is
    // why an item here can be rejected at a frequency that reads as above the cutoff.
    ss << td(ALIGN_RIGHT,
             Html_Mutation_Table_String::freq_range_to_string(c[FREQUENCY_LOWER], c[FREQUENCY_UPPER])) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c.entry_exists(MP_SCORE) ? c[MP_SCORE] : "&nbsp;")) << endl;

    if (c.entry_exists(GENE_NAME))
      ss << td(ALIGN_CENTER, i(nonbreaking(substitute(c[GENE_NAME], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))));
    else
      ss << td("&nbsp;");
    if (c.entry_exists(GENE_PRODUCT))
      ss << td(ALIGN_LEFT, htmlize(substitute(c[GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)));
    else
      ss << td("&nbsp;");

    ss << end_tr();

    if (show_details && c.entry_exists(REJECT)) {
      vector<string> reject_reasons = c.get_reject_reasons();
      for (vector<string>::iterator it = reject_reasons.begin(); it != reject_reasons.end(); it++) {
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + decode_reject_reason(*it)));
      }
    }
  }

  ss << "</tbody>" << endl;
  ss << end_table() << endl;
  ss << "</div>" << endl;

  return ss.str();
}


string html_read_linkage_table_string(diff_entry_list_t& list_ref, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size() == 0) return "";

  stringstream ss;
  cDiffEntry& test_item = *list_ref.front();

  bool link = test_item.entry_exists(_EVIDENCE_FILE_NAME);

  ss << "<div id=\"read_linkage_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  size_t total_cols = link ? 12 : 11;

  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"read_linkage_header_row\"", title)) << endl;
  }

  ss << "<tr>" << endl;
  if (link) ss << th("&nbsp;") << endl;
  ss << th(nonbreaking("seq id")) << endl;
  ss << th("columns") << endl;
  ss << th("kind") << endl;
  ss << th("ref&rarr;new") << endl;
  ss << th("haplotypes") << endl;
  ss << th("spanning") << endl;
  ss << th("freq") << endl;
  ss << th("range") << endl;
  ss << th("score") << endl;
  ss << th("width=\"100%\"", "result") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << endl;
  ss << "<tbody class=\"list\">" << endl;

  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr++) {
    cDiffEntry& c = **itr;

    ss << start_tr("class=\"normal_table_row\"") << endl;

    if (link)
      ss << td(a(relative_link + c[_EVIDENCE_FILE_NAME], "*")) << endl;

    bool contiguous = c.entry_exists(LN_CONTIGUOUS) && (c[LN_CONTIGUOUS] == "1");

    // Columns are written in RA notation: position.insert_position, with .0 (the reference base
    // itself) left implicit.
    string first = html_coordinate(c, POSITION, c[POSITION]) + ((c[INSERT_POSITION] != "0") ? "." + c[INSERT_POSITION] : "");
    string last  = html_coordinate(c, END, c[END]) + ((c[LN_INSERT_END] != "0") ? "." + c[LN_INSERT_END] : "");
    string columns = (first == last) ? first : first + "&ndash;" + last;
    if (!contiguous) {
      string first_2 = html_coordinate(c, LN_POSITION_2, c[LN_POSITION_2]) + ((c[LN_INSERT_POSITION_2] != "0") ? "." + c[LN_INSERT_POSITION_2] : "");
      string last_2  = html_coordinate(c, LN_END_2, c[LN_END_2]) + ((c[LN_INSERT_END_2] != "0") ? "." + c[LN_INSERT_END_2] : "");
      columns += "&nbsp;/&nbsp;" + ((first_2 == last_2) ? first_2 : first_2 + "&ndash;" + last_2);
    }

    ss << td(ALIGN_LEFT, nonbreaking(c[SEQ_ID])) << endl;
    ss << td(ALIGN_RIGHT, columns) << endl;
    ss << td(ALIGN_CENTER, contiguous ? "adjacent" : "nearby") << endl;
    ss << td(ALIGN_CENTER, nonbreaking(c[LN_REF_HAPLOTYPE] + "&rarr;" + c[LN_NEW_HAPLOTYPE])) << endl;

    // Haplotypes: "<string>:<reads>" from the counts, with the fitted frequency appended for an
    // adjacent run, e.g. "AC:8 (16%)".
    {
      map<string, string> fitted;
      if (c.entry_exists(LN_HAPLOTYPE_FREQUENCIES)) {
        vector<string> items = split(c[LN_HAPLOTYPE_FREQUENCIES], ",");
        for (size_t k = 0; k < items.size(); k++) {
          size_t colon = items[k].rfind(':');
          if (colon != string::npos) fitted[items[k].substr(0, colon)] = items[k].substr(colon + 1);
        }
      }
      vector<string> cells;
      vector<string> items = split(c[LN_HAPLOTYPES], ",");
      for (size_t k = 0; k < items.size(); k++) {
        size_t colon = items[k].rfind(':');
        string name = (colon == string::npos) ? items[k] : items[k].substr(0, colon);
        string cell = items[k];
        if (fitted.count(name)) cell += " (" + Html_Mutation_Table_String::freq_to_string(fitted[name]) + ")";
        cells.push_back(cell);
      }
      ss << td(ALIGN_LEFT, nonbreaking(join(cells, " "))) << endl;
    }
    ss << td(ALIGN_RIGHT, nonbreaking(c[LN_SPANNING_READS])) << endl;
    if (c.entry_exists(FREQUENCY)) {
      ss << td(string(CLASS_FREQ) + " " + string(ALIGN_RIGHT), Html_Mutation_Table_String::freq_to_string(c[FREQUENCY])) << endl;
      ss << td(ALIGN_RIGHT, Html_Mutation_Table_String::freq_range_to_string(c[FREQUENCY_LOWER], c[FREQUENCY_UPPER])) << endl;
    } else {
      ss << td("&nbsp;") << td("&nbsp;") << endl;
    }
    ss << td(ALIGN_RIGHT, nonbreaking(c.entry_exists(SCORE) ? c[SCORE] : "&nbsp;")) << endl;

    // What the item concluded: which haplotypes of an adjacent run are called (each becomes a
    // mutation), or the phase of a nearby pair.
    string result;
    if (contiguous) {
      vector<string> called;
      if (c.entry_exists(LN_HAPLOTYPE_PREDICTIONS)) {
        vector<string> items = split(c[LN_HAPLOTYPE_PREDICTIONS], ",");
        for (size_t k = 0; k < items.size(); k++) {
          size_t colon = items[k].rfind(':');
          if ((colon != string::npos) && (items[k].substr(colon + 1) != "none"))
            called.push_back(items[k].substr(0, colon) + " " + items[k].substr(colon + 1));
        }
      }
      result = called.empty() ? "none called" : "called: " + join(called, ", ");
    } else {
      result = c.entry_exists(LN_PHASE) ? c[LN_PHASE] : "";
    }
    if (c.entry_exists(LN_REALIGNED) && (c[LN_REALIGNED] == "1")) result += " (realigned)";
    ss << td(ALIGN_LEFT, nonbreaking(result)) << endl;

    ss << end_tr();

    if (show_details && c.entry_exists(REJECT)) {
      vector<string> reject_reasons = c.get_reject_reasons();
      for (vector<string>::iterator it = reject_reasons.begin(); it != reject_reasons.end(); it++) {
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + decode_reject_reason(*it)));
      }
    }
  }

  ss << "</tbody>" << endl;
  ss << end_table() << endl;
  ss << "</div>" << endl;

  return ss.str();
}


string html_pair_distance_table_string(diff_entry_list_t& list_ref, bool show_details, const string& title, const string& relative_link)
{
  if (list_ref.size() == 0) return "";

  stringstream ss;
  cDiffEntry& test_item = *list_ref.front();

  bool link = test_item.entry_exists(_EVIDENCE_FILE_NAME);

  ss << "<div id=\"pair_distance_list\">" << endl;
  ss << start_table("class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\"") << endl;
  size_t total_cols = link ? 13 : 12;

  ss << "<thead>" << endl;
  if (title != "") {
    ss << tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"pair_distance_header_row\"", title)) << endl;
  }

  ss << "<tr>" << endl;
  if (link) ss << th("&nbsp;") << endl;
  ss << th(nonbreaking("seq id")) << endl;
  ss << th("position") << endl;
  ss << th("size") << endl;
  ss << th(nonbreaking("size range")) << endl;
  ss << th("shifted") << endl;
  ss << th("normal") << endl;
  ss << th("distinct") << endl;
  ss << th("freq") << endl;
  ss << th("range") << endl;
  ss << th("score") << endl;
  ss << th("gene") << endl;
  ss << th("width=\"100%\"", "product") << endl;
  ss << "</tr>" << endl;
  ss << "</thead>" << endl;
  ss << endl;
  ss << "<tbody class=\"list\">" << endl;

  for (diff_entry_list_t::iterator itr = list_ref.begin(); itr != list_ref.end(); itr++) {
    cDiffEntry& c = **itr;

    ss << start_tr("class=\"normal_table_row\"") << endl;

    if (link)
      ss << td(a(relative_link + c[_EVIDENCE_FILE_NAME], "*")) << endl;

    ss << td(ALIGN_LEFT, nonbreaking(c[SIDE_1_SEQ_ID])) << endl;

    // One position, not two: the sides are adjacent unless reference bases were lost, and the size
    // column already says how many that was.
    string pos_str = html_coordinate(c, SIDE_1_POSITION, nonbreaking(c[SIDE_1_POSITION]));
    if (c.entry_exists("snapped_to_junction"))
      pos_str += "&nbsp;&bull;";   // located by a split-read junction, so exact to the base
    ss << td(ALIGN_RIGHT, pos_str) << endl;

    // The sign IS the call, so it is carried on the size itself: "-200 bp" means 200 bases of
    // reference sequence are missing from the sample (its pairs map that much FARTHER apart than the
    // library predicts), "+200 bp" that 200 bases were added (they map that much closer together).
    // Note this reads opposite to the size_shift field in the .gd, which states the shift in mapping
    // DISTANCE; here the question a reader is asking is how much sequence changed.
    //
    // The confidence limits below stay unsigned. They bracket the same quantity, so repeating the
    // sign on them would only add clutter.
    int32_t shift = c.entry_exists(PD_SIZE_SHIFT) ? from_string<int32_t>(c[PD_SIZE_SHIFT]) : 0;
    ss << td(ALIGN_RIGHT, nonbreaking(string((shift > 0) ? "&minus;" : "+") + to_string(abs(shift)) + "&nbsp;bp")) << endl;
    if (c.entry_exists(PD_SIZE_SHIFT_LOWER) && c.entry_exists(PD_SIZE_SHIFT_UPPER)) {
      int32_t a_lo = abs(from_string<int32_t>(c[PD_SIZE_SHIFT_LOWER]));
      int32_t a_hi = abs(from_string<int32_t>(c[PD_SIZE_SHIFT_UPPER]));
      ss << td(ALIGN_RIGHT, nonbreaking("[" + to_string(min(a_lo, a_hi)) + "," + to_string(max(a_lo, a_hi)) + "]")) << endl;
    } else {
      ss << td("&nbsp;") << endl;
    }

    ss << td(ALIGN_RIGHT, nonbreaking(c[PD_SUPPORTING_COUNT])) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c[PD_AGAINST_COUNT])) << endl;
    ss << td(ALIGN_RIGHT, nonbreaking(c[PD_DISTINCT_COUNT])) << endl;
    ss << td(string(CLASS_FREQ) + " " + string(ALIGN_RIGHT), Html_Mutation_Table_String::freq_to_string(c[FREQUENCY])) << endl;
    // "range" column: the confidence limits the frequency cutoff is actually applied to, which is
    // why an item here can be rejected at a frequency that reads as above the cutoff.
    ss << td(ALIGN_RIGHT,
             Html_Mutation_Table_String::freq_range_to_string(c[FREQUENCY_LOWER], c[FREQUENCY_UPPER])) << endl;

    // The genome-wide score: -log10 of the expected number of PD regions anywhere in this reference
    // that would look at least this good by chance. 0 means "expected once per genome", so this is
    // the column that says whether a call is believable at all -- everything to its left is local.
    ss << td(ALIGN_RIGHT, nonbreaking(c.entry_exists(PD_SCORE) ? c[PD_SCORE] : "&nbsp;")) << endl;

    if (c.entry_exists("side_1_gene_name"))
      ss << td(ALIGN_CENTER, i(nonbreaking(substitute(c["side_1_gene_name"], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator))));
    else
      ss << td("&nbsp;");
    if (c.entry_exists("side_1_gene_product"))
      ss << td(ALIGN_LEFT, htmlize(substitute(c["side_1_gene_product"], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator)));
    else
      ss << td("&nbsp;");

    ss << end_tr();

    if (show_details && c.entry_exists(REJECT)) {
      vector<string> reject_reasons = c.get_reject_reasons();
      for (vector<string>::iterator it = reject_reasons.begin(); it != reject_reasons.end(); it++) {
        ss << tr("class=\"reject_table_row\"",
                 td("colspan=\"" + to_string(total_cols) + "\"",
                    "Rejected: " + decode_reject_reason(*it)));
      }
    }
  }

  ss << "</tbody>" << endl;
  ss << end_table() << endl;
  ss << "</div>" << endl;

  return ss.str();
}


string decode_reject_reason(const string& reject)
{

  if (reject == "COVERAGE_EVENNESS_SKEW")
  {
    return "Coverage evenness skew score above cutoff.";
  }
  else if (reject == "MISSING_PAIR_COUNT")
  {
    return "Too few reads with unmapped mates support this position.";
  }
  else if (reject == "MISSING_PAIR_DUPLICATES")
  {
    return "Supporting reads with unmapped mates start at too few distinct positions.";
  }
  else if (reject == "MISSING_PAIR_FREQUENCY")
  {
    return "Missing pair local frequency below cutoff.";
  }
  else if (reject == "MISSING_PAIR_SCORE")
  {
    return "Missing pair score below the genome-wide false-positive cutoff.";
  }
  else if (reject == "NEARBY_BETTER_MISSING_PAIR")
  {
    return "A better-scoring missing pair prediction lies within one paired-mapping distance.";
  }
  else if (reject == "PAIR_DISTANCE_COUNT")
  {
    return "Too few read pairs with a shifted mapping distance support this position.";
  }
  else if (reject == "PAIR_DISTANCE_DUPLICATES")
  {
    return "Supporting read pairs span too few distinct fragment ends.";
  }
  else if (reject == "PAIR_DISTANCE_FREQUENCY")
  {
    return "Pair distance local frequency below cutoff.";
  }
  else if (reject == "PAIR_DISTANCE_SIZE")
  {
    return "Size of the mapping distance shift is not distinguishable from zero.";
  }
  else if (reject == "PAIR_DISTANCE_INCONSISTENT")
  {
    return "Supporting read pairs cannot all be spanning an event of the estimated size at one position.";
  }
  else if (reject == "NEARBY_BETTER_PAIR_DISTANCE")
  {
    return "A better-supported pair distance prediction lies within one paired-mapping distance.";
  }
  else if (reject == "CONCORDANT_PAIR_SKEW")
  {
    return "Concordant pair skew score above cutoff.";
  }
  else if (reject == "BETWEEN_TWO_JUNCTION_ONLY_SEQUENCES")
  {
    return "Between two junction-only reference sequences.";
  }
  else if (reject == "SCORE_CUTOFF")
  {
    return "E-value score below prediction cutoff.";
  }
  else if (reject == "FREQUENCY_CUTOFF")
  {
    return "Frequency below/above cutoff threshold.";
  }
  else if (reject == "DISCORDANT_PAIR_SUPPORT")
  {
    return "Fewer read pairs bridge the breakpoint than are expected by chance between unrelated regions.";
  }
  else if (reject == "DISCORDANT_PAIR_FREQUENCY")
  {
    // The comparison is against the lower confidence bound, which is below the frequency shown in the
    // table; the DP table replaces this with the actual numbers, so this is the fallback wording.
    return "Lower confidence bound on discordant pair frequency below cutoff.";
  }
  else if (reject == "KS_BASE_QUALITY")
  {
    return "Biased base quality scores supporting prediction .";
  }
  else if (reject == "FISHER_STRAND")
  {
    return "Biased read strand distribution supporting prediction.";
  }
  else if (reject == "VARIANT_COVERAGE")
  {
    return "Variant not supported by required number of total reads.";
  }
  else if (reject == "TOTAL_COVERAGE")
  {
    return "Genome position does not have required minimum number of aligned reads.";
  }
  else if (reject == "VARIANT_STRAND_COVERAGE")
  {
    return "Variant not supported by required number of reads on each strand.";
  }
  else if (reject == "TOTAL_STRAND_COVERAGE")
  {
    return "Genome position does not have required minimum number of aligned reads on each strand.";
  }
  else if (reject == "INDEL_HOMOPOLYMER")
  {
    return "Polymorphic indel expands or contracts a homopolymer stretch.";
  }
  else if (reject == "SURROUNDING_HOMOPOLYMER")
  {
    return "Polymorphic base substitution creates a homopolymer stretch.";
  }
  else if (reject == "FREQUENCY_BELOW_CUTOFF")
  {
    // Distinct from FREQUENCY_CUTOFF: soft-clipping is only ever rejected for being
    // too infrequent. A high clipped fraction means something really was detected.
    // What is compared is the lower confidence bound -- the left end of the range column --
    // so an item can be rejected at a frequency that reads as above the cutoff.
    return "Lower confidence bound on frequency below cutoff threshold.";
  }
  else if (reject == "CLIPPED_TAIL_CONSENSUS")
  {
    return "Clipped read tails do not agree on a consensus sequence.";
  }
  else if (reject == "NEARBY_BETTER_SOFT_CLIPPING")
  {
    return "Stronger soft-clipping evidence in the same direction within a few bases; probably the same breakpoint.";
  }
  else if (reject == "LOW_COMPLEXITY_TAIL")
  {
    return "Clipped read tails are a homopolymer or nearly one base; typical of dark-cycle (poly-G) or adapter read-through, not of donor sequence.";
  }

  return "Unknown rejection reason.";
}
// #



/*-----------------------------------------------------------------------------
 *  //End Create_Evidence_Files
 *-----------------------------------------------------------------------------*/

void draw_coverage_thread_helper(int thread_id, const Settings& settings, const string region, const string& output_file_name, const string& output_format, const int32_t shaded_flanking) {
  
  cerr << "Creating coverage plot for region: " << region << endl;
  coverage_output co(
                     settings.reference_bam_file_name,
                     settings.reference_fasta_file_name,
                     thread_id,
                     settings.coverage_plot_path
                     );
  co.output_format(output_format);
  if (shaded_flanking>=0) co.shaded_flanking(shaded_flanking);
  co.plot(region, output_file_name);
}

void draw_coverage(Settings& settings, cReferenceSequences& ref_seq_info, cGenomeDiff& gd)
{  
  const string& _output_format("svg");

  create_path(settings.coverage_plot_path);
  string coverage_plot_path = settings.coverage_plot_path;
  
  // Coverage overview plots of entire reference sequences
  for (cReferenceSequences::iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); ++it)
  {
    cAnnotatedSequence& seq = *it;
    string region = seq.m_seq_id + ":" + "1" + "-" + to_string(seq.m_length);
    string this_complete_coverage_text_file_name = settings.file_name(settings.overview_coverage_plot_file_name, "@", seq.m_seq_id);
    
    Settings::pool.push(draw_coverage_thread_helper, settings, region, this_complete_coverage_text_file_name, _output_format, -1);
    
   }
  
  // Don't create other plots in --brief-html-mode
  if (!settings.no_evidence_html) {
    // Zoom-in plots of individual deletions and copy number variation
    vector<gd_entry_type> mc_types = make_vector<gd_entry_type>(MC)(CN);
    diff_entry_list_t mc = gd.show_list(mc_types);
    for (diff_entry_list_t::iterator it=mc.begin(); it!=mc.end(); it++)
    {
      diff_entry_ptr_t& item = *it;
      uint32_t start = from_string<uint32_t>((*item)[START]);
      uint32_t end = from_string<uint32_t>((*item)[END]);
      uint32_t size = end - start + 1;
      
      uint32_t _shaded_flanking = static_cast<uint32_t>(floor(static_cast<double>(size) / 10.0));
      if (_shaded_flanking < 100) _shaded_flanking = 100;
      
      string region = (*item)[SEQ_ID] + ":" + (*item)[START] + "-" + (*item)[END];
      string coverage_plot_file_name = settings.evidence_path + "/" + (*item)[SEQ_ID] + "_" + (*item)[START] + "-" + (*item)[END] + "." + _output_format;

      string link_coverage_plot_file_name = Settings::relative_path(coverage_plot_file_name, settings.evidence_path);
      (*item)[_COVERAGE_PLOT_FILE_NAME] = link_coverage_plot_file_name;
      
      Settings::pool.push(draw_coverage_thread_helper, settings, region, coverage_plot_file_name, _output_format, _shaded_flanking);
    }
  }
}


// ---------------------------------------------------------------------------------------------
// Discordant read-pair plots (built by traversing the final data/reference.bam)
//
// A read is part of a discordant pair iff it is paired, mapped, and NOT flagged proper-pair
// (mark_pair_info sets BAM_FPROPER_PAIR only for concordant pairs). Each such record carries its
// own seq_id/pos/strand and the mate's seq_id (mtid) / pos (mpos) / strand (BAM_FMREVERSE), which
// is all we need to place a point. The X and Y axes are built independently as "axis layouts":
// either all reference sequences ("exploded" into boxed bands separated by whitespace gaps) or a
// single zoomed region.
// ---------------------------------------------------------------------------------------------

// One contiguous stretch of one reference sequence occupying part of an axis.
struct axis_band {
  string  seq_id;
  int64_t lo_local;   // first local (reference) coordinate shown in this band
  int64_t hi_local;   // last local coordinate shown
  int64_t global_lo;  // global axis coordinate of lo_local
};

struct axis_layout {
  vector<axis_band> bands;
  int64_t axis_max;

  // Map a (seq_id, local reference position) to a global axis coordinate; false if outside.
  bool to_global(const string& seq_id, int64_t local_pos, int64_t& out) const {
    for (const axis_band& b : bands) {
      if (b.seq_id == seq_id && local_pos >= b.lo_local && local_pos <= b.hi_local) {
        out = b.global_lo + (local_pos - b.lo_local);
        return true;
      }
    }
    return false;
  }
};

// Single region occupying a whole axis (no gaps).
static axis_layout make_region_layout(const string& seq_id, int64_t start, int64_t end) {
  axis_layout L;
  axis_band b; b.seq_id = seq_id; b.lo_local = start; b.hi_local = end; b.global_lo = 0;
  L.bands.push_back(b);
  L.axis_max = end - start;
  return L;
}

// Uniform tic formatting for one axis: an interval snapped to one significant figure giving ~15
// tics across the axis span, plus a single unit (M/k/bp) and precision shared by every label.
struct tic_format { int64_t interval; string suffix; int precision; double divisor; };

static tic_format compute_tic_format(int64_t total_span, int64_t max_coord) {
  tic_format tf; tf.interval = 1;
  double best = 1e18; int64_t mag = 1;
  for (int k = 0; k <= 15; k++) {
    for (int d = 1; d <= 9; d++) {
      int64_t cand = static_cast<int64_t>(d) * mag;
      double count = static_cast<double>(total_span) / static_cast<double>(cand);
      double score = fabs(count - 15.0) + ((count < 10.0 || count > 20.0) ? 1000.0 : 0.0);
      if (score < best) { best = score; tf.interval = cand; }
    }
    mag *= 10;
  }
  int unit_exp;
  if (max_coord >= 1000000)   { unit_exp = 6; tf.suffix = "M"; }
  else if (max_coord >= 1000) { unit_exp = 3; tf.suffix = "k"; }
  else                        { unit_exp = 0; tf.suffix = "";  }
  int interval_exp = static_cast<int>(floor(log10(static_cast<double>(tf.interval))));
  tf.precision = max(0, unit_exp - interval_exp);
  tf.divisor = pow(10.0, static_cast<double>(unit_exp));
  return tf;
}

// Build a gnuplot "set (x|y)tics (...)" list for one axis: within each band, a tic at the band
// start then at multiples of the interval, labeled with the LOCAL reference coordinate in the
// shared unit/precision.
static string build_axis_tics(const axis_layout& L) {
  int64_t total_span = 0, max_coord = 0;
  for (const axis_band& b : L.bands) { total_span += (b.hi_local - b.lo_local + 1); max_coord = max(max_coord, b.hi_local); }
  tic_format tf = compute_tic_format(total_span, max_coord);
  ostringstream tics; bool first = true;
  for (const axis_band& b : L.bands) {
    vector<int64_t> coords; coords.push_back(b.lo_local);
    int64_t first_mult = ((b.lo_local / tf.interval) + 1) * tf.interval;   // smallest multiple > lo_local
    for (int64_t c = first_mult; c <= b.hi_local; c += tf.interval) coords.push_back(c);
    for (int64_t coord : coords) {
      int64_t g = b.global_lo + (coord - b.lo_local);
      ostringstream lbl; lbl << fixed << setprecision(tf.precision) << (static_cast<double>(coord) / tf.divisor) << tf.suffix;
      if (!first) tics << ", ";
      first = false;
      tics << double_quote(lbl.str()) << " " << g;
    }
  }
  return tics.str();
}

// Traverses a BAM and writes one temp-CSV row (x_seq,x_pos,y_seq,y_pos,strand) per discordant-read
// endpoint that falls inside both axis layouts. The read's OWN end maps to the "fetch axis"
// (whichever axis we fetched over); its mate maps to the other axis and is span-filtered.
class discordant_read_finder : public pileup_base {
public:
  discordant_read_finder(const string& bam, const string& fasta)
    : pileup_base(bam, fasta), m_X(NULL), m_Y(NULL), m_fetch_on_x(true), m_out(NULL) { set_print_progress(false); }

  void configure(const axis_layout* X, const axis_layout* Y, bool fetch_on_x, ostream* out) {
    m_X = X; m_Y = Y; m_fetch_on_x = fetch_on_x; m_out = out;
  }

  // Exploded layout of every reference sequence in BAM-header (== reference) order.
  axis_layout all_targets_layout() const {
    int64_t total = 0;
    for (uint32_t t = 0; t < num_targets(); t++) total += target_length(t);
    int64_t gap = static_cast<int64_t>(0.02 * static_cast<double>(total));
    if (gap < 200) gap = 200;
    axis_layout L; int64_t running = 0;
    for (uint32_t t = 0; t < num_targets(); t++) {
      axis_band b; b.seq_id = target_name(t); b.lo_local = 1;
      b.hi_local = target_length(t); b.global_lo = running;
      L.bands.push_back(b);
      running += static_cast<int64_t>(target_length(t)) + gap;
    }
    L.axis_max = (running > gap) ? (running - gap) : total;
    return L;
  }

  void gather_whole_bam() {
    for (uint32_t t = 0; t < num_targets(); t++)
      do_fetch(string(target_name(t)) + ":1-" + to_string(target_length(t)));
  }
  void gather_region(const string& region) { do_fetch(region); }

  void fetch_callback(const alignment_wrapper& a) {
    // Discordant = paired, this read mapped, mate mapped, but breseq did not call it concordant.
    if (!a.is_paired() || a.unmapped() || a.proper_pair()) return;
    if (a.flag() & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FMUNMAP)) return;
    uint32_t mtid = a.mate_reference_target_id();
    if (mtid >= num_targets()) return;

    string  own_seq    = target_name(a.reference_target_id());
    int64_t own_pos    = a.reference_start_1();
    char    own_strand = a.reversed() ? 'R' : 'F';
    string  mate_seq   = target_name(mtid);
    int64_t mate_pos   = a.mate_start_1();
    char    mate_strand = (a.flag() & BAM_FMREVERSE) ? 'R' : 'F';

    // Own end -> the axis we fetched over; mate -> the other axis.
    string x_seq, y_seq; int64_t x_pos, y_pos; char color;
    if (m_fetch_on_x) { x_seq = own_seq; x_pos = own_pos; color = own_strand;  y_seq = mate_seq; y_pos = mate_pos; }
    else              { y_seq = own_seq; y_pos = own_pos; color = mate_strand; x_seq = mate_seq; x_pos = mate_pos; }

    int64_t gx, gy;
    if (!m_X->to_global(x_seq, x_pos, gx)) return;
    if (!m_Y->to_global(y_seq, y_pos, gy)) return;
    (*m_out) << x_seq << "," << x_pos << "," << y_seq << "," << y_pos << "," << color << "\n";
  }

private:
  const axis_layout* m_X;
  const axis_layout* m_Y;
  bool m_fetch_on_x;
  ostream* m_out;
};

// Render a discordant plot SVG from a temp CSV (x_seq,x_pos,y_seq,y_pos,strand) + the two axis
// layouts. X and Y may differ (whole genome vs a zoomed region).
static void render_discordant_plot(const string& csv_file_name, const axis_layout& X,
                                   const axis_layout& Y, const string& output_svg, const string& title) {
  string blue_table = output_svg + ".blue.tab";
  string red_table  = output_svg + ".red.tab";
  ofstream blue_out(blue_table.c_str());
  ofstream red_out(red_table.c_str());
  size_t blue_count = 0, red_count = 0;
  {
    ifstream in(csv_file_name.c_str());
    string line;
    while (getline(in, line)) {
      if (line.empty()) continue;
      vector<string> f = split(line, ",");
      if (f.size() < 5) continue;
      int64_t gx, gy;
      if (!X.to_global(f[0], from_string<int64_t>(f[1]), gx)) continue;
      if (!Y.to_global(f[2], from_string<int64_t>(f[3]), gy)) continue;
      if (f[4] == "R") { red_out  << gx << "\t" << gy << "\n"; ++red_count; }
      else             { blue_out << gx << "\t" << gy << "\n"; ++blue_count; }
    }
  }
  blue_out.close();
  red_out.close();

  // 'noenhanced' so '_'/'^' in seq_ids render literally instead of as subscripts/superscripts.
  ostringstream s;
  s << "set terminal svg size 2000,2000 font ',20' noenhanced" << endl;
  s << "set output " << double_quote(output_svg) << endl;
  s << "set size square" << endl;
  s << "set border lw 2" << endl;
  s << "set tics out" << endl;
  s << "set title " << double_quote(title) << " font ',28'" << endl;
  s << "set xlabel 'Reference position (bp)'" << endl;
  s << "set ylabel 'Reference position (bp)'" << endl;
  s << "set xrange [0:" << X.axis_max << "]" << endl;
  s << "set yrange [0:" << Y.axis_max << "]" << endl;
  s << "set xtics (" << build_axis_tics(X) << ") rotate by -45 font ',14'" << endl;
  s << "set ytics (" << build_axis_tics(Y) << ") font ',14'" << endl;
  s << "set grid xtics ytics lc rgb 'gray85' lw 1 back" << endl;

  // seq_id labels: X-bands along the top edge, Y-bands along the left edge (inside the plot).
  int label_id = 1;
  for (const axis_band& bx : X.bands) {
    int64_t xc = bx.global_lo + (bx.hi_local - bx.lo_local) / 2;
    s << "set label " << label_id++ << " " << double_quote(bx.seq_id)
      << " at first " << xc << ", first " << static_cast<int64_t>(Y.axis_max * 0.985)
      << " center font ',14' tc rgb 'gray40' front" << endl;
  }
  for (const axis_band& by : Y.bands) {
    int64_t yc = by.global_lo + (by.hi_local - by.lo_local) / 2;
    s << "set label " << label_id++ << " " << double_quote(by.seq_id)
      << " at first " << static_cast<int64_t>(X.axis_max * 0.015) << ", first " << yc
      << " left font ',14' tc rgb 'gray40' front" << endl;
  }

  // Empty boxes for every (X-band x Y-band) cell; the whitespace gaps stay white ("exploded").
  int obj_id = 1;
  for (const axis_band& bx : X.bands) {
    for (const axis_band& by : Y.bands) {
      int64_t x0 = bx.global_lo, x1 = bx.global_lo + (bx.hi_local - bx.lo_local);
      int64_t y0 = by.global_lo, y1 = by.global_lo + (by.hi_local - by.lo_local);
      s << "set object " << obj_id++ << " rectangle from " << x0 << "," << y0 << " to " << x1 << "," << y1
        << " fs empty border lc rgb 'gray60' lw 1 front" << endl;
    }
  }
  // Light y=x diagonal only in cells whose X-band and Y-band are the same sequence, over the
  // overlapping coordinate range.
  int arrow_id = 1;
  for (const axis_band& bx : X.bands) {
    for (const axis_band& by : Y.bands) {
      if (bx.seq_id != by.seq_id) continue;
      int64_t lo = max(bx.lo_local, by.lo_local), hi = min(bx.hi_local, by.hi_local);
      if (lo > hi) continue;
      int64_t gx0 = bx.global_lo + (lo - bx.lo_local), gy0 = by.global_lo + (lo - by.lo_local);
      int64_t gx1 = bx.global_lo + (hi - bx.lo_local), gy1 = by.global_lo + (hi - by.lo_local);
      s << "set arrow " << arrow_id++ << " from " << gx0 << "," << gy0 << " to " << gx1 << "," << gy1
        << " nohead lc rgb 'gray80' lw 1 dt 2 back" << endl;
    }
  }

  // Transparent open circles (pt 6); ARGB alpha 0xC0 ~= 75% transparent so density builds up.
  vector<string> plot_clauses;
  if (red_count)  plot_clauses.push_back(double_quote(red_table)  + " using 1:2 with points pt 6 ps 0.4 lc rgb '#C0ff0000' notitle");
  if (blue_count) plot_clauses.push_back(double_quote(blue_table) + " using 1:2 with points pt 6 ps 0.4 lc rgb '#C00000ff' notitle");
  if (plot_clauses.empty()) plot_clauses.push_back("-1 notitle");
  s << "plot " << join(plot_clauses, string(", \\\n     ")) << endl;

  string script_name = output_svg + ".gp";
  string log_name    = output_svg + ".gp.log";
  run_gnuplot_script(s.str(), script_name, log_name);
  remove(log_name.c_str());
  remove(blue_table.c_str());
  remove(red_table.c_str());
}

// Parse+validate a "seq_id[:start-end]" region against the finder's targets into (seq,lo,hi),
// clamping to the sequence bounds. Region without a colon means the whole sequence.
static bool parse_validated_region(const discordant_read_finder& finder, const string& region,
                                   string& seq, int64_t& lo, int64_t& hi) {
  string sname; uint32_t ustart = 1, uend = 0;
  if (region.find(':') == string::npos) {
    sname = region;
  } else {
    breseq::parse_region(region, sname, ustart, uend);
  }
  int32_t tid = finder.seq_id_to_target_id(sname);
  if (tid < 0) { cerr << "Unknown reference sequence in region: " << region << endl; return false; }
  int64_t len = finder.target_length(static_cast<uint32_t>(tid));
  lo = (ustart < 1) ? 1 : static_cast<int64_t>(ustart);
  hi = (uend == 0 || static_cast<int64_t>(uend) > len) ? len : static_cast<int64_t>(uend);
  if (lo > hi) { int64_t t = lo; lo = hi; hi = t; }
  seq = sname;
  return true;
}

// Core: build a discordant plot from a BAM given 0, 1, or 2 regions.
//   0 regions -> X = Y = all references
//   1 region  -> Y = region, X = all references
//   2 regions -> Y = region1, X = region2
int draw_discordant_pairs_plot_from_bam(const string& bam_file_name, const string& fasta_file_name,
                                        const vector<string>& regions, const string& output_svg) {
  if (!file_exists(bam_file_name.c_str())) { cerr << "BAM file not found: " << bam_file_name << endl; return -1; }
  if (!file_exists(fasta_file_name.c_str())) { cerr << "FASTA file not found: " << fasta_file_name << endl; return -1; }

  discordant_read_finder finder(bam_file_name, fasta_file_name);

  axis_layout X, Y;
  bool fetch_on_x = true;
  string fetch_region;   // empty => whole BAM
  string title = "Discordant Read Pairs";

  if (regions.empty()) {
    X = finder.all_targets_layout();
    Y = X;
    fetch_on_x = true;
    fetch_region = "";
  } else if (regions.size() == 1) {
    string seq; int64_t lo, hi;
    if (!parse_validated_region(finder, regions[0], seq, lo, hi)) return -1;
    Y = make_region_layout(seq, lo, hi);
    X = finder.all_targets_layout();
    fetch_on_x = false;                                     // fetched over the Y region
    fetch_region = seq + ":" + to_string(lo) + "-" + to_string(hi);
    title += " (Y: " + fetch_region + ")";
  } else {
    string seqY, seqX; int64_t loY, hiY, loX, hiX;
    if (!parse_validated_region(finder, regions[0], seqY, loY, hiY)) return -1;
    if (!parse_validated_region(finder, regions[1], seqX, loX, hiX)) return -1;
    Y = make_region_layout(seqY, loY, hiY);
    X = make_region_layout(seqX, loX, hiX);
    fetch_on_x = true;                                      // fetched over the X region, mate filtered to Y
    fetch_region = seqX + ":" + to_string(loX) + "-" + to_string(hiX);
    title += " (Y: " + seqY + ":" + to_string(loY) + "-" + to_string(hiY) + ", X: " + fetch_region + ")";
  }

  string tmp_csv = output_svg + ".discordant.tmp.csv";
  {
    ofstream out(tmp_csv.c_str());
    ASSERT(out.is_open(), "Could not write to file: " + tmp_csv);
    finder.configure(&X, &Y, fetch_on_x, &out);
    if (fetch_region.empty()) finder.gather_whole_bam();
    else                      finder.gather_region(fetch_region);
  }
  render_discordant_plot(tmp_csv, X, Y, output_svg, title);
  remove(tmp_csv.c_str());
  return 0;
}

// Pipeline entry: whole-genome discordant plot from data/reference.bam for summary.html.
void draw_discordant_pairs_plot(Settings& settings, cReferenceSequences& ref_seq_info) {
  (void)ref_seq_info;   // axis layout is taken from the BAM header (== reference order)
  if (!file_exists(settings.reference_bam_file_name.c_str())) return;
  create_path(settings.evidence_path);
  draw_discordant_pairs_plot_from_bam(settings.reference_bam_file_name,
                                      settings.reference_fasta_file_name,
                                      vector<string>(),
                                      settings.discordant_pairs_plot_file_name);
}


// An AMP row from a gdtools compare table that stands for every copy number of one block, with each
// sample's mean copy number in its column (see tabulate_mutation_frequencies_from_multiple_gds).
// Only when those per-sample columns are what the table shows: a single-column table reads the
// mutation's own [frequency], which is still an ordinary frequency.
static bool amp_shows_mean_copy_numbers(const cDiffEntry& mut, const MutationTableOptions& options)
{
  return (mut._type == AMP) && mut.entry_exists("_amp_merged")
         && ((options.gd_name_list_ref.size() > 1) || options.force_show_sample_headers);
}

// "5,000 bp x 2" -- or, for a merged compare row, the size alone, since the copies are per sample.
static string amp_size_description(const cDiffEntry& mut, bool merged_row, bool with_commas)
{
  string size = with_commas ? commify(mut.get("size")) : mut.get("size");
  if (merged_row) return size + " bp";
  return size + " bp x " + mut.get("new_copy_number");
}

void add_text_fields_to_mutation(cDiffEntry& mut, const MutationTableOptions& options)
{
  //Preflight checks
  ASSERT(mut.entry_exists(GENE_NAME), "Could not find \"gene_name\" field for mutation.");
  //ASSERT(mut.entry_exists(GENE_STRAND), "Could not find \"gene_strand\" field for mutation.");

  // Decide if we are intergenic or not and reformat appropriately
  //  * italics for gene names
  //  * javascript or concatenated gene names as when overlapping many genes
  //  * annotate gene position
  string html_gene_name;
  string html_gene_product;
    
  if (mut[GENE_NAME].find(cReferenceSequences::intergenic_separator) != string::npos ) {
    //
    // Mutation is intergenic. There must be exactly two gene names and strands
    //
    
    vector<string> gene_names = split(mut[GENE_NAME], cReferenceSequences::intergenic_separator);
    vector<string> gene_strands = split(mut[GENE_STRAND], cReferenceSequences::intergenic_separator);
    
    ASSERT(gene_names.size() == 2, "Expected two gene names for intergenic mutation.");
    ASSERT(gene_strands.size() == 2, "Expected two gene strands for intergenic mutation.");
    
    html_gene_name += gene_names[0];
    if (gene_names[0] != cReferenceSequences::no_gene_name) {
      html_gene_name += (gene_strands[0] == cReferenceSequences::gene_strand_reverse_char)
        ? " \u2190"
        : " \u2192";
    }
    html_gene_name += " " + cReferenceSequences::text_intergenic_separator + " ";
    if (gene_names[1] != cReferenceSequences::no_gene_name) {
      html_gene_name += (gene_strands[1] == cReferenceSequences::gene_strand_reverse_char)
        ? "\u2190 "
        : "\u2192 ";
    }
    html_gene_name += gene_names[1];
    
    html_gene_product = mut[GENE_PRODUCT];
    
  } else if ( (mut[GENE_NAME].find(cReferenceSequences::gene_range_separator) != string::npos )
             || ((mut[GENE_NAME][0] == '[') && (mut[GENE_NAME][mut[GENE_NAME].size()-1] == ']')) )
  {
    //
    // Mutation covers a range of genes, including a large deletion overlapping one gene in brackets
    //
    
    // IMPORTANT: gene names are stored as a list in GENE_PRODUCT not GENE_NAME in this case
    vector<string> gene_names = split(mut[GENE_PRODUCT], cReferenceSequences::gene_list_separator);
    
    if (mut[GENE_NAME].find(cReferenceSequences::gene_range_separator) != string::npos ) {
      // multiple genes
      html_gene_name = gene_names.front() + cReferenceSequences::gene_range_separator + gene_names.back();
    } else {
      // one gene in brackets
      html_gene_name = gene_names.front();
    }
    
    
    string sJoinedGeneList = join(gene_names, cReferenceSequences::text_gene_list_separator + " ");
    
    // If the product contains more than a set number of genes, show the number of genes
    // and, if javascript is enabled, hide the gene names until a button is pushed.
    
    if (gene_names.size() < 15) {
      html_gene_product = sJoinedGeneList;
    } else {
        html_gene_product = to_string(gene_names.size()) + " genes; ";
        html_gene_product += sJoinedGeneList;
    }
    
  } else  {
    //
    // Mutation impacts one gene or a set of overlapping genes
    //
    
    vector<string> gene_name_lists = split(mut[GENE_NAME], cReferenceSequences::multiple_separator);
    vector<string> gene_strands = split(mut[GENE_STRAND], cReferenceSequences::multiple_separator);
      
    // add italics  and gene strands if there are true gene names
    vector<string> html_gene_names;
    
    for(size_t i = 0; i<gene_name_lists.size(); i++) {
      
      string this_gene_name = gene_name_lists[i];
      
      if (this_gene_name != cReferenceSequences::no_gene_name) {
        string this_html_gene_name = this_gene_name;
        if (i < gene_strands.size()) {
          this_html_gene_name += (gene_strands[i] == cReferenceSequences::gene_strand_reverse_char) ? " \u2190" : " \u2192";
        }
        html_gene_names.push_back(this_html_gene_name);

      } else {
        html_gene_names.push_back(this_gene_name);
      }
    }
      
    html_gene_name = join(html_gene_names, cReferenceSequences::text_multiple_separator);
    html_gene_product = substitute(mut[GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::text_multiple_separator);
  }
  
  // This four fields are filled by the code below
  
  string html_seq_id = mut[SEQ_ID];
  string html_position = mut[POSITION];
  
  string html_mutation;
  string html_mutation_annotation = text_formatted_mutation_annotation(mut); // Do NOT make nonbreaking
  
  // build 'mutation' column = description of the genetic change
  switch (mut._type)
  {
    case SNP:{
      html_mutation = mut["ref_seq"] + "\u2192" + mut[NEW_SEQ];
    } break;
      
    case INS:{
      if (mut.entry_exists("repeat_seq")) {
        // alternative way of depicting
        html_mutation = "(" + mut["repeat_seq"] + ")" + mut["repeat_ref_copies"] + "\u2192" + mut["repeat_new_copies"];
        //cell_mutation = mut["repeat_seq"] + "&times;" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"];
      }
      // If repeat seq is very long, it will not be present
      else if (mut.entry_exists("repeat_length")) {
        html_mutation = "(" + mut["repeat_length"] + " bp)" + mut["repeat_ref_copies"] + "\u2192" + mut["repeat_new_copies"];
      }
      else if (options.detailed || (mut["new_seq"].size() <= options.max_nucleotides_to_show_in_tables)) {
        html_mutation = "\u200B+" + mut[NEW_SEQ];
      } else {
        html_mutation = "\u200B+" + s(mut[NEW_SEQ].size()) + " bp";
      }
    } break;
      
    case DEL:{
      
      if (mut.entry_exists("repeat_seq")) {
        // alternative way of depicting
        if (mut["repeat_seq"].size() > 12) {
          html_mutation = "(" + to_string<int32_t>(mut["repeat_seq"].size()) + "-bp)" + mut["repeat_ref_copies"] + "\u2192" + mut["repeat_new_copies"];
        } else {
          html_mutation = "(" + mut["repeat_seq"] + ")" + mut["repeat_ref_copies"] + "\u2192" + mut["repeat_new_copies"];
        }
        //cell_mutation = mut["repeat_seq"] + "&times;" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"];
      }
      else {
        html_mutation = "\u0394" + mut["size"] + " bp";
        
        string annotation_str;
        
        // special annotation for mediated- and between repeat elements
        if (mut.entry_exists("mediated"))
          annotation_str = html_format_repeat_name(mut["mediated"]) + "-mediated";
        if (mut.entry_exists("between"))
          annotation_str = "between " + html_format_repeat_name(mut["between"]);
        // default
        if(annotation_str.empty()) {
          annotation_str = mut["gene_position"];
        }
        html_mutation_annotation =  annotation_str;
      }
    } break;
      
    case SUB:{
      if (options.detailed || (mut["new_seq"].size() <= 4)) {
        html_mutation = mut["size"] + " bp \u2192" + mut["new_seq"];
      } else {
        html_mutation = mut["size"] + " bp \u2192" + s(mut["new_seq"].size()) + " bp";
      }
    } break;
      
    case CON:
    case INT:{
      html_mutation = mut["size"] + " bp → " + mut["region"];
    } break;
      
    case MOB:{
      stringstream s;
      
      stringstream s_start;
      if (mut.entry_exists("ins_start")) {
        s_start << "+" << mut["ins_start"] << " ";
      }
      if (mut.entry_exists("del_start")) {
        s_start << "\u0394" << mut["del_start"] << " bp ";
      }
      if (!(s_start.str()).empty()) {
        s << s_start.str() << ":: ";
      }
      
      s << html_format_repeat_name(mut["repeat_name"]) << " (";
      switch (from_string<int32_t>(mut["strand"]))
      {
        case -1:
          s << "–";
          break;
        case 0:
          s << "?";
          break;
        case +1:
          s << "+";
          break;
      }
      s << ")";
      
      if (mut.entry_exists("indeterminate_duplication_size")) {
        s << " ? bp";
      } else if (from_string<int32_t>(mut["duplication_size"]) > 0) {
        s << " +" << mut["duplication_size"] << " bp";
      } else if (from_string<int32_t>(mut["duplication_size"]) < 0) {
        s << " \u0394" << abs(from_string<int32_t>(mut["duplication_size"])) << " bp";
      }

      stringstream s_end;
      if (mut.entry_exists("del_end")) {
        s_end << " \u0394" << mut["del_end"] << " bp";
      }
      if (mut.entry_exists("ins_end")) {
        s_end << " +" << mut["ins_end"];
      }
      if (!(s_end.str()).empty()) {
        s << " ::" << s_end.str();
      }

      html_mutation = s.str();
    } break;
      
    case INV:{
      html_mutation = mut["size"] + " bp inversion";
      
      html_gene_name = substitute(html_gene_name, cReferenceSequences::html_multiple_separator, " / ");
      html_gene_product = substitute(html_gene_product, cReferenceSequences::html_multiple_separator, " / ; ");

      string annotation_str;
      if (mut.entry_exists("between"))
        annotation_str = "between " + html_format_repeat_name(mut["between"]);
      // default
      if(annotation_str.empty()) {
        annotation_str = mut["gene_position"];
      }
      html_mutation_annotation = annotation_str;
      
    } break;
      
    case AMP:{
      // The text fields feed gdtools COMPARE's TABLE, which always shows the per-sample columns, so
      // the merge marker alone decides (MutationTableOptions there carries no sample names).
      html_mutation = amp_size_description(mut, mut.entry_exists("_amp_merged"), false);
      html_mutation_annotation =
      from_string<uint32_t>(mut["new_copy_number"]) == 2 ?
      "duplication" : "amplification";
      html_mutation_annotation += amp_between_description(mut);
    } break;
      
    default:
      break;
  }

  // This is the order of the columns shown in a results table
  mut["TEXT_SEQ_ID"] = html_seq_id;
  mut["TEXT_POSITION"] = html_position;
  mut["TEXT_GENE_NAME"] = html_gene_name;
  mut["TEXT_MUTATION"] = html_mutation;
  mut["TEXT_MUTATION_ANNOTATION"] = html_mutation_annotation;
  mut["TEXT_GENE_NAME"] = html_gene_name;
  mut["TEXT_GENE_PRODUCT"] = html_gene_product;
}
void add_html_fields_to_mutation(cDiffEntry& mut, const MutationTableOptions& options)
{
  
  //Preflight checks
  ASSERT(mut.entry_exists(GENE_NAME), "Could not find \"gene_name\" field for mutation.");
  //ASSERT(mut.entry_exists(GENE_STRAND), "Could not find \"gene_strand\" field for mutation.");

  // Decide if we are intergenic or not and reformat appropriately
  //  * italics for gene names
  //  * javascript or concatenated gene names as when overlapping many genes
  //  * annotate gene position
  string html_gene_name;
  string html_gene_product;
    
  if (mut[GENE_NAME].find(cReferenceSequences::intergenic_separator) != string::npos ) {
    //
    // Mutation is intergenic. There must be exactly two gene names and strands
    //
    
    vector<string> gene_names = split(mut[GENE_NAME], cReferenceSequences::intergenic_separator);
    vector<string> gene_strands = split(mut[GENE_STRAND], cReferenceSequences::intergenic_separator);
    
    ASSERT(gene_names.size() == 2, "Expected two gene names for intergenic mutation.");
    ASSERT(gene_strands.size() == 2, "Expected two gene strands for intergenic mutation.");
    
    html_gene_name += "<i>" + gene_names[0] + "</i>";
    if (gene_names[0] != cReferenceSequences::no_gene_name) {
      html_gene_name += (gene_strands[0] == cReferenceSequences::gene_strand_reverse_char)
        ? "&nbsp;&larr;"
        : "&nbsp;&rarr;";
    }
    html_gene_name += "&nbsp;";
    html_gene_name += cReferenceSequences::html_intergenic_separator;
    if (gene_names[1] != cReferenceSequences::no_gene_name) {
      html_gene_name += (gene_strands[1] == cReferenceSequences::gene_strand_reverse_char)
        ? "&nbsp;&larr;"
        : "&nbsp;&rarr;";
    }
    html_gene_name += "&nbsp;";
    html_gene_name += "<i>" + gene_names[1] + "</i>";;
    
    html_gene_product = mut[GENE_PRODUCT];
    
  } else if ( (mut[GENE_NAME].find(cReferenceSequences::gene_range_separator) != string::npos )
             || ((mut[GENE_NAME][0] == '[') && (mut[GENE_NAME][mut[GENE_NAME].size()-1] == ']')) )
  {
    //
    // Mutation covers a range of genes, including a large deletion overlapping one gene in brackets
    //
    
    // IMPORTANT: gene names are stored as a list in GENE_PRODUCT not GENE_NAME in this case
    vector<string> gene_names = split(mut[GENE_PRODUCT], cReferenceSequences::gene_list_separator);
  
    // add italics if there are true gene names
    for(vector<string>::iterator it = gene_names.begin(); it != gene_names.end(); it++) {
      if (*it != cReferenceSequences::no_gene_name) {
        *it = "<i>" + *it + "</i>";
      }
    }
    
    if (mut[GENE_NAME].find(cReferenceSequences::gene_range_separator) != string::npos ) {
      // multiple genes
      html_gene_name = gene_names.front() + cReferenceSequences::gene_range_separator + gene_names.back();
    } else {
      // one gene in brackets
      html_gene_name = gene_names.front();
    }
    
    
    string sJoinedGeneList = join(gene_names, cReferenceSequences::html_gene_list_separator + " ");
    
    // If the product contains more than a set number of genes, show the number of genes
    // and, if javascript is enabled, hide the gene names until a button is pushed.
    
    if (gene_names.size() < 15) {
      html_gene_product = sJoinedGeneList;
    } else {
      
      if (options.no_javascript) {
        html_gene_product = "<b>" + to_string(gene_names.size()) + " genes</b><br>";
        html_gene_product += sJoinedGeneList;
      } else {
        //javascript version
        string id = "gene_hide_" + to_string(mut._type) + "_" + mut._id;
        string button_id = id + "_button";
        html_gene_product = "<b>" + to_string(gene_names.size()) + " genes </b>"
        + "<noscript>" + sJoinedGeneList+ "</noscript>"
        + "<div id=\"" + id + "\" class=\"hidden\">"
        + sJoinedGeneList + "</div>"
        + "<input id=\"" + button_id + "\" type=\"button\" onclick=\"hideTog('" + id + "');showTog('" + button_id + "')\" value=\"Show\" />";
      }
    }
    
  } else  {
    //
    // Mutation impacts one gene or a set of overlapping genes
    //
    
    vector<string> gene_name_lists = split(mut[GENE_NAME], cReferenceSequences::multiple_separator);
    vector<string> gene_strands = split(mut[GENE_STRAND], cReferenceSequences::multiple_separator);
      
    // add italics  and gene strands if there are true gene names
    vector<string> html_gene_names;
    
    for(size_t i = 0; i<gene_name_lists.size(); i++) {
      
      string this_gene_name = gene_name_lists[i];
      
      if (this_gene_name != cReferenceSequences::no_gene_name) {
        string this_html_gene_name = "<i>" + this_gene_name + "</i>";
        if (i < gene_strands.size()) {
          this_html_gene_name += (gene_strands[i] == cReferenceSequences::gene_strand_reverse_char) ? "&nbsp;&larr;" : "&nbsp;&rarr;";
        }
        html_gene_names.push_back(this_html_gene_name);

      } else {
        html_gene_names.push_back(this_gene_name);
      }
    }
      
    html_gene_name = join(html_gene_names, cReferenceSequences::html_multiple_separator);
    html_gene_product = substitute(mut[GENE_PRODUCT], cReferenceSequences::multiple_separator, cReferenceSequences::html_multiple_separator);
  }
  
  // htmlize as the final step
  html_gene_name = htmlize(html_gene_name);
  html_gene_product = htmlize(html_gene_product);

  
  // This four fields are filled by the code below
  
  string html_seq_id = nonbreaking(mut[SEQ_ID]);
  string html_position = commify(mut[POSITION]);
  
  string html_mutation;
  string html_mutation_annotation = html_formatted_mutation_annotation(mut); // Do NOT make nonbreaking
  
  // build 'mutation' column = description of the genetic change
  switch (mut._type)
  {
    case SNP:{
      html_mutation = mut["ref_seq"] + "&rarr;" + mut[NEW_SEQ];
    } break;
      
    case INS:{
      if (mut.entry_exists("repeat_seq")) {
        // alternative way of depicting
        html_mutation = "(" + mut["repeat_seq"] + ")" + "<sub>" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"] + "</sub>";
        //cell_mutation = mut["repeat_seq"] + "&times;" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"];
      }
      // If repeat seq is very long, it will not be present
      else if (mut.entry_exists("repeat_length")) {
        html_mutation = "(" + mut["repeat_length"] + " bp)" + "<sub>" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"] + "</sub>";
      }
      else if (options.detailed || (mut["new_seq"].size() <= options.max_nucleotides_to_show_in_tables)) {
        html_mutation = "+" + mut[NEW_SEQ];
      } else {
        html_mutation = "+" + s(mut[NEW_SEQ].size()) + " bp";
      }
    } break;
      
    case DEL:{
      
      if (mut.entry_exists("repeat_seq")) {
        // alternative way of depicting
        if (mut["repeat_seq"].size() > 12) {
          html_mutation = "(" + to_string<int32_t>(mut["repeat_seq"].size()) + "-bp)" + "<sub>" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"] + "</sub>";
        } else {
          html_mutation = "(" + mut["repeat_seq"] + ")" + "<sub>" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"] + "</sub>";
        }
        //cell_mutation = mut["repeat_seq"] + "&times;" + mut["repeat_ref_copies"] + "&rarr;" + mut["repeat_new_copies"];
      }
      else {
        html_mutation = nonbreaking("&Delta;" + commify(mut["size"]) + " bp");
        
        string annotation_str;
        
        // special annotation for mediated- and between repeat elements
        if (mut.entry_exists("mediated"))
          annotation_str = html_format_repeat_name(mut["mediated"]) + "-mediated";
        if (mut.entry_exists("between"))
          annotation_str = "between " + html_format_repeat_name(mut["between"]);
        // default
        if(annotation_str.empty()) {
          annotation_str = nonbreaking(mut["gene_position"]);
        }
        html_mutation_annotation =  nonbreaking(annotation_str);
      }
    } break;
      
    case SUB:{
      if (options.detailed || (mut["new_seq"].size() <= 4)) {
        html_mutation = nonbreaking(mut["size"] + " bp&rarr;" + mut["new_seq"]);
      } else {
        html_mutation = nonbreaking(mut["size"] + " bp&rarr;" + s(mut["new_seq"].size()) + " bp");
      }
    } break;
      
    case CON:
    case INT: {
      html_mutation = nonbreaking(mut["size"] + " bp&rarr;" + mut["region"]);
    } break;
      
    case MOB:{
      stringstream s;
      
      stringstream s_start;
      if (mut.entry_exists("ins_start")) {
        s_start << "+" << mut["ins_start"] << " ";
      }
      if (mut.entry_exists("del_start")) {
        s_start << "&Delta;" << mut["del_start"] << " bp ";
      }
      if (!(s_start.str()).empty()) {
        s << s_start.str() << ":: ";
      }
      
      s << html_format_repeat_name(mut["repeat_name"]) << " (";
      switch (from_string<int32_t>(mut["strand"]))
      {
        case -1:
          s << "–";
          break;
        case 0:
          s << "?";
          break;
        case +1:
          s << "+";
          break;
      }
      s << ")";
      
      if (mut.entry_exists("indeterminate_duplication_size")) {
        s << " ? bp";
      } else if (from_string<int32_t>(mut["duplication_size"]) > 0) {
        s << " +" << mut["duplication_size"] << " bp";
      } else if (from_string<int32_t>(mut["duplication_size"]) < 0) {
        s << " &Delta;" << abs(from_string<int32_t>(mut["duplication_size"])) << " bp";
      }

      stringstream s_end;
      if (mut.entry_exists("del_end")) {
        s_end << " &Delta;" << mut["del_end"] << " bp";
      }
      if (mut.entry_exists("ins_end")) {
        s_end << " +" << mut["ins_end"];
      }
      if (!(s_end.str()).empty()) {
        s << " ::" << s_end.str();
      }

      html_mutation = nonbreaking(s.str());
    } break;
      
    case INV:{
      html_mutation = nonbreaking(commify(mut["size"]) + " bp inversion");
      
      html_gene_name = substitute(html_gene_name, cReferenceSequences::html_multiple_separator, " &#8634; ");
      html_gene_product = substitute(html_gene_product, cReferenceSequences::html_multiple_separator, " &#8634; ");

      string annotation_str;
      if (mut.entry_exists("between"))
        annotation_str = "between " + html_format_repeat_name(mut["between"]);
      // default
      if(annotation_str.empty()) {
        annotation_str = nonbreaking(mut["gene_position"]);
      }
      html_mutation_annotation =  nonbreaking(annotation_str);
      
    } break;
      
    case AMP:{
      html_mutation = nonbreaking(amp_size_description(mut, amp_shows_mean_copy_numbers(mut, options), true));
      html_mutation_annotation =
      from_string<uint32_t>(mut["new_copy_number"]) == 2 ?
      "duplication" : "amplification";
      html_mutation_annotation += nonbreaking(amp_between_description(mut));
    } break;
      
    default:
      break;
  }

  // This is the order of the columns shown in a results table
  mut[HTML_SEQ_ID] = html_seq_id;
  mut[HTML_POSITION] = html_position;
  mut[HTML_GENE_NAME] = html_gene_name;
  mut[HTML_MUTATION] = html_mutation;
  mut[HTML_MUTATION_ANNOTATION] = html_mutation_annotation;
  mut[HTML_GENE_NAME] = html_gene_name;
  mut[HTML_GENE_PRODUCT] = html_gene_product;
}
  
/*
 * =====================================================================================
 *        Class:  Html_Mutation_Table_String
 *  Description:
 * =====================================================================================
 */
Html_Mutation_Table_String::Html_Mutation_Table_String(
                                                       const Settings& settings,
                                                       const cGenomeDiff& gd,
                                                       const diff_entry_list_t& list_ref,
                                                       const MutationTableOptions& options
                                                       )
  : string()
  , total_cols(0)
  , settings(settings)
  , gd(gd)
  , list_ref(list_ref)
  , options(options)
{
  (*this) += "<!--Output Html_Mutation_Table_String-->\n";
  // Freeze the position/mutation columns only for the multi-sample gdtools
  // COMPARE/ANNOTATE table (one frequency column per sample), which can get very wide.
  bool sticky_left_cols =
      (options.gd_name_list_ref.size() > 1) || options.force_show_sample_headers;
  (*this) += "<div id=\"mutation_list\"";
  if (sticky_left_cols) (*this) += " class=\"compare_table\"";
  (*this) += ">\n";
  // Opaque strips over the page's left and top margins so cells scrolling under the frozen
  // block / sticky header don't peek through the gaps at the viewport edges. The top strip
  // also covers the band to the right of the (viewport-width, horizontally scrolling) search
  // header. Their sizes are set at runtime by the alignSticky* functions.
  if (sticky_left_cols) {
    (*this) += "<div class=\"sticky_left_mask\"></div>\n";
    (*this) += "<div class=\"sticky_top_mask\"></div>\n";
  }
  (*this) += "<table class=\"report_table\" border=\"0\" cellspacing=\"1\" cellpadding=\"3\">\n";
  this->Header_Line();
  this->Item_Lines();
  (*this) += "</table></div>\n";
}

/*
 *--------------------------------------------------------------------------------------
 *       Class:  Html_Mutation_Table_String
 *      Method:  Html_Mutation_Table_String :: Header_Line
 * Description:
 *--------------------------------------------------------------------------------------
 */
void Html_Mutation_Table_String::Header_Line(bool print_main_header)
{
  // #####################
  // #### HEADER LINE ####
  // #####################
  
  string header_text = ((list_ref.size() > 1) ? "Predicted mutations" : "Predicted mutation");

  stringstream ss; //<! Main Build Object for Function

  // There are three possibilities for the frequency column(s)
  // (1) We don't want it at all. (Single genome no poly prediction)
  vector<string> freq_header_list;

  if ( (options.gd_name_list_ref.size() > 1) || (options.force_show_sample_headers)) {
    freq_header_list = options.gd_name_list_ref;
  }
  else if(settings.polymorphism_prediction || options.force_frequencies_for_one_reference) {
    freq_header_list = make_vector<string>("freq");
  }

  if (settings.lenski_format) {
    vector<string> header_list = split(freq_header_list.front(), "|");
    size_t header_rows = header_list.size() - 1; //!< -1 is necessary for C++

    total_cols = 7 + freq_header_list.size() ;
    if(!options.one_ref_seq) total_cols += 1;
    if(!settings.no_evidence) total_cols += 1;

    for (size_t i = 1; i <= header_rows; i++) {
     ss << "<!-- Header Line -->" << endl;
     ss << "<tr>" << endl;
      if(!settings.no_evidence)
        ss << th(CLASS_EVIDENCE, "evidence") << endl;
      if(!options.one_ref_seq)
       ss << th(CLASS_SEQ_ID, nonbreaking("seq id")) << endl;

      ss << th( CLASS_POSITION, (header_rows == i) ? "position" : "") << endl;
      ss << th( CLASS_MUTATION, (header_rows == i) ? "mutation" : "") << endl;
      ss << th( CLASS_ANNOTATION, (header_rows == i) ? "annotation" : "") << endl;
      ss << th( CLASS_GENE, (header_rows == i) ? "gene" : "") << endl;
      ss << th(string(CLASS_DESCRIPTION)+string(" width=\"100%\""), (header_rows == i) ? "description" : "") << endl;
      for (vector<string>::iterator itr = freq_header_list.begin(); itr != freq_header_list.end(); itr++) {
        string& freq_header_item(*itr);

        vector<string> header_list = split(freq_header_item, "|");
        string this_header_string = header_list[i-1];
        while(this_header_string.find("_") != string::npos)
        {
          size_t pos = this_header_string.find("_");
          this_header_string.replace(pos, 1, "&nbsp;");//TODO confim "_" is 1 char
        }
        string this_header_string_1 = header_list.front();
        string this_header_string_2 = header_list[1];

        string color = "black";
  
        if( this_header_string_1 == "UC" )
        color = "gray";
        else if( this_header_string_1 == "clade_1" )
        color = "green";
        else if( this_header_string_1 == "clade_2" )
          color = "blue";
        else if( this_header_string_1 == "clade_3" &&
                 (this_header_string_2 == "ZDB483" ||
                 this_header_string_2 == "ZDB30") )
          color = "orange";
        else if( this_header_string_1 == "clade_3" )
          color = "red";

        ss << th("style=\"background-color:" + color + "\"", this_header_string) << endl;
        ss << th(this_header_string) << endl;
      }
      ss << th(CLASS_POSITION , header_rows == i ? "position" : "") << endl;
      ss << "</tr>" << endl;
    }
  } else {
    total_cols = 5 + freq_header_list.size();
    if (!options.one_ref_seq)
      total_cols += 1;

    if (!settings.no_evidence)
      total_cols += 1;


    ss <<  "<tr>" << endl;
    if (!settings.no_evidence)
      ss << th(CLASS_EVIDENCE ,"evidence") << endl;

    if(!options.one_ref_seq)
      ss << th(CLASS_SEQ_ID, nonbreaking("seq id")) << endl;

    ss << th(CLASS_POSITION, "position") << endl;
    ss << th(CLASS_MUTATION, "mutation") << endl;

    if(freq_header_list.size() > 0) {
      for (vector<string>::iterator itr = freq_header_list.begin() ;
          itr != freq_header_list.end() ; itr++) {
        string& freq_header_item = *itr;
        ss << th(CLASS_FREQ, freq_header_item) << endl;
      }
    }
 
    ss << th(CLASS_ANNOTATION, "annotation") << endl;
    ss << th(CLASS_GENE, "gene") << endl;
    ss << th(string(CLASS_DESCRIPTION)+string(" width=\"100%\""),"description") << endl;
    ss << "</tr>" << endl;
  }

  if (print_main_header) (*this) += "<thead>\n";
  if(print_main_header && (header_text != ""))
    (*this) += tr(th("colspan=\"" + to_string(total_cols) + "\" align=\"left\" class=\"mutation_header_row\"", header_text));

  ss << endl;
  (*this) += ss.str();
  if (print_main_header) (*this) += "</thead>\n";
}
//===============================================================================
//       CLASS: Html_Mutation_Table_String
//      METHOD: Item_Lines
// DESCRIPTION:
//===============================================================================
void Html_Mutation_Table_String::Item_Lines()
{
// #   ####################
// #   #### ITEM LINES ####
// #   ####################
// #
  size_t row_num = 0;
  bool any_gene_conversion_candidate = false;

  stringstream ss;
  ss << "<!-- Item Lines -->" << endl;
  ss << "<tbody class=\"list\">" << endl;
  (*this) += ss.str();
  ss.str("");
  for (diff_entry_list_t::const_iterator itr = list_ref.begin(); itr != list_ref.end(); itr ++) {
    // We must create a copy here and annotate it to be safe for multithreading!
    cDiffEntry mut(**itr);

    if ((row_num != 0) && (options.repeat_header != 0) && (row_num % options.repeat_header == 0)) {
      Header_Line(false); // don't print main header again
    }
    
    row_num++;
        
    // Build Evidence Column
    string evidence_string;
    if (!settings.no_evidence) {
      bool already_added_RA = false;
       
      diff_entry_list_t in_evidence_list = gd.in_evidence_list(mut);
      
      for (diff_entry_list_t::iterator evitr = in_evidence_list.begin(); evitr != in_evidence_list.end(); evitr ++) {
        cDiffEntry& evidence_item = **evitr;

        if (evidence_item._type == RA) {
          if (already_added_RA)
            continue;
          else
            already_added_RA = true;
        }

        // LN is shown on the evidence page of the mutation it supports, under the RA table there,
        // and is not itself linked from the mutation table.
        if (evidence_item._type == LN) continue;

        if (!evidence_string.empty()) evidence_string += "&nbsp;";
        
        // This will be empty if we are in the mode where we don't create evidence files.
        if (evidence_item[_EVIDENCE_FILE_NAME].size()) {
          evidence_string += a(options.relative_link + evidence_item[_EVIDENCE_FILE_NAME], to_string(evidence_item._type));
        } else {
          evidence_string += to_string(evidence_item._type);
        }
      }
    }
  
    string row_class = "normal_table_row";
    if (options.gd_name_list_ref.size() > 1) {
      row_class = "alternate_table_row_" + to_string(row_num % 2);
    }
    
    // There are three possibilities for the frequency column(s)
    // (1) We don't want it at all. (Single genome no poly prediction)
    vector<string> freq_list;
    const bool mean_copy_numbers = amp_shows_mean_copy_numbers(mut, options);
    vector<bool> fixed_list;

    // (2) We are in compare mode and need a column for each file
    if ((options.gd_name_list_ref.size() > 1) || (options.force_show_sample_headers)) {
      //for each gd
      bool any_polymorphic = false;
      for (uint32_t j = 0; j < options.gd_name_list_ref.size(); j++) {
        string base_name = options.gd_name_list_ref[j];
        string key = "frequency_" + base_name;
        freq_list.push_back(mut.count(key) ? mut[key] : "0");
        fixed_list.push_back(mut.entry_exists("_fixed_" + base_name));

        // A frequency strictly between 0 and 1. Cells can also hold '?', 'D', 'H', 'NA', or be
        // empty, so parse strictly. A merged AMP row holds mean copy numbers, not frequencies.
        const string& f = freq_list.back();
        if (!mean_copy_numbers && !f.empty()) {
          char* parse_end = NULL;
          double value = strtod(f.c_str(), &parse_end);
          if ((*parse_end == '\0') && (value > 0.0) && (value < 1.0)) any_polymorphic = true;
        }
      }
      // Highlight the row if the mutation is polymorphic in any sample
      if (any_polymorphic) row_class = "polymorphism_table_row";
    }
    
    // (3) We want a single column (polymorphism prediction)
    else if (settings.polymorphism_prediction || options.force_frequencies_for_one_reference) {
      // polymorphisms get highlighted
      if(mut.entry_exists(FREQUENCY) && (from_string<double>(mut[FREQUENCY]) != 1.0)) {
        row_class = "polymorphism_table_row";
        freq_list.push_back(mut[FREQUENCY]);
      }
      else // frequencies of other entries assumed to be 1.00
      {
        freq_list.push_back("1");
      }
    }
      
    // ### marshal cells defined depending on mutation type/Users/jbarrick/src/breseq/src/c/breseq/alignment_output.cpp
    
    add_html_fields_to_mutation(mut, options);
    
    // ###### PRINT THE TABLE ROW ####
    // Emit a hidden, render-safe data-key (<id>_<type>_<position>) so a downstream tool
    // can find/replace a row by its mutation key (matches gdtools PHYLOGENY's key file).
    // A mutation that could be part of a gene conversion that was not called as one is light blue,
    // unless the row is already colored as a polymorphism.
    string row_title;
    if (mut.entry_exists(POSSIBLE_DONORS)) {
      any_gene_conversion_candidate = true;
      if (row_class != "polymorphism_table_row") row_class = "gene_conversion_candidate_table_row";
      row_title = " title=\"" + possible_donors_note(mut) + "\"";
    }
    ss << endl << "<!-- Print The Table Row -->" << endl;
    ss << start_tr("class=\"" + row_class + "\" data-key=\"" + mut.to_key() + "\"" + row_title) << endl;

    if (!settings.no_evidence) {
      
      ss << td(string(CLASS_EVIDENCE)+" "+string(ALIGN_CENTER), evidence_string) << "<!-- Evidence -->" << endl;
    }
    if (!options.one_ref_seq) {
      ss << td(string(CLASS_SEQ_ID)+" "+ALIGN_CENTER, mut[HTML_SEQ_ID]) << "<!-- Seq_Id -->" << endl;
    }
    
    // Embellish with insert position and phylogeny ID information.
    string position_str = html_coordinate(mut, POSITION, mut[HTML_POSITION]);
    if (mut.entry_exists(INSERT_POSITION) && !mut.entry_exists("_dont_print_insert_position") ) {
      if (mut[INSERT_POSITION] != "0") {
        position_str += nonbreaking(":" + mut[INSERT_POSITION]);
      }
    }
    ss << td(string(CLASS_POSITION)+" "+string(ALIGN_RIGHT)+" "+string(POSITION_ATTR)+"=\""+mut[POSITION] + "\"", position_str) << "<!-- Position -->" << endl;
    
    string mutation_str = mut[HTML_MUTATION];
    if (mut.entry_exists(PHYLOGENY_ID)) {
      if (mut[PHYLOGENY_ID] != "0") {
        mutation_str += nonbreaking(" #" + mut[PHYLOGENY_ID]);
      }
    }
    ss << td(string(CLASS_MUTATION)+" "+string(ALIGN_CENTER), mutation_str) << "<!-- Cell Mutation -->" << endl;
          
    if (settings.lenski_format) {
      ss << "<!-- Lenski_Format -->" << endl;
      ss << td(string(CLASS_ANNOTATION)+" "+string(ALIGN_CENTER), mut[HTML_MUTATION_ANNOTATION]) << endl;
      ss << td(string(CLASS_GENE)+" "+string(ALIGN_CENTER), mut[HTML_GENE_NAME]) << endl;
      ss << td(string(CLASS_DESCRIPTION)+" "+string(ALIGN_LEFT), mut[HTML_GENE_PRODUCT]) << endl;
    }
    
    //Need if statement for C++
    if (freq_list.size() >= 1 && !freq_list[0].empty()) {
      ss << freq_cols(freq_list, mean_copy_numbers, fixed_list) << endl;
    }
    if (settings.lenski_format) {
      ss << "<!-- Lenski Format -->" << endl;
      ss << td(string(CLASS_POSITION)+" "+string(ALIGN_CENTER), html_coordinate(mut, POSITION, mut[HTML_POSITION])) << endl;
    } else {
      ss << td(string(CLASS_ANNOTATION)+" "+string(ALIGN_CENTER), mut[HTML_MUTATION_ANNOTATION]) << endl;
      ss << td(string(CLASS_GENE)+" "+string(ALIGN_CENTER), mut[HTML_GENE_NAME]) << endl;
      ss << td(string(CLASS_DESCRIPTION)+" "+string(ALIGN_LEFT), mut[HTML_GENE_PRODUCT]) << endl;
    }
    ss << end_tr() << endl;
    
    
    ss << "<!-- End Table Row -->" << endl;
    
    (*this) += ss.str();
    ss.str("");
    
  } //##### END TABLE ROW ####
  
  ss << "</tbody>" << endl;

  if (any_gene_conversion_candidate) {
    ss << "<tr class=\"gene_conversion_candidate_table_row\">" << endl;
    ss << td("colspan=\"" + to_string(total_cols) + "\"",
             "Light blue: possible gene conversion. The change makes this sequence match another copy of it in the reference. Hover over a row for the possible donors; the evidence page lists them all.");
    ss << "</tr>" << endl;
  }
  
  if (options.legend_row) {
    ss << "<tr>" << endl;
    ss << td("colspan=\"" + to_string(total_cols) + "\"",
                    b("Evidence codes: RA = read alignment, MC = missing coverage, JC = new junction, SC = soft clipping"));
    ss << "</tr>" << endl;
  }
  
  (*this) += ss.str();
}
// #
//===============================================================================
//       CLASS: Html_Mutation_Table_String
//      METHOD: freq_to_string
// DESCRIPTION: Helper function used in Item_Lines
//===============================================================================
string Html_Mutation_Table_String::freq_to_string(const string& freq, bool multiple_columns)
{
  if (freq == "?")
    return "?";
  
  if (freq == "D")
    return "&Delta;";
  
  if (freq == "H")
    return "H";

  if (freq == "NA")
    return "NA";
  
  // Leave blank if there are multiple columns (for gdtools ANNOTATE comparing files)
  if (multiple_columns && (from_string<double>(freq) == 0.0))
    return "";

  stringstream ss;
  if (from_string<double>(freq) == 1.0 || freq.empty())
    ss << "100%";

  else if (from_string<double>(freq) == 0.0)
    // Exactly zero has no significant figures to show, so show none. The branch below cannot
    // handle it: log(0) is -infinity, so the computed precision is infinite and casting it to
    // int32_t is undefined behavior -- in practice it fell through to the stream's default and
    // printed "0.000000%".
    ss << "0%";

  else { // want to show at minimum: one decimal place and two significant figures
    double conv_freq = from_string<double>(freq) * 100;

    double first_digit_magnitude = ceil(-log(conv_freq) / log(10));

    //ss.width(4);
    ss.setf(ios_base::fixed);
    ss.precision( max(1, static_cast<int32_t>(first_digit_magnitude)+1));
    ss << conv_freq << "%";

  }
  return ss.str();
}

//===============================================================================
//       CLASS: Html_Mutation_Table_String
//      METHOD: freq_range_to_string
// DESCRIPTION: Confidence limits on a frequency, as "X.X-X.X%", for the evidence
//              tables' range column.
//===============================================================================
string Html_Mutation_Table_String::freq_range_to_string(const string& lower, const string& upper)
{
  // MUST come first. freq_to_string() maps an empty string to "100%", so an entry that carries no
  // bounds -- a DP item that never got a BAM rescan, or evidence written before they were
  // recorded -- would otherwise render a confident "100-100%" out of nothing at all.
  if (lower.empty() || upper.empty())
    return "";

  // A frequency that could not be assigned has no interval either.
  if ((lower == "NA") || (upper == "NA"))
    return "NA";

  string lo = freq_to_string(lower);
  string hi = freq_to_string(upper);

  // One trailing '%' for the pair, so the cell reads as a range rather than as two numbers.
  // Conditional because the non-numeric passthroughs ("?", "&Delta;", "H") carry no '%'.
  if (!lo.empty() && (lo[lo.size()-1] == '%'))
    lo.erase(lo.size()-1);

  // Non-breaking hyphen (what nonbreaking() would produce) so the range never wraps mid-cell.
  return lo + "&#8209;" + hi;
}

//===============================================================================
//       CLASS: Html_Mutation_Table_String
//      METHOD: freq_cols
// DESCRIPTION: Helper function used in Item_Lines
//===============================================================================
string Html_Mutation_Table_String::freq_cols(vector<string> freq_list, bool mean_copy_numbers, const vector<bool>& fixed_list)
{
  stringstream ss;
  for (size_t i = 0; i < freq_list.size(); i++) {
    string& freq = freq_list[i];
    // A merged AMP row's cells are mean copy numbers, where 1 means "absent", not "fixed": whether
    // that sample's call was fixed is carried separately.
    bool is_fixed = mean_copy_numbers ? ((i < fixed_list.size()) && fixed_list[i]) : (freq == "1");
    if (options.shade_frequencies) {
      string bgcolor;
      if (is_fixed) {
       bgcolor = "Blue";
      }
      if (!bgcolor.empty()) {
        ss << td("align=\"right\" bgcolor=\"" + bgcolor +"\"", "&nbsp;");
      }
      else {
        ss << td(ALIGN_RIGHT,"&nbsp;");
      }
    }
    else if (mean_copy_numbers) {
      // Already formatted by the tabulation ("1.75", "2"). Blank where the sample lacks it, as an
      // ordinary frequency of 0 is; D and ? pass through freq_to_string's markers.
      bool numeric = !((freq == "D") || (freq == "?") || (freq == "H") || (freq == "NA") || freq.empty());
      string cell = !numeric ? freq_to_string(freq, freq_list.size() > 1)
                             : ((from_string<double>(freq) == 0.0) ? "" : (freq + "&times;"));
      ss << td (string(CLASS_FREQ)+" "+string(ALIGN_RIGHT), cell);
    }
    else {
      ss << td (string(CLASS_FREQ)+" "+string(ALIGN_RIGHT), freq_to_string(freq, freq_list.size() > 1));
    }
  }
  return ss.str();
}
  

/*
 * =====================================================================================
 *        Class:  Evidence_Files
 *  Description:
 * =====================================================================================
 */
cOutputEvidenceFiles::cOutputEvidenceFiles(const Settings& settings, const cGenomeDiff& gd)
{
  // Fasta and BAM files for making alignments.
  string reference_bam_file_name = settings.reference_bam_file_name;
  string reference_fasta_file_name = settings.reference_fasta_file_name;
  
  // hybrids use different BAM files for making the alignments!!!
  string junction_bam_file_name = settings.junction_bam_file_name;
  string junction_fasta_file_name = settings.candidate_junction_fasta_file_name;
  
  
  // We make alignments of two regions for deletions: upstream and downstream edges.
  diff_entry_list_t items_MC = gd.show_list(make_vector<gd_entry_type>(MC));
  //cerr << "Number of MC evidence items: " << items_MC.size() << endl;
  
  
  for (diff_entry_list_t::iterator itr = items_MC.begin(); itr != items_MC.end(); itr ++)
  {
    diff_entry_ptr_t item(*itr);
    
    diff_entry_ptr_t parent_item;
    diff_entry_list_t parents = gd.using_evidence_list(*item);
    if (parents.size() > 0)
      parent_item = parents.front();
    else {
      parent_item = *itr;
    }
    
    add_evidence(_SIDE_1_EVIDENCE_FILE_NAME,
                 item,
                 parent_item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (PREFIX, "MC_SIDE_1")
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, to_string(from_string<uint32_t>((*item)[START]) - 1))
                 (END,  to_string(from_string<uint32_t>((*item)[START]) - 1)));
    
    add_evidence(_SIDE_2_EVIDENCE_FILE_NAME,
                 item,
                 parent_item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (PREFIX, "MC_SIDE_2")
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, to_string(from_string<uint32_t>((*item)[END]) + 1))
                 (END,  to_string(from_string<uint32_t>((*item)[END]) + 1)));
    
    add_evidence(_EVIDENCE_FILE_NAME,
                 item,
                 parent_item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (PREFIX, "MC_PLOT")
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, (*item)[START])
                 (END,  (*item)[END])
                 (PLOT, (*item)[_COVERAGE_PLOT_FILE_NAME])); // filled by draw_coverage
    
  } // mc_item list
  
  
  // This adds RA evidence
  
  diff_entry_list_t items_SNP_INS_DEL_SUB = gd.show_list(make_vector<gd_entry_type>(SNP)(INS)(DEL)(SUB));
  //cerr << "Number of SNP_INS_DEL_SUB evidence items: " << items_SNP_INS_DEL_SUB.size() << endl;
  
  for (diff_entry_list_t::iterator itr = items_SNP_INS_DEL_SUB.begin(); itr != items_SNP_INS_DEL_SUB.end(); itr ++)
  {
    diff_entry_ptr_t item = *itr;
    diff_entry_list_t in_evidence_list = gd.in_evidence_list(*item);
    
    bool has_ra_evidence = false;
    for (diff_entry_list_t::iterator itr = in_evidence_list.begin(); itr != in_evidence_list.end(); itr ++)
    {
      cDiffEntry& evidence_item = **itr;
      if (evidence_item._type == RA) has_ra_evidence = true;
    }
    if(!has_ra_evidence) continue;
    
    // #this reconstructs the proper columns to draw
    uint32_t start = from_string<uint32_t>((*item)[POSITION]);
    // This handled coordinates that were shifted in INS/DEL mutations
    if (item->entry_exists("_original_aligned_position"))
      start = from_string<uint32_t>((*item)["_original_aligned_position"]);
    uint32_t end = start;
    uint32_t insert_start = 0;
    uint32_t insert_end = 0;
    
    if (item->_type == INS)
    {
      insert_start = n((*(in_evidence_list.front()))[INSERT_POSITION]);
      insert_end = insert_start + (*item)[NEW_SEQ].size() - 1;
      
    }
    else if (item->_type == DEL)
    {
      end = start + from_string<uint32_t>((*item)[SIZE]) - 1;
    }
    
    else if (item->_type == SUB )
    {
      end = start + (*item)[NEW_SEQ].size() - 1;
    }
    
    add_evidence(_EVIDENCE_FILE_NAME,
                 item,
                 item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, to_string(start))
                 (END,  to_string(end))
                 (INSERT_START, to_string(insert_start))
                 (INSERT_END, to_string(insert_end))
                 (PREFIX,"RA")
                 );
    
    
    // Add evidence to non-RA items as well
    for (diff_entry_list_t::iterator itr = in_evidence_list.begin(); itr != in_evidence_list.end(); itr ++)
    {
      cDiffEntry& evidence_item = **itr;
      if (evidence_item._type != RA) continue;
      evidence_item[_EVIDENCE_FILE_NAME] = (*item)[_EVIDENCE_FILE_NAME];
    }
  }
  
  
  
  
  // A gene conversion inherits the RA evidence of the SNPs it replaced, and can claim RA inside its
  // tract that were never turned into mutations. Those RA are no longer unassigned, so the loop below
  // would not draw them, and the loop above only knows SNP/INS/DEL/SUB. Draw one alignment per RA at
  // the RA's own position, with the CON as the parent the page links back to.
  diff_entry_list_t items_CON = gd.show_list(make_vector<gd_entry_type>(CON));
  for (diff_entry_list_t::iterator itr = items_CON.begin(); itr != items_CON.end(); itr ++)
  {
    diff_entry_ptr_t item = *itr;
    diff_entry_list_t in_evidence_list = gd.in_evidence_list(*item);
    for (diff_entry_list_t::iterator eit = in_evidence_list.begin(); eit != in_evidence_list.end(); eit ++)
    {
      diff_entry_ptr_t evidence_item = *eit;
      if (evidence_item->_type != RA) continue;
      add_evidence(_EVIDENCE_FILE_NAME,
                   evidence_item,
                   item,
                   make_map<string,string>
                   (BAM_PATH, reference_bam_file_name)
                   (FASTA_PATH, reference_fasta_file_name)
                   (SEQ_ID, (*evidence_item)[SEQ_ID])
                   (START, (*evidence_item)[POSITION])
                   (END, (*evidence_item)[POSITION])
                   (INSERT_START, (*evidence_item)[INSERT_POSITION])
                   (INSERT_END, (*evidence_item)[INSERT_POSITION])
                   (PREFIX, "RA")
                   );
    }
  }

  // Still create files for RA evidence that was not good enough to predict a mutation from
  diff_entry_list_t items_RA = gd.filter_used_as_evidence(gd.show_list(make_vector<gd_entry_type>(RA)));
  //cerr << "Number of RA evidence items: " << items_RA.size() << endl;
  
  for (diff_entry_list_t::iterator itr = items_RA.begin(); itr != items_RA.end(); itr ++)
  {
    diff_entry_ptr_t item = *itr;
    
    add_evidence(_EVIDENCE_FILE_NAME,
                 item,
                 item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, (*item)[POSITION])
                 (END, (*item)[POSITION])
                 (INSERT_START, (*item)[INSERT_POSITION])
                 (INSERT_END, (*item)[INSERT_POSITION])
                 (PREFIX, to_string(item->_type)));
  }
  // This additional information is used for the complex reference line.
  // Note that it is completely determined by the original candidate junction sequence
  // positions and overlap: alignment_pos and alignment_overlap.
  
  
  diff_entry_list_t items_JC = gd.show_list(make_vector<gd_entry_type>(JC));
  //cerr << "Number of JC evidence items: " << items_JC.size() << endl;
  
  for (diff_entry_list_t::iterator itr = items_JC.begin(); itr != items_JC.end(); itr ++)
  {
    diff_entry_ptr_t item = *itr;
    
    diff_entry_ptr_t parent_item;
    diff_entry_list_t parents = gd.using_evidence_list(*item);
    if (parents.size() > 0)
      parent_item = parents.front();
    else {
      parent_item = *itr;
    }
    
    uint32_t start = from_string<uint32_t>((*item)[FLANKING_LEFT]);
    uint32_t end = from_string<uint32_t>((*item)[FLANKING_LEFT]) + 1 + abs(from_string<int32_t>((*item)[ALIGNMENT_OVERLAP]));
    
    // The "key"/ID is set early in breseq.  It must remain unique and unchanging
    // through the run so we know what we're referencing.  Because we derive values
    // from the name (like here), sometimes those values won't match the new resolved
    // values for each side.  This is a dirty fix so that the evidence files
    // will be operating with the correct positions for each side.  Search @MDS0001
    // to find out where we finally access this modified information.
    
    //cout << item->as_string() << endl;
    //cout << "***" << (*item)[SIDE_1_REDUNDANT] << endl;

    JunctionInfo juncInfo((*item)["key"]);
    
    
    juncInfo.sides[0].redundant = from_string<int32_t>((*item)[SIDE_1_REDUNDANT]);
    juncInfo.sides[0].position = from_string<int32_t>((*item)[SIDE_1_POSITION]);
    juncInfo.sides[1].position = from_string<int32_t>((*item)[SIDE_2_POSITION]);
    
    add_evidence(_NEW_JUNCTION_EVIDENCE_FILE_NAME,
                 item,
                 parent_item,
                 make_map<diff_entry_key_t,diff_entry_value_t>
                 (BAM_PATH, junction_bam_file_name)
                 (FASTA_PATH, junction_fasta_file_name)
                 (SEQ_ID, (*item)["key"])
                 (START, to_string(start))
                 (END, to_string(end))
                 (PREFIX, "JC")
                 (ALIGNMENT_EMPTY_CHANGE_LINE, "1")
                 // 0 = the low-quality-side test is off, so its reads are not marked
                 ("junction_side_quality_cutoff", to_string((settings.junction_low_quality_side_p_value_cutoff > 0) ? settings.junction_side_quality_cutoff : 0))
                 );
    // set as the flagship file that we show first when clicking on evidence from a mutation...
    (*item)[_EVIDENCE_FILE_NAME] = (*item)[_NEW_JUNCTION_EVIDENCE_FILE_NAME];
    
    add_evidence(_SIDE_1_EVIDENCE_FILE_NAME,
                 item,
                 parent_item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (SEQ_ID, (*item)[SIDE_1_SEQ_ID])
                 (START, (*item)[SIDE_1_POSITION])
                 (END, (*item)[SIDE_1_POSITION])
                 (PREFIX, "JC_SIDE_1")
                 );
    
    add_evidence(_SIDE_2_EVIDENCE_FILE_NAME,
                 item,
                 parent_item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (SEQ_ID, (*item)[SIDE_2_SEQ_ID])
                 (START, (*item)[SIDE_2_POSITION])
                 (END, (*item)[SIDE_2_POSITION])
                 (PREFIX, "JC_SIDE_2")
                 );
  }

  // Discordant pair evidence.
  //  '*' flagship: the joined plot bridging the two flanks (stamped by draw_discordant_pair_evidence_
  //  plots); if that SVG is absent it falls back to an empty page (just the item's DP table).
  //  per-side '?': a plot page showing the counted concordant/discordant reads at that side; the SVG
  //  filename was stamped onto the entry by draw_discordant_pair_evidence_plots (run earlier in output).
  diff_entry_list_t items_DP = gd.show_list(make_vector<gd_entry_type>(DP));

  for (diff_entry_list_t::iterator itr = items_DP.begin(); itr != items_DP.end(); itr ++)
  {
    diff_entry_ptr_t item = *itr;

    // When this DP was assigned as evidence for a mutation (add_matching_DP_evidence), make the
    // mutation the parent so its evidence page shows the mutation + all its evidence (RA/MC/JC/DP)
    // at the top, matching JC evidence pages. Unassigned DP stay their own parent.
    diff_entry_ptr_t parent_item;
    diff_entry_list_t parents = gd.using_evidence_list(*item);
    parent_item = parents.size() ? parents.front() : *itr;

    map<string,string> dp_flagship = make_map<string,string>
                 (PREFIX, "DP")
                 (SEQ_ID, (*item)[SIDE_1_SEQ_ID])
                 (START, (*item)[SIDE_1_POSITION])
                 (END, (*item)[SIDE_1_POSITION]);
    if (item->entry_exists("_dp_plot_file_name"))
      dp_flagship[PLOT] = (*item)["_dp_plot_file_name"];
    if (item->entry_exists("_dp_plot_message"))
      dp_flagship[PLOT_MESSAGE] = (*item)["_dp_plot_message"];
    add_evidence(_EVIDENCE_FILE_NAME, item, parent_item, dp_flagship);

    if (item->entry_exists("_side_1_dp_plot_file_name")) {
      map<string,string> side_1_map = make_map<string,string>
                   (PREFIX, "DP_SIDE_1")
                   (SEQ_ID, (*item)[SIDE_1_SEQ_ID])
                   (START, (*item)[SIDE_1_POSITION])
                   (END, (*item)[SIDE_1_POSITION])
                   (PLOT, (*item)["_side_1_dp_plot_file_name"]);
      if (item->entry_exists("_side_1_dp_plot_message"))
        side_1_map[PLOT_MESSAGE] = (*item)["_side_1_dp_plot_message"];
      add_evidence(_SIDE_1_EVIDENCE_FILE_NAME, item, parent_item, side_1_map);
    }
    if (item->entry_exists("_side_2_dp_plot_file_name")) {
      map<string,string> side_2_map = make_map<string,string>
                   (PREFIX, "DP_SIDE_2")
                   (SEQ_ID, (*item)[SIDE_2_SEQ_ID])
                   (START, (*item)[SIDE_2_POSITION])
                   (END, (*item)[SIDE_2_POSITION])
                   (PLOT, (*item)["_side_2_dp_plot_file_name"]);
      if (item->entry_exists("_side_2_dp_plot_message"))
        side_2_map[PLOT_MESSAGE] = (*item)["_side_2_dp_plot_message"];
      add_evidence(_SIDE_2_EVIDENCE_FILE_NAME, item, parent_item, side_2_map);
    }
  }

  // Copy number evidence. Every CN item gets a page, including the ones a mutation rests on -- the
  // same as MC above. This used to filter those out, which was invisible only because nothing ever
  // cited CN as evidence; once an AMP does, filtering left its CN chip in the mutation table as bare
  // text with no page to link to.
  diff_entry_list_t items_CN = gd.show_list(make_vector<gd_entry_type>(CN));

  for (diff_entry_list_t::iterator itr = items_CN.begin(); itr != items_CN.end(); itr ++)
  {
    diff_entry_ptr_t item = *itr;

    // Point the page at the mutation this CN supports, when there is one, so it opens in the same
    // context the other evidence types do.
    diff_entry_ptr_t parent_item;
    diff_entry_list_t parents = gd.using_evidence_list(*item);
    parent_item = (parents.size() > 0) ? parents.front() : item;

    diff_entry_map_t cn_fields = make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (PREFIX, "CN_PLOT")
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, (*item)[START])
                 (END,  (*item)[END])
                 (PLOT, (*item)[_COVERAGE_PLOT_FILE_NAME]); // filled by draw_coverage

    // The corrected coverage CNery actually called this region from goes FIRST, over the same
    // interval as the raw plot beneath it (stamped by CNEvidence::draw_evidence_plots): it is the
    // evidence this page is about, and the raw coverage is what one checks it against. Absent when
    // CNery's per-window output was not available, in which case the page keeps just the raw plot
    // and no captions -- which is why the two are swapped here rather than at the emitter, where
    // the "Failed to generate coverage plot." fallback hangs off the PLOT slot and PLOT_2 is only
    // drawn when PLOT is filled.
    if (item->entry_exists("_cn_corrected_plot_file_name")) {
      cn_fields[PLOT] = (*item)["_cn_corrected_plot_file_name"];
      cn_fields[PLOT_2] = (*item)[_COVERAGE_PLOT_FILE_NAME];
      cn_fields[PLOT_CAPTION] = "Copy number from CNery bias-corrected coverage";
      cn_fields[PLOT_2_CAPTION] = "Read coverage depth";
    }

    add_evidence(_EVIDENCE_FILE_NAME, item, parent_item, cn_fields);
  }
  
  
  // Soft clipping evidence
  diff_entry_list_t items_SC = gd.show_list(make_vector<gd_entry_type>(SC));

  for (diff_entry_list_t::iterator itr = items_SC.begin(); itr != items_SC.end(); itr++) {
    diff_entry_ptr_t item = *itr;
    uint32_t pos = from_string<uint32_t>((*item)[POSITION]);

    add_evidence(_EVIDENCE_FILE_NAME,
                 item,
                 item,
                 make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (PREFIX, "SC")
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, to_string(pos))
                 (END, to_string(pos))
                 ("sc_minimum_clipped_bases", to_string(settings.soft_clipping_minimum_bases)));
  }

  // Missing pair evidence. A plain read-alignment page at the position: the supporting reads are
  // ordinary aligned reads, distinguished only by their "{mate unmapped}" pairing tag, so there is
  // nothing extra to pass through (unlike SC's clipped-base threshold).
  diff_entry_list_t items_MP = gd.show_list(make_vector<gd_entry_type>(MP));

  for (diff_entry_list_t::iterator itr = items_MP.begin(); itr != items_MP.end(); itr++) {
    diff_entry_ptr_t item = *itr;
    uint32_t pos = from_string<uint32_t>((*item)[POSITION]);

    diff_entry_map_t mp_fields = make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (PREFIX, "MP")
                 (SEQ_ID, (*item)[SEQ_ID])
                 (START, to_string(pos))
                 (END, to_string(pos));

    // The read plot -- arrows for every read counted here, mate-mapped in blue and mate-unmapped in
    // purple. Its filename was stamped onto the entry by draw_missing_pair_evidence_plots (run
    // earlier in output). Shown above the read alignment on the same evidence page.
    if (item->entry_exists("_mp_plot_file_name"))
      mp_fields[PLOT] = (*item)["_mp_plot_file_name"];
    if (item->entry_exists("_mp_plot_message"))
      mp_fields[PLOT_MESSAGE] = (*item)["_mp_plot_message"];

    add_evidence(_EVIDENCE_FILE_NAME, item, item, mp_fields);
  }

  // Pair distance evidence. One page per item, showing the read-pair plot above a read alignment
  // spanning the two sides -- which are adjacent unless reference bases were lost, in which case the
  // alignment covers the whole missing span.
  diff_entry_list_t items_PD = gd.show_list(make_vector<gd_entry_type>(PD));

  for (diff_entry_list_t::iterator itr = items_PD.begin(); itr != items_PD.end(); itr++) {
    diff_entry_ptr_t item = *itr;

    diff_entry_map_t pd_fields = make_map<string,string>
                 (BAM_PATH, reference_bam_file_name)
                 (FASTA_PATH, reference_fasta_file_name)
                 (PREFIX, "PD")
                 (SEQ_ID, (*item)[SIDE_1_SEQ_ID])
                 (START, (*item)[SIDE_1_POSITION])
                 (END, (*item)[SIDE_2_POSITION]);

    // Filename stamped onto the entry by draw_pair_distance_evidence_plots (run earlier in output).
    if (item->entry_exists("_pd_plot_file_name"))
      pd_fields[PLOT] = (*item)["_pd_plot_file_name"];
    if (item->entry_exists("_pd_plot_message"))
      pd_fields[PLOT_MESSAGE] = (*item)["_pd_plot_message"];

    add_evidence(_EVIDENCE_FILE_NAME, item, item, pd_fields);
  }

  // now create evidence files
  create_path(settings.evidence_path);
  //cerr << "Total number of evidence items: " << evidence_list.size() << endl;

  for (vector<cOutputEvidenceItem>::iterator itr = evidence_list.begin(); itr != evidence_list.end(); itr ++) 
  {  
    cOutputEvidenceItem& e = (*itr);
    Settings::pool.push(cOutputEvidenceFiles::html_evidence_file_thread_helper, *this, settings, gd, e);
  }
}


void cOutputEvidenceFiles::add_evidence(const string& evidence_file_name_key, diff_entry_ptr_t item,
                                  diff_entry_ptr_t parent_item, diff_entry_map_t& fields)
{
  cOutputEvidenceItem evidence_item(fields, item, parent_item);
  
  evidence_item[FILE_NAME] = evidence_item[PREFIX] + "_" + evidence_item.item->_id + ".html";
  
  ASSERT(!evidence_item[FILE_NAME].empty(), "Empty file name for evidence.");
  
  // this is added to the actual genome diff entry so that we know where to link
  (*item)[evidence_file_name_key] = evidence_item[FILE_NAME];
  
  evidence_list.push_back(evidence_item);
}


/*-----------------------------------------------------------------------------
 *  Create the HTML Evidence File
 *-----------------------------------------------------------------------------*/
// #
// #
void
cOutputEvidenceFiles::html_evidence_file (
                                    const Settings& settings, 
                                    const cGenomeDiff& gd, 
                                    cOutputEvidenceItem& item
                                    ) const
{
  string output_path = settings.evidence_path + "/" + item[FILE_NAME];
  
  // Create Stream and Confirm It's Open
  ofstream HTML(output_path.c_str());
  
  if (!HTML.good()) {
    cerr << "Could not open file: " << item["output_path"] << endl;
    assert(HTML.good());
  }
  
  // Build HTML Head
  HTML << html_header("BRESEQ :: Evidence", settings, false);

  if (settings.zip_html) {
    // This page is only ever displayed inside evidence.html's own full-page
    // iframe. Force links to navigate the top-level browsing context so
    // clicking through to another evidence.html#... page updates the address
    // bar and replaces the current view, instead of nesting another copy of
    // evidence.html inside the iframe.
    HTML << "<base target=\"_top\">" << endl;
  }

  // Same graphic/version/navigation table as the main pages, so evidence pages
  // are not dead ends. No "Filter Mutations:" box (nothing to filter here) and
  // no sticky-header wrapper.
  //
  // Evidence pages live one directory below the other output pages
  // (output/evidence/), so their links need a "../" prefix -- EXCEPT under
  // zip_html, where the page is rendered inside evidence.html's iframe with a
  // runtime <base href> pointing at evidence.html's own directory (output/),
  // which is already where the link targets live. See create_evidence_page().
  // Same .breseq-page-header box as the main pages (but not sticky, since these
  // are single-entry pages) so the header lands on identical pixels and does not
  // shift as the user navigates between an evidence page and a list page.
  HTML << "<div class=\"breseq-page-header\">" << endl;
  HTML << breseq_header_string(settings, settings.zip_html ? "" : "../") << endl;
  HTML << "</div>" << endl;

  // Highlight the evidence-table cell whose link targets THIS page, so it is obvious which of the
  // several */? links corresponds to the view currently shown. The current file name is matched
  // against each anchor's basename (works in both plain and zip/evidence.html# modes); the mutation
  // table's own evidence-chip column (td class="evidence") is never highlighted. Kept inline here
  // rather than in the shared header CSS, which is byte-compared by the gdtools_compare tests.
  HTML << "<style>td.breseq-current-evidence { background: #FFFF00; font-weight: bold; }</style>" << endl;
  HTML << "<script>\n"
          "document.addEventListener('DOMContentLoaded', function() {\n"
          "  var cur = \"" << item[FILE_NAME] << "\";\n"
          "  var as = document.getElementsByTagName('a');\n"
          "  for (var i = 0; i < as.length; i++) {\n"
          "    var h = as[i].getAttribute('href'); if (!h) continue;\n"
          "    if (h.split('#').pop().split('/').pop() !== cur) continue;\n"
          "    var td = as[i].closest ? as[i].closest('td') : null;\n"
          "    if (!td) { var p = as[i].parentNode; while (p && p.tagName !== 'TD') p = p.parentNode; td = p; }\n"
          "    if (!td) continue;\n"
          "    if (td.className && td.className.split(/\\s+/).indexOf('evidence') !== -1) continue;\n"
          "    td.className += ' breseq-current-evidence';\n"
          "  }\n"
          "});\n"
          "</script>" << endl;

  // Message for a capped plot (e.g. "Only 100 of 201 mapped read pairs displayed.") at the top of the page.
  if (item.entry_exists(PLOT_MESSAGE) && !item[PLOT_MESSAGE].empty()) {
    HTML << "<p>" << b(item[PLOT_MESSAGE]) << "</p>" << endl;
  }

  // print a table for the main item
  // followed by auxiliary tables for each piece of evidence
  

  
  diff_entry_ptr_t parent_item = item.parent_item;
  diff_entry_list_t parent_list;
  parent_list.push_back(parent_item);
  HTML << html_genome_diff_item_table_string(settings, gd, parent_list);
  HTML << "<p>";
  
  diff_entry_list_t evidence_list = gd.in_evidence_list(*parent_item);

  // CN belongs here now that a mutation can rest on it: without it, a CN evidence page opened in the
  // context of the AMP it supports would show the mutation and no copy number table at all.
  // LN likewise: a mutation merged from linked RA columns shows the linkage that licensed it here,
  // and only here -- it is never listed on its own in index.html or marginal.html.
  vector<gd_entry_type> types = make_vector<gd_entry_type>(RA)(LN)(MC)(JC)(DP)(PD)(MP)(CN);
  
  for (vector<gd_entry_type>::iterator itr = types.begin(); itr != types.end(); itr ++)
  {
    const gd_entry_type type = *itr;
    diff_entry_list_t this_evidence_list = evidence_list;
    this_evidence_list.remove_if(cDiffEntry::is_not_type(type));
    
    if(this_evidence_list.empty()) continue;
    
    HTML << html_genome_diff_item_table_string(settings, gd, this_evidence_list);
    HTML << "<p>";
  }

  // Emits one plot image, optionally captioned. A caption is only worth printing when the page
  // carries more than one image and the reader has to tell them apart.
  auto emit_plot = [&](const char* plot_key, const char* caption_key) {
    if (item.entry_exists(caption_key) && !item[caption_key].empty())
      HTML << "<p>" << b(item[caption_key]) << endl;
    if (file_exists( (settings.evidence_path + "/" + item[plot_key]).c_str() )) {
      HTML << div(ALIGN_LEFT, img("style=\"width:100%;max-width:1200px;height:auto;\"", item[plot_key]));
    } else {
      HTML << div(ALIGN_LEFT, "Failed to generate coverage plot.");
    }
  };

  if (item.entry_exists(PLOT) && !item[PLOT].empty()) {
    emit_plot(PLOT, PLOT_CAPTION);
    // A second plot only ever accompanies a first one, so it hangs off this branch rather than
    // getting a fallback of its own.
    if (item.entry_exists(PLOT_2) && !item[PLOT_2].empty())
      emit_plot(PLOT_2, PLOT_2_CAPTION);
  } else if ( item.entry_exists(BAM_PATH) && item.entry_exists(FASTA_PATH)
              && file_exists(item[BAM_PATH].c_str()) && file_exists(item[FASTA_PATH].c_str()) ) {
    stringstream ss;

    ss << item[SEQ_ID] << ":" << item[START];

    if (item[INSERT_START].size() > 0)
    {
      ss << "." << item[INSERT_START];
    }

    ss << "-" << item[END];

    if (item[INSERT_END].size())
    {
      ss << "." << item[INSERT_END];
    }
    cerr << "Creating read alignment for region: " << ss.str() << endl;

    if (settings.base_quality_cutoff != 0)
      item["base_quality_cutoff"] = to_string(settings.base_quality_cutoff);

    alignment_output ao(item[BAM_PATH], item[FASTA_PATH], settings.max_flanking_columns, settings.max_displayed_reads, settings.base_quality_cutoff, settings.junction_minimum_side_match, settings.alignment_mask_ref_matches, false, settings.minimum_mapping_quality );

    HTML << ao.html_alignment(ss.str(), &item);
  }
  // else: no plot and no alignment inputs (e.g. the DP stub) -> just the item table(s) above.


  
  HTML << html_footer();
  HTML.close();

}
  
  
void create_evidence_archive(const Settings& settings)
{
  // Bundle evidence HTML and image files into a zip archive using miniz so that
  // index.html can load them in-browser via JSZip without needing a system
  // zip command.  All files are stored at the archive root (no path prefix).
  const string& zip_path     = settings.html_archive_file_name;
  const string& evidence_dir = settings.evidence_path;

  // Remove any stale archive before rebuilding
  if (file_exists(zip_path.c_str()))
    remove(zip_path.c_str());

  mz_zip_archive zip;
  memset(&zip, 0, sizeof(zip));

  if (!mz_zip_writer_init_file(&zip, zip_path.c_str(), 0)) {
    cerr << "WARNING: could not create evidence archive: " << zip_path << endl;
    return;
  }

  // Enumerate *.html, *.png, *.svg, and *.pdf in the evidence directory
  const char* exts[] = { ".html", ".png", ".svg", ".pdf" };
  bool any_added = false;

  for (size_t ei = 0; ei < sizeof(exts) / sizeof(exts[0]); ei++) {
    string pattern = evidence_dir + "/*" + exts[ei];
    glob_t g;
    memset(&g, 0, sizeof(g));
    if (glob(pattern.c_str(), 0, NULL, &g) == 0) {
      for (size_t i = 0; i < g.gl_pathc; i++) {
        string full_path = g.gl_pathv[i];
        // Store only the basename so there are no directory prefixes in the archive
        string basename = full_path.substr(full_path.find_last_of('/') + 1);
        if (!mz_zip_writer_add_file(&zip, basename.c_str(), full_path.c_str(),
                                    NULL, 0, MZ_DEFAULT_COMPRESSION)) {
          cerr << "WARNING: could not add to evidence archive: " << full_path << endl;
        } else {
          any_added = true;
        }
      }
      globfree(&g);
    }
  }

  // The evidence pages show the breseq graphic in their header, but it lives in
  // output/ rather than the evidence directory globbed above. Include it so the
  // viewer inlines it as a data URI instead of relying on <base href> resolution.
  if (file_exists(settings.breseq_icon_graphic_to_file_name.c_str())) {
    if (!mz_zip_writer_add_file(&zip, "breseq_icon.png",
                                settings.breseq_icon_graphic_to_file_name.c_str(),
                                NULL, 0, MZ_DEFAULT_COMPRESSION)) {
      cerr << "WARNING: could not add to evidence archive: " << settings.breseq_icon_graphic_to_file_name << endl;
    } else {
      any_added = true;
    }
  }

  if (!any_added)
    cerr << "WARNING: no evidence files found to archive in: " << evidence_dir << endl;

  if (!mz_zip_writer_finalize_archive(&zip))
    cerr << "WARNING: could not finalize evidence archive: " << zip_path << endl;

  mz_zip_writer_end(&zip);

  if (any_added)
    cerr << "Evidence archive created: " << zip_path << endl;
}

void create_evidence_page(const Settings& settings)
{
  // Generate a standalone evidence.html that embeds evidence.zip as a
  // base64 literal.  Evidence links of the form:
  //   evidence.html#RA_123.html
  // are opened by this page: it extracts the named file from the zip, inlines
  // all <img> references as data URIs, builds a Blob, and navigates to it so
  // the user sees a fully self-contained, normal HTML page.  Because the zip
  // is embedded (not fetched), this works when the file is opened directly
  // from disk via a file:// URL.

  const string& zip_path     = settings.html_archive_file_name;
  
  // Load jszip.min.js
  std::ifstream jszipfile(settings.program_data_path + "/jszip.min.js");
  if (!jszipfile) {
    cerr << "WARNING: could not find jszip.min.js — evidence.html not generated." << endl;
    return;
  }
  std::ostringstream jszipbuf;
  jszipbuf << jszipfile.rdbuf();

  // Read and base64-encode the zip so it is embedded directly in the page —
  // no fetch() required, works when opening from a file:// URL.
  std::ifstream zf(zip_path, std::ios::binary);
  if (!zf) {
    cerr << "WARNING: could not open " << settings.html_archive_file_name
         << " — evidence.html not generated." << endl;
    return;
  }
  vector<unsigned char> zip_bytes(
    (std::istreambuf_iterator<char>(zf)),
    std::istreambuf_iterator<char>());
  string zip_b64 = base64_encode(zip_bytes);

  ofstream out(settings.html_evidence_file_name.c_str());
  if (!out) {
    cerr << "WARNING: could not write " << settings.html_evidence_file_name << endl;
    return;
  }

  out << "<!DOCTYPE html>\n<html><head>\n";
  out << "<meta charset=\"utf-8\">\n";
  out << "<title>BRESEQ :: Evidence</title>\n";
  out << "<style>body{font-family:sans-serif;padding:2em;}</style>\n";

  // Inline JSZip
  out << "<script type=\"text/javascript\">\n" << jszipbuf.str() << "\n</script>\n";

  out << "<script type=\"text/javascript\">\n";
  out << "(function() {\n";
  out << "  var ZIP_B64 = \"" << zip_b64 << "\";\n";
  out << "\n";
  out << "  function loadZip() {\n";
  out << "    var binary = atob(ZIP_B64);\n";
  out << "    var buf = new Uint8Array(binary.length);\n";
  out << "    for (var i = 0; i < binary.length; i++) buf[i] = binary.charCodeAt(i);\n";
  out << "    return JSZip.loadAsync(buf.buffer);\n";
  out << "  }\n";
  out << "\n";
  // Replace img src="..." attributes in raw HTML text using regex so we never
  // round-trip through DOMParser+outerHTML, which mangles non-ASCII characters.
  out << "  function inlineImages(html, zip) {\n";
  out << "    // Collect unique src values (PNG/SVG filenames)\n";
  out << "    var seen = {};\n";
  out << "    var pattern = /src=\"([^\"]*\\.(?:png|svg)[^\"]*)\"/gi;\n";
  out << "    var m;\n";
  out << "    while ((m = pattern.exec(html)) !== null) seen[m[1]] = true;\n";
  out << "    var srcs = Object.keys(seen);\n";
  out << "    return Promise.all(srcs.map(function(src) {\n";
  out << "      var fname = src.replace(/^.*\\//, '');\n";
  out << "      var entry = zip.file(fname);\n";
  out << "      if (!entry) return Promise.resolve(null);\n";
  out << "      var mime = fname.match(/\\.svg$/i) ? 'image/svg+xml' : 'image/png';\n";
  out << "      return entry.async('base64').then(function(b64) {\n";
  out << "        return {src: src, uri: 'data:' + mime + ';base64,' + b64};\n";
  out << "      });\n";
  out << "    })).then(function(results) {\n";
  out << "      results.forEach(function(r) {\n";
  out << "        if (r) html = html.split('\"' + r.src + '\"').join('\"' + r.uri + '\"');\n";
  out << "      });\n";
  out << "      return html;\n";
  out << "    });\n";
  out << "  }\n";
  out << "\n";
  out << "  function showError(msg) {\n";
  out << "    var status = document.getElementById('status');\n";
  out << "    status.style.display = '';\n";
  out << "    status.textContent = msg;\n";
  out << "  }\n";
  out << "\n";
  // Remove any previously-rendered evidence view (img/iframe) so navigating
  // between evidence items replaces the prior view instead of stacking it, and
  // a slow async render can't leave a stale node behind.
  out << "  function resetView() {\n";
  out << "    var status = document.getElementById('status');\n";
  out << "    Array.prototype.slice.call(document.body.childNodes).forEach(function(node) {\n";
  out << "      if (node !== status) document.body.removeChild(node);\n";
  out << "    });\n";
  out << "    status.style.display = '';\n";
  out << "    document.body.style.margin = '';\n";
  out << "  }\n";
  out << "\n";
  // Render the evidence file named in location.hash. Registered for both 'load'
  // and 'hashchange' so clicking an evidence.html#... cross-link (which only
  // changes the top-window hash, not reloading the page) re-renders the view.
  out << "  var lastRenderedHash = null;\n";
  out << "  function render() {\n";
  out << "    var fname = location.hash ? location.hash.slice(1) : '';\n";
  out << "    if (fname === lastRenderedHash) return;\n";
  out << "    lastRenderedHash = fname;\n";
  out << "    resetView();\n";
  out << "    if (!fname) { showError('No evidence file specified in URL hash.'); return; }\n";
  out << "    document.getElementById('status').textContent = 'Loading ' + fname + '...';\n";
  out << "    loadZip().then(function(zip) {\n";
  out << "      var entry = zip.file(fname);\n";
  out << "      if (!entry) { showError('File not found in archive: ' + fname); return; }\n";
  out << "      var isPng = fname.match(/\\.png$/i);\n";
  out << "      var isSvg = fname.match(/\\.svg$/i);\n";
  out << "      var isPdf = fname.match(/\\.pdf$/i);\n";
  out << "      if (isPng || isSvg) {\n";
  out << "        // PNG/SVG: display in an img tag so the viewer URL stays meaningful.\n";
  out << "        var mime = isSvg ? 'image/svg+xml' : 'image/png';\n";
  out << "        return entry.async('base64').then(function(b64) {\n";
  out << "          document.title = fname;\n";
  out << "          var img = document.createElement('img');\n";
  out << "          img.src = 'data:' + mime + ';base64,' + b64;\n";
  out << "          img.style.cssText = 'max-width:100%;display:block;margin:auto;';\n";
  out << "          document.getElementById('status').style.display = 'none';\n";
  out << "          document.body.style.margin = '0';\n";
  out << "          document.body.appendChild(img);\n";
  out << "        });\n";
  out << "      } else if (isPdf) {\n";
  out << "        // PDF: render in a full-page iframe using a blob URL as the src.\n";
  out << "        // The address bar stays at evidence.html#fname.pdf,\n";
  out << "        // giving a descriptive URL while the browser PDF viewer fills the page.\n";
  out << "        return entry.async('arraybuffer').then(function(buf) {\n";
  out << "          document.title = fname;\n";
  out << "          var blob = new Blob([buf], {type: 'application/pdf'});\n";
  out << "          var iframe = document.createElement('iframe');\n";
  out << "          iframe.style.cssText = 'position:fixed;top:0;left:0;width:100%;height:100%;border:none;margin:0;padding:0;';\n";
  out << "          iframe.src = URL.createObjectURL(blob);\n";
  out << "          document.body.style.margin = '0';\n";
  out << "          document.getElementById('status').style.display = 'none';\n";
  out << "          document.body.appendChild(iframe);\n";
  out << "        });\n";
  out << "      }\n";
  out << "      // Use uint8array so JSZip preserves the original bytes exactly,\n";
  out << "      // then decode as UTF-8 (the actual encoding used by breseq output).\n";
  out << "      return entry.async('uint8array').then(function(bytes) {\n";
  out << "        var html = new TextDecoder('utf-8').decode(bytes);\n";
  out << "        // Rewrite charset declaration so the browser renders UTF-8 correctly.\n";
  out << "        html = html.replace(/charset=iso-8859-1/gi, 'charset=utf-8');\n";
  out << "        return inlineImages(html, zip);\n";
  out << "      }).then(function(html) {\n";
  out << "        // Give the rendered page a concrete, current base URL. A srcdoc\n";
  out << "        // document's own URL is about:srcdoc, whose relative-link resolution\n";
  out << "        // is unreliable across browsers, so the page's relative\n";
  out << "        // evidence.html#... cross-links (and any non-inlined images) would\n";
  out << "        // otherwise break -- notably after the output folder is moved.\n";
  out << "        // baseHref is recomputed from the live location on every render, so\n";
  out << "        // links always resolve against evidence.html's actual directory.\n";
  out << "        var baseHref = location.href.replace(/[#?].*$/, '').replace(/[^\\/]*$/, '');\n";
  out << "        html = html.replace('<base target=\"_top\">', '<base href=\"' + baseHref + '\" target=\"_top\">');\n";
  out << "        // Display in a full-page iframe so the address bar keeps the\n";
  out << "        // meaningful evidence.html#RA_123.html URL rather than\n";
  out << "        // showing an opaque blob: URL.\n";
  out << "        document.title = fname;\n";
  out << "        var iframe = document.createElement('iframe');\n";
  out << "        iframe.style.cssText = 'position:fixed;top:0;left:0;width:100%;height:100%;border:none;margin:0;padding:0;';\n";
  out << "        iframe.srcdoc = html;\n";
  out << "        document.body.style.margin = '0';\n";
  out << "        document.getElementById('status').style.display = 'none';\n";
  out << "        document.body.appendChild(iframe);\n";
  out << "      });\n";
  out << "    }).catch(function(e) {\n";
  out << "      var msg = 'Could not load evidence archive: ' + e + '.';\n";
  out << "      if (location.protocol === 'file:') {\n";
  out << "        msg += ' This page must be served over HTTP. '\n";
  out << "             + 'Run: python3 -m http.server  in the output directory '\n";
  out << "             + 'and open http://localhost:8000/index.html';\n";
  out << "      }\n";
  out << "      showError(msg);\n";
  out << "    });\n";
  out << "  }\n";
  out << "  window.addEventListener('load', render);\n";
  out << "  window.addEventListener('hashchange', render);\n";
  // Re-render when the page is restored from the back/forward cache. On a
  // bfcache restore neither 'load' nor 'hashchange' fires, and the browser may
  // drop the iframe's srcdoc content, so navigating back to the same evidence
  // item (unchanged hash) would otherwise show a blank page until a manual reload.
  out << "  window.addEventListener('pageshow', function(e) {\n";
  out << "    if (e.persisted) { lastRenderedHash = null; render(); }\n";
  out << "  });\n";
  out << "})();\n";
  out << "</script>\n";
  out << "</head>\n";
  out << "<body><p id=\"status\">Loading evidence...</p></body>\n";
  out << "</html>\n";
  out.close();

  cerr << "Evidence viewer page created: " << settings.html_evidence_file_name << endl;
  
  // Remove the zip archive
  if (file_exists(zip_path.c_str()))
    remove(zip_path.c_str());
}

}//end namespace output
}//end namespace breseq

