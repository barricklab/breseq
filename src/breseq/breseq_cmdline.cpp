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

#include <future>
#include <iostream>
#include <string>
#include <vector>

#include "anyoption.h"
#include "alignment_output.h"
#include "reference_sequence.h"
#include "calculate_trims.h"
#include "candidate_junctions.h"
#include "cn_evidence.h"
#include "contingency_loci.h"
#include "coverage_distribution.h"
#include "coverage_output.h"
#include "error_count.h"
#include "fastq.h"
#include "genome_diff.h"
#include "identify_mutations.h"
#include "dp_evidence.h"
#include "mp_evidence.h"
#include "pd_evidence.h"
#include "resolve_alignments.h"
#include "samtools_commands.h"
#include "soft_clipping.h"
#include "settings.h"
#include "summary.h"
#include "contingency_loci.h"
#include "mutation_predictor.h"
#include "output.h"
#include "ctpl_stl.h"



using namespace breseq;
using namespace std;


/*! bam2aln
 Draw HTML alignment from BAM
 */

// Options for the 'samtools view' that turns bowtie2's SAM stream into a BAM file. The file is an
// intermediate that breseq reads back once, so it is written at the fastest compression level, and
// with -j above 1 the compression gets threads of its own instead of holding up the pipe bowtie2
// writes into. The records are the same either way.
static string samtools_view_pipe_options(const Settings& settings)
{
  string options = "-bS -1";
  if (settings.num_processors > 1)
    options += " -@ " + to_string(min<int32_t>(settings.num_processors, 4));
  return options;
}

int do_bam2aln(int argc, char* argv[]) {
  
  // setup and parse configuration options:
	AnyOption options("Usage: breseq BAM2ALN [-b reference.bam -f reference.fasta -o alignment.html -n 200] region1 [region2 region3 ...]");
  options.addUsage("");
  options.addUsage("Display reads aligned to the specified region or regions.");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("bam,b", "BAM database file of read alignments", "data/reference.bam").isInputFile();
  options("fasta,f", "FASTA file of reference sequences", "data/reference.fasta").isInputFile();
  options("output,o", "Output path. If there is just one region, the name of the output file (DEFAULT=ACCESSION_START-END.alignment.*). If there are multiple regions, this argument must be a directory path, and all output files will be output here with names ACCESSION_START-END.alignment.*, ... (DEFAULT=.)").isOutputFile();
  options("region,r", "Regions to create alignments for. Must be provided as sequence regions in the format ACCESSION:START-END, where ACCESSION is a valid identifier for one of the sequences in the FASTA file, and START and END are 1-indexed coordinates of the beginning and end positions. Any read overlapping these positions will be shown. A separate output file is created for each region. Regions may be provided at the end of the command line as unnamed arguments");
  options("format", "Format of output alignment(s): HTML, TXT, or JSON", "HTML");
  options("max-flanking-columns,w", "Maximum number of bases in aligned reads to show flanking the region of interest (0=ALL)", 100);
  options("max-displayed-reads,n", "Maximum number of reads to display in alignment (0=ALL)", 100);
  options("repeat", "Show reads with multiple best matches in reference", TAKES_NO_ARGUMENT, NORMAL_OPTION);
  options("quality-score-cutoff,c", "Base quality score cutoff below which reads are highlighted as yellow", 0);
  options("minimum-mapping-quality,m", "Mapping quality (MQ) score cutoff below which reads are counted as repeat matches (0=OFF)", 0);
  options("stdout", "Write output to stdout", TAKES_NO_ARGUMENT, NORMAL_OPTION);
  options("allow-large-regions", "Allow regions larger than 200 bases to be displayed without truncation", TAKES_NO_ARGUMENT);
  options.processCommandArgs(argc, argv);
  
	// make sure that the config options are good:
  if(options.count("help")) {
		options.printNormalUsage();
		return -1;
	}

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;

  vector<string> region_list;
  if (options.count("region")) {
    region_list= from_string<vector<string> >(options["region"]);
  }
  
  // Also take regions off the command line
  for (int32_t i = 0; i < options.getArgc(); i++) {
    string region = options.getArgv(i);
    region_list.push_back(region);
  }
  
  if (region_list.size() == 0) {
    options.addUsage("");
    options.addUsage("No input regions provided (-r or unnamed args).");
    options.printUsage();
    return -1;
  }
  
  string format = to_upper(options["format"]);
  if ((format != "HTML") && (format != "TXT") && (format != "JSON")) {
    options.addUsage("");
    options.addUsage("Unknown format requested: " + format);
    options.printUsage();
    return -1;
  }
  
  cerr << "COMMAND: BAM2ALN" << endl;
  cerr << "+++   Creating alignments..." << endl;

  for(uint32_t j = 0; j < region_list.size(); j++) {
    
    cReferenceSequences::normalize_region(region_list[j]);

    {
      const uint32_t max_region_size = 200;
      string seq_id;
      uint32_t start_pos_1, end_pos_1;
      cReferenceSequences::parse_region(region_list[j], seq_id, start_pos_1, end_pos_1);
      uint32_t region_size = end_pos_1 - start_pos_1 + 1;

      if (region_size > max_region_size && !options.count("allow-large-regions")) {
        uint32_t center = (start_pos_1 + end_pos_1) / 2;
        uint32_t half = max_region_size / 2;
        uint32_t new_start = (center > half) ? (center - half) : 1;
        uint32_t new_end = new_start + max_region_size - 1;

        WARN("Requested region '" + region_list[j] + "' spans " + to_string<uint32_t>(region_size) +
             " bases, which exceeds the maximum of " + to_string<uint32_t>(max_region_size) + " bases.\n"
             "Displaying a centered " + to_string<uint32_t>(max_region_size) +
             "-base window instead. Use --allow-large-regions to display the entire requested region.");

        region_list[j] = seq_id + ":" + to_string<int32_t>(new_start) + "-" + to_string<int32_t>(new_end);
      }
    }

    cerr << "  Region : " << region_list[j] << endl;
    
    
    // Generate Alignment!
    alignment_output ao(
                        options["bam"],
                        options["fasta"],
                        from_string<uint32_t>(options["max-flanking-columns"]),
                        from_string<uint32_t>(options["max-displayed-reads"]),
                        from_string<uint32_t>(options["quality-score-cutoff"]),
                        1,
                        false,
                        options.count("repeat"),
                        from_string<uint32_t>(options["minimum-mapping-quality"])
                        );
    
    // Automatically generated file names use the region with its colon replaced by an
    // underscore, so that they are valid/portable file names on all platforms.
    string region_file_name = substitute(region_list[j], ":", "_") + ".alignment";

    string output_string;
    string file_extension;
    if (format == "HTML") {
      output_string = ao.html_alignment(region_list[j]);
      file_extension = ".html";
    }
    else if (format == "TXT") {
      output_string = ao.text_alignment(region_list[j]);
      file_extension = ".txt";
    }
    else if (format == "JSON") {
      output_string = ao.json_alignment(region_list[j]);
      file_extension = ".json";
    }

    if (options.count("stdout")) {
      cout << output_string << endl;
    } else {
      ///Write to file
      string file_name = region_file_name + file_extension;

      if (options.count("output")) {
        file_name = options["output"];
        if(region_list.size() > 1)  {
          file_name = (split(options["output"], "."))[0] + "_" + region_file_name + file_extension;  }
      }
      
      // Create the output path if necessary
      string path = path_to_dirname(file_name);
      create_path(path);
      
      ofstream myfile (file_name.c_str());
      cerr << "    File : " << file_name << endl;
      
      if (myfile.is_open()) {
        Settings settings;
        if (to_upper(options["format"]) == "HTML")
          myfile << html_header("BRESEQ :: bam2aln output", settings);
        myfile << output_string;
        if (to_upper(options["format"]) == "HTML")
          myfile << html_footer();
        myfile.close();
      } else {
        cerr << "Unable to open file: " << file_name.c_str();
      }
    }
  }
  
  end_progress_line();
  cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
  return 0;
}

/*! bam2cov
 Draw HTML coverage from BAM
 */
int do_bam2drp(int argc, char* argv[]) {

  // setup and parse configuration options:
  AnyOption options("Usage: breseq BAM2DRP [-b reference.bam -f reference.fasta -o output.svg] [region1] [region2]");
  options.addUsage("");
  options.addUsage("Create a discordant read-pair plot: a 2D dot plot of the two mapped ends of every");
  options.addUsage("discordant read pair. A pair is discordant if it mapped as a pair but breseq did not");
  options.addUsage("call it concordant (proper pair). Each point is colored by strand (F=blue, R=red).");
  options.addUsage("");
  options.addUsage("Zero, one, or two regions may be given as unnamed arguments (format ACCESSION:START-END):");
  options.addUsage("  no region  : X and Y axes both span all reference sequences.");
  options.addUsage("  one region : Y axis spans that region, X axis spans all reference sequences.");
  options.addUsage("  two regions: Y axis spans region 1, X axis spans region 2 (only reads overlapping");
  options.addUsage("               region 2 whose mate falls in region 1 are shown).");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("bam,b", "BAM database file of read alignments", "data/reference.bam").isInputFile();
  options("fasta,f", "FASTA file of reference sequences", "data/reference.fasta").isInputFile();
  options("output,o", "Output SVG plot file name", "discordant_pairs.svg").isOutputFile();

  options.processCommandArgs(argc, argv);

  if (options.count("help")) {
    options.printUsage();
    return -1;
  }

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;

  // 0, 1, or 2 regions as unnamed command-line arguments.
  vector<string> region_list;
  for (int32_t i = 0; i < options.getArgc(); i++)
    region_list.push_back(options.getArgv(i));

  if (region_list.size() > 2) {
    options.addUsage("");
    options.addUsage("At most two regions may be provided.");
    options.printUsage();
    return -1;
  }

  string output_file_name = options["output"];
  string dir = path_to_dirname(output_file_name);
  if (dir.size()) create_path(dir);

  return output::draw_discordant_pairs_plot_from_bam(options["bam"], options["fasta"], region_list, output_file_name);
}

int do_bam2cov(int argc, char* argv[]) {

  // create empty settings object to have R script name and default summary.json file name
  Settings settings;
  
  // setup and parse configuration options:
	AnyOption options("Usage: breseq BAM2COV [-b reference.bam -f reference.fasta --format PNG -o output.png] [region1 region2 region3 ...]\n       breseq BAM2COV --format TSV [-b reference.bam -f reference.fasta -o output.tsv] [region1 region2 region3 ...]");
  options.addUsage("");
  options.addUsage("Create a coverage plot(s) or table(s). These will be for a certain region or regions, if provided. If not, defaults to creating coverage plots for each reference sequence.");
  options.addUsage("");
  options.addUsage("Allowed Options");

  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  // required options
  options("bam,b", "BAM database file of read alignments", "data/reference.bam").isInputFile();
  options("fasta,f", "FASTA file of reference sequences", "data/reference.fasta").isInputFile();
  // options controlling what files are output
  options("output,o", "Output path. If there is just one region, the name of the output file (DEFAULT=ACCESSION_START-END.coverage.*). If there are multiple regions or no region is provided, this argument must be a directory path, and all output files will be output here with automatically generated names (DEFAULT=.). When no region is provided, one file is created per reference sequence, named ACCESSION.coverage.*").isOutputFile();
  options("prefix,x", "Output prefix. If there are multiple regions or no region is provided, this will be used as a prefix in front of the automatically generated names.", "");
  options("region,r", "Regions to create alignments for. Must be provided as sequence regions in the format ACCESSION:START-END, where ACCESSION is a valid identifier for one of the sequences in the FASTA file, and START and END are 1-indexed coordinates of the beginning and end positions. Any read overlapping these positions will be shown. A separate output file is created for each region. Regions may be provided at the end of the command line as unnamed arguments. If no regions are provided, then an output file will be created for each sequence in the FASTA file.");
  options("format", "Format of output: PNG, PDF, or SVG for a coverage plot; TSV (tab-separated) or CSV (comma-separated) for a coverage table", "PNG");
  options("table,t", "DEPRECATED: use --format TSV instead. Setting this creates a tab-delimited (TSV) coverage table.", TAKES_NO_ARGUMENT, DEPRECATED_OPTION);
  options.addUsage("", NORMAL_OPTION);
  options.addUsage("Advanced Output Options", NORMAL_OPTION);
  options("total-only,1", "Only plot/tabulate the total coverage at a position. That is, do not not output the coverage on each genomic strand", TAKES_NO_ARGUMENT, NORMAL_OPTION);
  options("per-read-group", "Repeat every coverage column once per read group (@RG) in the BAM file, prefixed RG-#_ where # is the read group's index in the BAM header. The normal columns are still output first, so this only adds columns. Requires a table format (TSV or CSV). A BAM file with no read groups produces a single RG-0 set.", TAKES_NO_ARGUMENT, NORMAL_OPTION);
  options("resolution,p", "Number of positions to output coverage information for in interval (0=ALL)", 600, NORMAL_OPTION);
  options("show-average,a", "Show the average coverage across the reference sequence as a horizontal line", TAKES_NO_ARGUMENT, NORMAL_OPTION);
  options("summary-json-file,j", "Path to summary.json file containing the average coverage", settings.data_json_summary_file_name, NORMAL_OPTION);
  options("fixed-coverage-scale,s", "Fix the maximum value on plots the coverage scale in plots. If the show-average option is provided, then this is a factor that will be multiplied times the average coverage (e.g., 1.5 x avg). Otherwise, this is a coverage value (e.g., 100-fold coverage)", "", NORMAL_OPTION);
  
  options.addUsage("", NORMAL_OPTION);
  options.addUsage("Tiling Mode (produce plots that span reference sequences from end to end)", NORMAL_OPTION);
  options
  ("tile-size", "In tiling mode, the size of each tile that will be output as a separate file", "", NORMAL_OPTION)
  ("tile-overlap", "In tiling mode, overlap between adjacent tiles (1/2 of this is added to each side of every tile)", "", NORMAL_OPTION)
  ;
//  ("read_start_output,r", "file name for table file binned by read start bases (DEFAULT: OFF)")
//  ("gc_output,g", "create additional table file binned by GC content of reads (DEFAULT: OFF)")

  options.processCommandArgs(argc, argv);

  if (options.count("help"))
  {
    options.printNormalUsage();
    exit(-1);
  }

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  vector<string> region_list;
  if (options.count("region"))
    region_list= from_string<vector<string> >(options["region"]);
  
  // Also take regions off the command line
  for (int32_t i = 0; i < options.getArgc(); i++)
  {
    string region = options.getArgv(i);
    region_list.push_back(region);
  }
  
  bool tiling_mode = options.count("tile-size") || options.count("tile-overlap");
  ASSERT(tiling_mode || (!options.count("tile-size") && !options.count("tile-overlap")),
         "--tile-size and --tile-overlap args must both be provided to activate tile mode");
  
  int64_t tile_size = 0;
  int64_t tile_overlap = 0;
  if (tiling_mode)
  {
    tile_size = from_string<int64_t>(options["tile-size"]);
    tile_overlap = from_string<int64_t>(options["tile-overlap"]);
  }
  
  // We implement output of all regions by tricking the tiling code to make one tile...
  if (!tiling_mode && !region_list.size()) {
    tiling_mode = true;
    tile_size = 1000000000000; // 1 trillion...
    tile_overlap = 0;

    // Previous code when it was an error to provide no regions
    // options.addUsage("");
    // options.addUsage("You must supply at least one genomic region (-r).");
    // options.printUsage();
    //return -1;
  }
  
  if (tiling_mode && (region_list.size() > 0))
  {
    options.addUsage("");
    options.addUsage("You cannot both provide specific regions (-r) and use tiling mode.");
    options.printUsage();
    return -1;
  }
  
  cerr << "COMMAND: BAM2COV" << endl;

  // Resolve the output format. TSV and CSV produce coverage tables; PNG/PDF/SVG produce plots.
  string output_format = to_lower(options["format"]);
  string table_extension = "." + output_format; // .tsv / .csv for the new table formats

  // Backward compatibility: --table (-t) is DEPRECATED. Accept it, but warn and map it to TSV.
  if (options.count("table")) {
    cerr << "WARNING: The --table (-t) option is DEPRECATED. Use --format TSV instead." << endl;
    cerr << "         Setting the output format to TSV." << endl;
    output_format   = "tsv";
    table_extension = ".tab"; // keep the legacy extension for the deprecated flag
  }

  bool table_mode = (output_format == "tsv") || (output_format == "csv");

  // Per-read-group output only exists as extra table columns; there is no plot equivalent.
  if (options.count("per-read-group") && !table_mode) {
    ERROR("The --per-read-group option requires a table output format.\nUse --format TSV or --format CSV.");
  }

  if (table_mode) {
    cerr << "+++   Tabulating coverage..." << endl;
  } else {
    cerr << "Plotting coverage..." << endl;
  }

  // generate coverage table/plot!
  coverage_output co(
                      options["bam"],
                      options["fasta"]
                      );

  // Set options
  co.total_only(options.count("total-only"));
  co.per_read_group(options.count("per-read-group"));
  co.output_format( output_format );
  if (options.count("show-average")) {
    co.show_average( options.count("show-average"), options["summary-json-file"] );
  }
  if (options.count("fixed-coverage-scale")) {
    co.fixed_coverage_scale(from_string<double>(options["fixed-coverage-scale"]));
  }
  
  // create regions that tile the genome
  if (tiling_mode)
  {
    tile_overlap = static_cast<int32_t>(floor( static_cast<double>(tile_overlap) / 2.0));

    for(int64_t target_id=0; target_id < co.num_targets(); target_id++)
    {
      const char* target_name = co.target_name(target_id);
      int64_t target_length = co.target_length(target_id);
      
      int64_t start = 1;
      while (start < target_length)
      {
        int64_t end = start + tile_size - 1;
        
        int64_t offset_start = start - tile_overlap;
        if (offset_start < 1) offset_start = 1;
        
        int64_t offset_end = end + tile_overlap;
        if (offset_end > target_length) offset_end = target_length;
        
        string region = target_name;
        region += ":" + to_string<int64_t>(offset_start) + "-" + to_string<int64_t>(offset_end);
        
        region_list.push_back(region);
        
        start += tile_size;
      }
    }
  }
  
  // When no regions were requested, the region list above was faked up to span each reference
  // sequence end to end. Those coordinates are not something the user asked for, so they are
  // left out of automatically generated file names (one file per sequence, so they are not
  // needed to keep the names unique either). Coordinates that came from a requested region --
  // or from a real tile -- are kept.
  bool whole_sequence_regions = tiling_mode && !options.count("tile-size") && !options.count("tile-overlap");

  for(vector<string>::iterator it = region_list.begin(); it!= region_list.end(); it++)
  {
    string& region = *it;
// these are experimental... additional table files
//    if (options.count("read_start_output"))
//      co.read_begin_output_file_name(options["read_start_output"]);
//    if (options.count("gc_output"))
//      co.gc_output_file_name(options["gc_output"]);
    
    cReferenceSequences::normalize_region(region);
    cerr << "  Region : " << region << endl;

    // Automatically generated file names use the region with its colon replaced by an
    // underscore, so that they are valid/portable file names on all platforms.
    string region_file_name = substitute(region, ":", "_");
    if (whole_sequence_regions) {
      string seq_id;
      uint32_t start_pos_1, end_pos_1;
      cReferenceSequences::parse_region(region, seq_id, start_pos_1, end_pos_1);
      region_file_name = seq_id;
    }
    region_file_name += ".coverage";

    string file_name;
    // When the user supplies a single explicit output file name, it is used verbatim
    // (they include the extension). Otherwise breseq generates the name and appends the
    // extension that matches the output format below.
    bool explicit_output_file = false;
    if (!tiling_mode && (region_list.size() == 1)) {
      if (options["output"].empty()) {
        file_name = region_file_name;
      } else {
        file_name = options["output"];
        explicit_output_file = true;
      }
    } else {
      if (options["output"].empty()) {
        file_name = region_file_name;
      } else {
        file_name = options["output"] + "/" + options["prefix"] + region_file_name;
      }
    }

    // Append the format-derived extension for auto-generated names only.
    if (!explicit_output_file) {
      file_name += table_mode ? table_extension : ("." + output_format);
    }

    // Create the output path if necessary
    string path = path_to_dirname(file_name);
    create_path(path);

    cerr << "    File : " << file_name << endl;
    if (table_mode) {
      co.table(region, file_name, from_string<uint32_t>(options["resolution"]));
    } else {
      co.plot(region, file_name , from_string<uint32_t>(options["resolution"]));
    }
  }
  
  end_progress_line();
  cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
  return 0;
}

int do_convert_fastq(int argc, char* argv[])
{
  
	// setup and parse configuration options:
	AnyOption options("Usage: breseq CONVERT-FASTQ [-o output.fastq -1 ILLUMINA_1.3+ -2 SANGER -r] input.fastq");
  options.addUsage("");
  options.addUsage("Convert between FASTQ formats using different base pair quality encodings.");
  options.addUsage("");
  options.addUsage("Valid input/output formats are 'SANGER', 'SOLEXA', 'ILLUMINA_1.3+'. GUESS will attempt to determine the input format by analyzing read quality scores. See http://wikipedia.org/wiki/FASTQ_format for a description of FASTQ formats.");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("output,o", "output FASTQ file", "output.fastq").isOutputFile();
  options("input-format,1", "format to convert from", "GUESS");
  options("output-format,2", "format to convert to", "SANGER");
  options("reverse-complement,r", "reverse complement all reads and add _RC to their names", TAKES_NO_ARGUMENT);
  
  options.processCommandArgs(argc, argv);
  
	// handle help
  if (options.count("help")) {
		options.printNormalUsage();
		return -1;
	}
     
  if (options.getArgc() == 0) {
    options.printUsage();
    return -1;
  }

  // The trailing unnamed arguments are the input FASTQ file.
  options.setPositionalArgumentsRole(INPUT_FILE, "Input FASTQ file");

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  // make sure that the config options are good:
  if (options.getArgc() != 1) {
    options.addUsage("");
    options.addUsage("Please provide exactly one input FASTQ file.");
    options.printUsage();
    return -1;
  }
  
  string input_file_name = options.getArgv(0);
  string output_file_name = options["output"];
  string input_format = options["input-format"];
  string output_format = options["output-format"];

  cerr << "COMMAND: CONVERT-FASTQ" << endl;
  cerr << " Input file    : " << input_file_name << endl;
  cerr << " Input format  : " << input_format << endl;
  cerr << " Output file   : " << input_file_name << endl;
  cerr << " Output format : " << input_file_name << endl;

  
  bool guessed_format = false;
  if (input_format == "GUESS") {
    cerr << "+++   Predicting input format..." << endl;

    uint64_t num_original_reads;
    uint64_t num_original_bases;
    uint32_t read_length_min;
    uint32_t read_length_max;
    uint8_t min_quality_score;
    uint8_t max_quality_score;
    
    input_format = cFastqQualityConverter::predict_fastq_file_format(input_file_name, num_original_reads, num_original_bases, read_length_min, read_length_max, min_quality_score, max_quality_score);
    
    cerr << " Predicted input format : " << input_format << endl;;
  }

  cerr << "+++   Converting FASTQ..." << endl;
  convert_fastq(input_file_name, output_file_name, input_format, output_format, options.count("reverse-complement"));

  end_progress_line();
  cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
  return 0;
}

int do_convert_reference(int argc, char* argv[]) {
	
	// setup and parse configuration options:
	AnyOption options("Usage: breseq CONVERT-REFERENCE [-f FASTA -o output.fna] input.gbk");
  options.addUsage("");
  options.addUsage("Convert a reference genome into another format. If multiple sequences");
  options.addUsage("are present in the input files, they will be merged into one output file.");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("format,f", "Output format. Valid options: FASTA, GFF3, GENBANK, CSV (Default = FASTA)", "FASTA");
  options("no-sequence,n", "Do not include the nucleotide sequence. The output file will only have features. (Not allowed with FASTA format.)", TAKES_NO_ARGUMENT);
  options("output,o", "Output reference file path (Default = output.*)").isOutputFile();
  options("isescan-results,s", "Path to CSV file output by isescan. Existing mobile_element, repeat_region, and transposon,  annotations will be replaced with these results.").isInputFile();
  options("list-seq-ids", "Load the input reference files and print one line per sequence, the name in the file and the seq id breseq uses for it, separated by a tab. Nothing else is written; -o names a file to print to instead of standard output.", TAKES_NO_ARGUMENT);
  options("genbank-field-for-seq-id", "Which GenBank header field will be used to assign sequence IDs. Valid choices are LOCUS, ACCESSION, and VERSION. The default is to check those fields, in that order, for the first one that exists. If you override the default, you will need to use the converted reference file (data/reference.gff) for further breseq and gdtools operations on breseq output!", "AUTOMATIC", NORMAL_OPTION);

	options.processCommandArgs(argc, argv);
	
  if (options.count("help")) {
    options.printUsage();
    return -1;
  }

  // The trailing unnamed arguments are the input reference files.
  options.setPositionalArgumentsRole(INPUT_FILE, "Input reference file");

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
	// make sure that the config options are good:
  if (options.getArgc() == 0) {
    options.addUsage("");
    options.addUsage("No input reference file(s) provided.");
		options.printUsage();
    return -1;
	}
  
  string output_format = to_upper(options["format"]);
  if (output_format=="GFF") output_format="GFF3";
  if ((output_format != "FASTA") && (output_format != "GENBANK") && (output_format != "GFF3") && (output_format != "CSV")) {
    options.addUsage("");
    options.addUsage("Unknown output file format requested: " + to_upper(options["format"]));
    options.printUsage();
    return -1;
  }
  
  if ( (output_format=="FASTA") && (options.count("no-sequence")) ) {
    options.addUsage("");
    options.addUsage("The --no-sequence|n option cannot be used with output format FASTA.");
    options.printUsage();
    return -1;
  }
  
  string genbank_field_for_seq_id = options["genbank-field-for-seq-id"];
  genbank_field_for_seq_id = to_upper(genbank_field_for_seq_id);
  if (   (genbank_field_for_seq_id != "AUTOMATIC")
      && (genbank_field_for_seq_id != "LOCUS")
      && (genbank_field_for_seq_id != "VERSION")
      && (genbank_field_for_seq_id != "ACCESSION")
      ) {
    options.addUsage("");
    options.addUsage("Value of --genbank-field-for-seq-id must be one of the following: AUTOMATIC, LOCUS, VERSION, ACCESSION.");
    options.addUsage("");
    options.addUsage("Value provided was: " + genbank_field_for_seq_id);
    options.printUsage();
    exit(-1);
  }
  
  cerr << "COMMAND: CONVERT-REFERENCE" << endl;
  
  cerr << "+++   Loading reference files..." << endl;
  vector<string> reference_file_names;
  for (int32_t i = 0; i < options.getArgc(); ++i) {
    cout << "  Input : " << options.getArgv(i) << endl;
    reference_file_names.push_back(options.getArgv(i));
  }
  
  cReferenceSequences refs;
  refs.LoadFiles(reference_file_names, genbank_field_for_seq_id);
  
  if (options.count("isescan-results")) {
    cerr << "+++   Adding isescan results..." << endl;
    cout << "  Input : " << options["isescan-results"] << endl;
    refs.ReadISEScan(options["isescan-results"]);
  }

  if (options.count("list-seq-ids")) {
    cerr << "+++   Listing seq ids..." << endl;
    ofstream out_file;
    if (options.count("output")) {
      out_file.open(options["output"].c_str());
      ASSERT(out_file.is_open(), "Could not open output file: " + options["output"]);
    }
    ostream& out = options.count("output") ? static_cast<ostream&>(out_file) : cout;
    for (cReferenceSequences::iterator it = refs.begin(); it != refs.end(); ++it) {
      out << refs.original_seq_id_name(it->m_seq_id) << "\t" << it->m_seq_id << endl;
    }
    end_progress_line();
    cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
    return 0;
  }

  cerr << "+++   Writing reference file..." << endl;
  
  cerr << "  Output : " << options["output"] << endl;
  cerr << "  Format : " << output_format << endl;
  if (output_format == "FASTA") {
    refs.WriteFASTA(options.count("output") ? options["output"] : "output.fna");
  } else if (output_format == "GENBANK") {
    refs.WriteGenBank(options.count("output") ? options["output"] : "output.gbk", options.count("no-sequence"));
  } else if (output_format == "GFF3") {
    refs.WriteGFF(options.count("output") ? options["output"] : "output.gff", options.count("no-sequence"));
  } else if (output_format == "CSV") {
    refs.WriteCSV(options.count("output") ? options["output"] : "output.csv");
  }
	
  end_progress_line();
  cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
	return 0;
}

int do_summarize_fastq(int argc, char* argv[])
{
  
  // setup and parse configuration options:
  AnyOption options("Usage: breseq SUMMARIZE-FASTQ [-o stdout] input.fastq");
  options.addUsage("");
  options.addUsage("Display summary statistics about FASTQ file.");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("output,o", "output JSON file or stdout", "stdout").isOutputFile();
  
  options.processCommandArgs(argc, argv);
  
  // handle help
  if (options.count("help")) {
    options.printNormalUsage();
    return -1;
  }

  // The trailing unnamed arguments are the input FASTQ files.
  options.setPositionalArgumentsRole(INPUT_FILE, "Input FASTQ file");

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  if (options.getArgc() == 0) {
    options.printUsage();
    return -1;
  }
  
  // make sure that the config options are good:
  if (options.getArgc() != 1) {
    options.addUsage("");
    options.addUsage("Please provide exactly one input FASTQ file.");
    options.printUsage();
    return -1;
  }
  
  string input_file_name = options.getArgv(0);
  string output_file_name = options["output"];
  string input_format = options["input-format"];
  string output_format = options["output-format"];
  
  uint64_t num_original_reads;
  uint64_t num_original_bases;
  uint32_t read_length_min;
  uint32_t read_length_max;
  uint8_t min_quality_score;
  uint8_t max_quality_score;
  
  input_format = cFastqQualityConverter::predict_fastq_file_format(input_file_name, num_original_reads, num_original_bases, read_length_min, read_length_max, min_quality_score, max_quality_score);
  
  // Read type, from the first reads as in the pipeline, and the numbers it is guessed from when
  // the read names do not say (see cReadTypeDetector)
  map<string,uint8_t> format_to_chr_offset;
  format_to_chr_offset["SANGER"] = 33;
  format_to_chr_offset["SOLEXA"] = 64;
  format_to_chr_offset["ILLUMINA_1.3+"] = 64;
  const uint8_t chr_offset = format_to_chr_offset[input_format];
  cReadTypeDetector read_type_detector;
  sample_fastq_file_for_read_type(input_file_name, read_type_detector);
  string read_type, read_type_source;
  read_type_detector.detect(chr_offset, read_type, read_type_source);

  json j = json{
    {"read_type", read_type},
    {"read_type_source", read_type_source},
    {"read_type_sample_reads", read_type_detector.num_reads()},
    {"read_type_sample_read_length_99th_percentile", read_type_detector.read_length_percentile(0.99)},
    {"read_type_sample_mean_quality", read_type_detector.mean_quality(chr_offset)},
    {"read_type_sample_fraction_bases_Q60", read_type_detector.fraction_bases_at_least_quality(chr_offset, kReadTypeHiFiQuality)},
    {"read_type_sample_distinct_qualities", read_type_detector.num_distinct_qualities()},
    //! Settings: Workflow
    {"num_reads", num_original_reads},
    {"num_bases", num_original_bases},
    {"min_read_length", read_length_min},
    {"max_read_length", read_length_max},
    {"avg_read_length", double(num_original_bases)/num_original_reads},
    {"min_quality_score", min_quality_score},
    {"max_quality_score", max_quality_score},
    {"format", input_format},
  };
  
  if (options["output"] == "stdout") {
    cout << j << endl;
  } else {
    ofstream output_file(options["output"]);
    output_file << j;
  }
  
  return 0;
}

int do_summarize_reference(int argc, char* argv[]) {
  
  // setup and parse configuration options:
  AnyOption options("Usage: breseq SUMMARIZE-REFERENCE [-o stdout] input.gbk");
  options.addUsage("");
  options.addUsage("Display summary statistics about reference file.");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("output,o", "output JSON file or stdout", "stdout").isOutputFile();

  options.processCommandArgs(argc, argv);
  
  if (options.count("help")) {
    options.printUsage();
    return -1;
  }

  // The trailing unnamed arguments are the input reference files.
  options.setPositionalArgumentsRole(INPUT_FILE, "Input reference file");

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  // make sure that the config options are good:
  if (options.getArgc() == 0) {
    options.addUsage("");
    options.addUsage("No input reference file(s) provided.");
    options.printUsage();
    return -1;
  }
  
  vector<string> reference_file_names;
  for (int32_t i = 0; i < options.getArgc(); ++i) {
    reference_file_names.push_back(options.getArgv(i));
  }
  
  cReferenceSequences refs;
  refs.LoadFiles(reference_file_names);
  
  json j = json{
    //! Settings: Workflow
    {"total_length", refs.get_total_length()},
    {"num_sequences", refs.seq_ids().size()},
    {"format", refs.get_file_formats()},
    {"num_repeats", refs.get_total_num_repeats()},
    {"num_genes", refs.get_total_num_genes()},
    {"gc_content", refs.get_total_gc_content()},
  };
  
  if (options["output"] == "stdout") {
    cout << j << endl;
  } else {
    ofstream output_file(options["output"]);
    output_file << j;
  }
  
  return 0;
}


int do_get_sequence(int argc, char *argv[])
{
  AnyOption options("Usage: breseq GET-SEQUENCE [-o output.fna -c -r input.gbk] REL606:50-100 [REL606:378-403 ...]");
  options.addUsage("");
  options.addUsage("Takes a reference sequence and outputs the DNA base sequences of specific regions in FASTA format.");
  options.addUsage("");
  options.addUsage("Regions are of the format ACCESSION:START-END. For example, REL606:1234-2345");
  options.addUsage("");
  options.addUsage("If START is greater than END, then the reverse complement sequence will be returned.");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("reference,r",  "File containing reference sequences in GenBank, GFF3, or FASTA format. Option may be provided multiple times for multiple files (Default=data/reference.fasta)").isInputFile();
  options("output,o","output FASTA file. Will write to STDOUT if not provided.").isOutputFile();
  options("reverse-complement,c","reverse complement", TAKES_NO_ARGUMENT);
  options.processCommandArgs(argc, argv);
  
  // Handle help
  if (options.count("help")) {
    options.printNormalUsage();
    return -1;
  }

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  if (options.getArgc() == 0) {
    options.addUsage("");
    options.addUsage("Must provide at least one region to retrieve sequence for.");
    options.printUsage();
    return -1;
  }
  
  cerr << "COMMAND: GET-SEQUENCE" << endl;
  
  // Sets default
  vector<string> reference_file_names;
  if (options.count("reference") == 0) {
    reference_file_names.push_back("data/reference.fasta");
  } else {
    reference_file_names = from_string<vector<string> >(options["reference"]);
  }
  
  if (reference_file_names.size() == 0) {
    options.addUsage("");
    options.addUsage("Must provide reference sequence(s) (-r).");
    options.printUsage();
    return -1;
  }
  
  vector<string> region_list;
  
  bool do_reverse_complement = options.count("reverse-complement");
  bool to_stdout = !options.count("output");
  
  // Also take positions off the command line
  for (int32_t i = 0; i < options.getArgc(); i++)
  {
    string position = options.getArgv(i);
    region_list.push_back(position);
  }
  
  cerr << "+++   Loading reference sequence(s)..." << endl;

  cReferenceSequences ref_seq_info, new_seq_info;
  ref_seq_info.LoadFiles(reference_file_names);
  
  for(uint32_t j = 0; j < region_list.size(); j++)
  {
    // clean commas
    region_list[j] = substitute(region_list[j], ",", "");
    
    cerr << "+++   Retrieving sequence of region..." << endl;
    
    uint32_t replace_target_id, replace_start, replace_end;
    string seq_name = "";
    
    do_reverse_complement = ref_seq_info.normalize_region(region_list[j]);
    if (options.count("reverse-complement")) {
      do_reverse_complement = !do_reverse_complement;
    }
    ref_seq_info.parse_region(region_list[j], replace_target_id, replace_start, replace_end);
    
    cerr << "  ACCESSION : " << ref_seq_info[replace_target_id].m_seq_id << endl;
    cerr << "  START     : " << replace_start << endl;
    cerr << "  END       : " << replace_end << endl;
    cerr << "  STRAND    : " << (do_reverse_complement ? "Reverse (Bottom)" : "Forward (Top)") << endl;
    cerr << endl;
    
    ASSERT((uint32_t)ref_seq_info[replace_target_id].m_length >= replace_start && (uint32_t)ref_seq_info[replace_target_id].m_length >= replace_end,
           "START:\t" + to_string(replace_start) + "\n" +
           "END:\t" + to_string(replace_end) + "\n" +
           "SIZE:\t" + to_string(ref_seq_info[replace_target_id].m_length) + "\n" +
           "Neither START or END can be greater than the SIZE of " + ref_seq_info[replace_target_id].m_seq_id + ".");
    
    seq_name = ref_seq_info[replace_target_id].m_seq_id + ":" + to_string(replace_start) + "-" + to_string(replace_end);
    
    new_seq_info.add_seq(seq_name, "");
    cAnnotatedSequence& new_seq = new_seq_info[seq_name];
    new_seq.m_fasta_sequence = ref_seq_info[replace_target_id].m_fasta_sequence;
    new_seq.m_fasta_sequence.set_name(seq_name);
    new_seq.m_fasta_sequence.set_sequence(to_upper(ref_seq_info.get_sequence_1(replace_target_id, replace_start, replace_end)));
    if(do_reverse_complement)
      new_seq.m_fasta_sequence.set_sequence(reverse_complement(new_seq.m_fasta_sequence.get_sequence()));
    new_seq.m_seq_id = region_list[j];
    new_seq.m_length = new_seq.m_fasta_sequence.get_sequence_length();
    
    if(to_stdout)  {
      cout << new_seq.m_fasta_sequence << endl;
    }
  }
  
  if(options.count("output"))  {
    cerr << "+++   Writing sequence(s) to file..." << endl;
    cerr << "  Output : " << options["output"] << endl;

    new_seq_info.WriteFASTA(options["output"]);
  }
  
  end_progress_line();
  cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
  return 0;
}



/*! Error Count
 
Calculate error calibrations from FASTA and BAM reference files.
 
 */
int do_error_count(int argc, char* argv[]) {
	  
	// setup and parse configuration options:
	AnyOption options("Usage: breseq ERROR_COUNT --bam reference.bam --fasta reference.fasta --output test --readfile reads.fastq --covariates ref_base,obs_base,quality=40 [--coverage] [--errors] [--minimum-quality-score 3]");
	options
		("help,h", "produce this help message", TAKES_NO_ARGUMENT)
		("bam,b", "BAM file containing aligned read sequences", "data/reference.bam").isInputFile()
		("fasta,f", "FASTA file of reference sequence", "data/reference.fasta").isInputFile()
		("output,o", "output directory", "./").isOutputDirectory()
		("coverage", "generate unique coverage distribution output", TAKES_NO_ARGUMENT)
		("errors", "generate unique error count output", TAKES_NO_ARGUMENT)
    ("covariates", "covariates for error model. a comma separated list (no spaces) of these choices: ref_base, obs_base, prev_base, quality, read_set, ref_pos, read_pos, base_repeat. For quality, read_pos, and base_repeat you must specify the maximum value possible, e.g. quality=40")
    ("minimum-quality-score", "ignore base quality scores lower than this", 0)
	.processCommandArgs(argc, argv);
  
	// make sure that the config options are good:
	if(options.count("help")
		 || (!options.count("coverage") && !options.count("errors")) ) {
		options.printUsage();
		return -1;
	}

	// Fail fast on any missing input file or unwritable output path.
	if (!check_option_paths(options)) return -1;
  
  if(options.count("errors") && !options.count("covariates") ) {
    WARN("Must provide --covariates when --errors specified.");
		options.printUsage();
		return -1;
	}

  Summary summary;
  Settings settings;
  
  // This loading required to set up reference
  // sequences that get parsed during error count
  // BETTER: would be to read them from the saved settings
  // of the breseq run?
  cReferenceSequences ref_seq_info;
  vector<string> reference_file_names;
  reference_file_names.push_back(options["fasta"]);
  ref_seq_info.LoadFiles(reference_file_names);
  settings.init_reference_sets(ref_seq_info);
  
  vector<string> no_read_file_names;

  error_count(
              settings,
              summary,
              options["bam"],
              options["fasta"],
              options["output"],
              no_read_file_names,
              options.count("coverage"),
              options.count("errors"),
              false,
              from_string<uint32_t>(options["minimum-quality-score"]),
              options["covariates"]
              );
  
	return 0;
}



/*! Contingency Loci
 
 Analyze lengths of homopolymer repeats in mixed samples.
 
 */
int do_tabulate_contingency_loci(int argc, char* argv[]) {
	
	// setup and parse configuration options:
	AnyOption options("Usage: breseq CL-TABULATE [-s -b data/reference.bam -f data/reference.fasta -r data/reference.gff -o contingency_loci.csv -m 8]");
  options.addUsage("");
  options.addUsage("Tabulate the frequencies of length distributions observed for putative contingency loci (homopolymer tracts).");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("bam,b", "BAM file containing aligned read sequences", "data/reference.bam").isInputFile();
  options("fasta,f", "FASTA file of reference sequence", "data/reference.fasta").isInputFile();
  options("reference,r","File containing reference sequences in GenBank, GFF3, or FASTA format. Option may be provided multiple times for multiple files", "data/reference.gff3").isInputFile();
  options("output,o", "Output CSV file", "contingency_loci.csv").isOutputFile();
  options("minimum-length,m", "Minimum length of a homopolymer tract in the reference genome to consider a putative contingency locus", "8");
  //options("loci,l", "Contingency loci coordinates", "");
  options("strict,s", "exclude non-perfect matches in surrounding 5 bases", TAKES_NO_ARGUMENT);
	options.processCommandArgs(argc, argv);
  
	if(options.count("help")
		 ) {
		options.printNormalUsage();
		return -1;
	}

	// Fail fast on any missing input file or unwritable output path.
	if (!check_option_paths(options)) return -1;
  
	// attempt to calculate error calibrations:
  analyze_contingency_loci(
                           options["bam"],
                           options["fasta"],
                           from_string<vector<string> >(options["reference"]),
                           options["output"],
                           "", //options["loci"], -->leave this blank
                           from_string<int32_t>(options["minimum-length"]),
                           options.count("strict")
                           );
	
	return 0;
}

int do_analyze_soft_clipping( int argc, char* argv[]){
  
  // create empty settings object to have R script name and default summary.json file name
  Settings settings;
  
  // setup and parse configuration options:
  AnyOption options("Usage: breseq SOFT-CLIPPING -f reference.fasta -o output.csv input1.bam [input2.bam ...]");
  options.addUsage("");
  options.addUsage("Given one or more indexed BAM files, output a CSV with information about where reads are soft-clipped (and there may be misassemblies or novel sequences inserted that are not present in the reference sequence. If no BAM files are provided as unnamed args, defaults to looking for \"data/reference.bam\".");
  options.addUsage("");
  options.addUsage("Allowed Options");

  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  // required options
  options("fasta,f", "FASTA file of reference sequences", "data/reference.fasta").isInputFile();
  // options controlling what files are output
  options("output,o", "Output CSV path", "output.csv").isOutputFile();
  options("minimum-clipped-bases,c", "Minimum bases that can be soft-clipped for a read to be reported", "100");

  options.processCommandArgs(argc, argv);

  if (options.count("help"))
  {
    options.printNormalUsage();
    exit(-1);
  }

  // The trailing unnamed arguments are the input BAM files.
  options.setPositionalArgumentsRole(INPUT_FILE, "Input BAM file");

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  vector<string> bam_file_names;
  if (options.getArgc() == 0)
  {
    options.addUsage("");
    options.addUsage("No BAM files provided.");
    options.printUsage();
    return -1;
  }
  for (int32_t i = 0; i < options.getArgc(); i++)
  {
    string bam_file_name = options.getArgv(i);
    bam_file_names.push_back(bam_file_name);
  }
  
  uint32_t minimum_clipped_bases = from_string<uint32_t>(options["minimum-clipped-bases"]);
                   
  UserOutput uout("SOFT-CLIPPING");
  uout("Output", options["output"]);
  uout("Minimum clipped bases", to_string(minimum_clipped_bases));
  uout("FASTA input", options["fasta"]);
  uout("BAM input", to_string(bam_file_names));
  cerr << endl;
  
  analyze_soft_clipping(
                        bam_file_names,
                        options["fasta"],
                        options["output"],
                        minimum_clipped_bases
                        );
  
  return 0;
}


int do_simulate_reads(int argc, char *argv[])
{
  AnyOption options("Usage: breseq SIMULATE-READS -r <reference file> -c <average coverage> -o <output file>");

  options
  ("mode,m",        "Simulation mode: 'single', 'paired-end' or 'tiled'.", "single")
  ("reference,r",   "File containing reference sequences in GenBank, GFF3, or FASTA format. Option may be provided multiple times for multiple files (REQUIRED)").isInputFile()
  ("output,o",      "Output file name. Should be of the form *.fastq. Two output files (*_1.fastq and *_2.fastq) will be created for paired-end reads.", "simulated_reads.fastq").isOutputFile()
  ("coverage,c",    "Average coverage value to simulate.", static_cast<uint32_t>(80))
  ("number-of-reads,n", "Number of reads (single/tiled) or read pairs (paired-end) to simulate. Overrides --coverage.")
  ("length,l",      "Read length to simulate.", static_cast<uint32_t>(50))
  ("mean",          "Mean fragment size to use for pair ended reads.", static_cast<uint32_t>(200))
  ("stdev",         "Standard deviation of fragment size to use for pair ended reads.", static_cast<uint32_t>(20))
  ("seed",          "Seed value to use for random number generation. REQUIRED for reproducible output: without it the seed is taken from the clock and every run differs. The seed actually used is always printed.")
  ("quality-start",  "Mean base quality score (Phred) at the first cycle of a read.", static_cast<uint32_t>(38))
  ("quality-end",    "Mean base quality score (Phred) at the last cycle of a read. Quality declines from --quality-start to this value across the read.", static_cast<uint32_t>(28))
  ("quality-stdev",  "Standard deviation of the base quality score around the mean for its cycle.", static_cast<uint32_t>(4))
  ("quality-min",    "Lowest base quality score (Phred) that may be assigned.", static_cast<uint32_t>(2))
  ("quality-max",    "Highest base quality score (Phred) that may be assigned.", static_cast<uint32_t>(41))
  ("indel-error-rate-per-million", "Rate of simulated single-base insertions, and separately of deletions, per million bases.", static_cast<uint32_t>(10))
  ("verbose,v",     "Verbose Mode (Flag)", TAKES_NO_ARGUMENT)

  ;
  options.processCommandArgs(argc, argv);
  
  options.addUsage("");
  options.addUsage("Simulates reads based on the input reference file.");
  options.addUsage("IMPORTANT: Only the first sequence in the reference file is used!");
  options.addUsage("");
  options.addUsage("Output is exactly reproducible, on any platform, for a given --seed: the");
  options.addUsage("generator uses only integer arithmetic and a standard-specified random");
  options.addUsage("engine. This is what allows test input to be generated at run time rather");
  options.addUsage("than committed. Without --seed the seed comes from the clock instead.");
  options.addUsage("");
  options.addUsage("Base quality scores decline across each read, from --quality-start at the");
  options.addUsage("first cycle to --quality-end at the last, with --quality-stdev scatter. The");
  options.addUsage("chance that a base is miscalled is derived from its own quality score, so");
  options.addUsage("the quality string is meaningful to breseq's error rate calibration. For");
  options.addUsage("constant quality, set --quality-start and --quality-end equal and");
  options.addUsage("--quality-stdev to 0.");
  options.addUsage("");
  options.addUsage("Fragments are simulated as FR ('innie') pairs and are placed entirely");
  options.addUsage("within the sequence, unless it is marked circular -- which a GenBank or");
  options.addUsage("GFF3 reference records but a FASTA one cannot.");
  options.addUsage("");
  options.addUsage("Mode 'tiled' simulates reads with all possible start positions");
  options.addUsage("and strands, ignoring the coverage option, and assuming the");
  options.addUsage("reference sequence is circular. It uses no randomness at all.");
  
  if(argc == 1)  {
    options.printUsage();
    return -1;  }
  
  if (!options.count("reference")) {
    options.addUsage("");
    options.addUsage("You must supply the --reference|r option for input.");
    options.printUsage();
    return -1;
  }

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;

  cerr << "COMMAND: SIMULATE-READS" << endl;


  if (options.count("seed")) {
    cSimFastqSequence::SEED_VALUE = from_string<int32_t>(options["seed"]);
  }
  // Always report the seed. Without --seed the default is the clock, so printing it is what makes an
  // unseeded run reproducible after the fact -- otherwise an interesting result could never be
  // regenerated.
  cerr << "+++   Random seed: " << cSimFastqSequence::SEED_VALUE << endl;
  const uint32_t seed = static_cast<uint32_t>(cSimFastqSequence::SEED_VALUE);

  cSimQualityModel quality_model;
  quality_model.phred_start = from_string<uint32_t>(options["quality-start"]);
  quality_model.phred_end   = from_string<uint32_t>(options["quality-end"]);
  quality_model.phred_stdev = from_string<uint32_t>(options["quality-stdev"]);
  quality_model.phred_min   = from_string<uint32_t>(options["quality-min"]);
  quality_model.phred_max   = from_string<uint32_t>(options["quality-max"]);
  ASSERT(quality_model.phred_min <= quality_model.phred_max,
         "--quality-min must not be greater than --quality-max");

  cSimErrorModel error_model;
  error_model.insertion_rate_per_million = from_string<uint32_t>(options["indel-error-rate-per-million"]);
  error_model.deletion_rate_per_million  = error_model.insertion_rate_per_million;

  const bool verbose = options.count("verbose");

//! Step: Load reference sequence file.
  cReferenceSequences ref_seq_info;
  cReferenceSequences new_ref_seq_info;
  const string &ref_file_name = options["reference"];
  ref_seq_info.LoadFiles(make_vector<string>(ref_file_name));
  new_ref_seq_info.LoadFiles(make_vector<string>(ref_file_name));

  cAnnotatedSequence &sequence = new_ref_seq_info[0];
  uint32_t coverage = from_string<uint32_t>(options["coverage"]);
  uint32_t read_size = from_string<uint32_t>(options["length"]);

  // Reads needed for the requested coverage. Paired-end emits PAIRS, i.e. two reads of read_size per
  // iteration, so its divisor is twice the read length -- previously it used the single-end count
  // and so delivered double the coverage asked for. Compute in 64-bit and divide once, rather than
  // the old (length / read_size) * coverage, whose truncation lost up to a whole read length.
  bool paired_mode = (to_upper(options["mode"]) == "PAIRED") || (to_upper(options["mode"]) == "PAIRED-END");
  uint64_t total_bases = static_cast<uint64_t>(sequence.get_sequence_length()) * coverage;
  uint32_t n_reads = static_cast<uint32_t>(total_bases / (read_size * (paired_mode ? 2 : 1)));
  if (options.count("number-of-reads"))
    n_reads = from_string<uint32_t>(options["number-of-reads"]);

  string mode = to_upper(options["mode"]);
  if ( (mode == "PAIRED") || (mode == "PAIRED-END") ) {
    cerr << "+++   Simulating paired-end reads." << endl;

    // Split "reads.fastq" into "reads_1.fastq" / "reads_2.fastq". get_file_extension() returns the
    // extension WITHOUT its dot, so the dot has to be dropped from the stem and put back explicitly;
    // previously it was left on the stem and the extension appended bare, producing the unusable
    // "reads._1fastq". The two names must differ at exactly one character position, one holding '1'
    // and the other '2', or breseq will not recognize them as a pair (see cReadFileSets::Init).
    cString output = options["output"];
    string extension = output.get_file_extension();

    string stem = output;
    if (!extension.empty()) stem = stem.substr(0, stem.size() - extension.size() - 1);

    string suffix = extension.empty() ? "" : ("." + extension);
    string pair_1_file_name = stem + "_1" + suffix;
    string pair_2_file_name = stem + "_2" + suffix;

    uint32_t mean  = from_string<uint32_t>(options["mean"]);
    uint32_t stdev = from_string<uint32_t>(options["stdev"]);

    cSimFastqSequence::simulate_paired_ends(sequence,
                                            n_reads,
                                            read_size,
                                            mean,
                                            stdev,
                                            seed,
                                            quality_model,
                                            error_model,
                                            pair_1_file_name,
                                            pair_2_file_name,
                                            verbose);

  } else if ( (mode == "SINGLE") || (mode == "SINGLE-END") ) {
    cerr << "+++   Simulating single-end reads." << endl;

    cSimFastqSequence::simulate_single_ends(sequence,
                                            n_reads,
                                            read_size,
                                            seed,
                                            quality_model,
                                            error_model,
                                            options["output"],
                                            verbose);
  } else if (mode == "TILED") {
    cerr << "+++   Simulating tiled reads." << endl;

    sequence.m_is_circular = true;
    // Tiled mode produces perfect reads -- no simulated errors -- so a declining quality model would
    // be actively misleading about them. Unless the user asks for a specific model, use a flat high
    // quality, which is what this mode has always written.
    if (!options.count("quality-start") && !options.count("quality-end") && !options.count("quality-stdev")) {
      quality_model.phred_start = 40;
      quality_model.phred_end   = 40;
      quality_model.phred_stdev = 0;
    }

    // Tiled mode is documented as assuming a circular genome and wraps reads around the origin, so
    // it forces circularity regardless of what the reference says.
    cSimFastqSequence::simulate_tiled(sequence,
                                      read_size,
                                      coverage,
                                      quality_model,
                                      options["output"],
                                      verbose);
  } else {
    options.addUsage("");
    options.addUsage("Unrecognized mode: " + mode);
    options.printUsage();
    return -1;
  }
  
  end_progress_line();
  cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
  return 0;
}


// Analyze biases in the coverage - must be done after a breseq run
int do_coverage_bias(int argc, char *argv[])
{
  // setup and parse configuration options:
  AnyOption options("Usage: breseq COVERAGE-BIAS [-b reference.bam -f reference.fasta -o alignment.html -n 200] region1 [region2 region3 ...]");
  options.addUsage("");
  options.addUsage("Display reads aligned to the specified region or regions.");
  options.addUsage("");
  options.addUsage("Allowed Options");
  options("help,h", "Display detailed help message", TAKES_NO_ARGUMENT);
  options("bam,b", "BAM database file of read alignments", "data/reference.bam").isInputFile();
  options("fasta,f", "FASTA file of reference sequences", "data/reference.fasta").isInputFile();
  options("read-length,l", "Length of read used to calculate %GC", 200);
  options("output,o", "Output file prefix", "coverage_bias").isOutputFile();
  options.processCommandArgs(argc, argv);
  
  if(options.count("help")) {
    options.printNormalUsage();
    return -1;
  }

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  //(re)load the reference sequences from our converted files
  //cReferenceSequences ref_seq_info;
  //ref_seq_info.LoadFiles(make_vector<string>(settings.reference_gff3_file_name));
    
  CoverageDistribution::analyze_coverage_bias(
        options["fasta"].c_str(),
        options["bam"].c_str(),
        options["output"],
        from_string<int32_t>(options["read-length"])
        );
  
  return 0;
}


int do_junction_polymorphism(int argc, char *argv[])
{
  AnyOption options("Usage: breseq JUNCTION-POLYMORPHISM -g input.gd [ -o output.gd ]");  
  options.addUsage("Counts the number of reads supporting a new junction versus supporting the reference junction.");
  options("genome-diff,g","Input Genome Diff file");  
  options("output,o","Output Genome Diff file", "output.gd");
  options("verbose,v","Verbose output", TAKES_NO_ARGUMENT);
  options.processCommandArgs(argc, argv);
  
  // Check options
  if ( !options.count("genome-diff") ) {
    options.printUsage();
    return -1;
  }

  ASSERT(false, "not implemented")
/* could re-implement with read length
  Settings settings;
  settings.verbose = options.count("verbose");
  cGenomeDiff gd(options["genome-diff"]);
  assign_junction_read_counts(settings, summary, gd);
  gd.write(options["output"]);
*/
  return 0;
}

int do_assemble_unmatched(int argc, char* argv[])
{
  AnyOption options("Usage: breseq ASSEMBLE-UNMATCHED-PAIRS [-o unmatched_assembly] reads1.fastq [reads2.fastq ...]");  
  options.addUsage("Assembles the unmatched reads from a breseq run given paired-end or mate-paired data.");
  options.addUsage("This command must be run from the main results directory of a breseq run (i.e., it must contain a data directory),");
  options.addUsage("You must provide the exact set of original fastq read files used in the breseq run. It is assumed that each set of two read files, in order, contain the first and second reads from pairs.");
  options.addUsage("Output is in directory: unmatched_assembly");
  options("output,o","Main directory containing output from the breseq run. A directory within this called unmatched_assembly will be created for the output of this command.", ".").isInputDirectory();
  options("verbose,v","Verbose output", TAKES_NO_ARGUMENT);
  options.addUsage("");
  options.addUsage("Example assembly commands:");
  options.addUsage("  velveth assemble_unmatched 51 -fastq -shortPaired assemble_unmatched/1.fastq assemble_unmatched/2.fastq");
  options.addUsage("  velvetg assemble_unmatched -exp_cov auto -cov_cutoff auto");

  options.processCommandArgs(argc, argv);

  // The trailing unnamed arguments are the input FASTQ files.
  options.setPositionalArgumentsRole(INPUT_FILE, "Input FASTQ file");

  // Fail fast on any missing input file or unwritable output path.
  if (!check_option_paths(options)) return -1;
  
  // Need empty setting object for trimming files.
  Summary summary;
  Settings settings(options["output"]);
  
  // Read the corresponding unmatched file and extract each pair from the original fastq files
  
  create_path(options["output"] + "/assemble_unmatched");
  string unmatched_paired_read_file_name_1 = options["output"] + "/assemble_unmatched/1.fastq";
  string unmatched_paired_read_file_name_2 = options["output"] + "/assemble_unmatched/2.fastq";
  
  cFastqFile unmatched_paired_read_file_1(unmatched_paired_read_file_name_1, fstream::out);
  cFastqFile unmatched_paired_read_file_2(unmatched_paired_read_file_name_2, fstream::out);
  
  cReadFileSets read_files;
  vector<string> read_file_names;
  for (int32_t i = 0; i < options.getArgc(); i++)
  {
    string read_file_name = options.getArgv(i);
    read_file_names.push_back(read_file_name);
  }
  read_files.Init(read_file_names, false);
  
  ASSERT(read_file_names.size() % 2 == 0, "Number of read files provided is not even.");
  
  vector<string> read_file_base_names = read_files.base_names();
  for(vector<string>::iterator it=read_file_base_names.begin(); it!=read_file_base_names.end(); it++)
  {
    string read_file_base_name_1 = *it;
    it++;
    string read_file_base_name_2 = *it;

    string read_file_name_1 = read_files.base_name_to_read_file_name(read_file_base_name_1);
    string read_file_name_2 = read_files.base_name_to_read_file_name(read_file_base_name_2);
    
    string unmatched_read_file_name_1 = settings.file_name(settings.unmapped_reads_fastq_file_name, "#", read_file_base_name_1);
    string unmatched_read_file_name_2 = settings.file_name(settings.unmapped_reads_fastq_file_name, "#", read_file_base_name_2);

    
    cFastqFile read_file_1(read_file_name_1, fstream::in);
    cFastqFile read_file_2(read_file_name_2, fstream::in);

    cFastqFile unmatched_read_file_1(unmatched_read_file_name_1, fstream::in);
    cFastqFile unmatched_read_file_2(unmatched_read_file_name_2, fstream::in);
    
    cFastqSequence on_seq_1, on_seq_2, um_on_seq_1, um_on_seq_2;
    
    // Figure out format (but just check one of the files to do this)
    uint64_t num_original_reads;
    uint64_t num_original_bases;
    uint32_t read_length_min;
    uint32_t read_length_max;
    uint8_t min_quality_score;
    uint8_t max_quality_score;
    string quality_format = cFastqQualityConverter::predict_fastq_file_format(read_file_name_1, num_original_reads, num_original_bases, read_length_min, read_length_max, min_quality_score, max_quality_score);
    
    cFastqQualityConverter fqc(quality_format, "SANGER");
    cFastqQualityConverter unmatched_fqc("SANGER", "SANGER");

    bool rf_1_ok = read_file_1.read_sequence(on_seq_1, fqc);
    bool rf_2_ok = read_file_2.read_sequence(on_seq_2, fqc);
    bool um_rf_1_ok = unmatched_read_file_1.read_sequence(um_on_seq_1, unmatched_fqc);
    bool um_rf_2_ok = unmatched_read_file_2.read_sequence(um_on_seq_2, unmatched_fqc);

    while (um_rf_1_ok || um_rf_2_ok) {
      
      // if we found the sequence in the original read file
      if (um_rf_1_ok && rf_1_ok && on_seq_1.identical(um_on_seq_1) ) {
        
        // write out both current normal seqs
        unmatched_paired_read_file_1.write_sequence(on_seq_1);
        unmatched_paired_read_file_2.write_sequence(on_seq_2);
        
        // advance 
        um_rf_1_ok = unmatched_read_file_1.read_sequence(um_on_seq_1, unmatched_fqc);
        if (um_rf_2_ok && rf_2_ok && on_seq_2.identical(um_on_seq_2))
          um_rf_2_ok = unmatched_read_file_2.read_sequence(um_on_seq_2, unmatched_fqc);
        rf_1_ok = read_file_1.read_sequence(on_seq_1, fqc);
        rf_2_ok = read_file_2.read_sequence(on_seq_2, fqc);
      }
      else if (um_rf_2_ok && rf_2_ok && on_seq_2.identical(um_on_seq_2) ) {
        // write out both current normal seqs
        unmatched_paired_read_file_1.write_sequence(on_seq_1);
        unmatched_paired_read_file_2.write_sequence(on_seq_2);
        
        // advance (we know 1 didn't match)
        um_rf_2_ok = unmatched_read_file_2.read_sequence(um_on_seq_2, unmatched_fqc);
        rf_1_ok = read_file_1.read_sequence(on_seq_1, fqc);
        rf_2_ok = read_file_2.read_sequence(on_seq_2, fqc);
      }
      else {
        // advance the matched reads
        rf_1_ok = read_file_1.read_sequence(on_seq_1, fqc);
        rf_2_ok = read_file_2.read_sequence(on_seq_2, fqc);
      }
    }
  }
  
  return 0;
}

// Registers the files bowtie2-build writes for index_base -- <index_base>.{1,2,3,4,rev.1,rev.2}.bt2,
// or .bt2l for a large index -- for deletion at done_key, and nothing else.
//
// Not "<index_base>*". The index shares its directory with the per-read-file alignments, which are
// named <read file base name>.stage1.bam, .reference.bam or .candidate_junction.bam, so that glob
// also matched every alignment of a read file whose name begins "reference" (02_reference_alignment)
// or "candidate_junction" (04_candidate_junction_alignment). Stage 02's done step then deleted the
// reads' stage1.bam before preprocessing could read it, and the run died with "Could not open bam
// file". No read-file output ends in .bt2 or .bt2l.
static void track_bowtie2_index_files(Settings& settings, const string& done_key, const string& index_base)
{
  settings.track_intermediate_file(done_key, index_base + ".*.bt2");
  settings.track_intermediate_file(done_key, index_base + ".*.bt2l");
}

int breseq_default_action(int argc, char* argv[])
{
	///
	/// Get options from the command line
	///
  Summary summary;
	Settings settings(argc, argv);
	settings.check_installed();

  // --dry-run: the Settings constructor has already validated every option value and every
  // file/folder argument (exiting nonzero if anything was wrong), and check_installed() has
  // confirmed the required executables. Nothing is left to check and nothing has been created,
  // so report success and stop.
  //
  // Deliberately placed BEFORE the output.done short-circuit below: asked to validate a command
  // line, breseq should validate it, not notice that some previous run already finished here.
  if (settings.dry_run) {
    cerr << endl << color_green("+++   DRY RUN PASSED -- options and paths are valid, no work performed") << endl;
    return 0;
  }

  // If the pipeline has already completed successfully, don't redo any work
  // (the numbered intermediate stage directories may have already been removed).
  if (file_exists(settings.output_done_file_name.c_str())) {
    cerr << "+++   ALREADY COMPLETE   Output" << endl;
    cerr << "+++   SUCCESSFULLY COMPLETED" << endl;
    return 0;
  }

  //Quick check that any provided header GD file is valid
  cGenomeDiff header_gd;
  if (settings.header_genome_diff_file_name.size() > 0) {
    header_gd.read(settings.header_genome_diff_file_name);
  }
  
	//
	// 01_sequence_conversion 
  // * Convert the input reference into FASTA for alignment and GFF3 for reloading features
  // * Rename reads in the input FASTQ and change quality scores to Sanger
	//
	create_path(settings.sequence_conversion_path);
  create_path(settings.data_path);

  cReferenceSequences ref_seq_info;

  // Two things need only the converted reference, which is written before the reads are read, and
  // so are started then and run while the reads are converted: the bowtie2 index (collected at the
  // start of the alignment stage, which may be some time after this one ends for a large genome),
  // and the faidx index and trims (collected at the end of this stage).
  //
  // The index build is started only by the run that converts the reference. A restarted run finds
  // the future empty and builds the index in the alignment stage as before, over whatever an
  // interrupted build left behind.
  future<void> reference_index_build;
  const string reference_index_build_command = "bowtie2-build -q " + double_quote(settings.reference_fasta_file_name) + " " + double_quote(settings.reference_hash_file_name);

	if (settings.do_step(settings.sequence_conversion_done_file_name, "Read and reference sequence file input"))
	{
		SequenceConversionSummary s;
    cReferenceSequences conv_ref_seq_info;
    
    // Load all of the reference sequences and convert to FASTA and GFF3
    conv_ref_seq_info.LoadFiles(
                                settings.all_reference_file_names,
                                settings.genbank_field_for_seq_id
                                );

    // Per-sequence output files are named after the seq id, so refuse one that would push a file
    // name past the filesystem limit here rather than fail stages later on "Could not open file".
    for (cReferenceSequences::const_iterator it = conv_ref_seq_info.begin(); it != conv_ref_seq_info.end(); it++) {
      if (it->m_seq_id.size() > cReferenceSequences::kMaxSeqIdLength) {
        ERROR("Reference seq id is " + to_string(it->m_seq_id.size()) + " characters long, more than the maximum of "
              + to_string(cReferenceSequences::kMaxSeqIdLength) + ":\n  " + it->m_seq_id.substr(0, 60) + "...\n"
              + "breseq names some output files after each seq id, and file names are limited in length.\n"
              + "Shorten this sequence's FASTA header (or GenBank LOCUS/ACCESSION/VERSION name), or choose "
              + "another GenBank field with --genbank-field-for-seq-id.");
      }
    }

    // --apply-check: the reads are analyzed against the reference with these mutations applied.
    // The applied copy tracks where each of its bases came from, and that map is what the Output
    // stage uses to report original coordinates next to every position.
    if (settings.apply_check_genome_diff_file_name != "") {
      cerr << "  APPLYING MUTATIONS::" << settings.apply_check_genome_diff_file_name << endl;
      cGenomeDiff apply_gd(settings.apply_check_genome_diff_file_name);
      apply_gd.valid_with_reference_sequences(conv_ref_seq_info);
      cReferenceSequences applied_ref_seq_info = cReferenceSequences::deep_copy(conv_ref_seq_info);
      // deep_copy leaves the file provenance behind on purpose (see it); the GFF3 written below
      // must still say which input file each sequence came from, since init_reference_sets() reads
      // that back to tell contig and junction-only references apart.
      for (size_t i = 0; i < conv_ref_seq_info.size(); i++) {
        applied_ref_seq_info[i].m_file_name = conv_ref_seq_info[i].m_file_name;
        applied_ref_seq_info[i].m_file_format = conv_ref_seq_info[i].m_file_format;
        applied_ref_seq_info[i].m_is_contig = conv_ref_seq_info[i].m_is_contig;
      }
      applied_ref_seq_info.start_original_coordinate_tracking();
      uint64_t original_length = conv_ref_seq_info.get_total_length();
      apply_gd.apply_to_sequences(conv_ref_seq_info, applied_ref_seq_info, settings.verbose);
      applied_ref_seq_info.write_original_coordinates(settings.original_coordinates_file_name);
      // apply_to_sequences skips (and warns about) polymorphic mutations, so count what it applied
      diff_entry_list_t applied_mutation_list = apply_gd.mutation_list();
      size_t num_applied = 0;
      for (diff_entry_list_t::iterator it = applied_mutation_list.begin(); it != applied_mutation_list.end(); it++) {
        if (!(*it)->entry_exists(FREQUENCY) || (from_string<double>((**it)[FREQUENCY]) == 1.0)) num_applied++;
      }
      cerr << "    Applied " << num_applied << " mutations. Reference length "
           << original_length << " -> " << applied_ref_seq_info.get_total_length() << " bases." << endl;
      conv_ref_seq_info = applied_ref_seq_info;
    }

    conv_ref_seq_info.WriteFASTA(settings.reference_fasta_file_name);
    conv_ref_seq_info.WriteGFF(settings.reference_gff3_file_name);
    s.total_reference_sequence_length = conv_ref_seq_info.get_total_length();

    if (!settings.aligned_sam_mode && !file_exists(settings.reference_alignment_done_file_name.c_str())) {
      create_path(settings.reference_alignment_path);
      reference_index_build = async(launch::async, [&reference_index_build_command]() {
        SYSTEM(reference_index_build_command);
      });
    }
    future<void> reference_faidx_and_trims = async(launch::async, [&settings]() {
      samtools_faidx(settings.reference_fasta_file_name);
      calculate_trims(settings.reference_fasta_file_name, settings.reference_trim_file_name);
    });
    
    // Do a quick load of the user evidence file to detect formatting errors.
    if (settings.user_evidence_genome_diff_file_name != "") {
      cGenomeDiff gd(settings.user_evidence_genome_diff_file_name);
      gd.valid_with_reference_sequences(conv_ref_seq_info, false);
    }
    
    // Score given to every base of a read file whose bases all have one score (0 = never; see fastq.h)
    const uint32_t constant_base_quality_replacement = settings.detect_constant_base_quality ? settings.constant_base_quality_replacement : 0;
    s.constant_base_quality_replacement = constant_base_quality_replacement;

    // No conversion if already is sam mode
    if (!settings.aligned_sam_mode) {

      // Print detected read file sets.
      for (const auto& rfs : settings.read_file_sets) {
        if (rfs.is_paired()) {
          cerr << "  READ FILE SET::PAIRED::" << rfs.m_base_name << endl;
          cerr << "    R1::" << rfs.m_files[0].m_base_name << endl;
          cerr << "    R2::" << rfs.m_files[1].m_base_name << endl;
        } else {
          cerr << "  READ FILE SET::UNPAIRED::" << rfs.m_base_name << endl;
        }
      }

      //Check the FASTQ format and collect some information about the input read files at the same time
      uint32_t overall_read_length_min = UNDEFINED_UINT32;
      uint32_t overall_read_length_max = UNDEFINED_UINT32;
      uint32_t overall_max_qual = 0;

      s.num_reads = 0;
      s.num_bases = 0;


      // --limit-fold-coverage keeps reads (or read pairs) at even intervals through every file,
      // at one fraction: the bases wanted divided by the bases there are. The reads analyzed are
      // then spread through all of the input, in whatever order it is, where taking them from the
      // start covered only the start of the genome for reads deposited sorted by reference
      // position. The total is estimated from the start of each file, so that the reads are chosen
      // as they are converted and the input is not read twice; the coverage achieved is approximate.
      double read_keep_fraction = 1.0;
      if (settings.read_file_coverage_fold_limit) {
        const double read_file_base_limit = settings.read_file_coverage_fold_limit * static_cast<double>(conv_ref_seq_info.get_total_length());
        uint64_t estimated_total_bases = 0;
        for (const auto& rfs : settings.read_file_sets) {
          for (const auto& rf : rfs.m_files) {
            estimated_total_bases += estimate_fastq_file_bases(settings.base_name_to_read_file_name(rf.m_base_name));
          }
        }
        if (static_cast<double>(estimated_total_bases) > read_file_base_limit) {
          read_keep_fraction = read_file_base_limit / static_cast<double>(estimated_total_bases);
        }
        cerr << "  COVERAGE LIMIT::" << settings.read_file_coverage_fold_limit << "-fold" << endl;
        cerr << "    Estimated bases in read files: " << estimated_total_bases
             << " (" << formatted_double(static_cast<double>(estimated_total_bases) / static_cast<double>(conv_ref_seq_info.get_total_length()), 1).to_string() << "-fold)" << endl;
        if (read_keep_fraction < 1.0) {
          cerr << "    Keeping this fraction of reads, evenly spaced through each file: " << formatted_double(read_keep_fraction, 4).to_string() << endl;
        } else {
          cerr << "    Keeping all reads" << endl;
        }
      }

      // Iterate over read file sets (not flat files) so that a pair is never split.
      uint32_t flat_file_counter = 0;  // monotonically increasing per-file index for read naming
      for (const auto& rfs : settings.read_file_sets)
      {
        if (rfs.is_paired()) {
          const cReadFile& rf_r1 = rfs.m_files[0];
          const cReadFile& rf_r2 = rfs.m_files[1];

          string r1_fastq = settings.base_name_to_read_file_name(rf_r1.m_base_name);
          string r2_fastq = settings.base_name_to_read_file_name(rf_r2.m_base_name);
          string r1_conv = settings.file_name(settings.converted_fastq_file_name, "#", rf_r1.m_base_name);
          string r2_conv = settings.file_name(settings.converted_fastq_file_name, "#", rf_r2.m_base_name);

          pair<AnalyzeFastqSummary, AnalyzeFastqSummary> paired_result = normalize_fastq_paired(
              r1_fastq, r1_conv,
              r2_fastq, r2_conv,
              flat_file_counter + 1,
              flat_file_counter + 2,
              settings.quality_score_trim,
              settings.filter_reads,
              read_keep_fraction,
              settings.read_file_read_length_min,
              settings.read_file_max_same_base_fraction,
              settings.read_file_max_N_fraction,
              settings.read_file_long_read_trigger_length,
              settings.read_file_long_read_split_length,
              settings.read_file_long_read_distribute_remainder,
              constant_base_quality_replacement,
              settings.trim_mate_pair_junction_adapters,
              settings.num_processors
          );
          AnalyzeFastqSummary& s_r1 = paired_result.first;
          AnalyzeFastqSummary& s_r2 = paired_result.second;
          // Init() gave both mates the same specified type, if either had one
          resolve_read_type(r1_fastq, rf_r1.m_read_type, s_r1.read_type, s_r1.read_type_source);
          s_r2.read_type = s_r1.read_type;
          s_r2.read_type_source = s_r1.read_type_source;
          s.read_file_types[rf_r1.m_base_name] = s_r1.read_type;
          s.read_file_types[rf_r2.m_base_name] = s_r2.read_type;
          s.read_file_type_sources[rf_r1.m_base_name] = s_r1.read_type_source;
          s.read_file_type_sources[rf_r2.m_base_name] = s_r2.read_type_source;
          settings.track_intermediate_file(settings.alignment_correction_done_file_name, r1_conv);
          settings.track_intermediate_file(settings.alignment_correction_done_file_name, r2_conv);

          for (const auto& s_rf : {s_r1, s_r2}) {
            if ((overall_read_length_min == UNDEFINED_UINT32) || (s_rf.read_length_min < overall_read_length_min))
              overall_read_length_min = s_rf.read_length_min;
            if ((overall_read_length_max == UNDEFINED_UINT32) || (s_rf.read_length_max > overall_read_length_max))
              overall_read_length_max = s_rf.read_length_max;
            if ((overall_max_qual == UNDEFINED_UINT32) || (s_rf.max_quality_score > overall_max_qual))
              overall_max_qual = s_rf.max_quality_score;
            s.num_reads += s_rf.num_reads;
            s.num_original_reads += s_rf.num_original_reads;
            s.num_bases += s_rf.num_bases;
            s.num_original_bases += s_rf.num_original_bases;
          }
          s.reads[rf_r1.m_base_name] = s_r1;
          s.reads[rf_r2.m_base_name] = s_r2;
          if (s_r1.replaced_constant_base_quality >= 0) s.constant_base_quality_files[rf_r1.m_base_name] = s_r1.replaced_constant_base_quality;
          if (s_r2.replaced_constant_base_quality >= 0) s.constant_base_quality_files[rf_r2.m_base_name] = s_r2.replaced_constant_base_quality;

          flat_file_counter += 2;

        } else {
          const cReadFile& rf = rfs.m_files[0];
          string base_name = rf.m_base_name;

          cerr << "  READ FILE::" << base_name << endl;

          string fastq_file_name = settings.base_name_to_read_file_name(base_name);
          string convert_file_name = settings.file_name(settings.converted_fastq_file_name, "#", base_name);

          // Synthetic pairs from long reads: an unpaired file may also produce two mate files, which
          // take the two file indices after its own. Those indices are reserved only when the file
          // actually produced pairs (below), so that a run with no long reads names its reads exactly
          // as it would with --long-read-pair-distance 0 -- bowtie2 seeds its tie-breaking from the
          // read name, so merely renumbering the reads of a short-read file changes its alignments.
          const bool make_long_read_pairs = (settings.read_file_long_read_pair_distance != 0);
          const string lp_base_names[2] = { base_name + ".LP1", base_name + ".LP2" };
          const string lp_convert_file_names[2] = {
            make_long_read_pairs ? settings.file_name(settings.converted_fastq_file_name, "#", lp_base_names[0]) : "",
            make_long_read_pairs ? settings.file_name(settings.converted_fastq_file_name, "#", lp_base_names[1]) : ""
          };
          AnalyzeFastqSummary s_lp[2];

          AnalyzeFastqSummary s_rf = normalize_fastq(fastq_file_name,
                                                       convert_file_name,
                                                       flat_file_counter + 1,
                                                       settings.quality_score_trim,
                                                       settings.filter_reads,
                                                       read_keep_fraction,
                                                       settings.read_file_read_length_min,
                                                       settings.read_file_max_same_base_fraction,
                                                       settings.read_file_max_N_fraction,
                                                       settings.read_file_long_read_trigger_length,
                                                       settings.read_file_long_read_split_length,
                                                       settings.read_file_long_read_distribute_remainder,
                                                       constant_base_quality_replacement,
                                                       settings.trim_mate_pair_junction_adapters,
                                                       settings.num_processors,
                                                       settings.read_file_long_read_pair_distance,
                                                       lp_convert_file_names[0],
                                                       lp_convert_file_names[1],
                                                       &s_lp[0],
                                                       &s_lp[1]
                                                       );
          settings.track_intermediate_file(settings.alignment_correction_done_file_name, convert_file_name);
          s_rf.read_name_file_index = flat_file_counter + 1;
          resolve_read_type(fastq_file_name, rf.m_read_type, s_rf.read_type, s_rf.read_type_source);
          s.read_file_types[base_name] = s_rf.read_type;
          s.read_file_type_sources[base_name] = s_rf.read_type_source;

          if (make_long_read_pairs) {
            for (uint32_t m = 0; m < 2; m++) {
              s_lp[m].read_type = s_rf.read_type;
              s_lp[m].read_type_source = s_rf.read_type_source;
              settings.track_intermediate_file(settings.alignment_correction_done_file_name, lp_convert_file_names[m]);
              s_lp[m].long_read_pair_source = base_name;
              s_lp[m].long_read_pair_mate = m + 1;
              s_lp[m].read_name_file_index = flat_file_counter + 2 + m;

              // A file with no long reads makes no pairs: leave no trace of its empty mate files
              if (s_lp[m].num_reads == 0) continue;
              if ((overall_read_length_min == UNDEFINED_UINT32) || (s_lp[m].read_length_min < overall_read_length_min))
                overall_read_length_min = s_lp[m].read_length_min;
              if ((overall_read_length_max == UNDEFINED_UINT32) || (s_lp[m].read_length_max > overall_read_length_max))
                overall_read_length_max = s_lp[m].read_length_max;
              s.num_reads += s_lp[m].num_reads;
              s.num_bases += s_lp[m].num_bases;
              s.reads[lp_base_names[m]] = s_lp[m];
              s.read_file_types[lp_base_names[m]] = s_lp[m].read_type;
              s.read_file_type_sources[lp_base_names[m]] = s_lp[m].read_type_source;
              if (s_lp[m].replaced_constant_base_quality >= 0) s.constant_base_quality_files[lp_base_names[m]] = s_lp[m].replaced_constant_base_quality;
            }
            if ((s_lp[0].num_reads != 0) && (s_lp[1].num_reads != 0)) flat_file_counter += 2;
          }

          if ((overall_read_length_min == UNDEFINED_UINT32) || (s_rf.read_length_min < overall_read_length_min))
            overall_read_length_min = s_rf.read_length_min;
          if ((overall_read_length_max == UNDEFINED_UINT32) || (s_rf.read_length_max > overall_read_length_max))
            overall_read_length_max = s_rf.read_length_max;
          if ((overall_max_qual == UNDEFINED_UINT32) || (s_rf.max_quality_score > overall_max_qual))
            overall_max_qual = s_rf.max_quality_score;
          s.num_reads += s_rf.num_reads;
          s.num_original_reads += s_rf.num_original_reads;
          s.num_bases += s_rf.num_bases;
          s.num_original_bases += s_rf.num_original_bases;

          s.reads[base_name] = s_rf;
          if (s_rf.replaced_constant_base_quality >= 0) s.constant_base_quality_files[base_name] = s_rf.replaced_constant_base_quality;
          flat_file_counter++;
        }

      }
      
      s.read_length_avg = static_cast<double>(s.num_bases) / static_cast<double>(s.num_reads);
      s.read_length_min = overall_read_length_min;
      s.read_length_max = overall_read_length_max;
      s.max_qual = overall_max_qual;
      summary.sequence_conversion = s;
      
      // Print totals
      uint32_t width_for_reads = to_string(s.num_original_reads).size();
      uint32_t width_for_bases = to_string(s.num_original_bases).size();
      
      cerr << "  ::TOTAL::" << endl;
      cerr << "    Original reads: " << setw(width_for_reads) << s.num_original_reads << " bases: " << setw(width_for_bases) << s.num_original_bases << endl;
      cerr << "    Analyzed reads: " << setw(width_for_reads) << s.num_reads << " bases: " << setw(width_for_bases) << s.num_bases << endl;
      
    } else {
      for (const auto& rf : settings.read_file_sets.flat_files()) {
        string sam_file_name = settings.base_name_to_read_file_name(rf.m_base_name);
        cerr << "  READ FILE::" << rf.m_base_name << endl;

        string read_type, read_type_source;
        sam_file_detect_read_type(sam_file_name, read_type, read_type_source);
        resolve_read_type(sam_file_name, rf.m_read_type, read_type, read_type_source);
        summary.sequence_conversion.read_file_types[rf.m_base_name] = read_type;
        summary.sequence_conversion.read_file_type_sources[rf.m_base_name] = read_type_source;

        // The SAM records are copied as they are when they are loaded (stage 05, load_sam_only_alignments),
        // and the scores are replaced there. Whether to replace them is decided here, for the whole file,
        // so that it is settled before any record is written.
        if (constant_base_quality_replacement) {
          uint8_t constant_quality = 0;
          cerr << "    Checking base quality scores..." << endl;
          if (sam_file_constant_base_quality(sam_file_name, constant_quality)) {
            summary.sequence_conversion.constant_base_quality_files[rf.m_base_name] = constant_quality;
            warn_constant_base_quality(sam_file_name, constant_quality, constant_base_quality_replacement);
          }
        }
      }
      summary.sequence_conversion.constant_base_quality_replacement = constant_base_quality_replacement;
    }

    // -x was written for fast-basecalled nanopore reads, and nothing turns it on for them
    if (!settings.nanopore_fast) {
      vector<string> nanopore_fast_files;
      for (const auto& rt : summary.sequence_conversion.read_file_types) {
        if ((rt.second != kReadTypeNanopore) && (rt.second != kReadTypeNanoporeFast)) continue;
        // not the synthetic mate files cut from a file that is already listed
        map<string, AnalyzeFastqSummary>::const_iterator reads_it = summary.sequence_conversion.reads.find(rt.first);
        if ((reads_it != summary.sequence_conversion.reads.end()) && (reads_it->second.long_read_pair_mate != 0)) continue;
        nanopore_fast_files.push_back(rt.first);
      }
      if (!nanopore_fast_files.empty()) {
        cerr << "  NOTE: These read files appear to be fast-basecalled nanopore reads: " << join(nanopore_fast_files, ", ") << endl;
        cerr << "        Consider the -x/--nanopore-fast option, which rejects the indels in homopolymers" << endl;
        cerr << "        that are common errors in such reads. It is not applied automatically." << endl;
      }
    }
      
		// the SAM faidx and the trim files, started above
    reference_faidx_and_trims.get();
    settings.track_intermediate_file(settings.output_done_file_name, settings.sequence_conversion_path + "/*.trims");

		// store summary information
		summary.sequence_conversion.store(settings.sequence_conversion_summary_file_name);
		settings.done_step(settings.sequence_conversion_done_file_name);
	}

	summary.sequence_conversion.retrieve(settings.sequence_conversion_summary_file_name);
	ASSERT(summary.sequence_conversion.read_length_max != UNDEFINED_UINT32, "Can't retrieve max read length from file: " + settings.sequence_conversion_summary_file_name);

  // (re)load the reference sequences from our converted files
  // we must be sure to associate them with their original file names
  // so that contig and junction-only references are correctly flagged
  ref_seq_info.LoadFiles(
                         make_vector<string>(settings.reference_gff3_file_name),
                         settings.genbank_field_for_seq_id
                         );
  ref_seq_info.use_original_file_names();
  
  // update the normal versus junction-only lists
  // - must be done after reading from our own GFF3 file
  settings.init_reference_sets(ref_seq_info);
  
  // Calculate the total reference sequence length
  summary.sequence_conversion.total_reference_sequence_length = ref_seq_info.get_total_length();
  
  
  // Reload certain information into settings from summary to make re-entrant

  // --> read types, detected or specified, for both kinds of input. Done before the sets are
  //     rebuilt below so that the synthetic long-read mate files copy their source file's type.
  for (const auto& rt : summary.sequence_conversion.read_file_types) {
    map<string, string>::const_iterator source_it = summary.sequence_conversion.read_file_type_sources.find(rt.first);
    settings.read_file_sets.set_read_type(rt.first, rt.second,
                                          (source_it != summary.sequence_conversion.read_file_type_sources.end()) ? source_it->second : "");
  }

  // Aligned SAM mode knows nothing of read limits, so unused.
  
  if (!settings.aligned_sam_mode) {
    map<string, bool> read_files_surviving_conversion;
    
    // --> converted names
    for (map<string, AnalyzeFastqSummary>::iterator it = summary.sequence_conversion.reads.begin(); it != summary.sequence_conversion.reads.end(); it++)
    {
      string base_name = it->first;
      read_files_surviving_conversion[base_name] = (it->second.num_reads != 0);

      if (it->second.converted_fastq_name.size() > 0) {
        settings.read_file_sets.read_file_to_converted_fastq_file_name_map[base_name] = it->second.converted_fastq_name;
      }
    }

    // --> remove any read files that were not used due to coverage limits; rebuild sets
    cReadFileSets surviving_sets;
    surviving_sets.read_file_to_fastq_file_name_map = settings.read_file_sets.read_file_to_fastq_file_name_map;
    surviving_sets.read_file_to_converted_fastq_file_name_map = settings.read_file_sets.read_file_to_converted_fastq_file_name_map;
    for (auto& rfs : settings.read_file_sets) {
      cReadFileSet new_rfs;
      new_rfs.m_base_name = rfs.m_base_name;
      for (auto& rf : rfs.m_files) {
        if (read_files_surviving_conversion.count(rf.base_name())) {
          new_rfs.m_files.push_back(rf);
        } else {
          surviving_sets.read_file_to_fastq_file_name_map.erase(rf.base_name());
          surviving_sets.read_file_to_converted_fastq_file_name_map.erase(rf.base_name());
        }
      }
      if (!new_rfs.m_files.empty()) {
        if (new_rfs.m_files.size() == 1 && rfs.is_paired())
          new_rfs.m_base_name = new_rfs.m_files[0].m_base_name;
        surviving_sets.push_back(new_rfs);
      }

      // EXPERIMENTAL synthetic pairs from long reads: an unpaired long-read file that produced mate
      // files gains a PAIRED set holding them, right after its own (now leftovers-only) set. This
      // is driven entirely by the stored summary, so it is identical on a restart.
      if (!rfs.is_paired()) {
        const string source_base_name = rfs.m_files[0].base_name();
        cReadFileSet lp_rfs;
        lp_rfs.m_base_name = source_base_name + ".LPX";
        for (uint32_t mate = 1; mate <= 2; mate++) {
          const string lp_base_name = source_base_name + ".LP" + to_string(mate);
          map<string, AnalyzeFastqSummary>::iterator lp_it = summary.sequence_conversion.reads.find(lp_base_name);
          if ( (lp_it == summary.sequence_conversion.reads.end()) || (lp_it->second.num_reads == 0)
              || (lp_it->second.long_read_pair_source != source_base_name) || (lp_it->second.long_read_pair_mate != mate) )
            break;
          cReadFile lp_rf = rfs.m_files[0];   // same original file and error group as its source
          lp_rf.m_base_name = lp_base_name;
          lp_rf.m_converted_file_name = lp_it->second.converted_fastq_name;
          // m_id + 1 is how DP/MP rebuild a mate's read name, so it must be this file's prefix
          lp_rf.m_id = lp_it->second.read_name_file_index - 1;
          lp_rfs.m_files.push_back(lp_rf);
          surviving_sets.read_file_to_fastq_file_name_map[lp_base_name] = lp_rf.m_original_file_name;
        }
        if (lp_rfs.m_files.size() == 2) {
          lp_rfs.m_long_read_pairs = true;
          surviving_sets.push_back(lp_rfs);
        }
      }
    }
    settings.read_file_sets = surviving_sets;
  }

	//
  // 02_reference_alignment
	// * Match all reads against the reference genome
	//

	if (
      settings.do_step(settings.reference_alignment_done_file_name, "Read alignment to reference genome")
      && !settings.aligned_sam_mode
      )
	{
		create_path(settings.reference_alignment_path);

    
    /////////////////////////
    // BUILD MAPPING INDEX //
    /////////////////////////
    
    string reference_hash_file_name = settings.reference_hash_file_name;
    string reference_fasta_file_name = settings.reference_fasta_file_name;
    string command;
    if (reference_index_build.valid())
      reference_index_build.get();    // started while the reads were being converted
    else
      SYSTEM(reference_index_build_command);
    track_bowtie2_index_files(settings, settings.reference_alignment_done_file_name, settings.reference_hash_file_name);

    ////// For each read file set (paired or unpaired)
    bool do_2_stage_alignment = settings.bowtie2_stage2.size() != 0;

    // Every read file is aligned independently in single-end mode, whether or not it belongs
    // to a detected paired set (settings.read_file_sets / rfs.is_paired() is only used for
    // reporting and paired-aware FASTQ normalization, not for bowtie2 alignment mode).
    for (const auto& rfs : settings.read_file_sets)
    {
      for (const auto& read_file : rfs.m_files)
      {

        ///////////////////////////////////////////////////////
        // STAGE 1 ALIGNMENT — UNPAIRED                      //
        ///////////////////////////////////////////////////////

        string base_read_file_name = read_file.base_name();
        string reference_sam_file_name = settings.file_name(settings.reference_sam_file_name, "#", base_read_file_name);

        { // local vars

          string read_fastq_file = settings.base_name_to_read_file_name(base_read_file_name);

          string stage1_reference_sam_file_name = settings.file_name(settings.stage1_reference_sam_file_name, "#", base_read_file_name);
          string stage1_unmapped_reads_fastq_file_name = settings.file_name(settings.stage1_unmapped_reads_fastq_file_name, "#", base_read_file_name);

          uint32_t bowtie2_seed_substring_size_stringent = trunc(summary.sequence_conversion.reads[base_read_file_name].read_length_avg * 0.5);
          bowtie2_seed_substring_size_stringent = max<uint32_t>(9, bowtie2_seed_substring_size_stringent);
          bowtie2_seed_substring_size_stringent = min<uint32_t>(32, bowtie2_seed_substring_size_stringent);

          string bowtie2_base = "bowtie2 -t --no-unal -p " + s(settings.num_processors) + " -L " + to_string<uint32_t>(bowtie2_seed_substring_size_stringent) + " " + settings.bowtie2_stage1 + " --reorder -x " + double_quote(reference_hash_file_name) + " -U " + double_quote(read_fastq_file);
          string command;
          if (do_2_stage_alignment) {
            command = bowtie2_base + " --un " + double_quote(stage1_unmapped_reads_fastq_file_name) + " -S - | samtools view " + samtools_view_pipe_options(settings) + " -t " + double_quote(settings.reference_faidx_file_name) + " -o " + double_quote(stage1_reference_sam_file_name);
          } else {
            command = bowtie2_base + " -S - | samtools view " + samtools_view_pipe_options(settings) + " -t " + double_quote(settings.reference_faidx_file_name) + " -o " + double_quote(reference_sam_file_name);
          }
          SYSTEM(command, false, false, false);

          if (do_2_stage_alignment) {
            settings.track_intermediate_file(settings.preprocess_junction_done_file_name, stage1_unmapped_reads_fastq_file_name);
            settings.track_intermediate_file(settings.preprocess_junction_done_file_name, stage1_reference_sam_file_name);
          }
        }

        ///////////////////////////////////////////////////////
        // STAGE 2 ALIGNMENT — UNPAIRED                       //
        ///////////////////////////////////////////////////////

        if (do_2_stage_alignment) {

          { // local vars

            string read_fastq_file = settings.file_name(settings.stage1_unmapped_reads_fastq_file_name, "#", base_read_file_name);
            string stage2_reference_sam_file_name = settings.file_name(settings.stage2_reference_sam_file_name, "#", base_read_file_name);

            uint32_t bowtie2_seed_substring_size_relaxed = trunc(summary.sequence_conversion.reads[base_read_file_name].read_length_avg * 0.25);
            bowtie2_seed_substring_size_relaxed = max<uint32_t>(9, bowtie2_seed_substring_size_relaxed);
            bowtie2_seed_substring_size_relaxed = min<uint32_t>(32, bowtie2_seed_substring_size_relaxed);

            string command = "bowtie2 -t --no-unal -p " + s(settings.num_processors) + " -L " + to_string<uint32_t>(bowtie2_seed_substring_size_relaxed) + " " + settings.bowtie2_stage2 + " --reorder -x " + double_quote(reference_hash_file_name) + " -U " + double_quote(read_fastq_file) + " -S - | samtools view " + samtools_view_pipe_options(settings) + " -t " + double_quote(settings.reference_faidx_file_name) + " -o " + double_quote(stage2_reference_sam_file_name);
            SYSTEM(command, false, false, false);

            settings.track_intermediate_file(settings.preprocess_junction_done_file_name, stage2_reference_sam_file_name);
          }
        } // end do_stage_2_alignment

      } // end for each file in the read file set

    } // end for each read file set

		settings.done_step(settings.reference_alignment_done_file_name);
	}

  // Needed even when skipping junction prediction: done_step() below writes
  // its done-file marker inside this directory regardless.
  create_path(settings.candidate_junction_path);

  if ( !settings.aligned_sam_mode &&
      settings.do_step(settings.preprocess_junction_done_file_name, settings.predict_new_junctions ? "Preprocessing alignments: merging files and finding alignments for candidate junction identification" : "Preprocessing alignments: merging files"))
  {
    /////////////////////////////////////////////
    // MERGE SAM FILES AND PREPROCESS ALIGNMENTS //
    /////////////////////////////////////////////

    // For each read file, merges the stage1/stage2 alignment BAMs (if two-stage
    // alignment was used) into reference_sam_file_name. If new junction prediction
    // is enabled, this is done in the same pass as preprocessing for candidate
    // junction identification (writing preprocess_junction_best_sam_file_name and
    // preprocess_junction_split_sam_file_name).
    PreprocessAlignments::merge_sort_and_preprocess_alignments(settings, summary, ref_seq_info);
    settings.done_step(settings.preprocess_junction_done_file_name);
  }

  // Tested before do_step() so that a run with no paired reads prints no banner for a step that
  // would have had nothing to fit.
  if ( !settings.aligned_sam_mode && settings.have_paired_reads() &&
      settings.do_step(settings.paired_mapping_distance_done_file_name, "Fitting paired-end mapping distance distributions"))
  {
    ////////////////////////////////////////////////
    // FIT PAIRED-END MAPPING DISTANCE DISTRIBUTIONS //
    ////////////////////////////////////////////////

    create_path(settings.evidence_path); // need output for plots

    // For each paired read file set, fits a censored negative binomial to the majority-orientation
    // distance histogram written by merge_sort_and_preprocess_alignments above, and draws a
    // diagnostic plot (analogous to the unique-coverage distribution fit/plot).
    PairedMappingDistanceDistribution::fit_paired_mapping_distance_distributions(settings, summary);
    summary.preliminary_paired_mapping_distance_distribution.store(settings.paired_mapping_distance_summary_file_name);
    settings.done_step(settings.paired_mapping_distance_done_file_name);
  }
  // Guarded because JSONStorable::retrieve asserts on a missing file, and the step above does not
  // run -- so never writes this one -- when there are no paired reads.
  if (!settings.aligned_sam_mode && file_exists(settings.paired_mapping_distance_summary_file_name.c_str()))
    summary.preliminary_paired_mapping_distance_distribution.retrieve(settings.paired_mapping_distance_summary_file_name);

  //
  // Only do steps 03 and 04 if we are performing new junction prediction
  //
  
  if ( settings.predict_new_junctions )
  {
  
  //
	// 03_candidate_junctions
	// * Identify candidate junctions from split read alignments
	//

		create_path(settings.candidate_junction_path);
    
    if (settings.do_step(settings.coverage_junction_done_file_name, "Preliminary analysis of coverage distribution"))
    {
      string preprocess_junction_best_sam_file_name = settings.preprocess_junction_best_sam_file_name;
      string coverage_junction_best_bam_file_name = settings.coverage_junction_best_bam_file_name;

      samtools_sort(preprocess_junction_best_sam_file_name, coverage_junction_best_bam_file_name, settings.num_processors);

      samtools_index(coverage_junction_best_bam_file_name);

      settings.track_intermediate_file(settings.coverage_junction_done_file_name, preprocess_junction_best_sam_file_name);

      // Count errors
      string reference_fasta_file_name = settings.reference_fasta_file_name;
      string reference_bam_file_name = settings.coverage_junction_best_bam_file_name;

      error_count(
        settings,
        summary,
        reference_bam_file_name,
        reference_fasta_file_name,
        settings.candidate_junction_path,
        settings.read_file_names,
        true, // coverage
        false, // errors
        true, //preprocess
        settings.base_quality_cutoff,
        "" //covariates
      );
      settings.track_intermediate_file(settings.coverage_junction_done_file_name, reference_bam_file_name);
      settings.track_intermediate_file(settings.coverage_junction_done_file_name, reference_bam_file_name + ".bai");



      // NOTE: step_key is alignment_correction_done_file_name (the resolve stage), NOT
      // coverage_junction_done_file_name. resolve_alignments() is now the last consumer of the
      // preprocess unique-coverage histogram tab: PosHashProbabilityTable reads it to build the
      // empirical coverage null for the JC pos_hash (skew) p-value. Keying the tab (and its plot) to
      // the resolve done-file keeps it alive past this stage's cleanup (done_step below) and deletes
      // it right after resolve completes.
      CoverageDistribution::analyze_unique_coverage_distributions(settings,
                                                                  summary,
                                                                  ref_seq_info,
                                                                  settings.coverage_junction_plot_file_name,
                                                                  settings.coverage_junction_distribution_file_name,
                                                                  settings.alignment_correction_done_file_name
                                                                  );

      // Note that storing from unique_coverage and reloading in preprocess_coverage is by design
      summary.unique_coverage.store(settings.coverage_junction_summary_file_name);
      summary.preprocess_error_count.store(settings.coverage_junction_error_count_summary_file_name);
      settings.done_step(settings.coverage_junction_done_file_name);
    }
    summary.preprocess_coverage.retrieve(settings.coverage_junction_summary_file_name);
    summary.preprocess_error_count.retrieve(settings.coverage_junction_error_count_summary_file_name);
    
		string candidate_junction_summary_file_name = settings.candidate_junction_summary_file_name;
		if (settings.do_step(settings.candidate_junction_done_file_name, "Identifying junction candidates"))
		{
      CandidateJunctions::identify_candidate_junctions(settings, summary, ref_seq_info);
      
      if (!file_empty(settings.candidate_junction_fasta_file_name.c_str())) {
        samtools_faidx(settings.candidate_junction_fasta_file_name);
        calculate_trims(settings.candidate_junction_fasta_file_name, settings.candidate_junction_trim_file_name);
      }

      settings.track_intermediate_file(settings.output_done_file_name, settings.candidate_junction_fasta_file_name);
      settings.track_intermediate_file(settings.output_done_file_name, settings.candidate_junction_fasta_file_name + ".fai");
      settings.track_intermediate_file(settings.output_done_file_name, settings.candidate_junction_path + "/*.trims");

			summary.candidate_junction.store(candidate_junction_summary_file_name);
			settings.done_step(settings.candidate_junction_done_file_name);
		}
		summary.candidate_junction.retrieve(candidate_junction_summary_file_name);

    
    //
    // 04 candidate_junction_alignment
    // * Align reads to new junction candidates
    //
		if (
        settings.do_step(settings.candidate_junction_alignment_done_file_name, "Re-alignment to junction candidates")
        )
		{
			create_path(settings.candidate_junction_alignment_path);

			/// create index
			string candidate_junction_hash_file_name = settings.candidate_junction_hash_file_name;
			string candidate_junction_fasta_file_name = settings.candidate_junction_fasta_file_name;

			if (!file_empty(candidate_junction_fasta_file_name.c_str()))
			{
        string command = "bowtie2-build -q " + double_quote(candidate_junction_fasta_file_name) + " " + double_quote(candidate_junction_hash_file_name);
        SYSTEM(command);
        track_bowtie2_index_files(settings, settings.candidate_junction_alignment_done_file_name, candidate_junction_hash_file_name);

        /// align reads to candidate junction sequences
        vector<cReadFile> flat_junc_align_files = settings.read_file_sets.flat_files();
        for (uint32_t i = 0; i < flat_junc_align_files.size(); i++)
        {
          string base_read_file_name = flat_junc_align_files[i].m_base_name;
          string candidate_junction_sam_file_name = settings.file_name(settings.candidate_junction_sam_file_name, "#", base_read_file_name);

          string read_fastq_file = settings.base_name_to_read_file_name(base_read_file_name);

          string filename = candidate_junction_hash_file_name + ".1.bt2";
          if (!file_exists(filename.c_str()))
            continue;

          uint32_t bowtie2_seed_substring_size_junction = trunc(summary.sequence_conversion.reads[flat_junc_align_files[i].base_name()].read_length_avg * 0.25);
          // Check bounds
          bowtie2_seed_substring_size_junction = max<uint32_t>(9, bowtie2_seed_substring_size_junction);
          bowtie2_seed_substring_size_junction = min<uint32_t>(32, bowtie2_seed_substring_size_junction);
          
          string command = "bowtie2 -t --no-unal -p " + s(settings.num_processors) + " -L " + to_string<uint32_t>(bowtie2_seed_substring_size_junction) + " "
          + settings.bowtie2_junction + " --reorder -x " + double_quote(candidate_junction_hash_file_name) + " -U " + double_quote(read_fastq_file) + " -S - | samtools view " + samtools_view_pipe_options(settings) + " -t " + double_quote(settings.candidate_junction_faidx_file_name) + " -o " + double_quote(candidate_junction_sam_file_name);

          SYSTEM(command, false, false, false);
          
          settings.track_intermediate_file(settings.alignment_correction_done_file_name, candidate_junction_sam_file_name + "*");
        }
      }
      
			settings.done_step(settings.candidate_junction_alignment_done_file_name);
    }
  }

	
	//
  // 05 alignment_correction
	// * Resolve matches to new junction candidates
	//
	if (settings.do_step(settings.alignment_correction_done_file_name, "Resolving best read alignments"))
	{
		create_path(settings.alignment_resolution_path);

    bool junction_prediction = settings.predict_new_junctions;
    
    // Fail-safe to not try to resolve to junctions if none exist
    if (file_empty(settings.candidate_junction_fasta_file_name.c_str())) junction_prediction = false;

		resolve_alignments(
			settings,
			summary,
			ref_seq_info,
      junction_prediction,
			settings.read_file_sets
		);

		summary.alignment_resolution.store(settings.alignment_resolution_summary_file_name);
		summary.paired_mapping_distance_distribution.store(settings.resolved_paired_mapping_distance_summary_file_name);
		settings.done_step(settings.alignment_correction_done_file_name);
	}

	if (file_exists(settings.alignment_resolution_summary_file_name.c_str()))
    summary.alignment_resolution.retrieve(settings.alignment_resolution_summary_file_name);
	if (file_exists(settings.resolved_paired_mapping_distance_summary_file_name.c_str()))
    summary.paired_mapping_distance_distribution.retrieve(settings.resolved_paired_mapping_distance_summary_file_name);
  
	//
  // 05 bam
	// * Create BAM read alignment database files
	//

	if (settings.do_step(settings.bam_done_file_name, "Creating BAM files"))
	{
		create_path(settings.bam_path);

		string reference_faidx_file_name = settings.reference_faidx_file_name;
		string candidate_junction_faidx_file_name = settings.candidate_junction_faidx_file_name;

		string resolved_junction_sam_file_name = settings.resolved_junction_sam_file_name;
		string junction_bam_file_name = settings.junction_bam_file_name;

    // only run samtools if we are predicting junctions (resolved_junction BAM already in BAM format)
		if (settings.predict_new_junctions && !file_empty(settings.candidate_junction_fasta_file_name.c_str()))
		{
      samtools_sort(resolved_junction_sam_file_name, junction_bam_file_name, settings.num_processors);
      samtools_index(junction_bam_file_name);
		}

		string resolved_reference_sam_file_name = settings.resolved_reference_sam_file_name;
		string reference_bam_file_name = settings.reference_bam_file_name;

    // resolved_reference BAM is already in BAM format — sort directly
    samtools_sort(resolved_reference_sam_file_name, reference_bam_file_name, settings.num_processors);
    samtools_index(reference_bam_file_name);
    
    settings.track_intermediate_file(settings.output_done_file_name, settings.junction_bam_file_name);
    settings.track_intermediate_file(settings.output_done_file_name, settings.junction_bam_file_name + ".bai");

		settings.done_step(settings.bam_done_file_name);
	}

	//
	//#  Graph paired read outliers (experimental)
	//# sub paired_read_distances {}
	//#
	//# {
	//# 	my @rs = settings.read_structures;
	//#
	//# 	my @min_pair_dist;
	//# 	my @max_pair_dist;
	//#
	//# 	my $paired = 0;
	//#
	//# 	my $i=0;
	//# 	foreach my $rfi (@{settings.{read_file_index_to_struct_index}})
	//# 	{
	//# 		$min_pair_dist[$i] = 0;
	//# 		$max_pair_dist[$i] = 0;
	//#
	//# 		if ($rs[$rfi]->{paired})
	//# 		{
	//# 			$paired = 1;
	//# 			$min_pair_dist[$i] = $rs[$rfi]->{min_pair_dist};
	//# 			$max_pair_dist[$i] = $rs[$rfi]->{max_pair_dist};
	//# 		}
	//# 		$i++;
	//# 	}
	//#
	//# 	my $long_pairs_file_name = settings.file_name("long_pairs_file_name");
	//#
	//# 	if ($paired && (!-e $long_pairs_file_name))
	//# 	{
	//#
	//# 		my $reference_sam_file_name = settings.file_name("resolved_reference_sam_file_name");
	//# 		my $reference_tam = Bio::DB::Tam->open($reference_sam_file_name) or die "Could not open $reference_sam_file_name";
	//#
	//# 		my $reference_faidx_file_name = settings.file_name("reference_faidx_file_name");
	//# 		my $reference_header = $reference_tam->header_read2($reference_faidx_file_name) or throw("Error reading reference fasta index file: $reference_faidx_file_name");
	//# 		my $target_names = $reference_header->target_name;
	//#
	//# 		my $save;
	//# 		my $on_alignment = 0;
	//# 		my $last;
	//#
	//# 		while (1)
	//# 		{
	//# 			$a = Bio::DB::Bam::Alignment->new();
	//# 			my $bytes = $reference_tam->read1($reference_header, $a);
	//# 			last if ($bytes <= 0);
	//#
	//#
	//# 			my $start       = $a->start;
	//# 		    my $end         = $a->end;
	//# 		    my $seqid       = $target_names->[$a->tid];
	//#
	//# 			$on_alignment++;
	//# 			print "$on_alignment\n" if ($on_alignment % 10000 == 0);
	//#
	//# 			//#last if ($on_alignment > 100000);
	//#
	//# 			//#print $a->qname . "" << endl;
	//#
	//# 			if (!$a->unmapped)
	//# 			{
	//# 				my $mate_insert_size = abs($a->isize);
	//# 				my $mate_end = $a->mate_end;
	//# 				my $mate_start = $a->mate_start;
	//# 				my $mate_reversed = 2*$a->mreversed + $a->reversed;
	//# 		 		my $mreversed = $a->mreversed;
	//# 		 		my $reversed = $a->reversed;
	//#
	//# 				my $fastq_file_index = $a->aux_get("X2");
	//# 				//#print "$mate_insert_size $min_pair_dist[$fastq_file_index] $max_pair_dist[$fastq_file_index]" << endl;
	//# 				//#if (($mate_insert_size < $min_pair_dist[$fastq_file_index]) || ($mate_insert_size > $max_pair_dist[$fastq_file_index]))
	//# 				if ((($mate_insert_size >= 400) && ($mate_insert_size < $min_pair_dist[$fastq_file_index])) || ($mate_insert_size > $max_pair_dist[$fastq_file_index]))
	//# 				{
	//# 					//#correct pair
	//#
	//# 					if ($last && ($last->{start} == $mate_start))
	//# 					{
	//# 						$save->{int($start/100)}->{int($mate_start/100)}->{$mate_reversed}++;
	//# 						$save->{int($last->{start}/100)}->{int($last->{mate_start}/100)}->{$last->{mate_reversed}}++;
	//# 						undef $last;
	//# 					}
	//# 					else
	//# 					{
	//# 						($last->{mate_reversed}, $last->{start}, $last->{mate_start}) = ($mate_reversed, $start, $mate_start);
	//# 					}
	//#
	//# 					//#$save->{$mate_reversed}->{int($start/100)}->{int($mate_start/100)}++;
	//# 				    //print $a->qname," aligns to $seqid:$start..$end, $mate_start $mate_reversed ($mreversed $reversed) $mate_insert_size" << endl;
	//# 				}
	//#
	//# 			}
	//# 		}
	//#
	//# 		open LP, ">$long_pairs_file_name" or die;
	//#
	//# 		foreach my $key_1 (sort {$a <=> $b} keys %$save)
	//# 		{
	//# 			foreach my $key_2 (sort {$a <=> $b} keys %{$save->{$key_1}})
	//# 			{
	//# 				foreach my $key_reversed (sort {$a <=> $b} keys %{$save->{$key_1}->{$key_2}})
	//# 				{
	//# 					print LP "$key_1\t$key_2\t$key_reversed\t$save->{$key_1}->{$key_2}->{$key_reversed}" << endl;
	//# 				}
	//# 			}
	//# 		}
	//# 		close LP;
	//# 	}
	//#
	//# 	if ($paired)
	//# 	{
	//# 		open LP, "$long_pairs_file_name" or die;
	//# 		while ($_ = <LP>)
	//# 		{
	//# 			chomp $_;
	//# 			my ($start, $end, $key_reversed);
	//# 		}
	//# 	}
	//# }
	//#

  if (settings.predict_read_alignments)
  {
    
    //
    // Tabulate error counts and coverage distribution at unique only sites
    //

    if (settings.do_step(settings.error_counts_done_file_name, "Tabulating error counts"))
    {
      create_path(settings.error_calibration_path);

      string reference_fasta_file_name = settings.reference_fasta_file_name;
      string reference_bam_file_name = settings.reference_bam_file_name;

      // deal with distribution or error count keys being undefined...

      uint32_t num_read_files = settings.read_file_sets.flat_files().size();
      uint32_t num_qual;
      if (!settings.aligned_sam_mode) {
        num_qual = summary.sequence_conversion.max_qual + 1; // only filled in when using FASTQ input
      } else {
        num_qual = summary.alignment_resolution.max_sam_base_quality_score + 1; // only filled in when using aligned_sam_mode
      }

      error_count(
        settings,
        summary,
        reference_bam_file_name, // bam
        reference_fasta_file_name, // fasta
        settings.error_calibration_path, // output
        settings.read_file_sets.base_names(), // readfile
        true, // coverage
        true, // errors
        false, //preprocess
        settings.base_quality_cutoff, // minimum quality score
        "read_set=" + to_string(num_read_files) + ",obs_base,ref_base,quality=" + to_string(num_qual) // covariates
      );

      // Tabulate soft-clipping counts for SC evidence (run in same step as error_count)
      if (settings.predict_soft_clipping) {
        tabulate_soft_clipping_counts(
          settings,
          summary,
          make_vector<string>(reference_bam_file_name),
          reference_fasta_file_name,
          ref_seq_info
        );
        summary.soft_clipping.store(settings.soft_clipping_summary_file_name);

        // Written here (stage 07) but consumed by add_sc_evidence() in stage 08, so it is
        // keyed to the mutation-identification done-file. The per-position clipped-tail
        // consensus makes this file substantially larger than the counts alone.
        settings.track_intermediate_file(
          settings.mutation_identification_done_file_name,
          settings.soft_clipping_counts_file_name
        );
      }

      settings.done_step(settings.error_counts_done_file_name);
    }


    //
    // Calculate error rates
    //

    create_path(settings.output_path); //need output for plots
    create_path(settings.output_calibration_path);
    
    if (settings.do_step(settings.error_rates_done_file_name, "Re-calibrating base error rates"))
    {
      if (settings.predict_missing_coverage) {
        CoverageDistribution::analyze_unique_coverage_distributions(
                                                                    settings,
                                                                    summary,
                                                                    ref_seq_info,
                                                                    settings.unique_only_coverage_plot_file_name,
                                                                    settings.unique_only_coverage_distribution_file_name,
                                                                    "NULL" // means to never delete intermediates
                                                                    );

        
        //Coverage distribution user option --deletion-coverage-propagation-cutoff
        if (settings.deletion_coverage_propagation_cutoff) {
          if (settings.deletion_coverage_propagation_cutoff < 1) {
            for (uint32_t i = 0; i < ref_seq_info.size(); i++) {
              string seq_id = ref_seq_info[i].m_seq_id;
              double average = summary.unique_coverage[seq_id].average;
              double &deletion_coverage_propagation_cutoff = summary.unique_coverage[seq_id].deletion_coverage_propagation_cutoff;

              deletion_coverage_propagation_cutoff = average * settings.deletion_coverage_propagation_cutoff;
            }
          } else if (settings.deletion_coverage_propagation_cutoff >= 1) {
            for (uint32_t i = 0; i < ref_seq_info.size(); i++) {
              string seq_id = ref_seq_info[i].m_seq_id;
              double &deletion_coverage_propagation_cutoff = summary.unique_coverage[seq_id].deletion_coverage_propagation_cutoff;

              deletion_coverage_propagation_cutoff = settings.deletion_coverage_propagation_cutoff;
            }
          }
        }
        
        
        // If the fit failed or there was insufficient coverage for some reference sequences
        //    deletion_coverage_propagation_cutoff == -1 for insufficient coverage
        //    nbinom_mean_parameter == 0 for failed fit
        vector<string> failed_fit_seq_ids;
        vector<string> no_coverage_seq_ids;

        for (uint32_t i = 0; i < ref_seq_info.size(); i++) {
          string seq_id = ref_seq_info[i].m_seq_id;
          
          // For junction-only sequences, don't provide these warnings
          if (settings.call_mutations_seq_id_set().count(seq_id)) {
            if (summary.unique_coverage[seq_id].deletion_coverage_propagation_cutoff <= 0) {
              no_coverage_seq_ids.push_back(seq_id);
            } else if (summary.unique_coverage[seq_id].nbinom_mean_parameter == 0) {
              failed_fit_seq_ids.push_back(seq_id);
            }
          }
        }
        
        if (failed_fit_seq_ids.size()) {
          
          string warning_string = "Failed to fit coverage distribution for some reference sequences. This may degrade the quality of predicting mutations from new sequence junctions (JC evidence).";
          if (!settings.deletion_coverage_propagation_cutoff) {
            warning_string += " You may want to set --deletion-coverage-propagation-cutoff to improve the quality of deletion prediction (MC evidence).";
          }
          warning_string += "\n\nFailed fit seq ids: " + join(failed_fit_seq_ids, ", ");
          
          WARN(warning_string);
        }
        
        if (no_coverage_seq_ids.size()) {
          
          string warning_string = "Insufficient coverage to call mutations for some reference sequences. Set either the --targeted-sequencing or --contig-reference option if you want mutations called on these reference sequences. (Coverage here is uniquely placed reads, so a sequence whose reads nearly all also match another copy of it in the reference is listed too; it is not called missing if some of its reads place uniquely.)";
          warning_string += "\n\nInsufficient coverage seq ids: " + join(no_coverage_seq_ids, ", ");
          
          WARN(warning_string);
        }
      

        //Coverage distribution user option --deletion-coverage-seed-cutoff
        if (settings.deletion_coverage_seed_cutoff) {
          if (settings.deletion_coverage_seed_cutoff < 1) {
            for (uint32_t i = 0; i < ref_seq_info.size(); i++) {
              string seq_id = ref_seq_info[i].m_seq_id;
              double average = summary.unique_coverage[seq_id].average;
              double &deletion_coverage_seed_cutoff = summary.unique_coverage[seq_id].deletion_coverage_seed_cutoff;

              deletion_coverage_seed_cutoff = average * settings.deletion_coverage_seed_cutoff;
            }
        } else if (settings.deletion_coverage_seed_cutoff >= 1) {
            for (uint32_t i = 0; i < ref_seq_info.size(); i++) {
              string seq_id = ref_seq_info[i].m_seq_id;
              double &deletion_coverage_seed_cutoff = summary.unique_coverage[seq_id].deletion_coverage_seed_cutoff;

              deletion_coverage_seed_cutoff = settings.deletion_coverage_seed_cutoff;
            }
          }
        }
        
      }
      for (const auto& rf : settings.read_file_sets.flat_files()) {
        string base_name = rf.base_name();
        string error_rates_base_qual_error_prob_file_name = settings.file_name(settings.error_rates_base_qual_error_prob_file_name, "#", base_name);
        string error_rates_plot_file_name = settings.file_name(settings.error_rates_plot_file_name, "#", base_name);
        plot_error_rates(error_rates_base_qual_error_prob_file_name, error_rates_plot_file_name);
      }

      summary.unique_coverage.store(settings.error_rates_summary_file_name);
      settings.done_step(settings.error_rates_done_file_name);
    }
    summary.unique_coverage.retrieve(settings.error_rates_summary_file_name);
    // Guarded as MP, PD, DP and CN are: JSONStorable::retrieve asserts on a missing file, and
    // this one is absent for any output directory produced before SC reporting existed -- a case
    // that stopped being exotic once SC became the default.
    if (settings.predict_soft_clipping
        && file_exists(settings.soft_clipping_summary_file_name.c_str())) {
      summary.soft_clipping.retrieve(settings.soft_clipping_summary_file_name);
    }

    //
    // 08 Mutation Identification
    // Make predictions of point mutations, small indels, and large deletions
    //

		create_path(settings.mutation_identification_path);

		if (settings.do_step(settings.mutation_identification_done_file_name, "Examining read alignment evidence"))
		{
			string reference_fasta_file_name = settings.reference_fasta_file_name;
			string reference_bam_file_name = settings.reference_bam_file_name;

			string output_dir = settings.mutation_identification_path;
			string ra_mc_genome_diff_file_name = settings.ra_mc_genome_diff_file_name;

			// It is important that these are in consistent order with the fasta file!!
      vector<double> deletion_propagation_cutoffs;
      vector<double> deletion_seed_cutoffs;
      for (uint32_t i = 0; i < ref_seq_info.size(); i++) {
        deletion_propagation_cutoffs.push_back(summary.unique_coverage[ref_seq_info[i].m_seq_id].deletion_coverage_propagation_cutoff);
        deletion_seed_cutoffs.push_back(summary.unique_coverage[ref_seq_info[i].m_seq_id].deletion_coverage_seed_cutoff);
        //cout << ref_seq_info[i].m_seq_id << " " << to_string<double>(deletion_propagation_cutoffs.back()) << " " << to_string<double>(deletion_seed_cutoffs.back()) << endl;
      }

			identify_mutations(
        settings,
        summary,
				reference_bam_file_name,
				reference_fasta_file_name,
				ra_mc_genome_diff_file_name,
        ref_seq_info,
        deletion_propagation_cutoffs,
        deletion_seed_cutoffs,
				settings.mutation_log10_e_value_cutoff, // mutation_cutoff
				settings.polymorphism_log10_e_value_cutoff, // polymorphism_cutoff
        settings.polymorphism_precision_decimal,
        settings.polymorphism_precision_places,
				settings.print_mutation_identification_per_position_file //per_position_file
			);

			settings.done_step(settings.mutation_identification_done_file_name);
		}
	}

  // Copy number prediction (stage 09 below) hands the coverage tables the evidence pileup just
  // wrote to CNery, an external program that takes as long as any stage here, and nothing between
  // here and the Output stage uses its result. So it is started now and collected at its own
  // step, which lets it run while the pair evidence stages do. It reads only those tables and
  // writes only summary.copy_number, which no stage before its own step touches. The time its
  // step then reports is the wait that was left, not CNery's whole run.
  future<void> copy_number_prediction;
  if (settings.predict_copy_number && !file_exists(settings.copy_number_variation_done_file_name.c_str())) {
    create_path( settings.copy_number_variation_path );
    copy_number_prediction = async(launch::async, [&settings, &summary, &ref_seq_info]() {
      CNEvidence::predict(settings, summary, ref_seq_info);
    });
  }

    //
    // Discordant Pair (DP) evidence
    // Pair up discordant-pair candidate regions (from the identify_mutations CSV) into DP evidence.
    //
  if (settings.have_paired_reads() && settings.predict_discordant_pairs) {
    if (settings.do_step(settings.discordant_pair_done_file_name, "Examining discordant pairing evidence")) {

      predict_discordant_pairs(settings, summary, ref_seq_info);
      summary.discordant_pair.store(settings.discordant_pair_summary_file_name);

      settings.done_step(settings.discordant_pair_done_file_name);
    }
    // Restore on a restart that skipped the step above: Output reports these gates in summary.html
    // and summary.json, and they are not recoverable from the evidence .gd alone. Guarded as MP, PD
    // and CN are, because JSONStorable::retrieve asserts on a missing file and this one is absent
    // for any output directory produced before DP reporting existed -- a case that stopped being
    // exotic once DP became the default.
    if (file_exists(settings.discordant_pair_summary_file_name.c_str()))
      summary.discordant_pair.retrieve(settings.discordant_pair_summary_file_name);
  }

    //
    // Missing Pair (MP) evidence
    // Turn clusters of reads whose mates did not map anywhere (from the identify_mutations CSV) into
    // one-sided MP evidence: the signature of a novel sequence inserted at that point.
    //
  if (settings.have_paired_reads() && settings.predict_missing_pairs) {
    if (settings.do_step(settings.missing_pair_done_file_name, "Examining missing pair evidence")) {

      predict_missing_pairs(settings, summary, ref_seq_info);
      summary.missing_pair.store(settings.missing_pair_summary_file_name);
      // The candidate-region CSV is written in stage 08 but consumed only here, so it is keyed to
      // THIS step's done-file -- cleanup happens when its last consumer finishes.
      settings.track_intermediate_file(settings.missing_pair_done_file_name,
                                       settings.mp_candidate_regions_file_name);

      settings.done_step(settings.missing_pair_done_file_name);
    }
    // Restore on a restart that skipped the step above, as DP and PD do: Output reports the null and
    // the gates in summary.html and summary.json, and none of it is recoverable from the evidence
    // .gd. Guarded because JSONStorable::retrieve asserts on a missing file, and this one is absent
    // for any run made before MP reporting existed.
    if (file_exists(settings.missing_pair_summary_file_name.c_str()))
      summary.missing_pair.retrieve(settings.missing_pair_summary_file_name);
  }

    //
    // Pair Distance (PD) evidence
    // Turn the columns where the read pairs covering one point are collectively shifted to longer or
    // shorter mapping distances (from the identify_mutations CSV) into two-sided PD evidence: the
    // deletions and insertions of a few hundred bases that no single pair is anomalous enough to
    // reveal, and that DP therefore cannot see in either direction.
    //
  if (settings.have_paired_reads() && settings.predict_pair_distance) {
    if (settings.do_step(settings.pair_distance_done_file_name, "Examining pair distance evidence")) {

      predict_pair_distances(settings, summary, ref_seq_info);
      summary.pair_distance.store(settings.pair_distance_summary_file_name);
      // As for MP: written in stage 08, consumed only here, so keyed to THIS step's done-file.
      settings.track_intermediate_file(settings.pair_distance_done_file_name,
                                       settings.pd_candidate_regions_file_name);

      settings.done_step(settings.pair_distance_done_file_name);
    }
    // Restore on a restart that skipped the step above, as DP does: the calibration behind every PD
    // decision is reported in summary.html and summary.json and is not recoverable from the .gd.
    // Guarded because JSONStorable::retrieve asserts on a missing file, and this one is absent for
    // any run made before PD reporting existed.
    if (file_exists(settings.pair_distance_summary_file_name.c_str()))
      summary.pair_distance.retrieve(settings.pair_distance_summary_file_name);
  }

    /*
     * 09 Copy number variation
     * --------------------------------
     * This conditional is run if "--cn-evidence" is passed as argument when invoking breseq on command line.
     */
  if (settings.predict_copy_number) {

    // Create copy_number_variation directory
    create_path( settings.copy_number_variation_path );

    if (settings.do_step(settings.copy_number_variation_done_file_name, "Predicting copy number variation evidence")) {

      // get() also rethrows anything the prediction threw.
      if (copy_number_prediction.valid()) copy_number_prediction.get();
      else CNEvidence::predict(settings, summary, ref_seq_info);
      summary.copy_number.store(settings.copy_number_summary_file_name);

      settings.done_step(settings.copy_number_variation_done_file_name);

    } // End of if cnv done file

    // Restore on a restart that skipped the step above: Output reports the ori-ter fit and the
    // correction statistics in summary.html and summary.json, and nothing else on disk holds them --
    // CNery's own output is gone once the pipeline has completed.
    //
    // Guarded on existence rather than retrieved unconditionally, because an output directory left
    // by a breseq that predates this file has the stage's done-file but not the file itself, and
    // retrieve() asserts rather than degrading. Missing simply means the section is not reported.
    if (file_exists(settings.copy_number_summary_file_name.c_str()))
      summary.copy_number.retrieve(settings.copy_number_summary_file_name);

  } // End of if do_cnv

   
  create_path(settings.evidence_path); //need output for plots

  if (settings.do_step(settings.output_done_file_name, "Output")) {
    ///
    // Output Genome Diff File
    ///

    cGenomeDiff mpgd;
    if (settings.do_step(settings.output_mutation_prediction_done_file_name, "Output :: Mutation Prediction")) {

      cerr << "Creating merged genome diff evidence file..." << endl;

      // merge all of the evidence GenomeDiff files into one...
      create_path(settings.evidence_path);
      
      cGenomeDiff jc_gd;
      if (settings.predict_new_junctions) {
        jc_gd.read(settings.jc_genome_diff_file_name);
      }
           
      // Add read count information to the JC entries -- call fails if no predictions, because BAM does not exist
      MutationPredictor mpj(ref_seq_info);
      mpj.prepare_junctions(settings, summary, jc_gd); // this step has to be done twice currently, which is a bit wasteful
      
      assign_junction_read_counts(settings, summary, jc_gd, &ref_seq_info);

      cGenomeDiff ra_mc_gd;
      if (settings.predict_read_alignments) {
        ra_mc_gd.read(settings.ra_mc_genome_diff_file_name);
      }
      test_RA_evidence(ra_mc_gd, ref_seq_info, settings);
      
      cGenomeDiff evidence_gd;
      evidence_gd.merge_preserving_duplicates(jc_gd);
      evidence_gd.merge_preserving_duplicates(ra_mc_gd);

      // Discordant pair (DP) evidence (only produced when paired mapping is enabled).
      if (settings.paired_mapping && file_exists(settings.dp_genome_diff_file_name.c_str())) {
        cGenomeDiff dp_gd(settings.dp_genome_diff_file_name);
        evidence_gd.merge_preserving_duplicates(dp_gd);
      }

      // Missing pair (MP) evidence (likewise).
      if (settings.paired_mapping && file_exists(settings.mp_genome_diff_file_name.c_str())) {
        cGenomeDiff mp_gd(settings.mp_genome_diff_file_name);
        evidence_gd.merge_preserving_duplicates(mp_gd);
      }

      // Pair distance (PD) evidence (likewise).
      if (settings.paired_mapping && file_exists(settings.pd_genome_diff_file_name.c_str())) {
        cGenomeDiff pd_gd(settings.pd_genome_diff_file_name);
        evidence_gd.merge_preserving_duplicates(pd_gd);
      }


      // there is a copy number genome diff for each sequence separately -- except the junction-only
      // ones, which are never pileup'd, so they have no coverage table, were never handed to CNery,
      // and have no copy number to merge. Same set CNEvidence::predict() wrote.
      if (settings.predict_copy_number) {
        const set<string> analyzed_seq_ids = settings.call_mutations_seq_id_set();
        for (cReferenceSequences::iterator it = ref_seq_info.begin(); it != ref_seq_info.end(); ++it) {
          cAnnotatedSequence& seq = *it;
          if (analyzed_seq_ids.count(seq.m_seq_id) == 0) continue;
          string this_copy_number_evidence_genome_diff_file_name = settings.file_name(settings.copy_number_evidence_genome_diff_file_name, "@", seq.m_seq_id);
          cGenomeDiff cn_gd(this_copy_number_evidence_genome_diff_file_name);
          evidence_gd.merge_preserving_duplicates(cn_gd);
        }
      }

      // A few mismapped reads inside a real deletion split its missing coverage into fragments, and
      // each fragment is then too short to seed deletion prediction. Where a CN region called at copy
      // number zero spans them, join them back into one MC. Done here, before the evidence is
      // written, so evidence.gd and the HTML show the same single MC the deletion rests on.
      merge_MC_fragments_spanned_by_CN(evidence_gd);

      evidence_gd.write(settings.evidence_genome_diff_file_name);

      // predict mutations from evidence in the GenomeDiff
      cerr << "Predicting mutations from evidence..." << endl;

      MutationPredictor mp(ref_seq_info);
      mpgd.read(settings.evidence_genome_diff_file_name);
      mp.predict(settings, summary, mpgd);
      mpgd.reassign_unique_ids();

      // Apply mutation masking if a mask GD file was provided
      if (settings.mask_mode != "NONE") {
        cGenomeDiff mask_gd;
        mask_gd.read(settings.mask_genome_diff_file_name);
        bool mask_only_small = (settings.mask_mode == "SMALL");
        mpgd.mask_mutations(mask_gd, mask_only_small, settings.verbose, true);
      }

      // --apply-check: every entry also reports where its coordinates fall in the original reference
      if (settings.apply_check_genome_diff_file_name != "") {
        ref_seq_info.read_original_coordinates(settings.original_coordinates_file_name);
        mpgd.annotate_original_coordinates(ref_seq_info);
      }

      // Add metadata that will only be in the output.gd file
      
      //#=REFSEQ header lines.
      mpgd.metadata.ref_seqs = settings.all_reference_file_names;
      
      //#=READSEQ header lines.
      vector<cReadFile> flat_gd_files = settings.read_file_sets.flat_files();
      mpgd.metadata.read_seqs.resize(flat_gd_files.size());
      for (size_t i = 0; i < flat_gd_files.size(); i++) {
        mpgd.metadata.read_seqs[i] = flat_gd_files[i].file_name();
      }
      
      // These fields will be overwritten by any header GenomeDiff provided
      mpgd.metadata.title = settings.custom_run_name;
      
      // Load metadata from existing header GenomeDiff file
      // This is purposefully done AFTER the previous metadata defs
      // in order to overwrite those (but not others)
      if (settings.header_genome_diff_file_name.size() > 0) {
        mpgd.metadata = header_gd.metadata;
      }
      
      // Fields here and below will write over any values in the header GenomeDiff file
      mpgd.metadata.program = string(PACKAGE_STRING) + " " + string(GITHUB_REVISION_STRING);
      mpgd.metadata.command = settings.full_command_line;
      mpgd.metadata.created = Settings::time2string(time(NULL));
      
      // Add additional SUMMARY metadata
      
      mpgd.add_breseq_data("INPUT-READS", to_string(summary.sequence_conversion.num_original_reads));
      mpgd.add_breseq_data("INPUT-BASES", to_string(summary.sequence_conversion.num_original_bases));
      mpgd.add_breseq_data("CONVERTED-READS", to_string(summary.alignment_resolution.total_reads));
      mpgd.add_breseq_data("CONVERTED-BASES", to_string(summary.alignment_resolution.total_bases));
      mpgd.add_breseq_data("MAPPED-READS", to_string(static_cast<int64_t>(summary.alignment_resolution.total_reads_mapped_to_references)));
      mpgd.add_breseq_data("MAPPED-BASES", to_string(summary.alignment_resolution.total_bases_mapped_to_references));

      // Write the output.gd file
      cerr << "  Writing final GD file..." << endl;
      mpgd.write(settings.final_genome_diff_file_name);
      
      // Save a copy in the data folder as well
      mpgd.write(settings.data_genome_diff_file_name);
      
      // Faster, less compatible way...
      // SYSTEM("cp " + settings.final_genome_diff_file_name + " " + settings.data_genome_diff_file_name);
      
      // Save a copy with invisible fields in the annotation folder (this is what true does)
      // We reload this to begin annotation if needed
      mpgd.write(settings.preannotated_genome_diff_file_name, true);
      settings.track_intermediate_file(settings.output_mutation_annotation_done_file_name, settings.preannotated_genome_diff_file_name);
      
      // Write VCF conversion (to just data)
      cerr << "  Writing final VCF file..." << endl;
      mpgd.write_vcf(settings.data_vcf_file_name, ref_seq_info);

      // Write a final JSON file with all summary information (to both data and output)
      PublicSummary public_summary(summary, settings, ref_seq_info);
      public_summary.store(settings.data_json_summary_file_name);

      
      settings.done_step(settings.output_mutation_prediction_done_file_name);

    }
    
    cGenomeDiff gd;
    if (settings.do_step(settings.output_mutation_annotation_done_file_name, "Output :: Mutation Annotation")) {

      // Might be faster to copy or use existing gd if already loaded?
      
      // Reload if necessary... (ex: interrupted in this step)
      gd.read(settings.preannotated_genome_diff_file_name);
      // Blank this out of the title unless it has been reassigned, for consistency
      if (gd.metadata.title == cString(settings.preannotated_genome_diff_file_name).get_base_name_no_extension()) {
        gd.metadata.title = "";
      }
            
      //
      // Mark marginal items as no_show to prevent further processing
      //
      output::mark_gd_entries_no_show(settings, gd);

      //
      // Annotate mutations
      //
      cerr << "Annotating mutations..." << endl;
      ref_seq_info.annotate_mutations(gd);
      
      // Annotated Genome Diff output #1 - public version
      gd.write(settings.data_annotated_genome_diff_file_name);
      
      settings.done_step(settings.output_mutation_annotation_done_file_name);
    }
      
		//
		// Plot coverage of genome and large deletions
		//
    
    // Reload if necessary... (ex: interrupted in this step)
    if (gd.get_list().size() == 0) {
      gd.read(settings.data_annotated_genome_diff_file_name);
    }

    cerr << "Drawing coverage plots..." << endl;
    output::draw_coverage(settings, ref_seq_info, gd);
    // summary.html links this plot only from its paired-end section, so without paired reads it
    // would be drawn and never shown.
    if (settings.have_paired_reads())
      output::draw_discordant_pairs_plot(settings, ref_seq_info);

    // Run-wide + per-sequence concordant-pair crossing distribution plots (the DP null distribution).
    if (settings.have_paired_reads())
      breseq::draw_concordant_pair_crossing_plots(settings, summary, ref_seq_info);

    // Per-side read-pair plots for DP evidence (stamps plot filenames onto the DP entries so
    // cOutputEvidenceFiles can surface them as per-side '?' pages). Must run before that step.
    // The braces matter: the MP call below was indented as though it were inside this condition but
    // was a separate statement, so MP plots were drawn even under --no-evidence-html.
    if (!settings.no_evidence_html && settings.have_paired_reads()) {
      breseq::draw_discordant_pair_evidence_plots(settings, summary, ref_seq_info, gd);
      // Must also run before cOutputEvidenceFiles: it stamps _mp_plot_file_name onto each MP entry.
      if (settings.predict_missing_pairs)
        breseq::draw_missing_pair_evidence_plots(settings, summary, ref_seq_info, gd);
      // Likewise for _pd_plot_file_name on each PD entry.
      if (settings.predict_pair_distance)
        breseq::draw_pair_distance_evidence_plots(settings, summary, ref_seq_info, gd);
    }

    // CNery's bias-corrected coverage: a per-reference overview, plus a per-CN-item plot whose
    // filename is stamped on the entry as _cn_corrected_plot_file_name -- so, like the three above,
    // this has to run before cOutputEvidenceFiles. Not gated on no_evidence_html: it draws the
    // overviews either way and skips only the per-item plots, matching draw_coverage.
    if (settings.predict_copy_number)
      CNEvidence::draw_evidence_plots(settings, ref_seq_info, gd);

    // !!! Currently, we need to wait for the creation of coverage plots to finish
    // b/c we check whether files exist in creating the HTML files next.
    Settings::sync_threads();
    
		//
		// Create evidence files containing alignments and coverage plots
		// --- must occur after marking entries no_show
		if (!settings.no_evidence_html)
			output::cOutputEvidenceFiles(settings, gd);

    Settings::sync_threads();

    if (settings.zip_html) {
      cerr << "Creating evidence HTML archive..." << endl;
      output::create_evidence_archive(settings);
      cerr << "Creating evidence viewer page..." << endl;
      output::create_evidence_page(settings);
    }

		///
		// HTML output
		///

		cerr << "Creating index HTML table..." << endl;

		output::html_index(settings.index_html_file_name, settings, summary, ref_seq_info, gd);
		output::html_marginal_predictions(settings.marginal_html_file_name, settings, summary, ref_seq_info, gd);
        
		// record the final time and print summary table
		settings.record_end_time("Output");

		output::html_summary(settings.summary_html_file_name, settings, summary, ref_seq_info, gd);

    // Remove the individual evidence files now that everything is archived.
    // Skipped under --keep-intermediates so the raw evidence/ dir (plots, alignments)
    // is preserved alongside the other kept intermediates -- e.g. for re-running a
    // single output step without losing stage-only artifacts like #.pair_distance.svg.
    if (settings.zip_html && !settings.keep_all_intermediates) {
      cerr << "Removing evidence directory (files are archived in " << settings.local_html_archive_file_name << ")..." << endl;
      remove_folder(settings.evidence_path, /*silent=*/false, /*ignore_errors=*/true);
    }
    
		settings.done_step(settings.output_done_file_name);

    // Remove the numbered intermediate stage directories now that the
    // pipeline is complete -- everything needed going forward is in
    // settings.data_path and settings.output_path.
    if (!settings.keep_all_intermediates) {
      cerr << "Removing intermediate files..." << endl;
      remove_folder(settings.sequence_conversion_path, false, true);
      remove_folder(settings.reference_alignment_path, false, true);
      remove_folder(settings.candidate_junction_path, false, true);
      remove_folder(settings.candidate_junction_alignment_path, false, true);
      remove_folder(settings.alignment_resolution_path, false, true);
      remove_folder(settings.bam_path, false, true);
      remove_folder(settings.error_calibration_path, false, true);
      remove_folder(settings.mutation_identification_path, false, true);
      remove_folder(settings.copy_number_variation_path, false, true);
    }

	}
  end_progress_line();
  cerr << "+++   SUCCESSFULLY COMPLETED" << endl;

  
  return 0;
}

/*! breseq commands
 
    First argument is a command that should be removed from argv.
 
 */
int main(int argc, char* argv[]) {

  signal(SIGSEGV, seg_fault_handler);
  
  Settings::set_global_paths();
  
	// Extract the sub-command argument
	string command;
	vector<char*> argv_new(argc);
	int argc_new = argc - 1;


	if (argc > 1) {

		command = argv[1];
		argv_new[0] = argv[0];
		for (int32_t i = 1; i < argc; i++)
			argv_new[i] = argv[i + 1];

	} else {
    Settings::command_line_run_header();
    breseq_default_action(argc, argv); // Gives default usage in this case.
    return -1; 
	}

	// Pass the command to the proper handler
	command = to_upper(command);
  
  
  // Commands that do not get the normal header go here
  
  // gnu standard return version string
  if ( (argc_new == 1) && (command == "--VERSION") ) {
    string github_revision_string(GITHUB_REVISION_STRING);
    if (github_revision_string.length() > 0) github_revision_string = " " + github_revision_string;
    cout << "breseq " << VERSION << github_revision_string << endl;
    return 0;
  }
  
  if (command == "SUMMARIZE-FASTQ") {
    return do_summarize_fastq(argc_new, argv_new.data());
  } else if (command == "SUMMARIZE-REFERENCE") {
    return do_summarize_reference(argc_new, argv_new.data());
  }
  
  // Print out our generic header
  Settings::command_line_run_header();
  
  // Sequence COMMANDs:
  if (command == "CONVERT-FASTQ") {
		return do_convert_fastq(argc_new, argv_new.data());
	} else if (command == "CONVERT-REFERENCE") {
		return do_convert_reference(argc_new, argv_new.data());
  } else if ((command == "GET-SEQUENCE") || (command == "SUBSEQUENCE")) {
    return do_get_sequence(argc_new, argv_new.data());
    
  // Breseq Post-Run Commands:
  } else if (command == "BAM2ALN") {
    return do_bam2aln( argc_new, argv_new.data());  
  } else if (command == "BAM2COV") {
    return do_bam2cov( argc_new, argv_new.data());
  } else if (command == "BAM2DRP") {
    return do_bam2drp( argc_new, argv_new.data());


  // Experimental and Development Commands:
  //
  // None of these commands are documented for use by others. 
  // They may change without warning.
  } else if ((command == "SIMULATE-READ") ||  (command == "SIMULATE-READS")) {
    return do_simulate_reads(argc_new, argv_new.data());
  } else if (command == "COVERAGE-BIAS"){
    return do_coverage_bias(argc_new, argv_new.data());
  } else if ( (command == "ERROR_COUNT") || (command == "ERROR-COUNT") ) {
    return do_error_count(argc_new, argv_new.data());
  } else if (command == "JUNCTION-POLYMORPHISM") {
    return do_junction_polymorphism(argc_new, argv_new.data());
  } else if (command == "CL-TABULATE") {
    return do_tabulate_contingency_loci(argc_new, argv_new.data());
  } else if (command == "SOFT-CLIPPING") {
    return do_analyze_soft_clipping(argc_new, argv_new.data());
  } else if (command == "ASSEMBLE-UNMATCHED") {
    return do_assemble_unmatched( argc_new, argv_new.data());
  }
  else {
    // Not a sub-command. Use original argument list.
    return breseq_default_action(argc, argv);
  }
	return -1;
}
