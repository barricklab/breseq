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

#ifndef _BRESEQ_COMMON_H_
#define _BRESEQ_COMMON_H_

// Optional/debug compile-time features:
// Define to also emit the legacy per-read-set discordant-pairs CSV (data/#.discordant_pairs.csv)
// from resolve_alignments. It is NOT used for plotting anymore (the discordant read-pair plot is
// now built by traversing the final data/reference.bam); this is kept only as a debugging artifact.
// #define BRESEQ_WRITE_DISCORDANT_PAIRS_CSV

// System headers

#include <config.h>

// C
#include <signal.h>
#include <execinfo.h>
#include <assert.h>
#include <libgen.h>
#if (__APPLE__)
  #include <libproc.h>
#endif
#include <limits.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <glob.h>
#include <sys/stat.h>
#include <sys/types.h>

#include <cxxabi.h>
#include <dlfcn.h>
#include <unistd.h>
#include <spawn.h>
#include <sys/wait.h>

extern char** environ;   // for posix_spawn; declared here, outside any namespace

// C++
// Containers
#include <list>
#include <map>
#include <set>
#include <vector>
#include <string>
// Streams
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <iomanip>
// Other
#include <cerrno>
#include <cmath>
#include <limits>
#include <memory>
#include <utility>
#include <functional>
#include <iterator>
#include <mutex>

#include "pgzstream.h"

// Begin breseq specific --->
// Library specific headers
// htslib/hts.h declares a deprecated enum value named "json" in the global
// namespace (htsExactFormat::json) which conflicts with nlohmann::json.
// Define a macro to rename it during parsing so it doesn't pollute global scope.
#define json _htslib_deprecated_json_enum_value_
#include <htslib/sam.h>
#include <htslib/faidx.h>
#undef json

#define _base_bam_is_A(x) (x == 0x01)
#define _base_bam_is_C(x) (x == 0x02)
#define _base_bam_is_G(x) (x == 0x04)
#define _base_bam_is_T(x) (x == 0x08)
#define _base_bam_is_N(x) (x == 0x0f)
#define _base_char_is_N(x) (x == 'N')



using namespace std;

namespace breseq {
  
  const uint32_t UNDEFINED_UINT32 = 0xFFFFFFFF;
  const int32_t UNDEFINED_INT32 = 0x80000000;
	
  // These are our own local wrappers for common functions.
  
  inline void  my_error_handler(bool condition, bool fatal, bool include_backtrace, const char *file, const char *base_file, int line, const string& message = "")
  {
    (void)base_file;
    if (condition) return;
    
    
    if (fatal) {
      
      cerr << "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!> FATAL ERROR <!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" << endl;
      if (message.length() > 0) cerr << message << endl;
      if (file && base_file && line) {
        cerr << "FILE: " << file << "   LINE: " << line << endl;
      }

    } else {
      cerr << "----------------------------------> WARNING <-----------------------------------" << endl;
      if (message.length() > 0) cerr << message << endl;
      if (file && base_file && line) {
        cerr << "FILE: " << file << "   LINE: " << line << endl;
      }
      
    }
    
    if (include_backtrace) {

      if (fatal) {
        cerr << "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!> STACK TRACE <!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" << endl;
      } else {
        cerr << "--------------------------------> STACK TRACE <---------------------------------" << endl;
      }

      void *frames[50];
      int nframes = backtrace(frames, 50);

      for (int i = 1; i < nframes; i++) {
        Dl_info info;
        if (dladdr(frames[i], &info) && info.dli_sname) {
          int status = 0;
          char *demangled = abi::__cxa_demangle(info.dli_sname, nullptr, nullptr, &status);
          const char *name = (status == 0 && demangled) ? demangled : info.dli_sname;
          ptrdiff_t offset = (char*)frames[i] - (char*)info.dli_saddr;
          cerr << "#" << dec << (i-1) << "  0x" << hex << setw(16) << setfill('0')
               << (uintptr_t)frames[i] << "  " << name << " + " << dec << offset << endl;
          free(demangled);
        } else {
          cerr << "#" << dec << (i-1) << "  0x" << hex << setw(16) << setfill('0')
               << (uintptr_t)frames[i] << "  ???" << endl;
        }
      }
    }
    
    if (fatal) {
      cerr << "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" << endl;
    } else {
      cerr << "--------------------------------------------------------------------------------" << endl;
    }

    
    if (fatal) {
#ifdef DEBUG
    assert(false);
#else
    exit(1);
#endif
    }
  }
  
  inline void seg_fault_handler(int sig) {
    (void) sig;
    my_error_handler(false, true, true, NULL, NULL, 0 , "Segmentation Fault");
  }
  
  
// Fatal versions, always add backtrace
#define ASSERT(condition, message) { my_error_handler( condition, true, true, __FILE__, __BASE_FILE__, __LINE__, message); }
#define ASSERT_NO_BACKTRACE(condition, message) { my_error_handler( condition, true, false, NULL, NULL, 0, message); }
#define ERROR(message) { my_error_handler( false, true, true, __FILE__, __BASE_FILE__, __LINE__, message); }
#define ERROR_NO_BACKTRACE(message) { my_error_handler( false, true, false, NULL, NULL, 0, message); }

  
// Nonfatal versions, add backtrace if requested
#define CHECK(condition, message) { my_error_handler( condition, false, false, __FILE__, __BASE_FILE__, __LINE__, message); }
#define WARN(message) { my_error_handler( false,  false, false, NULL, NULL, 0, message); }
#define WARN_WITH_BACKTRACE(message) { my_error_handler( false, false, true, __FILE__, __BASE_FILE__, __LINE__, message); }
  
  // There are three ways to represent a base.
  // We use typing to prevent coding errors when converting.
  // 
  // bam: SamTools representation, uses four bit codes 
  //      A(0x1), C(0x2), G(0x4), T(0x8), N(0xf), .('.')
  // &     Note that we add '.' for convenience to this list.
  typedef uint8_t base_bam;
  
  // char: Normal human-readable representation
  //       'A', 'C', 'G', 'T', 'N', '.'
  typedef char base_char;
  
  // index: Numbered starting at zero, used for array storage and lookups
  //       A(0), C(1), G(2), T(3), .(4)  No 'N' bases allowed!
  typedef uint8_t base_index;

  /*! Definition of all single-base states that are considered */
  static base_char base_char_list[] = {'A', 'C', 'G', 'T', '.'};
  static const uint8_t base_list_size = 5;
  static const uint8_t base_list_including_N_size = 6;
  static const uint8_t base_list_N_index = 5;

	/*! Reverse a base.
	 */
	inline base_bam complement_base_bam(base_bam base) {
    // sam-style 4-bit field
    switch(base) {
      case 0x1: return 0x8;
      case 0x2: return 0x4;
      case 0x4: return 0x2;
      case 0x8: return 0x1;        
      case 0xf: return 0xf;
      case '.': return '.';
      default: ASSERT(false, "Unrecognized BAM base");
    }		
    return ' ';
	}
  
  inline base_char complement_base_char(base_char base ) {
    switch(base) {
      case 'A': return 'T';
      case 'C': return 'G';
      case 'G': return 'C';
      case 'T': return 'A';
      case '.': return '.';
      case 'N': return 'N';
      default: ASSERT(false, "Unrecognized base char");
    }
    return ' ';
  }
    
  inline base_index complement_base_index(base_index base) {
    // ascii
    switch(base) {
      case 0: return 3;
      case 1: return 2;
      case 2: return 1;
      case 3: return 0;
      case 4: return 4;
      default: return 4; //ASSERT(false, "Unrecognized base index");
    }
    return 0;
  }

	
	/*! Convert a base to an ASCII character.
	 */
	inline char basebam2char(base_bam base) {
    // sam-style 4-bit field
    switch(base) {
      case 0x01: return 'A';
      case 0x02: return 'C';
      case 0x04: return 'G';
      case 0x08: return 'T';
      case '.': return '.';
      case 0x0f: return 'N'; // might want to assert here 
      default: return 'N';   //ASSERT(false, "Unrecognized BAM base");
    }		
    return ' ';
	}

  inline char baseindex2char(base_index base) {
    switch(base) {
      case 0: return 'A';
      case 1: return 'C';
      case 2: return 'G';
      case 3: return 'T';        
      case 4: return '.';
      case 5: return 'N';
      default: ASSERT(false, "Unrecognized base index");
    }
    return ' ';
  }
 
 	/*! Convert a base to an index
	 */
	inline char basebam2index(base_bam base) {
    switch(base) {
      case 0x1: return 0;
      case 0x2: return 1;
      case 0x4: return 2;
      case 0x8: return 3;  
      case '.': return 4;        
      case 0xf: ASSERT(false, "BAM base not allowed: 0xf");
      default: ASSERT(false, "Unrecognized BAM base");
    }			
    return 0;
	}
  
  inline uint8_t basechar2index(base_char base) {
    switch(base) {
      case 'A': return 0;
      case 'C': return 1;
      case 'G': return 2;
      case 'T': return 3;
      case '.': return 4;
      case 'N': return 5;
      default: ASSERT(false, "Unrecognized base char");
    }
    return ' ';
  }
  
  // takes a string that is supposed to be bases
  inline bool is_base_sequence(const string& base_string) {
    for(size_t i=0; i<base_string.size(); i++) {
      if (!strchr( "ATCGN",  toupper(base_string[i])))
        return false;
    }
    return true;
  }
  
  // this is our version that scrubs windows line endings by default
  inline istream& getline(istream& is, string& str) {
    std::getline(is, str);
    
    if (str.size() == 0) return is;
      
    if( str[str.size()-1] == '\r') {
      str.resize(str.size()-1);
    }
    
    return is;
  }
  
  // this is our version that scrubs windows line endings by default
  inline istream& getline(istream& is, string& str, char delim) {
    std::getline(is, str, delim);
    
    if( str[str.size()-1] == '\r') {
      str.resize(str.size()-1);
    }
    
    return is;
  }
  
  // Utility functions
  inline bool file_exists(const char *filename)
  {
    ifstream ifile(filename);
    return !ifile.fail();
  }

  inline bool directory_exists(const char *dirname)
  {
    struct stat buffer;
    return (stat(dirname, &buffer) == 0);
  }

  // Terminal capability detection and in-place progress-line printing.
  // stderr_is_terminal() and terminal_color_enabled() are cached via
  // function-local statics (construct-on-first-use), since this project
  // builds with -std=c++11 and so can't use C++17 inline variables for
  // shared state across translation units.
  inline bool stderr_is_terminal()
  {
    static const bool is_tty = (isatty(STDERR_FILENO) != 0);
    return is_tty;
  }

  inline bool terminal_color_enabled()
  {
    static const bool enabled = stderr_is_terminal() && !getenv("NO_COLOR");
    return enabled;
  }

  inline string color_yellow(const string& message)
  {
    if (!terminal_color_enabled()) return message;
    return "\033[33m" + message + "\033[0m";
  }

  inline string color_green(const string& message)
  {
    if (!terminal_color_enabled()) return message;
    return "\033[32m" + message + "\033[0m";
  }

  inline string color_red(const string& message)
  {
    if (!terminal_color_enabled()) return message;
    return "\033[31m" + message + "\033[0m";
  }

  inline string color_cyan(const string& message)
  {
    if (!terminal_color_enabled()) return message;
    return "\033[96m" + message + "\033[0m";
  }

  // Tracks whether the last thing written to cerr was an in-place progress
  // line (no trailing newline), so callers can cleanly end it before
  // printing anything else. Function-local static + reference return gives
  // a single process-wide instance under C++11.
  inline bool& progress_line_is_active()
  {
    static bool active = false;
    return active;
  }

  inline void end_progress_line()
  {
    if (progress_line_is_active()) {
      cerr << endl;
      progress_line_is_active() = false;
    }
  }

  // Print a progress update. On an interactive terminal, this overwrites
  // the previous update in place; otherwise (e.g. redirected to a log
  // file) it falls back to one line per update, identical to before.
  inline void print_progress_line(const string& message)
  {
    if (stderr_is_terminal()) {
      cerr << "\r\033[K" << color_cyan(message);
      progress_line_is_active() = true;
    } else {
      cerr << message << endl;
    }
  }

  inline bool file_is_gzipped(const char * filename)
  {
    ifstream in(filename, ios::binary);
    ASSERT(in.is_open(), "Could not open file for input: " + string(filename));
    char magic[4] = {0};
    in.read(magic, sizeof(magic));
    uint8_t temp = 0x1f;
    char compare = static_cast<char>(0x1f);
    return ( magic[0] == static_cast<char>(0x1f) && magic[1] == static_cast<char>(0x8b));
  }
 
  inline void copy_file(const string& in_fn, const string& out_fn)
  {
    ifstream ifile(in_fn.c_str());
    ASSERT(!ifile.fail(), "Could not open file for input: " + in_fn);
    ofstream ofile(out_fn.c_str());
    ASSERT(!ofile.fail(), "Could not open file for output: " + out_fn);
    ofile << ifile.rdbuf();
  }
  
  inline void replace_file_contents_using_map(
    const string & in_file_name, 
    const string & out_file_name,
    map<string, string> & replacement_map)
  {
    //written by: Aaron Reba
    
    //given a map with keys as strings to look for in a file,
    //replace those strings found with the corresponding values in the map
    
    //this will only replace the first key found!!!
    
    //method for doing this:
    //1: find the largest string to look for. this will be the largest key in
    //the map.
    //2: read the file 1 character at a time, keep track of all characters in
    //a string the size of the largest key in the map.
    //3: if a key is encountered, write the replacement to the output,
    //      write all characters that won't be replaced that have already been read,
    //      and clear all characters in the string
    //4: if the last_read string was full for this iteration, write the
    //      character that was kicked out to make room for the next character
    
    ifstream in_file(in_file_name.c_str());
    ASSERT(!in_file.fail(), "Could not open file for input: " + in_file_name);
    ofstream out_file(out_file_name.c_str());
    ASSERT(!out_file.fail(), "Could not open file for output: " + out_file_name);
    
    size_t largest_key_size = 0;
    
    map<string, string>::iterator it;
    
    //1: find the largest string to look for. this will be the largest key in
    //the map.
    for (it = replacement_map.begin(); it != replacement_map.end(); it++){
      size_t key_size = (*it).first.size();
      if (key_size > largest_key_size){
        largest_key_size = key_size;
      }
    }
    
    string last_read = "";
    char single;
    bool do_write_single;
    bool do_write_last_read;
    
    //2: read the file 1 character at a time, keep track of all characters in
    //a string the size of the largest key in the map.
    while (in_file.good()){
      string not_comparison_string;
      string comparison_string;
      
      single = in_file.get();
      last_read += single;
      single = last_read[0];
      
      do_write_single = false;
      if (last_read.size() == largest_key_size + 1){
        last_read.erase(0, 1);
        do_write_single = true;
      }
      
      do_write_last_read = false;
      for (it = replacement_map.begin(); it != replacement_map.end(); it++){
        size_t key_size = (*it).first.size();
        if (key_size > last_read.size()){
          continue;
        }
        not_comparison_string = last_read.substr(0, last_read.size() - key_size);
        comparison_string = last_read.substr(last_read.size() - key_size, key_size);
        //3: if a key is encountered, write the replacement to the output,
        //      write all characters that won't be replaced that have already been read,
        //      and clear all characters in the string
        if ((*it).first == comparison_string){
          do_write_last_read = true;
          last_read = "";
          break;
        }
      }
      //4: if the last_read string was full for this iteration, write the
      //      character that was kicked out to make room for the next character
      if (do_write_single){
        out_file << single;
      }
      if (do_write_last_read){
        out_file << not_comparison_string;
        out_file << (*it).second;
      }
    }
    
    
    last_read.erase(last_read.size() - 1, 1);
    //On my system, there seems to be an end of file character.
    //This removes it.
    
    out_file << last_read;
    
    in_file.close();
    out_file.close();
  }

  inline bool file_empty(const char *filename)
  {
    if (!file_exists(filename))
      return true;
    
    struct stat filestatus;
    if (stat( filename, &filestatus ) == 0)
      return (filestatus.st_size == 0);
    
    // error getting stat, call it empty
    return true;
  }
  inline bool file_empty(const string& filename) 
  {
    return file_empty(filename.c_str());
  }

	//! Normalize a SAM FLAG on the way out of breseq.
	//
	// Keeps bits 0-7 (through 0x80 BAM_FREAD2) and bits 9+ (0x200 BAM_FQCFAIL and up), dropping
	// only 0x100 BAM_FSECONDARY -- breseq resolves each read to a single placement, so nothing it
	// writes is a secondary alignment.
	//
	// This deliberately preserves 0x40/0x80: they are how a record says which mate it is, which is
	// what makes a read group shared by both mates of a pair still resolvable to a single read
	// file. Before read groups existed, 0x80 was dropped here along with 0x100.
	inline uint32_t fix_flags(uint32_t flags)
	{
		flags = ((flags >> 9) << 9) + flags % 256;
		return flags;
	}

  //! One SAM @RG read group.
  //
  // breseq emits one per cReadFileSet, so both mates of a paired set share a group; the mate is
  // recovered from BAM_FREAD1/BAM_FREAD2. See Settings::read_groups().
  struct cReadGroup {
    string id;           // @RG ID -- breseq writes the set's index, but never parses it back as a
                         //           number, so a BAM from any other source is equally readable.
    string library;      // @RG LB -- the cReadFileSet base name (a read pair's shared name)
    string sample;       // @RG SM
    string description;  // @RG DS -- names the member read files
    string platform;     // @RG PL -- from the set's read type (see READ TYPES in fastq.h); "" = omitted
  };
  typedef vector<cReadGroup> cReadGroupList;

  //! Make a string safe to write as a SAM header tag value.
  //
  // Tag values are tab-delimited and newline-terminated, so an embedded tab or newline would
  // silently corrupt the header into extra fields or lines. Sample names can come straight from
  // --name or a genome diff title, so they are arbitrary user text.
  inline string sanitize_sam_tag_value(const string& value)
  {
    string s;
    for (string::const_iterator it = value.begin(); it != value.end(); it++) {
      char c = *it;
      s += ((c >= ' ') && (c <= '~')) ? c : ' ';
    }
    return s;
  }

	template <typename T, typename U> struct make_map : public map<T,U>
	{
	public:
		make_map(const T& key, const U& val) { (*this)(key, val); }
		make_map<T, U>& operator()(const T& key, const U& val)
		{
			(*this)[key] = val;
			return *this;
		}
	};

  template <typename T> struct make_vector : public vector<T>
	{
	public:
      make_vector(const T& t) { (*this)(t); }
      make_vector& operator()(const T& t) {
	        this->push_back(t);
	        return *this;
	    }
	};


	template <class T, class U> inline vector<T> get_keys(const map<T,U>& input)
	{
		vector<T> retval;
		for (typename map<T,U>::const_iterator it = input.begin(); it != input.end(); it++)
			retval.push_back(it->first);
		return retval;
	}

	//!< Split a string on a delimiter into a vector
	inline vector<string> split(
					const  string  & theString,
					const  string  & theDelimiter
	) {
    assert(theDelimiter.size() > 0); // My own ASSERT macro.

		size_t start = 0, end = 0;
		vector<string> theStringVector;

    if (theString.size() == 0) return theStringVector;
    // return empty list if the string is empty
    
		while (end != string::npos)
		{
			end = theString.find( theDelimiter, start );

			// If at end, use length=maxLength.  Else use length=end-start.
			theStringVector.push_back(
					theString.substr(
						start,
						(end == string::npos) ? string::npos : end - start
					  )
				  );

			// If at end, use start=maxSize.  Else use start=end+delimiter.
			start =
					(end > (string::npos - theDelimiter.size()))
					? string::npos
					: end + theDelimiter.size();
		}
		return theStringVector;
	}
  
  //!< Split a string on any char in string of delimiters into a vector
	inline vector<string> split_on_any(
                              const  string  & theString,
                              const  string  & theDelimiters
                              ) {
		CHECK(theDelimiters.size() > 0, ""); // My own ASSERT macro.
    
		size_t start = 0, end = 0;
		vector<string> theStringVector;
    
		while (end != string::npos)
		{
			end = theString.find_first_of( theDelimiters, start );
      
			// If at end, use length=maxLength.  Else use length=end-start.
			theStringVector.push_back(
        theString.substr(
           start,
           (end == string::npos) ? string::npos : end - start
           )
        );
      
			// If at end, use start=maxSize.  Else use start=end+delimiter.
			start =
      (end > (string::npos - 1))
      ? string::npos
      : end + 1;
		}
		return theStringVector;
	}
  
  //!< Split a string on any char in string of delimiters into a vector
	inline vector<string> split_on_whitespace(
                                     const  string  & theString
                                     ) {
    
    string theDelimiters = "\t \n\r";
		size_t start = 0, end = 0;
		vector<string> theStringVector;
    
    start = theString.find_first_not_of( theDelimiters, start );
    
		while (start != string::npos)
		{
			end = theString.find_first_of( theDelimiters, start );
      
			// If at end, use length=maxLength.  Else use length=end-start.
			theStringVector.push_back(
                                theString.substr(
                                                 start,
                                                 (end == string::npos) ? string::npos : end - start
                                                 )
                                );
      
      
      start = theString.find_first_not_of( theDelimiters, end );
		}
		return theStringVector;
	}

	inline string join(const vector<string>& values, const string& separator)
	{
		if(values.size() == 0)
			return "";

		string::size_type size = separator.length() * values.size();
		for(uint32_t i=0; i < values.size(); i++)
			size += values[i].size();

		string retval;
		retval.reserve(size);
		retval = values[0];
		for(uint32_t i = 1; i < values.size(); i++)
			retval += separator + values[i];

		return retval;
	}

inline string join(const list<string>& values, const string& separator)
{
  if(values.size() == 0)
    return "";

  string::size_type size = separator.length() * values.size();
  for(list<string>::const_iterator it=values.begin(); it!=values.begin(); it++)
    size += it->size();

  string retval;
  retval.reserve(size);
  
  list<string>::const_iterator it=values.begin();
  retval = *it;
  it++;
  for(; it!=values.end(); it++) {
    retval += separator + *it;
  }
  return retval;
}

	inline string chomp(const string& str)
	{
		return str.substr(0, str.find_last_not_of("\n \t")-1);
	}


	inline ostream &operator << (ostream &stream, vector<string> lhs)
	{
		stream << join(lhs, ",");
		return stream;
	}
	/*inline ostream &operator << (ostream &stream, time_t lhs)
	{
		//stream << sprintf("%04d-%02d-%02d %02d:%02d:%02d", lhs.year+1900, lhs.mon+1, lhs.mday, lhs.hour, lhs.min, lhs.sec);
		stream << ctime(&lhs);
		return stream;
	}*/
	/*istream &operator >> (istream &stream, vector<string>& lhs)
	{
		string value;
		stream >> value;
		lhs = split(value, ",");
		return stream;
	}*/
	inline istream &operator >> (istream &stream, vector<string>& rhs)
  {
    /*
     * NOTE: Can't rely on templated form to properly read in strings,
     * since it will split them on whitespace (not \n) with the operator >>.
     */
    string value = "";

    while(!stream.eof()) {
      breseq::getline(stream, value, '\n');
      rhs.push_back(value);
    }

    return stream;
  }

	template <typename T> inline istream &operator >> (istream &stream, vector<T>& rhs)
	{
		rhs.clear();
		string value;
    // the different values are separated by newlines "\n" in the string
    // so they are read out correctly this way! @JEB
    while (!stream.eof())
    {
      T t;
      stream >> boolalpha >> t;
      rhs.push_back(t);
		}
		return stream;
	}

	template <typename T> inline string to_string (const T& t)
	{
		stringstream ss;
		ss << t;
		return ss.str();
	}
	inline string to_string (const pair<int,int>& t)
	{
		return to_string(t.first) + '/' + to_string(t.second);
	}
	inline string to_string (const double& t, const uint32_t precision=1, const bool use_scientific=false)
	{
    if(std::isnan(t)) {
			return "NA";
		} else {
			ostringstream interpreter;
			interpreter << (use_scientific ? scientific : fixed) << setprecision(precision) << t;
      
      // Not a fan of negative zeros...
      if (interpreter.str().substr(0,3) == "-0.")
      {
        interpreter.str().replace(0,3, "0.");
      }
      string return_str = interpreter.str();
      
      // Some C++ implementations may use 3 digits for the scientific notation exponent part
      if (use_scientific && (return_str[return_str.size()-3] == '0' )) {
        return_str.erase(return_str.size()-3, 1);
      }
      
			return return_str;
		}
	}
	// NOTE: deliberately no `to_string(time_t&)` overload. `time_t` is `long` on
	// LP64 platforms (Linux), which is the same type as `int64_t`, so such an
	// overload silently hijacks every non-const `int64_t`/`long` lvalue passed to
	// to_string() and formats it as a ctime() date string (only on Linux -- on
	// macOS `int64_t` is `long long`, a distinct type, so the bug is invisible
	// there). Format times explicitly (e.g. Settings::time2string / ctime) instead.

  // handle bool as either TRUE/FALSE or zero/non-zero number
  // Does not handle single-character T/F correctly 
  // Deliberately NOT an overload of from_string<T>(): when it was, a call that forgot the template
  // argument, from_string(x), compiled silently and turned any number into 0/1.
  inline bool bool_from_string(const string& s)
  {
    bool t = false;
    istringstream iss1(s);
    iss1 >> boolalpha >> t;
    
    int32_t t2;
    istringstream iss2(s);
    iss2 >> noboolalpha >> t2;
    t = t || (t2 != 0);
    
    return t;
  }
  
  template <typename T> inline T from_string(const string &s)
	{
    ASSERT(!s.empty(), "Attempt to convert empty string");
    T t;
		istringstream iss(s);
		iss >> boolalpha >> t;
		return t;
	}
  
  // Fast path for the integers that fill Genome Diff files: 1-9 decimal digits and nothing else, which
  // always fit. Returns false for anything different, which must then be parsed by the general code.
  inline bool parse_plain_digits(const string& s, int32_t& value)
  {
    if (s.empty() || (s.size() > 9)) return false;
    int32_t v = 0;
    for (size_t i = 0; i < s.size(); i++) {
      if ((s[i] < '0') || (s[i] > '9')) return false;
      v = v * 10 + (s[i] - '0');
    }
    value = v;
    return true;
  }

  template <> inline int32_t from_string<int32_t>(const string &s)
  {
    int32_t t;
    if (parse_plain_digits(s, t)) return t;
    ASSERT(!s.empty(), "Attempt to convert empty string");
    istringstream iss(s);
    iss >> boolalpha >> t;
    return t;
  }

  template <> inline uint32_t from_string<uint32_t>(const string &s)
  {
    int32_t v;
    if (parse_plain_digits(s, v)) return static_cast<uint32_t>(v);
    ASSERT(!s.empty(), "Attempt to convert empty string");
    uint32_t t;
    istringstream iss(s);
    iss >> boolalpha >> t;
    return t;
  }

  inline bool is_integer(const string& s, int32_t& ret_value)
  {
    char* p;
    ret_value = static_cast<int32_t>(strtol(s.c_str(), &p, 10));
    // strtol parses nothing from "" and leaves p at its terminating NUL, which read as a valid 0
    return !s.empty() && !(*p);
  }
  
  
  //! Short aliases to conversions
  inline int32_t n(string input) { return from_string<int32_t>(input); }
  inline uint32_t un(string input) { return from_string<uint32_t>(input); }
	inline bool b(string input) { return bool_from_string(input); }
	inline string s(int32_t input) { return to_string(input); }
  
	inline string to_upper(const string& input)
	{
		string str = input;
		transform(str.begin(), str.end(),str.begin(), (int (*)(int))std::toupper);
		return str;
	}
	
	inline string to_lower(const string& input)
  {
      string str = input;
      transform(str.begin(), str.end(),str.begin(), (int (*)(int))std::tolower);
      return str;
  }
  
  inline string double_quote(const string& input)
  {
    return "\"" + input + "\"";
  }
  
  //  Special handling of NA and INF values in doubles
  //  Used for consensus and polymorphism scores
  //  compatible with C++ limits and R representations
  //  Using this function prevents some incompatibilities
  //  In different compilers (MacOS 10.7 compilation, for example)
  inline double double_from_string(const string& input)
  {
    string compare_string = to_upper(input);
    if ((compare_string == "NA") || (compare_string == "#NA") || (compare_string == "NAN"))
      return numeric_limits<double>::quiet_NaN();
    if (compare_string == "INF")
      return numeric_limits<double>::infinity();
    if (compare_string == "-INF")
      return -numeric_limits<double>::infinity();
    
    return from_string<double>(input);
  }
  

  inline string reverse_string(const string &in_string)
  {
    string rev_string("");
    for(string::const_reverse_iterator rit=in_string.rbegin(); rit<in_string.rend(); rit++)
    {
      rev_string+=*rit;
    }
    return rev_string;
  }
  
  inline string repeat_char(const char char_to_append, const uint32_t num_times)
  {
    string s;
    // reserve memory to be a little more efficient
    s.reserve(num_times);
    for (uint32_t i=0; i< num_times; i++)
    {
      s += char_to_append;
    }
    return s;
  }
  
  inline string substitute(const string& in_s, const string& replace_this, const string& with_this)
  {
    string s = in_s;
    size_t pos = s.find(replace_this);
    while (pos != string::npos)
    {
      s.replace(pos, replace_this.size(), with_this);
      pos += with_this.size();
      pos = s.find(replace_this, pos);
    }
    return s;
  }
  
  // Return the path of the file without the trailing forward-slash
  inline string path_to_dirname(string file_name)
  {
    size_t found = file_name.rfind("/");
    return ((found != string::npos) ? file_name.substr(0, found) : ".");
  }
  
  inline string path_to_filename(string file_name)
  {
    size_t found = file_name.rfind("/");
    if (found == file_name.length()) return "";
    return ((found != string::npos) ? file_name.substr(found+1, string::npos) : file_name);
  }
  
  // Returns the number of bases overlapping 
  inline int32_t overlap_length(int32_t a1_start, int32_t a1_end, int32_t a2_start, int32_t a2_end)
  {
    // bigger start
    int32_t intersection_start = max(a1_start, a2_start);
    int32_t intersection_end = min(a1_end, a2_end);
    int32_t intersection_length = intersection_end - intersection_start + 1;
    
    return max(0, intersection_length);
  }
  
  
  inline string create_path(string path)
  {
    int status = umask(0);
    
    if (path.find("/") != string::npos) {
      string accumulate_path;
      vector<string> directories = split(path, "/");
      
      for (vector<string>::iterator itr = directories.begin();
           itr != directories.end(); itr ++) {
        accumulate_path.append(*itr);
        status = mkdir(accumulate_path.c_str(), S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
        accumulate_path.append("/");
      }
    } else {
      status = mkdir(path.c_str(), S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
    }
    
    if (status && (errno != EEXIST))
    {
      cerr << "Could not create path: '" << path << "'" << endl;
      exit(-1);
    }
    
		return path;
	}
  
  /* Returns executable path or empty string if not able to find it */
  inline string getExecPath ()
  {
    bool debug = false;
    
    const uint32_t dest_len = 1024;
    char path[dest_len];
    
    /* the easiest case: we are in linux */
    
    if (readlink ("/proc/self/exe", path, dest_len) != -1)
    {
      if (debug) cout << "Found path using /proc/self/exe" << endl;
      size_t len = readlink ("/proc/self/exe", path, dest_len);
      path[len] = '\0';
      return path_to_dirname(path);
    }
    
    /* code that should work in MacOSX */
    
#if (__APPLE__)
    pid_t pid = getpid();
    int ret = proc_pidpath(pid, path, dest_len);
    if (path[0] != '\0')
    {
      if (debug) cout << "Found path using proc_pidpath" << endl;
      return path_to_dirname(path);
    }
#endif
    
    return "";
  }


  inline vector<string> prefix_each_in_vector(const vector<string>& in_list, string prefix)
  {
    vector<string> return_list;
    for (vector<string>::const_iterator it = in_list.begin(); it != in_list.end(); it++)
    {
      return_list.push_back(prefix + *it);
    }
    return return_list;
  }
  
  
  template <typename T, typename U> vector<T> map_keys_to_list (map<T,U>& the_map)
  {
    vector<T> return_list;
    for (typename map<T,U>::const_iterator it = the_map.begin(); it != the_map.end(); it++ )
    {
      return_list.push_back(it->first);
    }
    return return_list;
  }
  
  
  template <typename T, typename U> vector<U> map_key_list_to_values (map<T,U>& the_map,vector<T> the_keys)
  {
    vector<U> return_list;
    for (typename vector<T>::iterator it = the_keys.begin(); it != the_keys.end(); it++ ) {
      return_list.push_back(the_map[*it]);
    }
    return return_list;
  }
  
  template <typename T, typename U> vector<string> map_key_list_to_values_as_strings(map<T,U>& the_map,vector<T> the_keys, string prefix = "")
  {
    vector<string> return_list;
    for (typename vector<T>::iterator it = the_keys.begin(); it != the_keys.end(); it++ ) {
      return_list.push_back(prefix + to_string(the_map[*it]));
    }
    return return_list;
  }

  
  template <typename T, typename U> inline void print_map(const map<T,U>& the_map)
  {
    for (class map<T,U>::const_iterator it = the_map.begin(); it != the_map.end(); it++ )
      cout << it->first << '=' << it->second << endl;
  }

  template <class inputiterator, class outputiterator, class predicate>
  outputiterator copy_if(inputiterator first, inputiterator last, outputiterator result, predicate pred)
  {
    inputiterator currentin = first;
    outputiterator currentout = result;
    while (currentin != last) {
      if (pred(*currentin)) {
        *currentout = *currentin;
        ++currentout;
        ++currentin;
      } else {
        ++currentin;
      }
    }
    return currentout;
  }
  
  // Filesystem predicates used to validate command-line path arguments.
  //
  // These exist because the two older helpers above cannot tell a file from a
  // directory: file_exists() is ifstream-based and succeeds on a directory on
  // both macOS and Linux, and directory_exists() only checks that stat()
  // succeeds, so it is true for a plain file too. Validating a user's -r/-o
  // argument needs the distinction, so these use stat() and test the mode bits.
  //
  // All of them follow symlinks (stat, not lstat) -- a reference or read file
  // given as a symlink is a perfectly ordinary way to invoke breseq.
  inline bool path_exists(const string& path)
  {
    struct stat st;
    return ::stat(path.c_str(), &st) == 0;
  }

  inline bool is_regular_file(const string& path)
  {
    struct stat st;
    return (::stat(path.c_str(), &st) == 0) && S_ISREG(st.st_mode);
  }

  inline bool is_directory(const string& path)
  {
    struct stat st;
    return (::stat(path.c_str(), &st) == 0) && S_ISDIR(st.st_mode);
  }

  inline bool is_readable(const string& path)
  {
    return ::access(path.c_str(), R_OK) == 0;
  }

  inline bool is_writable_directory(const string& path)
  {
    return is_directory(path) && (::access(path.c_str(), W_OK) == 0);
  }

  // The closest ancestor of path that actually exists, or "" if even the
  // filesystem root does not resolve. Used to decide whether an OUTPUT path
  // could be created: create_path() is mkdir -p, so a deep path whose parent
  // does not exist yet is still perfectly valid as long as some ancestor of it
  // is a writable directory.
  //
  // A relative path with no '/' left resolves to "." (the current directory),
  // matching path_to_dirname().
  inline string nearest_existing_ancestor(string path)
  {
    // Strip any trailing slashes so "dir/" and "dir" behave the same.
    while ((path.size() > 1) && (path[path.size()-1] == '/'))
      path.resize(path.size()-1);

    while (true) {
      if (path_exists(path)) return path;

      string::size_type slash = path.rfind('/');
      if (slash == string::npos) return is_directory(".") ? "." : "";
      if (slash == 0) return is_directory("/") ? "/" : "";   // absolute path, root is next

      path.resize(slash);
    }
  }

  // Portable replacement for the Unix `which` command: returns the first entry
  // in $PATH for which "<dir>/<program>" is an executable regular file, or ""
  // if none is found. Reads $PATH fresh on every call so any PATH the caller
  // has set (e.g. get_bin_path() prepended) is honored. Avoids depending on the
  // `which` binary being installed, and never runs a subshell.
  inline string which(const string& program)
  {
    if (program.empty()) return "";

    // A name containing '/' is treated as a path, matching `which`.
    if (program.find('/') != string::npos) {
      struct stat st;
      if (::access(program.c_str(), X_OK) == 0 &&
          ::stat(program.c_str(), &st) == 0 && S_ISREG(st.st_mode))
        return program;
      return "";
    }

    const char* path_env = getenv("PATH");
    if (path_env == NULL || path_env[0] == '\0') return "";

    vector<string> dirs = split(path_env, ":");
    for (size_t i = 0; i < dirs.size(); i++) {
      string dir = dirs[i].empty() ? "." : dirs[i];   // POSIX: empty entry == "."
      string candidate = dir + "/" + program;
      struct stat st;
      if (::access(candidate.c_str(), X_OK) == 0 &&
          ::stat(candidate.c_str(), &st) == 0 && S_ISREG(st.st_mode))
        return candidate;
    }
    return "";
  }

  inline string SYSTEM_CAPTURE(string command, bool silent = false)
	{
    if (!silent) cout << "[system] " << command << endl;
    
		// Open the command for reading.
    string piped_command = command + " 2>&1";
		FILE *fp = popen(piped_command.c_str(), "r");
		assert(fp != NULL);
    
		// Read the output a line at a time
		stringstream ss;
		char path[1035];
		while (fgets(path, sizeof (path) - 1, fp) != NULL)
		{
			ss << path;
		}
    
		// Close
		pclose(fp);
    
    // Delete the trailing line ending as a convenience for 'which'
    string s = ss.str();
    size_t line_break_pos = s.rfind("\n");
    if (line_break_pos != string::npos) 
      s.erase(line_break_pos);
		return s;
	}

inline int32_t fprintf(ostream &os, const char *format,...) {
  int32_t ret_val;
  char buffer[32000];

  va_list p_args;

  const size_t &size = sizeof(buffer) - 1;
  va_start(p_args, format);
  ret_val = vsnprintf(buffer, size, format, p_args);
  va_end(p_args);

  buffer[size] = '\0';

  os.write(buffer, string(buffer).size());

  return ret_val;
}

inline int32_t sprintf(string &value, const char *format,...) {
  int32_t ret_val;
  char buffer[32000];

  va_list p_args;

  const size_t &size = sizeof(buffer) - 1;
  va_start(p_args, format);
  ret_val = vsnprintf(buffer, size, format, p_args);
  va_end(p_args);

  buffer[size] = '\0';

  value = buffer;

  return ret_val;
}

template <typename T, typename U>
inline bool map_comp_second(const pair<T, U> & lhs, const pair<T, U> &rhs) { return lhs.second < rhs.second;}

template<typename T> inline void SYSTEM_CAPTURE(T out_itr, string command, bool silent = false)
{
  if (!silent) cout << "[system] " << command << endl;

  // Open the command for reading.
  string piped_command = command + " 2>&1";
  FILE *fp = popen(piped_command.c_str(), "r");
  assert(fp != NULL);

  // Read the output a line at a time
  char str[1035];
  while (fgets(str, sizeof (str) - 1, fp) != NULL)
  {
    const char *pch = strchr(str, '\n');
    if (pch != NULL) {
      str[pch-str] = '\0';
    }
    *out_itr++ = str;
  }
  // Close
  pclose(fp);
}

class cKeyValuePair : public string
{
  public:
    cKeyValuePair(const string &line, const char split_chr);

    bool   valid(void)  const;
    string get_key(void)   const;
    string get_value(void) const;

  private:
    char   _split_chr;
    string _key;
    string _value;
};

inline cKeyValuePair::cKeyValuePair(const string &line, const char split_chr)
  : string(line)
  , _split_chr(split_chr)
  , _key(line.substr(0, line.find(split_chr)))
  , _value(line.substr(line.find(split_chr) + 1))
{}

inline bool cKeyValuePair::valid(void) const
{ return count(this->begin(), this->end(), _split_chr) >= 1 && _key.size() && _value.size(); }

inline string cKeyValuePair::get_key() const
{ return _key; }

inline string cKeyValuePair::get_value() const
{ return _value; }

class cString : public string
{
  public:
    template<class T> cString(const T &val) : string(val) {}
    cString(const char *format,...);
    cString() : string ("") {}

    bool   starts_with(const string &prefix) const;
    bool   ends_with(const string &suffix) const;
    bool   contains(const char chr)const
    ;
    cString remove_ending(const string &suffix);
    cString remove_starting(const string &prefix);
    cString trim_ends_of(const char val);
    cString& escape_shell_chars(void);
    cString& escape_spaces(void);

    cString get_base_name() const;
    cString get_base_name_no_extension(bool remove_all_extensions = false, bool one_name_for_pair = false) const;
    cString get_base_name_unzipped() const;
    cString get_file_extension() const;
    cString get_directory_path() const;

};

inline cString::cString(const char *format,...)
{
  char buffer[64000];

  va_list p_args;

  const size_t &size = sizeof(buffer) - 1;
  va_start(p_args, format);
  size_t chars_written = vsnprintf(buffer, size, format, p_args);
  va_end(p_args);

  ASSERT(chars_written < size, "Formatting string exceeded maximum of 64000 characters or had another error.")
  
  *this = buffer;
}

inline bool cString::starts_with(const string &prefix) const
{
  if (this->find(prefix) == 0) {
    return true;
  } else {
    return false;
  }
}

inline bool cString::ends_with(const string &suffix) const
{
  if (this->size() < suffix.size()) {
    return false;
  } else {
    return this->substr(this->size() - suffix.size(), suffix.size()) == suffix;
  }
}

inline cString cString::remove_ending(const string &suffix)
{
  if (this->ends_with(suffix))
    this->erase(this->size() - suffix.size());
  return *this;
}

inline cString cString::remove_starting(const string &prefix)
{
  if (this->starts_with(prefix))
    this->erase(0, prefix.size());
  return *this;
}

inline cString cString::trim_ends_of(const char val)
{
  for (size_t i = 0; (*this)[i] == val; this->erase(i++, 1)) {}
  for (size_t i = this->size() - 1; (*this)[i] == val; this->erase(i--)) {}
  return *this;
}

//! Returns file name and extension, removes any directory path beforehand.
inline cString cString::get_base_name() const
{
  // If it's a full path then we hit a slash last
  size_t pos = this->rfind('/');
  if (pos != string::npos)
    return this->substr(pos + 1);
  
  // If it is just a file name after a colon (e.g., no-download:file.fastq)
  pos = this->rfind(':');
  if (pos != string::npos)
    return this->substr(pos + 1);
  
  return *this;
}

//! Returns file name with no extension, removes any directory path beforehand.
//  input.1.gd
//  remove_all_extensions = TRUE removes everything past the first period  => input
//  remove_all_extensions = FALSE removes only the last period and beyond   => input.1
inline cString cString::get_base_name_no_extension(bool remove_all_extensions, bool one_name_for_pair) const
{
  cString this_return = this->get_base_name();
  
  if (one_name_for_pair) {
    this_return = substitute(this_return, "_R1_", "_RX_");
    this_return = substitute(this_return, "_R2_", "_RX_");
    this_return = substitute(this_return, "_R1.", "_RX.");
    this_return = substitute(this_return, "_R2.", "_RX.");
  }
  
  size_t pos;
  
  if (remove_all_extensions) 
    pos = this_return.find('.');
  else
    pos = this_return.rfind('.');
  
  if (pos == string::npos)
    return this_return;
  else
    return this_return.substr(0, pos);
}
  
inline cString cString::get_base_name_unzipped() const
{
  cString this_return = this->get_base_name();
  this_return.remove_ending(".gz");
  this_return.remove_ending(".zip");
  return this_return;
}


inline cString cString::get_file_extension() const
{
  const size_t n = this->rfind('.');
  if (n != string::npos) {
    return this->substr(n+1);
  } else {
    return "";
  }
}

inline bool cString::contains(const char chr) const
{
  return this->find(chr) != string::npos;
}

inline cString cString::get_directory_path() const
{
  size_t pos = this->rfind('/');
  if (pos == string::npos) {
    return "./";
  } else {
    return this->substr(0, pos);;
  }
}

inline cString& cString::escape_shell_chars(void) {
  cString& value = *this;
  char escapees[] = {'<', '>', '|', '&', ';', '\0'};
  cString temp;

  for(uint32_t i = 0; i < value.size(); ++i) {
    char found = '\0';
    for(uint32_t j = 0; escapees[j]; ++j) {
      if (value[i] == escapees[j]) {
        found = escapees[j];
        break;
      }
    }
    if (found) {
      temp += '\\';
    }
    temp += value[i];
  }

  *this = temp;

  return *this;
}

// handles file that may or may not be gzipped
//
// This IS-A std::iostream (rather than merely owning one), so it is a drop-in
// replacement for std::fstream/std::ifstream at a call site: operator<< and
// operator>>, breseq::getline(), eof(), fail(), good() and close() all work on
// it directly. That matters for reference sequence files, where the same object
// is used both as a bare stream (e.g. cReferenceSequences::ReadGFF/WriteGFF)
// and through the helper methods of cFastaFile, which derives from this.
//
// On INPUT, compression is detected from the file's magic bytes rather than its
// name, so a gzipped file is read transparently whatever it is called (NCBI, for
// example, serves references as '.gbff.gz' / '.fna.gz'). On OUTPUT, it gzips
// only when the file name ends in '.gz', so plain-text outputs are unchanged.
class flexgzfstream : public std::iostream {
protected:
  // Only one of these is ever attached as the stream buffer; the other stays
  // closed. They are members (rather than a heap-allocated stream) so that
  // their destructors run -- pgzstreambuf::~pgzstreambuf() calls close(), which
  // is what flushes any buffered output and finishes the gzip stream.
  pgzstreambuf m_gzbuf;
  std::filebuf m_filebuf;

  // Always points at *this. Kept so that code written against the older
  // pointer-holding version of this class still reads correctly (see cFastqFile).
  std::iostream* m_stream;

public:
  flexgzfstream() : std::iostream(NULL), m_stream(this) {}

  flexgzfstream(const char * file_name, std::ios::openmode mode, unsigned int num_threads = 1)
    : std::iostream(NULL), m_stream(this)
  {
    open(file_name, mode, num_threads);
  }

  void open(const char * file_name, std::ios::openmode mode, unsigned int num_threads = 1)
  {
    bool use_gzip = false;
    if ( (mode & ios::in) && file_is_gzipped(file_name)) {
      use_gzip = true;
    } else if ( (mode & ios::out) && (cString(file_name).get_file_extension() == "gz")) {
      use_gzip = true;
    }

    // Note: basic_ios::rdbuf() calls clear(), so it must come before any
    // setstate() reporting a failure to open.
    if (use_gzip) {
      rdbuf(&m_gzbuf);
      if (!m_gzbuf.open(file_name, mode, num_threads)) setstate(std::ios::badbit);
    } else {
      rdbuf(&m_filebuf);
      if (!m_filebuf.open(file_name, mode)) setstate(std::ios::badbit);
    }

    ASSERT(!fail(), "Could not open file: " +  std::string(file_name));
  }

  void close()
  {
    if (m_gzbuf.is_open()) m_gzbuf.close();
    if (m_filebuf.is_open()) m_filebuf.close();
  }

  std::iostream * get_stream() { return this; }
};

//! Used to add types that will print with a specified precision
struct formatted_double {
  
  double  _value;     //actual value
  uint8_t _precision; //number of digits past zero to print
  bool _use_scientific;
  
  //! Constructor.
  formatted_double(const double v, const uint8_t p=1, const bool use_scientific=false)
  : _value(v), _precision(p), _use_scientific(use_scientific) {}
  
  virtual ~formatted_double() { }
  
  string to_string() const {
    return breseq::to_string(_value, _precision, _use_scientific);
  }
  
};

// For writing formatted_doubles
inline ostream &operator<<( ostream &out, const formatted_double &fd ) {
  out << fd.to_string();
  return out;
}
  
//! Runs a command through /bin/sh and returns its wait status, as system() does.
//!
//! Used in place of system() because Apple's C library holds one process-wide lock for the whole
//! of a system() call, so a command issued from a second thread does not START until the first
//! thread's command has exited. That made the main thread wait for a copy number prediction that
//! had been started in the background precisely so that it would not. Here each caller waits only
//! for its own child.
//!
//! Like system(), SIGINT and SIGQUIT are ignored in this process while any command is running
//! (the terminal sends them to the command as well, and its failure is then reported in the
//! normal way). Signal dispositions belong to the process, hence the count of running commands.
inline int system_without_global_lock(const char* command)
{
  static std::mutex s_mutex;
  static int s_running = 0;
  static struct sigaction s_saved_int, s_saved_quit;

  posix_spawnattr_t attr;
  posix_spawnattr_init(&attr);
  {
    std::lock_guard<std::mutex> lock(s_mutex);
    if (s_running++ == 0) {
      struct sigaction ignore;
      memset(&ignore, 0, sizeof(ignore));
      ignore.sa_handler = SIG_IGN;
      sigemptyset(&ignore.sa_mask);
      sigaction(SIGINT, &ignore, &s_saved_int);
      sigaction(SIGQUIT, &ignore, &s_saved_quit);
    }
    // The command gets the dispositions this process had before it began ignoring them.
    sigset_t to_default;
    sigemptyset(&to_default);
    if (s_saved_int.sa_handler != SIG_IGN) sigaddset(&to_default, SIGINT);
    if (s_saved_quit.sa_handler != SIG_IGN) sigaddset(&to_default, SIGQUIT);
    posix_spawnattr_setsigdefault(&attr, &to_default);
    posix_spawnattr_setflags(&attr, POSIX_SPAWN_SETSIGDEF);
  }

  char* const argv[] = { const_cast<char*>("sh"), const_cast<char*>("-c"), const_cast<char*>(command), NULL };
  pid_t pid;
  int status = -1;
  if (posix_spawn(&pid, "/bin/sh", NULL, &attr, argv, ::environ) == 0) {
    while (waitpid(pid, &status, 0) == -1) {
      if (errno != EINTR) { status = -1; break; }
    }
  }
  posix_spawnattr_destroy(&attr);

  {
    std::lock_guard<std::mutex> lock(s_mutex);
    if (--s_running == 0) {
      sigaction(SIGINT, &s_saved_int, NULL);
      sigaction(SIGQUIT, &s_saved_quit, NULL);
    }
  }
  return status;
}

inline int SYSTEM(string command, bool silent = false, bool ignore_errors = false, bool escape_shell_chars = true)
{
  if (escape_shell_chars) {
    command = cString(command).escape_shell_chars();
  }
  if (!silent) cerr << "[system] " << command << endl;
  int return_value = system_without_global_lock(command.c_str());
  
  string error_message = "Error running command:\n[system] " + command + "\nResult code: " + to_string(return_value);
  if (ignore_errors)
  {
    if (return_value != 0) cerr << error_message;
  }
  else
  {
    ASSERT(return_value == 0, error_message);
  }
  return return_value;
}

//! Writes a gnuplot script to a temp file and runs it via SYSTEM(), getting
//! the same fail-loud (ASSERT on nonzero exit) behavior for free: gnuplot,
//! given a script as a file argument, exits nonzero on a script error.
inline void run_gnuplot_script(const string& script_text, const string& script_file_name, const string& log_file_name)
{
  ofstream script_file(script_file_name.c_str());
  script_file << script_text;
  script_file.close();

  string command = "gnuplot " + double_quote(script_file_name) + " > " + double_quote(log_file_name) + " 2>&1";
  SYSTEM(command, false, false, false);

  remove(script_file_name.c_str());
}

//! Injects a CSS rule into a gnuplot-generated SVG file so it scales to fill
//! its container width (preserving aspect ratio) instead of displaying at its
//! native pixel size -- both when opened directly in a browser and when
//! embedded via <img>. CSS width/height properties take precedence over the
//! SVG's own width/height presentation attributes, so this works without
//! needing to change how gnuplot sizes the canvas.
inline void make_svg_responsive(const string& svg_file_name, uint32_t max_width_px = 1200)
{
  ifstream in(svg_file_name.c_str());
  if (!in.good()) return;
  stringstream buffer;
  buffer << in.rdbuf();
  in.close();
  string content = buffer.str();

  size_t pos = content.find("<title>Gnuplot</title>");
  if (pos == string::npos) return;
  content.insert(pos, "<style>:root{width:100%;max-width:" + to_string(max_width_px)
                       + "px;height:auto;display:block;margin:0 auto;}</style>\n");

  ofstream out(svg_file_name.c_str());
  out << content;
}

inline string remove_file(string path, bool silent = false, bool ignore_errors = false)
{
  //remove(path.c_str()); // @JEB this does not work with wildcards
  // If path contains a glob pattern, quote only the directory portion (so
  // paths with spaces are handled correctly) and leave the filename pattern
  // unquoted so the shell can expand it.
  string command;
  if (path.find_first_of("*?[") != string::npos) {
    size_t slash_pos = path.find_last_of('/');
    if (slash_pos != string::npos) {
      command = "rm -f " + double_quote(path.substr(0, slash_pos)) + "/" + path.substr(slash_pos + 1);
    } else {
      command = "rm -f " + path;
    }
  } else {
    command = "rm -f " + double_quote(path);
  }
  SYSTEM(command, silent, ignore_errors);
  return path;
}

inline string remove_folder(string path, bool silent = false, bool ignore_errors = false)
{
  //remove(path.c_str()); // @JEB this does not work with wildcards
  SYSTEM("rm -rf " + double_quote(path), silent, ignore_errors);
  return path;
}

template<uint32_t nth_place> double roundp(double value) {
  return floor(value * nth_place + 0.5f) / nth_place;
}

//! Most generic form of these functions used by both cReferenceSequence and pileup_base
//!
//! Handles complete parsing for seq_id:start.insert_start-end.insert_end form.
//!
//! This function also deals with some problem cases:
//! * Removes commas from start and end (but not seq_id)
//! * If there is only a start and no end, sets end to start
//! * Substitutes different types of dashes to hyphens

inline void parse_region(const string& region, string& target_name, uint32_t& start_pos_1, uint32_t& end_pos_1, uint32_t& insert_start, uint32_t& insert_end)
{
  insert_start = 0;
  insert_end = 0;
        
  size_t start = 0;
  size_t end = 0;
  
  string start_pos_1_string;
  string insert_start_string("0");
  string end_pos_1_string;
  string insert_end_string("0");
  
  // Split on colon
  vector<string> colon_split_list = split(region, ":");
  ASSERT(colon_split_list.size() == 2, "Expected exactly one colon in region string:" + region);
  
  // Save region
  target_name = colon_split_list[0];
  
  // Fix hyphen variants and remove commas
  colon_split_list[1] = substitute(colon_split_list[1], "–", "-");
  colon_split_list[1] = substitute(colon_split_list[1], ",", "");
  
  // Split on hyphen
  vector<string> start_end_split_list = split(colon_split_list[1], "-");
  ASSERT(start_end_split_list.size() <= 2, "Expected no more than one hyphen in start-end portion of region string:" + region);

  // We always have a start
  {
    // Split start on periods
    vector<string> start_split_list = split(start_end_split_list[0], ".");
    ASSERT(start_split_list.size() <= 2, "Expected no more than one period in start of region string:" + region);
    
    // Save start and insert start
    start_pos_1_string = start_split_list[0];
    if (start_split_list.size() == 2) insert_start_string = start_split_list[1];
  }
  
  // We may or may not have an end...
  if (start_end_split_list.size()==1) {
    // No end, copy start!
    end_pos_1_string = start_pos_1_string;
    insert_end_string = insert_start_string;
  } else {
    // Split end on periods
    vector<string> end_split_list = split(start_end_split_list[1], ".");
    ASSERT(end_split_list.size() <= 2, "Expected no more than one period in end of region string:" + region);
    
    // Save end and insert end
    end_pos_1_string = end_split_list[0];
    if (end_split_list.size() == 2) insert_end_string = end_split_list[1];
  }
    
  start_pos_1 = from_string<uint32_t>(start_pos_1_string);
  end_pos_1 = from_string<uint32_t>(end_pos_1_string);
  
  insert_start = from_string<uint32_t>(insert_start_string);
  insert_end = from_string<uint32_t>(insert_end_string);
}

//! Short form for when there is no extended insert_start or insert_end
inline void parse_region(const string& region, string& target_name, uint32_t& start_pos_1, uint32_t& end_pos_1)
{
  uint32_t temp_insert_start, temp_insert_end;
  parse_region(region, target_name, start_pos_1, end_pos_1, temp_insert_start, temp_insert_end);
}


} // breseq

#endif
