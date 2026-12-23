//    --------------------------------------------------------------------
//
//    This file is part of Luna.
//
//    LUNA is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    Luna is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with Luna. If not, see <http://www.gnu.org/licenses/>.
//
//    Please see LICENSE.txt for more details.
//
//    --------------------------------------------------------------------

#include "luna.h"
#include "db/db.h"
#include <iomanip>

#include "optdefs.h"

extern globals global;

optdefs_t::optdefs_t()
{
  init();
}

void optdefs_t::init()
{
  domains.clear();
  domain2opt.clear();
  odesc.clear();
  otype.clear();
  labels.clear();

  // register all known options, by group: listed by 'luna -h options'.
  // nb. tests/check_options.py checks these against cmd_t::parse_special()

  labels[ "inputs" ] = "Sample lists and inputs";
  labels[ "logging" ] = "Logging";
  labels[ "param" ] = "Parameter files";
  labels[ "signals" ] = "Signals and EDFs";
  labels[ "annotations" ] = "Annotations";
  labels[ "metadata" ] = "Annotation meta-data";
  labels[ "aliasing" ] = "Channel and annotation labels";
  labels[ "epochs" ] = "Epochs";
  labels[ "datetimes" ] = "Dates and times";
  labels[ "scripts" ] = "Scripts";
  labels[ "staging" ] = "Sleep stages";
  labels[ "types" ] = "Channel types";
  labels[ "outputs" ] = "Text-table (-t) outputs";
  labels[ "numeric" ] = "Numeric methods and frequency bands";
  labels[ "misc" ] = "Miscellaneous";

  
  // ID inclusion/exclusion
  add( "inputs", "id" , OPT_STRVEC_T , "Select these IDs from the sample list" );
  add( "inputs", "skip" , OPT_STRVEC_T , "Skip these IDs from the sample list" );  
  add( "inputs", "vars" , OPT_FILE_T , "Specify file(s) of individual-specific variables" );
  add( "inputs", "ids" , OPT_FILE_T , "File to remap IDs (tab-delimited: sample-list ID, new ID)" );
  add( "inputs", "exclude" , OPT_FILE_T , "File of IDs to exclude" );
  add( "inputs", "include" , OPT_FILE_T , "File of IDs to include" );
  add( "inputs", "path" , OPT_PATH_T , "Folder that relative paths in the sample list are relative to" );
  add( "inputs", "loc-path" , OPT_BOOL_T , "Set 'path' to the folder containing the sample list" );
  add( "inputs", "preload" , OPT_BOOL_T , "Read all EDF(+) records on first attaching (default F)" );
  add( "inputs", "workers" , OPT_INT_T , "Process the sample list with this many parallel workers (needs file output)" );

  // logging
  add( "logging" , "verbose" , OPT_BOOL_T , "Enable verbose logging, including full command options (default F)" );
  add( "logging" , "silent" , OPT_BOOL_T , "Suppress console logging" );
  add( "logging" , "log" , OPT_FILE_T , "Write console output to this file" );
  add( "logging", "write-log" , OPT_BOOL_T , "Enable/disable writing the log file" );
  add( "logging" , "mirror" , OPT_BOOL_T , "Mirror inputs in console log" );
  add( "logging", "worker-progress" , OPT_BOOL_T , "Show a progress line when using workers (default T)" );

  // parameter files
  add( "param" , "param-spaces" , OPT_BOOL_T , "Allow space-delimiters in parameter files (default T)" );
  add( "param" , "param-equals" , OPT_BOOL_T , "Allow equal-delimiters in parameter files (default T)" );
  add( "param" , "register-specials" , OPT_BOOL_T , "Register default special variables (default T)" );
  
  // reading EDFs
  add( "signals", "force-edf" , OPT_BOOL_T , "Read EDF+ as EDF (i.e. ignore gaps, annotations)");
  add( "signals", "clear-reserved" , OPT_BOOL_T , "Clear EDF reserved header and signal fields on input (preserve EDF+C/EDF+D)");
  add( "signals", "sig" , OPT_STRVEC_T , "Signal(s) to load from the EDF (repeats add to the list)" );
  add( "signals", "drop" , OPT_STRVEC_T , "Signal(s) to exclude when loading the EDF (repeats add to the list)" );
  add( "signals", "order-signals" , OPT_BOOL_T , "Order signals alphabetically" );
  add( "signals", "anon" , OPT_BOOL_T , "Do not read EDF header IDs" );
  add( "signals", "fix-edf" , OPT_BOOL_T , "Attempt to correct truncated/extended EDFs" );  
  add( "signals", "digital" , OPT_BOOL_T , "(debug-mode) read digital values, do not map to physical values" );
  add( "signals", "force-digital-minmax" , OPT_BOOL_T , "(debug-mode) Force digital min/max (if it is invalid)" );
  add( "signals", "force-digital-min" , OPT_INT_T , "(debug-mode) Force digital min value" );
  add( "signals", "force-digital-max" , OPT_INT_T , "(debug-mode) Force digital max value" );
  
  // annotations
  add( "annotations", "keep-annot-spaces" , OPT_BOOL_T , "Keep spaces as is for annotation labels" );
  add( "annotations", "add-ellipsis" , OPT_BOOL_T , "Mark 0-duration intervals as '...' (WRITE-ANNOTS --> .annot)" );  
  add( "annotations", "class-instance-delimiter" , OPT_CHAR_T , "Annotation class/instance delimiter, default = :" );
  add( "annotations", "combine-annots" , OPT_BOOL_T , "Combine annotation class, instance and channel into one label (on if given any value)" );
  add( "annotations", "combine-annots-inst" , OPT_BOOL_T , "As combine-annots, but only class and instance" );
  add( "annotations", "combine-annots-channel" , OPT_BOOL_T , "As combine-annots, but only class and channel" );
  add( "annotations", "combine-annots-delimiter" , OPT_CHAR_T , "Character used by the combine-annots options (default _)" );
  add( "annotations", "annot-segment" , OPT_CHAR_T , "Single-character label for EDF+D segments, from SEGMENTS annot (default: segment)" );
  add( "annotations", "annot-gap" , OPT_CHAR_T , "Single-character label for EDF+D gaps, from SEGMENTS annot (default: gap)" );
  add( "annotations", "annot-span-gaps" , OPT_BOOL_T , "For discontinuous EDFs, allow annotations to span gaps [currently not used]" );
  add( "annotations", "annot-whitelist" , OPT_BOOL_T , "Only read annotations that have an explicit remap" );
  add( "annotations", "annot-unmapped" , OPT_BOOL_T , "Only read annotations that do not have an explicit remap" );
  add( "annotations", "edf-annot-class" , OPT_STRVEC_T , "For EDF+ annotations, treat these as full classes" );
  add( "annotations", "edf-annot-class-all" , OPT_BOOL_T , "Treat all EDF+ annotations as full classes (edf-annot-class=*)" );
  add( "annotations", "tab-only" , OPT_BOOL_T , "Set to F to allow space-delimiters in .annot files" );
  add( "annotations", "inst-hms" , OPT_BOOL_T , "If T, set blank annotation instances to hh:mm:ss" );
  add( "annotations", "force-inst-hms" , OPT_BOOL_T , "If T, force all annotation instances to hh:mm:ss" );
  add( "annotations", "skip-edf-annots" , OPT_BOOL_T , "Skip any EDF+ annotations" );
  add( "annotations", "skip-sl-annots" , OPT_BOOL_T , "Skip any sample-list annotations" );
  add( "annotations", "skip-sl-edfs" , OPT_BOOL_T , "Skip sample-list EDFs, i.e. treat as annotation-only (as if EDF field were '.')" );
  add( "annotations", "annot-time-wrap" , OPT_BOOL_T , "Wrap undated annotation clock-times to the next day when within the EDF duration (default T)" );
  add( "annotations", "skip-annots" , OPT_BOOL_T , "Skip all annotations: sample-list, EDF+ and annot-file" );
  add( "annotations", "skip-all-annots" , OPT_BOOL_T , "Same as skip-annots" );
  add( "annotations", "skip-bad-tals" , OPT_BOOL_T , "Skip malformed EDF+ annotation (TAL) entries with a warning, rather than halt (default F)" );
  add( "annotations", "drop-annots-past-end" , OPT_BOOL_T , "Drop annotations starting at or after the EDF end (default T; F for annotation-only inputs)" );
  add( "annotations", "annot-file" , OPT_FILE_T , "One or more additional annotation files" );
  add( "annotations", "annot" , OPT_STRVEC_T , "Only load these annotations(s) based on class ID ('.' for all)" );
  add( "annotations", "raw-annot" , OPT_STRVEC_T , "As annot option, but without label sanitization ('.' for all)" );
  add( "annotations", "ignore-annot" , OPT_STRVEC_T , "Exclude these annotations ('.' for all)" );
  add( "annotations", "ignore-raw-annot" , OPT_STRVEC_T , "As ignore-annot, but w/out label sanitization" );
  add( "annotations", "annot-remap" , OPT_BOOL_T , "If F, wipe all stage/preloaded annotation remappings" );
  add( "annotations", "nsrr-remap" , OPT_BOOL_T , "If T, add in extra NSRR-centric annotation remappings" );

  // annotation meta-date
  add( "metadata", "annot-keyval" , OPT_CHAR_T , "Assignment for key=value annotation meta-data (default '=')");
  add( "metadata", "annot-meta-delim1" , OPT_CHAR_T , "Delimiter for annotation meta-data (default ';')" );
  add( "metadata", "annot-meta-delim2" , OPT_CHAR_T , "Alternate delimiter for annotation meta-data (default '|')" );
  add( "metadata", "annot-meta-default-num" , OPT_BOOL_T , "Assume annotation meta-data is numeric unless told otherwise (default F)" );
  add( "metadata", "num-atype" , OPT_STRVEC_T , "Specify numeric metadata type(s)" );
  add( "metadata", "str-atype" , OPT_STRVEC_T , "Specify string metadata type(s)" );
  add( "metadata", "txt-atype" , OPT_STRVEC_T , "Same as str-atype" );
  add( "metadata", "int-atype" , OPT_STRVEC_T , "Specify integer metadata type(s)" );
  add( "metadata", "bool-atype" , OPT_STRVEC_T , "Specify boolean metadata type(s)" );

  // aliasing/remapping
  add( "aliasing", "alias" , OPT_STR_T , "Channel alias primary|alias1|alias2|..." );
  add( "aliasing", "remap" , OPT_STR_T , "Annotation remapping: primary|alias1|alias2|..." );
  add( "aliasing", "retain-case" , OPT_BOOL_T , "If aliasing a primary, retain input case (default F)" );
  add( "aliasing", "sanitize" , OPT_BOOL_T , "Replace special characters in labels (signals & annots) (default T)" );
  add( "aliasing", "spaces" , OPT_CHAR_T , "Character to replace spaces with; default = _" );
  add( "aliasing", "upper" , OPT_BOOL_T , "Set signal labels to uppercase" );
  add( "aliasing", "keep-spaces" , OPT_BOOL_T , "Keep spaces as is for channel & annotation labels" );
  add( "aliasing", "keep-channel-spaces" , OPT_BOOL_T , "Keep spaces as is for channel labels" );

  // epochs
  add( "epochs", "epoch-check" , OPT_INT_T , "Tolerance of EDF/.eannot epoch check (default 5)" );
  add( "epochs", "epoch-len" , OPT_INT_T , "Set default epoch length (seconds, default 30)" );

  // times/dates
  add( "datetimes", "date-format" , OPT_SPECIAL_T , "Set input date format (MDY, DMY or YMD)" );
  add( "datetimes", "write-date-format" , OPT_SPECIAL_T , "Set output date format (MDY, DMY or YMD) - currently not used" );
  add( "datetimes", "edf-date-format" , OPT_SPECIAL_T , "Set input EDF header date format (MDY, DMY or YMD)" );
  add( "datetimes", "starttime" , OPT_TIME_T , "Force EDF start time" );
  add( "datetimes", "startdate" , OPT_DATE_T , "Force EDF start date" );
  add( "datetimes", "start-file" , OPT_FILE_T , "Set EDF start dates/times from a file: columns ID, START_DATE and/or START_TIME" );
  add( "datetimes", "detect-times" , OPT_BOOL_T , "For annotation-only inputs, set start time and duration from the annotations (default T)" );
  add( "datetimes", "assume-pm-start" , OPT_INT_T , "Shift +12 hours if EDF starts in the AM at or after this hour (set 'n' to turn off)" );
  add( "datetimes", "default-starttime" , OPT_TIME_T , "Set default start time for EDFs" );
  add( "datetimes", "no-default-starttime" , OPT_BOOL_T , "Do not apply a default start time" );
  add( "datetimes", "default-startdate" , OPT_DATE_T , "Set default start date for EDFs" );
  add( "datetimes", "no-default-startdate" , OPT_BOOL_T , "Do not apply a default start date" );
  add( "datetimes", "sec-dp" , OPT_INT_T , "Decimal places for annotation time outputs (default 3)" );

  
  // scripts
  add( "scripts", "wildcard" , OPT_CHAR_T , "Set ID wildcard character; default = ^" );
  add( "scripts", "show-assignments" , OPT_BOOL_T , "Log all variable assignments" );
  add( "scripts", "add" , OPT_STRVEC_T , "Include these conditional [[blocks]] of a script" );

  // staging
  add( "staging", "ss-prefix" , OPT_STR_T , "Set sleep-stage prefix (e.g. pN1, pN2, etc)" );
  add( "staging", "ss-pops" , OPT_BOOL_T , "Implies ss-prefix=p" );
  add( "staging", "ss-soap" , OPT_BOOL_T , "Implies ss-prefix=s" );
  add( "staging", "assume-stage-duration" , OPT_BOOL_T , "Assume 0-duration sleep stages are of epoch-duration (default T)" );

  // channel types
  add( "types", "ch-match" , OPT_STRVEC_T , "Specify partial channel-type match(es) (type|label1|label2)" );
  add( "types", "ch-exact" , OPT_STRVEC_T , "Specify exact channel-type match(es) (type|label1|label2)" );
  add( "types", "ch-clear" , OPT_BOOL_T , "Wipe channel-type information" );
  
  // general output options
  add( "outputs", "tt-prefix" , OPT_STR_T , "Tag to add to start of -t output filenames" );
  add( "outputs", "tt-suffix" , OPT_STR_T , "Tag to add to end of -t output filenames" );
  add( "outputs", "tt-prepend" , OPT_STR_T , "Same as tt-prefix" );
  add( "outputs", "tt-append" , OPT_STR_T , "Same as tt-suffix" );
  add( "outputs", "compressed" , OPT_BOOL_T , "Force all -t output to be compressed (T) or not (F)" );

  // stats/numeric
  add( "numeric", "srand" , OPT_INT_T , "Set random seed (long unsigned int)" );
  add( "numeric", "legacy-hjorth" , OPT_BOOL_T , "Use legacy Hjorth complexity calculation" );
  add( "numeric", "slow" , OPT_NUM_INTERVAL_T , "Set SLOW [lwr,upr) band (default 0.5-1)" );
  add( "numeric", "delta" , OPT_NUM_INTERVAL_T , "Set DELTA [lwr,upr) band (default 1-4)" );
  add( "numeric", "theta" , OPT_NUM_INTERVAL_T , "Set THETA [lwr,upr) band (default 4-8)" );
  add( "numeric", "alpha" , OPT_NUM_INTERVAL_T , "Set ALPHA [lwr,upr) band (default 8-12)" );
  add( "numeric", "sigma" , OPT_NUM_INTERVAL_T , "Set SIGMA [lwr,upr) band (default 12-15)" );
  add( "numeric", "beta" , OPT_NUM_INTERVAL_T , "Set BETA [lwr,upr) band (default 15-30)" );
  add( "numeric", "gamma" , OPT_NUM_INTERVAL_T , "Set GAMMA [lwr,upr) band (default 30-50)" );
  add( "numeric", "total" , OPT_NUM_INTERVAL_T , "Set TOTAL [lwr,upr) band (default 0.5-50)" );
  add( "numeric", "band" , OPT_SPECIAL_T , "Redefine any named band: band=LABEL,lwr,upr" );
  add( "numeric", "hilbert-exact" , OPT_BOOL_T , "Use an exact-length FFT for the Hilbert transform, i.e. no zero-padding (default F)" );
  add( "numeric", "legacy-resample" , OPT_BOOL_T , "Resample with libsamplerate rather than the polyphase method (default F)" );

  // misc / possibly legacy
  add( "misc", "fail-list" , OPT_FILE_T , "Write failing IDs to this file" );
  add( "misc", "bail-on-fail" , OPT_BOOL_T , "Stop immediately on failure, rather than continuing (default T)" );
  add( "misc", "align-annots" , OPT_STRVEC_T , "(advanced) Align these annotations to EDF record starts" );
  add( "misc", "sample-store" , OPT_SPECIAL_T , "(advanced) How signals are held in memory: 'record' (default) or 'dense'" );
  add( "misc", "dense-quantize-updates" , OPT_BOOL_T , "(advanced) With sample-store=dense, quantize updated signals as in an EDF (default F)" );
  add( "misc", "devel" , OPT_BOOL_T , "Enable developer mode (default F)" );
  

  
}

void optdefs_t::add( const std::string & domain, const std::string & opt , const opt_type_t & type , const std::string & desc )
{
  // retain domain-ordering based on first exposure
  if ( domain2opt.find( domain ) == domain2opt.end() )
    domains.push_back( domain );
  domain2opt[ domain ].push_back( opt );
  odesc[ opt ] = desc;
  otype[ opt ] = type;
}



opt_type_t optdefs_t::get_type( const std::string & t ) const
{
  std::map<std::string,opt_type_t>::const_iterator ii = otype.find( t );
  if ( ii == otype.end() ) return OPT_UNDEFINED_T;
  return ii->second;
}

std::string optdefs_t::get_desc( const std::string & t ) const
{
  std::map<std::string,std::string>::const_iterator ii = odesc.find( t );
  if ( ii == odesc.end() ) return ".";
  return ii->second;
}

std::vector<std::string> optdefs_t::get_opts( const std::string & domain ) const
{
  std::vector<std::string> res;
  std::map<std::string,std::vector<std::string> >::const_iterator ii = domain2opt.find( domain );
  if ( ii == domain2opt.end() ) return res;
  return ii->second;
}

std::string optdefs_t::help( const std::string & opt ) const
{
  // name, type, then description wrapped with a hanging indent
  const size_t indent = 42 , width = 100;
  std::stringstream ss;
  ss << "  " << std::left << std::setw( 26 ) << opt << " " << std::setw( 12 ) << type( get_type( opt ) ) << " ";
  std::stringstream words( get_desc( opt ) );
  std::string word;
  size_t col = indent;
  while ( words >> word )
    {
      if ( col > indent && col + 1 + word.size() > width )
	{
	  ss << "\n" << std::string( indent , ' ' );
	  col = indent;
	}
      if ( col > indent ) { ss << " "; ++col; }
      ss << word;
      col += word.size();
    }
  ss << "\n";
  return ss.str();
}

std::string optdefs_t::help() const
{
  std::stringstream ss;
  for ( const auto & d : domains )
    {
      const auto ll = labels.find( d );
      const std::string label = ll == labels.end() ? d : ll->second;
      ss << label << "\n" << std::string( label.size() , '-' ) << "\n";
      for ( const auto & o : get_opts( d ) ) ss << help( o );
      ss << "\n";
    }
  return ss.str();
}
