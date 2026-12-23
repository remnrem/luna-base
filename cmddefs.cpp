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
#include <cctype>
#include <iomanip>

//#pragma GCC push_options
//#pragma GCC optimize ("O0")

#include "cmddefs.h"

extern globals global;

namespace {

const int verbose_help_wrap = 80;

std::string wrap_text( const std::string & text , const int width )
{
  std::stringstream in( text );
  std::stringstream out;
  std::string line;
  bool first_paragraph = true;

  while ( std::getline( in , line ) )
    {
      bool blank = true;
      for (int i=0; i<line.size(); i++)
        if ( ! std::isspace( static_cast<unsigned char>( line[i] ) ) )
          {
            blank = false;
            break;
          }

      if ( blank )
        {
          out << "\n";
          first_paragraph = false;
          continue;
        }

      std::stringstream words( line );
      std::string word;
      int col = 0;

      if ( ! first_paragraph ) out << "\n";
      first_paragraph = false;

      while ( words >> word )
        {
          if ( col == 0 )
            {
              out << word;
              col = word.size();
            }
          else if ( col + 1 + word.size() <= width )
            {
              out << " " << word;
              col += 1 + word.size();
            }
          else
            {
              out << "\n" << word;
              col = word.size();
            }
        }
    }

  return out.str();
}

// Formats one "label<spaces>description" row, word-wrapping the description
// to fit within the fixed verbose_help_wrap column budget. Continuation
// lines are indented to align under the description column, rather than
// being left for the terminal to hard-wrap raggedly at whatever width it
// happens to have -- which is what made long option/parameter descriptions
// hard to read. 'label' should already include any left-hand indent/padding
// of its own (e.g. built with std::setw); 'label_width' is label's printed
// width plus the desired gap before the description column.
std::string help_row( const std::string & label, const int label_width, const std::string & desc )
{
  std::stringstream out;
  out << label;
  if ( (int)label.size() < label_width )
    out << std::string( label_width - label.size() , ' ' );

  const int desc_width = std::max( 20 , verbose_help_wrap - label_width );
  std::stringstream words( desc );
  std::string word;
  int col = 0;

  while ( words >> word )
    {
      if ( col == 0 )
        {
          out << word;
          col = (int)word.size();
        }
      else if ( col + 1 + (int)word.size() <= desc_width )
        {
          out << " " << word;
          col += 1 + (int)word.size();
        }
      else
        {
          out << "\n" << std::string( label_width , ' ' ) << word;
          col = (int)word.size();
        }
    }

  out << "\n";
  return out.str();
}

}


cmddefs_t::cmddefs_t()
{
  //init();
}


void cmddefs_t::init()
{

  //
  // parameters
  //
  
  allz = false;
  nonez = false;
  
  /////////////////////////////////////////////////////////////////////////
  //
  // Document domains, commands, parameters, output tables and variables 
  //
  /////////////////////////////////////////////////////////////////////////


  //
  // base URL
  //

  url_root = "https://zzz-luna.org/luna/ref/";


  //
  // Domains
  //

  add_domain( "summ"       , "Summaries"        , "Basic summary commands" );
  add_domain( "annot"      , "Annotations"      , "Adding and displaying annotations" );
  add_domain( "expr"       , "Expressions"      , "Evaluating more advanced annotation-based expressions" );
  add_domain( "epoch"      , "Epochs"           , "Epoching signals and epoch-level annotations" );
  add_domain( "mask"       , "Masks"            , "Masking epochs based on annotations and other criteria" );
  add_domain( "freeze"     , "Freezes & caches" , "EDF freezes and cache mechanisms" );
  add_domain( "canon"      , "Canonoical signals" , "Canonical signal mapping" );
  add_domain( "manip"      , "Manipulations"    , "Manipulating signal data" );
  // add_domain( "align"      , "Record alignment" , "Signal/annotation alignment" );
  add_domain( "output"     , "Outputs"          , "Commands to output signals in different formats" );
  add_domain( "filter"     , "FIR filters"      , "FIR filter design and application" );
  add_domain( "artifact"   , "Artifacts"        , "Artifacts detection/correction routines" );
  add_domain( "physio"     , "Physiology"       , "ECG, EMG and related physiological analyses" );
  add_domain( "hypno"      , "Hypnograms"       , "Characterizations of hypnograms" );
  add_domain( "stage"      , "Staging"          , "Automated staging/stage evaluation" );
  add_domain( "actig"      , "Actigraphy"       , "Actigraphy: circadian metrics and wake/sleep scoring" );
  add_domain( "power"      , "Time/frequency analysis" , "TF including power spectral density estimation" );
  add_domain( "trans"      , "NREM transients (spindle/SO)"  , "Spindles and slow oscillations" );
  add_domain( "cc"         , "Coupling/connectvitiy" , "Coherence and other topographical analyses" );
  add_domain( "interval"   , "Interval-based analysis" , "Analyses and summaries based on time-domain intervals" );
  add_domain( "psc"        , "Principal spectral components" , "PSC command" );
  add_domain( "spatial"    , "Topographical analysis" , "EEG channel locations, interpolation and surface Laplacian" );
  add_domain( "multi"      , "Multi-channel analysis" , "ICA and PCA" );
  add_domain( "ms"         , "EEG microstate analysis" , "Segmentation, backfitting and sequence analysis" );
  add_domain( "cluster"    , "Clustering"  , "PDC-based epoch/channel clustering " ); 
  add_domain( "assoc"      , "Association"      , "Association models" );
  add_domain( "pred"       , "Prediction"       , "Prediction models" );
  add_domain( "simul"      , "Simulation"       , "Basic signal simulation" );
  add_domain( "helpers"    , "Helper utilities" , "Misc. utility functions" );
  add_domain( "exp"        , "Experimental"     , "Experimental features: under heavy development, for internal use only" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // SUMMARIES
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // DESC
  //

  add_cmd( "summ" , "DESC" , "Simple description of an EDF, sent to the console" );
  add_verb( "DESC" ,
	    "DESC lists channel labels with sampling rates and annotation classes with instance counts.\n"
	    "\n"
	    "Use it for a quick sanity check of the file contents. With channels specified,\n"
	    "it can also act as a simple channel-name dump." );
  add_param( "DESC" , "channels" , "" , "Only write channel names, one-per-line" );
  add_param( "DESC" , "table" , "" , "Write CH and ANNOT summary tables to the output stream (not console)" );

  add_table( "DESC" , "" , "Baseline summary (table mode)" );
  add_var( "DESC" , "" , "EDF_TYPE" , "EDF, EDF+C or EDF+D" , VT_TEXT );
  add_var( "DESC" , "" , "START_TIME" , "Start time (hh:mm:ss)" , VT_TEXT );
  add_var( "DESC" , "" , "REC_DUR_HMS" , "Recording duration, excluding gaps (hh:mm:ss)" , VT_TEXT );
  add_var( "DESC" , "" , "NS" , "Number of (selected) data channels" , VT_INTEGER );
  add_var( "DESC" , "" , "NA" , "Number of annotation classes" , VT_INTEGER );
  add_var( "DESC" , "" , "NSEGS" , "Number of contiguous segments (as SEGMENTS)" , VT_INTEGER );

  add_table( "DESC" , "CH" , "Per-channel summary (table mode)" );
  add_var( "DESC" , "CH" , "SR" , "Sample rate (Hz)" , VT_REAL );
  add_var( "DESC" , "CH" , "PDIM" , "Physical dimension (units)" , VT_TEXT );

  add_table( "DESC" , "ANNOT" , "Per-annotation-class summary (table mode)" );
  add_var( "DESC" , "ANNOT" , "N" , "Number of instances" , VT_INTEGER );
  add_var( "DESC" , "ANNOT" , "DUR" , "Total coverage (seconds; union of instance intervals)" , VT_REAL );

  //
  // SUMMARY
  //

  add_cmd( "summ" , "SUMMARY" , "More verbose description, sent to the console" );
  add_verb( "SUMMARY" ,
	    "SUMMARY prints a longer human-readable report on the EDF to the console.\n"
	    "\n"
	    "Compared to DESC, it is intended as a more narrative overview of the file\n"
	    "contents rather than structured tabular output." );

  //
  // HEADERS
  //

  add_cmd( "summ" , "HEADERS" , "Tabulate (channel-specific) EDF header information" );
  add_url( "HEADERS" , "summaries/#headers" );
  add_verb( "HEADERS" ,
	    "HEADERS emits structured EDF header information as Luna output tables.\n"
	    "\n"
	    "It reports both file-level metadata, such as start/stop times and duration,\n"
	    "and channel-level metadata, such as sample rate, scaling and channel type." );
  add_param( "HEADERS" , "sig" , "C3,C4" , "Restrict output to these signals" );
  add_param( "HEADERS" , "signals" , "" , "Include a comma-delimited list of selected signals" );
  
  add_table( "HEADERS" , "" , "Basic EDF header information" );
  add_var( "HEADERS" , "" , "NR" , "Number of records" , VT_INTEGER );
  add_var( "HEADERS" , "" , "NS" , "Number of signals/channels" , VT_INTEGER );
  add_var( "HEADERS" , "" , "EDF_ID" , "ID in the EDF header" , VT_TEXT );
  add_var( "HEADERS" , "" , "START_TIME" , "Start time in the EDF header" , VT_TEXT );
  add_var( "HEADERS" , "" , "STOP_TIME" , "Stop time" , VT_TEXT );
  add_var( "HEADERS" , "" , "START_DATE" , "Start date in the EDF header" , VT_TEXT );
  add_var( "HEADERS" , "" , "REC_DUR" , "Duration of each record (seconds)" , VT_REAL );
  add_var( "HEADERS" , "" , "TOT_DUR_SEC" , "Current EDF duration (seconds)" , VT_REAL );
  add_var( "HEADERS" , "" , "TOT_DUR_HMS" , "Current EDF duration (hh:mm:ss)" , VT_TEXT );
  add_var( "HEADERS" , "" , "EDF_TYPE" , "EDF, EDF+C or EDF+D" , VT_TEXT );
  add_var( "HEADERS" , "" , "NS_ALL" , "Number of signals in original EDF" , VT_INTEGER );
  add_var( "HEADERS" , "" , "REC_DUR_HMS" , "Original recording duration (hh:mm:ss)" , VT_TEXT );
  add_var( "HEADERS" , "" , "REC_DUR_SEC" , "Original recording duration (seconds)" , VT_REAL );
  add_var( "HEADERS" , "" , "STOP_DATE" , "Stop date" , VT_TEXT );
  add_var( "HEADERS" , "" , "SIGNALS" , "Comma-delimited list of selected signals [signals]" , VT_TEXT );
  
  add_table( "HEADERS" , "CH" , "Per-channel header information" );
  add_var( "HEADERS" , "CH" , "DMAX" , "Digital max" , VT_INTEGER );
  add_var( "HEADERS" , "CH" , "DMIN" , "Digital min" , VT_INTEGER );
  add_var( "HEADERS" , "CH" , "PDIM", "Physical dimension" , VT_TEXT );
  add_var( "HEADERS" , "CH" , "PMAX", "Physical max" , VT_REAL );
  add_var( "HEADERS" , "CH" , "PMIN", "Physical min" , VT_REAL );
  add_var( "HEADERS" , "CH" , "SR", "Sample rate (Hz)" , VT_REAL );
  add_var( "HEADERS" , "CH" , "SENS", "Sensitivity (unit/bit)" , VT_REAL );
  add_var( "HEADERS" , "CH" , "TRANS", "Transducer type" , VT_TEXT );
  add_var( "HEADERS" , "CH" , "POS", "Position in EDF" , VT_INTEGER );
  add_var( "HEADERS" , "CH" , "TYPE", "Channel type (from Luna TYPES)" , VT_TEXT );

  //
  // TYPES
  //

  add_cmd( "summ" , "TYPES" , "Show channel type mappings" );
  add_url( "TYPES" , "summaries/#types" );
  add_verb( "TYPES" ,
	    "TYPES reports Luna's current mapping from channel labels to channel types.\n"
	    "\n"
	    "This is useful for checking how canonicalization and type inference have\n"
	    "classified the signals in the current EDF." );

  //
  // VARS
  //

  add_cmd( "summ" , "VARS" , "Dump currently defined variables" );
  add_url( "VARS" , "summaries/#vars" );
  add_verb( "VARS" ,
	    "VARS lists currently defined Luna variables for the current individual.\n"
	    "\n"
	    "This includes variables created earlier in the command stream, whether they\n"
	    "are individual-specific, and their current values." );
  add_table( "VARS" , "VAR" , "Defined variables" );
  add_var( "VARS" , "VAR" , "INDIV" , "Indicator for an individual-specific variable (0/1)" , VT_BOOLEAN );
  add_var( "VARS" , "VAR" , "VAL" , "Variable value" , VT_TEXT );

  //
  // DUPES
  //

  add_cmd( "summ" , "DUPES" , "Find near-duplicate signals" );
  add_url( "DUPES" , "summaries/#dupes" );
  add_verb( "DUPES" ,
	    "DUPES looks for channels that are effectively duplicates, as well as flat or\n"
	    "otherwise invalid signals.\n"
	    "\n"
	    "It can compare signals using either digital or physical values, and is mainly\n"
	    "intended as a QC step for detecting redundant or problematic channels." );
  add_param( "DUPES" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "DUPES" , "physical" , "" , "Compare physical values instead of digital values" );
  add_param( "DUPES" , "eps" , "0.01" , "Epsilon used for physical-value comparisons" );
  add_param( "DUPES" , "prop" , "0.1" , "Minimum discordant proportion required to call channels different" );
  add_table( "DUPES" , "" , "Duplicate and flat-signal summary" );
  add_var( "DUPES" , "" , "INVALID" , "Number of signals with invalid ranges" , VT_INTEGER );
  add_var( "DUPES" , "" , "FLAT" , "Number of flat signals" , VT_INTEGER );
  add_var( "DUPES" , "" , "DUPES" , "Number of duplicated channel pairs" , VT_INTEGER );
  add_table( "DUPES" , "CH" , "Per-channel duplicate and flat-signal flags" );
  add_var( "DUPES" , "CH" , "INVALID" , "Signal has an invalid range" , VT_BOOLEAN );
  add_var( "DUPES" , "CH" , "FLAT" , "Signal is flat" , VT_BOOLEAN );
  add_var( "DUPES" , "CH" , "DUPE" , "Signal is part of at least one duplicated pair" , VT_BOOLEAN );
  add_table( "DUPES" , "CHS" , "Duplicated channel pairs" );
  add_var( "DUPES" , "CHS" , "DUPE" , "Channel pair is duplicated" , VT_BOOLEAN );

  //
  // CONTAINS
  //

  add_cmd( "summ" , "CONTAINS" , "Tests for particular signals/annotations/staging being present" );
  add_url( "CONTAINS" , "summaries/#contains" );
  add_verb( "CONTAINS" ,
	    "CONTAINS checks whether required channels, annotations or valid sleep staging\n"
	    "are present in the current EDF.\n"
	    "\n"
	    "It can be used as a gatekeeper in command streams, either by setting a variable\n"
	    "or by causing the current EDF to be skipped when requirements are not met." );
  add_param( "CONTAINS" , "sig" , "EMG,ECG" , "Test for these signals" );
  add_param( "CONTAINS" , "annot" , "apnea,hypopnea" , "Test for these annotations (present = at least one instance)" );
  add_param( "CONTAINS" , "annots" , "apnea,hypopnea" , "Test for these annotations (present = at least one instance)" );
  add_param( "CONTAINS" , "stages" , "" , "Test for valid staging" );
  add_param( "CONTAINS" , "epochs" , "" , "Test that at least one epoch is present" );
  add_param( "CONTAINS" , "channels" , "" , "Test that at least one channel is present" );
  add_param( "CONTAINS" , "var" , "HAS_SIGS" , "Set this variable to T/F instead of using the return code" );
  add_param( "CONTAINS" , "skip" , "" , "Skip to next EDF unless all requested signals/annotations are present (or staging is valid)" );
  add_param( "CONTAINS" , "skip-if-none" , "" , "Skip only if none of the requested signals/annotations are present" );

  add_table( "CONTAINS" , "" , "Base" );
  add_var( "CONTAINS" , "" , "OVERLAP" , "Sleep stage annotations overlapped one another (0/1)" , VT_BOOLEAN );
  add_var( "CONTAINS" , "" , "STAGES" , "Valid staging present (0/1)" , VT_BOOLEAN );
  add_var( "CONTAINS" , "" , "STAGE_COUNTS" , "Sleep stage counts" , VT_TEXT );
  add_var( "CONTAINS" , "" , "UNIQ_STAGES" , "Number of unique stage labels" , VT_INTEGER );
  add_var( "CONTAINS" , "" , "NA_REQ" , "Number of required annots" , VT_INTEGER );
  add_var( "CONTAINS" , "" , "NA_OBS" , "Number of observed annots" , VT_INTEGER );

  add_var( "CONTAINS" , "" , "NS_OBS" , "Number of observed channels" , VT_INTEGER );
  add_var( "CONTAINS" , "" , "NS_REQ" , "Number of required channels" , VT_INTEGER );
  add_var( "CONTAINS" , "" , "NS_TOT" , "Total number of channels" , VT_INTEGER );
  add_var( "CONTAINS" , "" , "NE" , "Total number of epochs" , VT_INTEGER );

  add_table( "CONTAINS" , "ANNOT" , "Annotation information" );
  add_var( "CONTAINS" , "ANNOT" , "PRESENT" , "Annotation present" , VT_BOOLEAN );

  add_table( "CONTAINS" , "CH" , "Channel information" );
  add_var( "CONTAINS" , "CH" , "PRESENT" , "Channel present" , VT_BOOLEAN );

  //
  // ALIASES
  //

  add_cmd( "summ" , "ALIASES" , "Tabulate channel and annotation alias replacements" );
  add_url( "ALIASES" , "summaries/#aliases" );
  add_verb( "ALIASES" ,
	    "ALIASES reports channel and annotation label substitutions that Luna has applied.\n"
	    "\n"
	    "This is mainly useful for auditing remapping and harmonization steps, so you can\n"
	    "see the original labels that were replaced by the current canonical labels." );
  
  add_table( "ALIASES" , "CH" , "Channel aliasing" );
  add_var( "ALIASES" , "CH" , "ORIG" , "Original channel label in EDF" , VT_TEXT );

  add_table( "ALIASES" , "ANNOT" , "Annotation aliasing" );
  add_var( "ALIASES" , "ANNOT" , "ORIG" , "Original annotation label" , VT_TEXT );

  //
  // TAG
  //

  add_cmd( "summ" , "TAG" , "Generic command to add a tag (level/factor) to the output" );  
  add_url( "TAG" , "summaries/#tag" );
  add_verb( "TAG" ,
	    "TAG adds a user-defined factor/level pair to downstream Luna output.\n"
	    "\n"
	    "It does not analyze the EDF itself; instead it annotates subsequent output so\n"
	    "results can be stratified or grouped by run, condition or any other label." );
  add_param( "TAG" , ""    , "RUN/L1" , "Add tag with level L1 to factor RUN in output" );
  add_param( "TAG" , "tag" , "RUN/L1" , "Identical to the above, but explicitly using the tag option" );

  //
  // STATS
  //

  add_cmd( "summ"   , "STATS" , "Basic signal statistics (min/max, mean, RMS, etc)" );
  add_url( "STATS" , "summaries/#stats" );
  add_verb( "STATS" ,
	    "STATS computes basic descriptive statistics for one or more signals.\n"
	    "\n"
	    "It can summarize whole-signal distributions, optionally emit per-epoch values,\n"
	    "tabulate digital encodings, and derive simple dynamics summaries from epoch-level\n"
	    "statistics." );
  add_param( "STATS" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "STATS" , "epoch" , "" , "Calculate per-epoch statistics" );
  add_param( "STATS" , "encoding" , "" , "Tabulate the digital encoding distribution" );
  add_param( "STATS" , "min" , "" , "Minimal output with mean only" );
  add_param( "STATS" , "minimal" , "" , "Minimal output with mean only" );
  add_param( "STATS" , "pct" , "F" , "Toggle percentile output (default T)" );
  add_param( "STATS" , "kurt3" , "" , "Report classical kurtosis instead of excess kurtosis" );
  add_param( "STATS" , "sr-under" , "128" , "Restrict analysis to channels at or below this sampling rate" );
  add_param( "STATS" , "dynam" , "" , "Run quantile dynamics on epoch-level statistics" );
  
  add_table( "STATS" , "CH" , "Whole-night, per-channel statistics, based on all epochs" );
  add_var( "STATS" , "CH" , "MEAN_MD" , "Median of epoch-level means [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "MEDIAN_MD" , "Median of epoch-level medians [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "RMS_MN" , "Mean of epoch-level RMS values [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "SKEW_MN" , "Mean of epoch-level skewness values [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "KURT_MN" , "Mean of epoch-level kurtosis values [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "RMS_MD" , "Median of epoch-level RMS values [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "SKEW_MD" , "Median of epoch-level skewness values [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "KURT_MD" , "Median of epoch-level kurtosis values [epoch]" , VT_REAL );
  add_var( "STATS" , "CH" , "MIN" , "Signal minimum (from data, not EDF header)" , VT_REAL );
  add_var( "STATS" , "CH" , "MAX" , "Signal maximum (from data, not EDF header)" , VT_REAL );
  add_var( "STATS" , "CH" , "MEAN" , "Signal mean" , VT_REAL );
  add_var( "STATS" , "CH" , "RMS" , "Signal root mean square" , VT_REAL );
  add_var( "STATS" , "CH" , "SKEW" , "Signal skewness" , VT_REAL );
  add_var( "STATS" , "CH" , "KURT" , "Signal kurtosis" , VT_REAL );
  add_var( "STATS" , "CH" , "SD" , "Signal SD" , VT_REAL );

  add_var( "STATS" , "CH" , "P01" , "1st percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P02" , "2nd percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P05" , "5th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P10" , "10th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P20" , "20th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P30" , "30th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P40" , "40th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P50" , "50th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P60" , "60th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P70" , "70th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P80" , "80th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P90" , "90th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P95" , "95th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P98" , "98th percentile" , VT_REAL );
  add_var( "STATS" , "CH" , "P99" , "99th percentile" , VT_REAL );


  add_var( "STATS" , "CH" , "MAX_ENCODING" , "Possible # of unique values" , VT_INTEGER );
  add_var( "STATS" , "CH" , "OBS_ENCODING" , "Observed # of unique values" , VT_INTEGER );
  add_var( "STATS" , "CH" , "PCT_ENCODING" , "Obs/possible unique values" , VT_REAL );

  add_table( "STATS" , "CH,VAL" , "Encoding value distribution [encoding]" );
  add_var( "STATS" , "CH,VAL" , "CNT" , "Number of observations" , VT_INTEGER );

  add_var( "STATS" , "CH" , "NE" ,  "Total number of epochs in record [epoch]" , VT_INTEGER );
  add_var( "STATS" , "CH" , "NE1" , "Number of unmasked epochs actually used in calculations [epoch]" , VT_INTEGER );

  add_table( "STATS" , "CH,E" , "Per-epoch, per-channel statistics for unmasked epochs only" );
  add_var( "STATS" , "CH,E" , "N" , "Number of samples in the epoch" , VT_INTEGER );
  add_var( "STATS" , "CH,E" , "MIN" , "Signal minimum (from data, not EDF header)" , VT_REAL );
  add_var( "STATS" , "CH,E" , "MAX" , "Signal maximum (from data, not EDF header)" , VT_REAL );
  add_var( "STATS" , "CH,E" , "MEAN" , "Signal mean" , VT_REAL );
  add_var( "STATS" , "CH,E" , "MEDIAN" , "Signal median" , VT_REAL );
  add_var( "STATS" , "CH,E" , "RMS" , "Signal root mean square" , VT_REAL );
  add_var( "STATS" , "CH,E" , "SD" , "Signal SD" , VT_REAL );
  add_var( "STATS" , "CH,E" , "SKEW" , "Signal skewness" , VT_REAL );
  add_var( "STATS" , "CH,E" , "KURT" , "Signal kurtosis" , VT_REAL );

  add_var( "STATS" , "CH,E" , "P01" , "1st percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P02" , "2nd percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P05" , "5th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P10" , "10th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P20" , "20th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P30" , "30th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P40" , "40th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P50" , "50th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P60" , "60th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P70" , "70th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P80" , "80th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P90" , "90th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P95" , "95th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P98" , "98th percentile" , VT_REAL );
  add_var( "STATS" , "CH,E" , "P99" , "99th percentile" , VT_REAL );

  //
  // SIGSTATS
  //

  add_cmd( "summ" , "SIGSTATS" , "Epoch-level signal statistics (Hjorth, RMS, clipping, catch22)" );
  add_url( "SIGSTATS" , "summaries/#sigstats" );
  add_verb( "SIGSTATS" ,
	    "SIGSTATS computes signal-quality and complexity summaries, centered on Hjorth\n"
	    "statistics and related epoch-level metrics.\n"
	    "\n"
	    "Depending on options, it can report clipping, flatness, RMS, max-threshold counts,\n"
	    "Petrosian fractal dimension, permutation entropy, catch22/catch24 features, and\n"
	    "second-order or epoch-series summaries of those metrics." );
  add_param( "SIGSTATS" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "SIGSTATS" , "verbose" , "" , "Report epoch-level statistics" );
  add_param( "SIGSTATS" , "epoch" , "" , "Report epoch-level statistics (same as verbose)" );
  add_param( "SIGSTATS" , "rms" , "" , "Report RMS values" );
  add_param( "SIGSTATS" , "clipped" , "0.05" , "Report proportion of clipped sample points" );
  add_param( "SIGSTATS" , "flat" , "1e-6" , "Report proportion of flat sample points using this epsilon" );
  add_param( "SIGSTATS" , "max" , "200" , "Report proportion of sample points above this absolute value" );
  add_param( "SIGSTATS" , "sr-over" , "128" , "Restrict analysis to channels at or above this sampling rate" );
  add_param( "SIGSTATS" , "catch22" , "" , "Calculate catch22 features" );
  add_param( "SIGSTATS" , "catch24" , "" , "Calculate catch22 plus mean and SD" );
  add_param( "SIGSTATS" , "epoch-catch22" , "" , "Calculate catch22 on epoch-to-epoch statistic series" );
  add_param( "SIGSTATS" , "epoch-catch24" , "" , "Calculate catch24 on epoch-to-epoch statistic series" );
  add_param( "SIGSTATS" , "pfd" , "" , "Calculate Petrosian fractal dimension" );
  add_param( "SIGSTATS" , "dynam" , "" , "Run quantile dynamics on epoch-level Hjorth statistics" );
  add_param( "SIGSTATS" , "pe" , "" , "Calculate permutation entropy for default embedding dimensions" );
  add_param( "SIGSTATS" , "pe-m" , "3,4,5,6,7" , "Embedding dimensions for permutation entropy" );
  add_param( "SIGSTATS" , "pe-t" , "1" , "Lag for permutation entropy" );
  add_param( "SIGSTATS" , "hjorth2" , "" , "Calculate second-order Hjorth statistics" );
  add_param( "SIGSTATS" , "hjorth2-win" , "1" , "Window size in seconds for second-order Hjorth statistics" );
  add_param( "SIGSTATS" , "hjorth2-inc" , "1" , "Window increment in seconds for second-order Hjorth statistics" );

  add_table( "SIGSTATS" , "CH" , "Per-channel whole-signal statistics" );
  add_var( "SIGSTATS" , "CH" , "H1" , "First Hjorth parameter (activity)" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "H2" , "Second Hjorth parameter (mobility)" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "H3" , "Third Hjorth parameter (complexity)" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "CLIP" , "Proportion of clipped sample points" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "FLAT" , "Proportion of flat sample points" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "MAX" , "Proportion of sample points exceeding the max threshold" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "RMS" , "Signal root mean square" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "EC22_NC" , "Number of contiguous epoch blocks used for epoch-catch22 summaries" , VT_INTEGER );
  add_var( "SIGSTATS" , "CH" , "EC22_NE" , "Total number of epochs contributing to epoch-catch22 summaries" , VT_INTEGER );

  add_var( "SIGSTATS" , "CH" , "acf_first_min" , "First minimum of the autocorrelation function" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "acf_timescale" , "First 1/e crossing of the autocorrelation function" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "ami2" , "Histogram-based automutual information at lag 2" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "ami_timescale" , "First minimum of the automutual information function" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "centroid_freq" , "Welch spectral centroid frequency" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "dfa" , "Detrended fluctuation analysis scaling statistic" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "embedding_dist" , "Goodness of exponential fit to embedding distance distribution" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "entropy_pairs" , "Entropy of successive pairs in a symbolized series" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "forecast_error" , "Error of a 3-point rolling mean forecast" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "high_fluctuation" , "Proportion of high incremental changes in the series" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "low_freq_power" , "Power in the lowest 20% of frequencies" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "mean" , "Series mean" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "mode_10" , "10-bin histogram mode" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "mode_5" , "5-bin histogram mode" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "outlier_timing_neg" , "Timing statistic for negative outliers" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "outlier_timing_pos" , "Timing statistic for positive outliers" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "periodicity" , "Wang periodicity metric" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "rs_range" , "Rescaled-range fluctuation analysis scaling statistic" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "SD" , "Series standard deviation" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "stretch_decreasing" , "Longest stretch of consecutive decreases" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "stretch_high" , "Longest stretch of above-mean values" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "transition_matrix" , "Transition matrix column variance in a symbolized series" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "trev" , "Time-reversibility statistic" , VT_REAL );
  add_var( "SIGSTATS" , "CH" , "whiten_timescale" , "Change in autocorrelation timescale after differencing" , VT_REAL );

  add_table( "SIGSTATS" , "CH,EC22" , "Epoch-series catch22 summaries" );
  add_var( "SIGSTATS" , "CH,EC22" , "H1" , "Catch22 summary for the epoch-wise H1 series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "H2" , "Catch22 summary for the epoch-wise H2 series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "H3" , "Catch22 summary for the epoch-wise H3 series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "acf_first_min" , "Catch22 summary for the epoch-wise acf_first_min series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "acf_timescale" , "Catch22 summary for the epoch-wise acf_timescale series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "ami2" , "Catch22 summary for the epoch-wise ami2 series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "ami_timescale" , "Catch22 summary for the epoch-wise ami_timescale series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "centroid_freq" , "Catch22 summary for the epoch-wise centroid_freq series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "dfa" , "Catch22 summary for the epoch-wise dfa series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "embedding_dist" , "Catch22 summary for the epoch-wise embedding_dist series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "entropy_pairs" , "Catch22 summary for the epoch-wise entropy_pairs series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "forecast_error" , "Catch22 summary for the epoch-wise forecast_error series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "high_fluctuation" , "Catch22 summary for the epoch-wise high_fluctuation series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "low_freq_power" , "Catch22 summary for the epoch-wise low_freq_power series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "mean" , "Catch22 summary for the epoch-wise mean series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "mode_10" , "Catch22 summary for the epoch-wise mode_10 series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "mode_5" , "Catch22 summary for the epoch-wise mode_5 series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "outlier_timing_neg" , "Catch22 summary for the epoch-wise outlier_timing_neg series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "outlier_timing_pos" , "Catch22 summary for the epoch-wise outlier_timing_pos series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "periodicity" , "Catch22 summary for the epoch-wise periodicity series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "rs_range" , "Catch22 summary for the epoch-wise rs_range series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "SD" , "Catch22 summary for the epoch-wise SD series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "stretch_decreasing" , "Catch22 summary for the epoch-wise stretch_decreasing series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "stretch_high" , "Catch22 summary for the epoch-wise stretch_high series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "transition_matrix" , "Catch22 summary for the epoch-wise transition_matrix series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "trev" , "Catch22 summary for the epoch-wise trev series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,EC22" , "whiten_timescale" , "Catch22 summary for the epoch-wise whiten_timescale series" , VT_REAL );

  add_table( "SIGSTATS" , "CH,E" , "Per-channel per-epoch statistics [epoch]" );
  add_var( "SIGSTATS" , "CH,E" , "H1" , "First Hjorth parameter (activity)" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H2" , "Second Hjorth parameter (mobility)" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H3" , "Third Hjorth parameter (complexity)" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H1H1" , "Second-order Hjorth summary for H1 activity" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H1H2" , "Second-order Hjorth summary for H1 mobility" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H1H3" , "Second-order Hjorth summary for H1 complexity" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H2H1" , "Second-order Hjorth summary for H2 activity" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H2H2" , "Second-order Hjorth summary for H2 mobility" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H2H3" , "Second-order Hjorth summary for H2 complexity" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H3H1" , "Second-order Hjorth summary for H3 activity" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H3H2" , "Second-order Hjorth summary for H3 mobility" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "H3H3" , "Second-order Hjorth summary for H3 complexity" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "CLIP" , "Proportion of clipped sample points" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "FLAT" , "Proportion of flat sample points" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "MAX" , "Proportion of sample points exceeding the max threshold" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "RMS" , "Signal root mean square" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "PFD" , "Petrosian fractal dimension" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "PE3" , "Permutation entropy with embedding dimension 3" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "PE4" , "Permutation entropy with embedding dimension 4" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "PE5" , "Permutation entropy with embedding dimension 5" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "PE6" , "Permutation entropy with embedding dimension 6" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "PE7" , "Permutation entropy with embedding dimension 7" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "acf_first_min" , "First minimum of the autocorrelation function" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "acf_timescale" , "First 1/e crossing of the autocorrelation function" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "ami2" , "Histogram-based automutual information at lag 2" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "ami_timescale" , "First minimum of the automutual information function" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "centroid_freq" , "Welch spectral centroid frequency" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "dfa" , "Detrended fluctuation analysis scaling statistic" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "embedding_dist" , "Goodness of exponential fit to embedding distance distribution" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "entropy_pairs" , "Entropy of successive pairs in a symbolized series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "forecast_error" , "Error of a 3-point rolling mean forecast" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "high_fluctuation" , "Proportion of high incremental changes in the series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "low_freq_power" , "Power in the lowest 20% of frequencies" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "mean" , "Series mean" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "mode_10" , "10-bin histogram mode" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "mode_5" , "5-bin histogram mode" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "outlier_timing_neg" , "Timing statistic for negative outliers" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "outlier_timing_pos" , "Timing statistic for positive outliers" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "periodicity" , "Wang periodicity metric" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "rs_range" , "Rescaled-range fluctuation analysis scaling statistic" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "SD" , "Series standard deviation" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "stretch_decreasing" , "Longest stretch of consecutive decreases" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "stretch_high" , "Longest stretch of above-mean values" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "transition_matrix" , "Transition matrix column variance in a symbolized series" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "trev" , "Time-reversibility statistic" , VT_REAL );
  add_var( "SIGSTATS" , "CH,E" , "whiten_timescale" , "Change in autocorrelation timescale after differencing" , VT_REAL );

  //
  // TABULATE
  //

  add_cmd( "summ" , "TABULATE" , "Tabulates discrete values in a signal" );
  add_url( "TABULATE" , "summaries/#tabulate" );
  add_verb( "TABULATE" ,
	    "TABULATE counts distinct sample values in one or more signals.\n"
	    "\n"
	    "It is mainly intended for discrete or quantized signals, where you want to know\n"
	    "how many values occur and how often each value is observed." );
  add_param( "TABULATE" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "TABULATE" , "req" , "1000", "Count distinct values (or bins) w/ at least this many observations" );
  add_param( "TABULATE" , "prec" , "2" , "Round values to this number of decimal places before tabulation" );
  add_param( "TABULATE" , "bin" , "100" , "Create N uniformly-spaced histogram bins instead of per-value counts; BIN = bin lower bound, BMAX = upper bound" );
  add_param( "TABULATE" , "min" , "-1.0" , "Lower bound for histogram bins (default: data minimum)" );
  add_param( "TABULATE" , "max" , "1.0" , "Upper bound for histogram bins (default: data maximum)" );

  add_table( "TABULATE" , "CH" , "Per-channel tabulation" );
  add_var( "TABULATE" , "CH" , "NV" , "Number of discrete values (or non-empty bins if bin=N) observed for this channel" , VT_INTEGER );

  add_table( "TABULATE" , "CH,REQ" , "Per-channel required-count summaries" );
  add_var( "TABULATE" , "CH,REQ" , "NV" , "Number of values (or bins) observed at least REQ times" , VT_INTEGER );

  add_table( "TABULATE" , "CH,VALUE" , "Per-channel/value tabulation statistics (default, without bin=N)" );
  add_var( "TABULATE" , "CH,VALUE" , "N" , "Number of sample points for this value/channel" , VT_INTEGER );

  add_table( "TABULATE" , "CH,BIN" , "Per-channel histogram bin tabulation (with bin=N); BIN is 1-based index" );
  add_var( "TABULATE" , "CH,BIN" , "BLWR" , "Lower bound of this histogram bin" , VT_REAL );
  add_var( "TABULATE" , "CH,BIN" , "BUPR" , "Upper bound of this histogram bin" , VT_REAL );
  add_var( "TABULATE" , "CH,BIN" , "N" , "Number of sample points in this histogram bin" , VT_INTEGER );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // ANNOTATIONS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // --xml
  //

  add_cmd( "helpers" , "--xml" , "View NSRR XML annotations" );
  add_verb( "--xml" ,
            "--xml reads a single NSRR-style XML annotation file and prints a "
            "compact console summary of the parsed annotations. It is a simple "
            "inspection utility and does not require an EDF or sample list." );
  add_param( "--xml" , "{xml}" , "f1.xml" , "A single XML file" );

  //
  // --xml2
  //

  add_cmd( "helpers" , "--xml2" , "View NSRR XML annotations verbosely" );
  add_verb( "--xml2" ,
            "--xml2 is the verbose counterpart to --xml. It dumps the full parsed "
            "XML tree to the console so the raw structure and nested fields can be "
            "inspected directly." );
  add_param( "--xml2" , "{xml}" , "f1.xml" , "A single XML file" );

  //
  // S2A
  //

  add_cmd( "annot" , "S2A" , "Signal-to-annotation" );
  add_url( "S2A" , "annotations/#s2a" );
  add_verb( "S2A" ,
	    "S2A creates annotations from signal values.\n"
	    "\n"
	    "Depending on options, it can threshold or otherwise convert a signal into\n"
	    "interval annotations, and in waveform mode it also reports per-channel QC\n"
	    "counts for detected waves." );
  add_param( "S2A" , "sig" , "C3,C4" , "Signal(s) to analyze" );
  add_param( "S2A" , "encoding" , "N2,0.5,+0.1" , "Encoding mode: label,value,window tuples" );
  add_param( "S2A" , "encoding2" , "N2,0.5,1.0" , "Encoding mode: label,lower,upper tuples" );
  add_param( "S2A" , "bins" , "0,360,12" , "For generic mode: bins=min,max,n; for wave mode: request phase-bin annotations" );
  add_param( "S2A" , "q" , "5" , "Create q quantile-based annotation bins" );
  add_param( "S2A" , "pos" , "75" , "Create annotations for values above this threshold" );
  add_param( "S2A" , "neg" , "-75" , "Create annotations for values below this threshold" );
  add_param( "S2A" , "pos-pct" , "0.95" , "Create annotations for values above this percentile" );
  add_param( "S2A" , "neg-pct" , "0.05" , "Create annotations for values below this percentile" );
  add_param( "S2A" , "class" , "STATE" , "Use one annotation class, with labels stored as instance IDs" );
  add_param( "S2A" , "add-channel-label" , "" , "Append channel labels to created annotation class names" );
  add_param( "S2A" , "bin-label" , "B" , "Base label for generated bins" );
  add_param( "S2A" , "no-bin-label" , "" , "Do not prepend an automatic bin label" );
  add_param( "S2A" , "span-gaps" , "" , "Allow annotations to span EDF discontinuities" );
  add_param( "S2A" , "waves" , "WAVE" , "Wave mode: create wave annotations from a phase-angle signal" );
  add_param( "S2A" , "phase-ext" , "_ht_ang" , "Suffix used to locate the phase-angle signal in wave mode" );
  add_param( "S2A" , "mag-sig" , "_ht_mag" , "Suffix used to locate the magnitude signal in wave mode" );
  add_param( "S2A" , "add-channel-inst-label" , "" , "Add channel names to wave-mode instance IDs" );
  add_param( "S2A" , "add-channel-class-label" , "" , "Add channel names to wave-mode class labels" );
  add_param( "S2A" , "pos2neg" , "" , "Wave mode: segment positive-to-negative crossings" );
  add_param( "S2A" , "t-min" , "0.3" , "Wave mode: minimum duration in seconds" );
  add_param( "S2A" , "t-max" , "2.0" , "Wave mode: maximum duration in seconds" );
  add_param( "S2A" , "t-min-phbin" , "0.01" , "Wave mode: minimum per-phase-bin duration in seconds" );
  add_param( "S2A" , "t-max-phbin" , "0.25" , "Wave mode: maximum per-phase-bin duration in seconds" );
  add_param( "S2A" , "mag-percentile" , "0.8" , "Wave mode: keep only waves above this magnitude percentile" );
  add_param( "S2A" , "mag-z" , "0.5" , "Wave mode: keep only waves above this magnitude z-score" );
  add_param( "S2A" , "monotonic" , "" , "Wave mode: require monotonic phase-bin progression" );
  add_param( "S2A" , "slope" , "" , "Wave mode: add slope annotations for monotonic waves" );
  add_param( "S2A" , "state" , "" , "Wave mode: add state annotations for monotonic waves" );

  add_table( "S2A" , "CH" , "Channel-level metrics (for waves option)" );
  add_var( "S2A" , "CH" , "N"  , "Final number of included waves" , VT_INTEGER );
  add_var( "S2A" , "CH" , "N0" , "Original (pre-QC) number of included waves" , VT_INTEGER );
  add_var( "S2A" , "CH" , "EXC1_DUR"  , "Number of exclusions due to duration criteria" , VT_INTEGER );
  add_var( "S2A" , "CH" , "EXC2_MONO" , "Number of exclusions due to monotonic phase constraint" , VT_INTEGER );
  add_var( "S2A" , "CH" , "EXC3_MAG" , "Number of exclusions due to magnitude criteria" , VT_INTEGER );
  add_var( "S2A" , "CH" , "EXC4_PDUR"  , "Number of exclusions due to phase-bin duration criteria" , VT_INTEGER );

  //
  // S2C
  //

  add_cmd( "annot" , "S2C" , "Signal-to-cycle" );
  add_url( "S2C" , "annotations/#s2c" );
  add_verb( "S2C" ,
	    "S2C segments oscillatory activity into cycle annotations and optional cycle-locked summaries.\n"
	    "\n"
	    "It is designed for extracting cycles, half-waves, peak points and aligned signal summaries,\n"
	    "with outputs ranging from seed-level summaries to per-cycle and phase/time-binned metrics.\n"
            "Fractional seed sampling rates, including below 1 Hz, are supported. Duration limits\n"
            "use interpolated cycle boundaries. Time-domain metrics require complete windows\n"
            "within contiguous data; SEC coordinates retain submillisecond precision." );

  add_table( "S2C" , "SEED" , "Seed-level summary statistics" );
  add_var( "S2C" , "SEED" , "N_PRE" , "Number of detected cycles before magnitude filtering" , VT_INTEGER );
  add_var( "S2C" , "SEED" , "N_POST" , "Number of detected cycles after magnitude filtering" , VT_INTEGER );
  add_var( "S2C" , "SEED" , "DUR_POS" , "Mean positive half-wave duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_POS_MD" , "Median positive half-wave duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_POS_MAD" , "MAD of positive half-wave duration (seconds) [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_NEG" , "Mean negative half-wave duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_NEG_MD" , "Median negative half-wave duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_NEG_MAD" , "MAD of negative half-wave duration (seconds) [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR" , "Mean total cycle duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_MD" , "Median total cycle duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_MAD" , "MAD of total cycle duration (seconds) [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_ZC_NEG" , "Mean duration from zero-crossing to negative peak (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_ZC_NEG_MD" , "Median duration from zero-crossing to negative peak (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_ZC_NEG_MAD" , "MAD of zero-crossing to negative peak duration [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_NEG_ZC" , "Mean duration from negative peak to next zero-crossing (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_NEG_ZC_MD" , "Median duration from negative peak to next zero-crossing (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_NEG_ZC_MAD" , "MAD of negative peak to zero-crossing duration [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_ZC_POS" , "Mean duration from zero-crossing to positive peak (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_ZC_POS_MD" , "Median duration from zero-crossing to positive peak (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_ZC_POS_MAD" , "MAD of zero-crossing to positive peak duration [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_POS_ZC" , "Mean duration from positive peak to next zero-crossing (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_POS_ZC_MD" , "Median duration from positive peak to next zero-crossing (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_POS_ZC_MAD" , "MAD of positive peak to zero-crossing duration [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_POS" , "Mean positive-peak amplitude (from baseline)" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_POS_MD" , "Median positive-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_POS_MAD" , "MAD of positive-peak amplitude [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_NEG" , "Mean absolute negative-peak amplitude (from baseline)" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_NEG_MD" , "Median absolute negative-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_NEG_MAD" , "MAD of absolute negative-peak amplitude [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_P2P" , "Mean per-cycle peak-to-peak amplitude (v_pos - v_neg)" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_P2P_MD" , "Median per-cycle peak-to-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_P2P_MAD" , "MAD of per-cycle peak-to-peak amplitude [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_POS" , "Mean absolute positive slope" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_POS_MD" , "Median absolute positive slope" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_POS_MAD" , "MAD of absolute positive slope [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_NEG" , "Mean absolute negative slope" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_NEG_MD" , "Median absolute negative slope" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_NEG_MAD" , "MAD of absolute negative slope [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_POS" , "Mean positive-peak sharpness" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_POS_MD" , "Median positive-peak sharpness" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_POS_MAD" , "MAD of positive-peak sharpness [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_NEG" , "Mean negative-peak sharpness" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_NEG_MD" , "Median negative-peak sharpness" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_NEG_MAD" , "MAD of negative-peak sharpness [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_RATIO" , "Mean ratio of pos/neg half-wave duration [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_RATIO_MD" , "Median ratio of pos/neg half-wave duration [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "DUR_RATIO_MAD" , "MAD of pos/neg half-wave duration ratio [emit-asym,emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_ASYM" , "Mean amplitude asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_ASYM_MD" , "Median amplitude asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "AMP_ASYM_MAD" , "MAD of amplitude asymmetry [emit-asym,emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_ASYM" , "Mean slope asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_ASYM_MD" , "Median slope asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SLOPE_ASYM_MAD" , "MAD of slope asymmetry [emit-asym,emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_ASYM" , "Mean sharpness asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_ASYM_MD" , "Median sharpness asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED" , "SHARP_ASYM_MAD" , "MAD of sharpness asymmetry [emit-asym,emit-mad]" , VT_REAL );

  add_table( "S2C" , "SEED,BIN" , "12-bin cycle-locked seed summary (B01..B12)" );
  add_var( "S2C" , "SEED,BIN" , "MEAN" , "Mean seed value in cycle bin" , VT_REAL );

  add_table( "S2C" , "SEED,CYCLE" , "Per-cycle metrics (optional)" );
  add_var( "S2C" , "SEED,CYCLE" , "T0_S" , "Cycle start time (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "T1_S" , "Cycle end time (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "DUR_POS" , "Positive half-wave duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "DUR_NEG" , "Negative half-wave duration (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "DUR_ZC_NEG" , "Duration from zero-crossing to negative peak (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "DUR_NEG_ZC" , "Duration from negative peak to next zero-crossing (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "DUR_ZC_POS" , "Duration from zero-crossing to positive peak (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "DUR_POS_ZC" , "Duration from positive peak to next zero-crossing (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "AMP_POS" , "Positive-peak amplitude (from baseline)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "AMP_NEG" , "Absolute negative-peak amplitude (from baseline)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "AMP_P2P" , "Peak-to-peak amplitude (v_pos - v_neg)" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "SLOPE_POS" , "Absolute positive slope" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "SLOPE_NEG" , "Absolute negative slope" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "SHARP_POS" , "Positive-peak sharpness" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "SHARP_NEG" , "Negative-peak sharpness" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "DUR_RATIO" , "Ratio of pos/neg half-wave duration [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "AMP_ASYM" , "Amplitude asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "SLOPE_ASYM" , "Slope asymmetry [emit-asym]" , VT_REAL );
  add_var( "S2C" , "SEED,CYCLE" , "SHARP_ASYM" , "Sharpness asymmetry [emit-asym]" , VT_REAL );

  add_table( "S2C" , "SEED,SIG" , "Seed-by-signal summary statistics" );
  add_var( "S2C" , "SEED,SIG" , "D" , "Mean waveform peak-to-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "TAU_MAX_DEG" , "Phase (deg) of peak in mean waveform" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "SINFIT_OVER_P2P" , "Sin/cos fit amplitude divided by peak-to-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "D_SD" , "SD of per-cycle peak-to-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "CIRC_MEAN_DEG" , "Circular mean phase of per-cycle peaks (deg)" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "R" , "Resultant vector length of per-cycle peak phases" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "CC_LAG" , "Cross-correlation lag (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "CC_R" , "Cross-correlation at lag" , VT_REAL );

  add_var( "S2C" , "SEED,SIG" , "DT" , "Mean lag to nearest local extremum (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "DT_MD" , "Median lag to nearest local extremum (seconds)" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "DT_MAD" , "MAD of lag to nearest local extremum [emit-mad]" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "TD_USED_PCT" , "Proportion of cycles with valid time-domain windows" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "TD_P2P" , "Mean window peak-to-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "TD_P2P_MD" , "Median window peak-to-peak amplitude" , VT_REAL );
  add_var( "S2C" , "SEED,SIG" , "TD_P2P_MAD" , "MAD of window peak-to-peak amplitude [emit-mad]" , VT_REAL );

  add_table( "S2C" , "SEED,SIG,BIN" , "12-bin cycle-locked means (B01..B12)" );
  add_var( "S2C" , "SEED,SIG,BIN" , "MEAN" , "Mean signal value in cycle bin" , VT_REAL );

  add_table( "S2C" , "SEED,SIG,PH" , "Phase-bin mean waveform" );
  add_var( "S2C" , "SEED,SIG,PH" , "MEAN" , "Mean amplitude in phase bin" , VT_REAL );
  add_var( "S2C" , "SEED,SIG,PH" , "SE" , "Bootstrap SE of mean [emit-se]" , VT_REAL );
  add_var( "S2C" , "SEED,SIG,PH" , "CI_LO" , "Bootstrap CI lower bound" , VT_REAL );
  add_var( "S2C" , "SEED,SIG,PH" , "CI_HI" , "Bootstrap CI upper bound" , VT_REAL );

  add_table( "S2C" , "SEED,SIG,PH,AMP" , "Phase-by-amplitude density" );
  add_var( "S2C" , "SEED,SIG,PH,AMP" , "DENS" , "Density in phase/amplitude bin" , VT_REAL );

  add_table( "S2C" , "SEED,SIG,SEC" , "Time-domain grid (time-locked)" );
  add_var( "S2C" , "SEED,SIG,SEC" , "MEAN" , "Mean amplitude at time bin" , VT_REAL );
  add_var( "S2C" , "SEED,SIG,SEC" , "SE" , "Bootstrap SE of mean [emit-se]" , VT_REAL );
  add_var( "S2C" , "SEED,SIG,SEC" , "CI_LO" , "Bootstrap CI lower bound" , VT_REAL );
  add_var( "S2C" , "SEED,SIG,SEC" , "CI_HI" , "Bootstrap CI upper bound" , VT_REAL );

  add_table( "S2C" , "SEED,SIG,SEC,AMP" , "Time-by-amplitude density" );
  add_var( "S2C" , "SEED,SIG,SEC,AMP" , "DENS" , "Density in time/amplitude bin" , VT_REAL );

  //
  // DROP-ANNOTS
  //

  add_cmd( "annot" , "DROP-ANNOTS" , "Drop annotations" );
  add_url( "DROP-ANNOTS" , "annotations/#drop-annots" );
  add_verb( "DROP-ANNOTS" ,
	    "DROP-ANNOTS removes one or more loaded annotation classes from the current EDF.\n"
	    "\n"
	    "Use it to discard unwanted annotations before downstream analysis or export.\n"
	    "\n"
	    "With the 'mask' option, it instead drops only the individual instances of the\n"
	    "named (or, if 'annot' is not given, all loaded) annotation classes that are\n"
	    "masked, using the same any/all/start overlap logic as ANNOTS; the annotation\n"
	    "class/channel itself is left in place even if this empties it of instances." );
  add_param( "DROP-ANNOTS" , "annot" , "N4,M" , "Drop annotations 'N4' and 'M' (or, with 'mask', restrict instance-dropping to these classes)" );
  add_param( "DROP-ANNOTS" , "mask" , "" , "Drop only masked instances, rather than whole annotation classes" );
  add_param( "DROP-ANNOTS" , "any" , "" , "With 'mask', drop instances with no overlap with an unmasked region (default)" );
  add_param( "DROP-ANNOTS" , "all" , "" , "With 'mask', drop instances not completely within an unmasked region" );
  add_param( "DROP-ANNOTS" , "start" , "" , "With 'mask', drop instances that start in a masked region" );

  //
  // ANNOTS
  //

  add_cmd( "annot" , "ANNOTS" , "List annotations" );
  add_url( "ANNOTS" , "annotations/#annots" );
  add_verb( "ANNOTS" ,
	    "ANNOTS lists loaded annotations either as class summaries, instance summaries or per-epoch overlaps.\n"
	    "\n"
	    "It can restrict output to annotations overlapping unmasked regions, or include masked annotations\n"
	    "with explicit mask-status fields for each instance." );
  //  add_note( "ANNOTS" , "Any formatted free text goes here,\n shown at end of verbose help link\n");

  add_param( "ANNOTS" , "annot" , "N2,N3" , "Restrict output to these annotations" );
  add_param( "ANNOTS" , "epoch" , "" , "Show epoch-level summaries" );
  add_param( "ANNOTS" , "show-masked" , "" , "Show masked annotations (default is not to do so)" );
  add_param( "ANNOTS" , "any" , "" , "Keep annotations that have any overlap with one or more unmasked epochs (default)" );
  add_param( "ANNOTS" , "all" , "" , "Only keep annotations that are completely within unmasked epochs" );
  add_param( "ANNOTS" , "start" , "" , "Keep annotations that start in an unmasked epoch" );

  add_table( "ANNOTS" , "ANNOT" , "Class-level annotation summary" );
  add_var( "ANNOTS" , "ANNOT" , "COUNT" , "Number of instances of that annotation class" , VT_INTEGER );
  add_var( "ANNOTS" , "ANNOT" , "DUR" , "Combined duration (seconds) of all instances of that annotation class" , VT_REAL );

  add_table( "ANNOTS" , "ANNOT,INST" , "Instance-level annotation summary" );
  add_var( "ANNOTS" , "ANNOT,INST" , "COUNT" , "Number of instances of that annotation class and instance ID" , VT_INTEGER );
  add_var( "ANNOTS" , "ANNOT,INST" , "DUR" , "Combined duration (seconds) of all instances of that annotation class and instance ID" , VT_REAL );

  add_table( "ANNOTS" , "ANNOT,INST,T" , "Instance-level annotation tabulation" );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "START" , "Start time (secs) of this instance" , VT_REAL );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "STOP" , "Stop time (secs) of this instance" , VT_REAL );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "DUR" , "Annotation duration (secs)" , VT_REAL );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "VAL" , "The meta-data for this instance, if any exists (otherwise missing NA)" , VT_TEXT );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "ALL_MASKED" , "Annotation interval is completely masked (1/0) [show-masked]" , VT_BOOLEAN );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "ALL_UNMASKED" , "Annotation interval is completely unmasked (1/0) [show-masked]" , VT_BOOLEAN );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "SOME_MASKED" , "Annotation interval overlaps any masked region (1/0) [show-masked]" , VT_BOOLEAN );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "SOME_UNMASKED" , "Annotation interval overlaps any unmasked region (1/0) [show-masked]" , VT_BOOLEAN );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "START_MASKED" , "Annotation start lies in a masked region (1/0) [show-masked]" , VT_BOOLEAN );

  add_var( "ANNOTS" , "ANNOT,INST,T" , "CH" , "Any associated channel(s)" , VT_TEXT );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "START_ELAPSED_HMS" , "Annotation start (elapsed hh:mm:ss)" , VT_TEXT );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "START_HMS" , "Annotation start" , VT_TEXT );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "STOP_ELAPSED_HMS" , "Annotation stop (elapsed hh:mm:ss)" , VT_TEXT );
  add_var( "ANNOTS" , "ANNOT,INST,T" , "STOP_HMS" , "Annotation stop" , VT_TEXT );

  add_table( "ANNOTS" , "E,INTERVAL,INST,CH" , "Per-epoch instance-level annotation tabulation" );
  add_var( "ANNOTS" , "E,INTERVAL,INST,CH" , "AMASK" , "Annotation instance is masked/excluded under the current overlap rule (1/0) [epoch]" , VT_BOOLEAN );
  add_var( "ANNOTS" , "E,INTERVAL,INST,CH" , "EMASK" , "Epoch is masked/excluded (1/0) [epoch]" , VT_BOOLEAN );

  //
  // AXA
  //

  add_cmd( "annot" , "AXA" , "Annotation cross-tabs" );
  add_url( "AXA" , "annotations/#axa" );
  add_verb( "AXA" ,
	    "AXA summarizes pairwise relationships between seed annotations and other annotations.\n"
	    "\n"
	    "It reports overlap, distance-to-nearest, counts and total spanned duration, optionally\n"
	    "stratified within channels or by annotation instance. Nearest distances select the smallest\n"
            "absolute anchor distance (ties precede); this correction can change previous results.\n"
            "Points contribute to distances; overlap means use positive-duration seeds only.\n"
            "Without w, nearest distances are unrestricted. Optional offset profiles require bg,\n"
            "use segment-specific baseline target rates, and are independent of w. offset=5,1,50\n"
            "has centres +/-2.5 through +/-52.5 seconds; windows are half-open." );
  add_param( "AXA" , "annot" , "N2,N3,arousal,apnea" , "Annotations to query" );
  add_param( "AXA" , "by-instance" , "" , "Define distinct annotations using class/instance ID" );
  add_param( "AXA" , "match-instance" , "" , "Only compare annotations with matching instance IDs [by-instance]" );
  add_param( "AXA" , "flatten" , "" , "Flatten events within each annotation before comparison" );
  add_param( "AXA" , "within-channel" , "" , "Restrict comparisons to annotations within the same channel" );
  add_param( "AXA" , "start" , "" , "Use annotation starts as the anchor for nearest-distance comparisons" );
  add_param( "AXA" , "stop" , "" , "Use annotation stops as the anchor for nearest-distance comparisons" );
  add_param( "AXA" , "w" , "5" , "Time window in seconds for nearest-distance comparisons" );
  add_param( "AXA" , "truncate" , "" , "Truncate nearest distances to the search window instead of excluding them" );
  add_param( "AXA" , "trunc" , "" , "Alias for truncate" );
  add_param( "AXA" , "bg" , "EPOCHED" , "Explicit background intervals; restrict anchors and forbid nearest matches across gaps" );
  add_param( "AXA" , "offset" , "5,1,50" , "Optional anchor-rate lag profile: width,increment,max (centres 0,+/-increment..+/-max, windows centre+/-width/2); requires bg; independent of w" );
  add_param( "AXA" , "offset-seed" , "arousal" , "Restrict offset profile output to these seeds (other AXA outputs remain all-by-all)" );
  add_param( "AXA" , "verbose" , "" , "Write additional event-level information to the console" );
  
  add_table( "AXA" , "SEED,ANNOT" , "AXA pairwise metrics" );
  add_var( "AXA" , "SEED,ANNOT" , "P" , "Mean proportion of each seed spanned by annotation" , VT_REAL );
  //add_var( "AXA" , "SEED,ANNOT" , "P_MD" , "Median proportion of each seed spanned by annotation" );
  add_var( "AXA" , "SEED,ANNOT" , "T" , "Mean time (secs) spanned by annotation per seed event" , VT_REAL );
  //add_var( "AXA" , "SEED,ANNOT" , "T_MD" , "Median time (secs) spanned by annotation per seed event" );
  add_var( "AXA" , "SEED,ANNOT" , "N" , "Mean number of spanning annotations per seed event" , VT_REAL );
  //add_var( "AXA" , "SEED,ANNOT" , "N_MD" , "Median number of spanning annotations per seed event" );
  add_var( "AXA" , "SEED,ANNOT" , "A" , "Proportion of seeds with any spanning annotation" , VT_REAL );
  add_var( "AXA" , "SEED,ANNOT" , "D" , "Time (distance) to nearest" , VT_REAL );
  add_var( "AXA" , "SEED,ANNOT" , "DABS" , "|Time| (distance) to nearest" , VT_REAL );
  add_var( "AXA" , "SEED,ANNOT" , "D_N" , "Number of seeds with a nearest event" , VT_INTEGER );
  add_var( "AXA" , "SEED,ANNOT" , "TOT_N" , "Total number of (flattened) annotations spanning all seeds" , VT_INTEGER );
  add_var( "AXA" , "SEED,ANNOT" , "TOT_T" , "Total duration (secs) of (flattened) annotations spanning all seeds" , VT_REAL );

  add_table( "AXA" , "CH,SEED,ANNOT" , "AXA pairwise metrics, within-channel" );
  add_var( "AXA" , "CH,SEED,ANNOT" , "P" , "Mean proportion of each seed spanned by annotation" , VT_REAL );
  //add_var( "AXA" , "CH,SEED,ANNOT" , "P_MD" , "Median proportion of each seed spanned by annotation" );
  add_var( "AXA" , "CH,SEED,ANNOT" , "T" , "Mean time (secs) spanned by annotation per seed event" , VT_REAL );
  //add_var( "AXA" , "CH,SEED,ANNOT" , "T_MD" , "Median time (secs) spanned by annotation per seed event" );
  add_var( "AXA" , "CH,SEED,ANNOT" , "N" , "Mean number of spanning annotations per seed event" , VT_REAL );
  //add_var( "AXA" , "CH,SEED,ANNOT" , "N_MD" , "Median number of spanning annotations per seed event" );
  add_var( "AXA" , "CH,SEED,ANNOT" , "A" , "Proportion of seeds with any spanning annotation" , VT_REAL );
  add_var( "AXA" , "CH,SEED,ANNOT" , "D" , "Time (distance) to nearest" , VT_REAL );
  add_var( "AXA" , "CH,SEED,ANNOT" , "DABS" , "|Time| (distance) to nearest" , VT_REAL );
  add_var( "AXA" , "CH,SEED,ANNOT" , "D_N" , "Number of seeds with a nearest event" , VT_INTEGER );
  add_var( "AXA" , "CH,SEED,ANNOT" , "TOT_N" , "Total number of (flattened) annotations spanning all seeds" , VT_INTEGER );
  add_var( "AXA" , "CH,SEED,ANNOT" , "TOT_T" , "Total duration (secs) of (flattened) annotations spanning all seeds" , VT_REAL );

  for ( const std::string strata : { "SEED,ANNOT,OFFSET", "CH,SEED,ANNOT,OFFSET" } )
    {
      add_table( "AXA", strata, "Descriptive anchor-rate offset profile (no permutations)" );
      add_var( "AXA", strata, "INT", "Half-open offset window bounds [centre-width/2,centre+width/2) in seconds; OFFSET is the centre" , VT_TEXT );
      add_var( "AXA", strata, "N_OBS", "All seed-target anchor pairs in window" , VT_INTEGER );
      add_var( "AXA", strata, "EXPOSURE", "Summed available window duration (seconds)" , VT_REAL );
      add_var( "AXA", strata, "N_EXP_RATE", "Segment-specific baseline-rate expected count" , VT_REAL );
      add_var( "AXA", strata, "RATE", "Observed pairs per second of exposure" , VT_REAL );
      add_var( "AXA", strata, "ENRICHMENT", "Observed / baseline-rate expectation; missing for zero exposure or expectation" , VT_REAL );
    }

  //
  // SPANNING
  //

  add_cmd( "annot" , "SPANNING" , "Annotation coverage" );
  add_url( "SPANNING" , "annotations/#spanning" );
  add_verb( "SPANNING" ,
	    "SPANNING measures how much of the recording is covered by one or more annotation classes.\n"
	    "\n"
	    "It reports total annotation duration, collapsed covered duration, uncovered duration and any\n"
	    "invalid annotations that extend beyond the EDF timeline." );
  add_param( "SPANNING" , "annot" , "N1,N2,N3,R,W" , "Spanning annotation group" );

  add_table( "SPANNING" , "N" , "Invalid annotations" );
  add_var( "SPANNING" , "N" , "ANNOT" , "Annotation class" , VT_TEXT );
  add_var( "SPANNING" , "N" , "INST" , "Annotation instance" , VT_TEXT );
  add_var( "SPANNING" , "N" , "START" , "Start (seconds)" , VT_REAL );
  add_var( "SPANNING" , "N" , "STOP" , "Stop (seconds)" , VT_REAL );
  add_var( "SPANNING" , "N" , "DUR" , "Duration beyond the EDF timeline (seconds)" , VT_REAL );

  add_table( "SPANNING" , "" , "Spanning summary report" );
  add_var( "SPANNING" , "" , "REC_SEC" , "EDF recording duration (seconds)" , VT_REAL );
  add_var( "SPANNING" , "" , "REC_HMS" , "EDF recording duration (hh:mm:ss)" , VT_TEXT );

  add_var( "SPANNING" , "" , "ANNOT_N" , "Number of annotations in group" , VT_INTEGER );
  add_var( "SPANNING" , "" , "ANNOT_SEC" , "Total (potentially overlapping) annotation duration (secs)" , VT_REAL );
  add_var( "SPANNING" , "" , "ANNOT_HMS" , "Total (potentially overlapping) annotation duration (hh:mm:ss)" , VT_TEXT );

  add_var( "SPANNING" , "" , "ANNOT_OVERLAP" , "Do any annotations in group overlap w/ one another (0/1)?" , VT_BOOLEAN );

  add_var( "SPANNING" , "" , "INVALID_N" , "Number of annotations that over-extend EDF duration" , VT_INTEGER );
  add_var( "SPANNING" , "" , "VALID_N" , "Number of valid annotations, ANNOT_N - INVALID_N" , VT_INTEGER );
  add_var( "SPANNING" , "" , "NSEGS" , "Number of contiguous annotation blocks" , VT_INTEGER );

  add_var( "SPANNING" , "" , "INVALID_SEC" , "Total duration of all annotation beyond EDF end" , VT_REAL );

  add_var( "SPANNING" , "" , "SPANNED_PCT" , "% of EDF spanned by 1+ of these annotations" , VT_REAL );
  add_var( "SPANNING" , "" , "SPANNED_SEC" , "Duration of EDF spanned by 1+ of these annotations (secs)" , VT_REAL );
  add_var( "SPANNING" , "" , "SPANNED_HMS" , "Duration of EDF spanned by 1+ of these annotations (hh:mm:ss)" , VT_TEXT );

  add_var( "SPANNING" , "" , "UNSPANNED_PCT" , "% of EDF unspanned by 1+ of these annotations" , VT_REAL );
  add_var( "SPANNING" , "" , "UNSPANNED_SEC" , "Duration of EDF unspanned by 1+ of these annotations (secs)" , VT_REAL );
  add_var( "SPANNING" , "" , "UNSPANNED_HMS" , "Duration of EDF unspanned by 1+ of these annotations (hh:mm:ss)" , VT_TEXT );

  //
  // WRITE-ANNOTS
  //

  add_cmd( "annot" , "WRITE-ANNOTS" , "Write annotations" );
  add_url( "WRITE-ANNOTS" , "outputs/#write-annots" );
  add_verb( "WRITE-ANNOTS" ,
	    "WRITE-ANNOTS exports the current annotation set to disk.\n"
	    "\n"
	    "It can write XML output or Luna's .annot format, making it useful after creating,\n"
	    "remapping or otherwise editing annotations inside a command stream." );
  
  add_param( "WRITE-ANNOTS" , "file" , "out.annot" , "Write annotations to this file" );
  add_param( "WRITE-ANNOTS" , "annot-dir" , "annots/" , "Write one annotation file per EDF into this directory" );
  add_param( "WRITE-ANNOTS" , "annot" , "N2,N3" , "Restrict output to these annotations" );
  add_param( "WRITE-ANNOTS" , "prefix" , "sp_" , "Also include annotations matching these prefixes" );
  add_param( "WRITE-ANNOTS" , "xml" , "" , "Force XML output format" );
  add_param( "WRITE-ANNOTS" , "hms" , "" , "Use clock times rather than elapsed seconds in .annot output" );
  add_param( "WRITE-ANNOTS" , "dhms" , "" , "Use date+time stamps in .annot output" );
  add_param( "WRITE-ANNOTS" , "collapse" , "" , "Collapse internal EDF+D offsets back to standard EDF timing" );
  add_param( "WRITE-ANNOTS" , "min-dur" , "30" , "Enforce a minimum duration for output annotations" );
  add_param( "WRITE-ANNOTS" , "meta" , "F" , "Toggle writing metadata fields" );
  add_param( "WRITE-ANNOTS" , "tab-meta" , "" , "Write metadata in tabular columns instead of key=value form" );
  add_param( "WRITE-ANNOTS" , "headers" , "" , "Include .annot header lines" );
  add_param( "WRITE-ANNOTS" , "specials" , "" , "Include Luna special annotations in output" );
  add_param( "WRITE-ANNOTS" , "minimal" , "" , "Minimal output format" );
  add_param( "WRITE-ANNOTS" , "min" , "" , "Alias for minimal" );
  add_param( "WRITE-ANNOTS" , "set-id" , "" , "Write the EDF ID as annotation metadata" );
  add_param( "WRITE-ANNOTS" , "set-id-key" , "ID" , "Metadata key name used with set-id" );
  add_param( "WRITE-ANNOTS" , "offset" , "2.5" , "Apply this time offset in seconds to all annotations on write" );
  add_param( "WRITE-ANNOTS" , "remap" , "N2|Stage2" , "On-the-fly class label remapping for output" );

  //
  // META
  //

  add_cmd( "annot" , "META" , "Annotation meta-data" );
  add_verb( "META" ,
	    "META adds or updates per-instance meta-data fields on existing annotations.\n"
	    "\n"
	    "Modes:\n"
	    "  dur               : store annotation duration in seconds\n"
	    "  sig (with mean/min/max/range) : store a signal statistic over the annotation interval\n"
	    "  other (with flag/count/gap/copy-md/...) : relate to other annotation classes\n"
	    "  expr=#...#        : evaluate an expression using existing metadata fields as variables\n"
	    "\n"
	    "In other= mode, look= selects candidate annotations (any/overlap/next/prev/nearest\n"
	    "and start/stop/midpoint anchored variants), and one output function writes a flag,\n"
	    "count, signed gap, or copied metadata value.\n"
	    "\n"
	    "Use it when annotations need extra attached values for later tabulation, filtering or export." );
  add_param( "META" , "annot" , "spindle" , "Annotations to update" );
  add_param( "META" , "md" , "DUR" , "Metadata field name to set" );
  add_param( "META" , "dur" , "" , "Store the annotation duration" );
  add_param( "META" , "sig" , "C3" , "Use signal-based summaries over each annotation interval" );
  add_param( "META" , "mean" , "" , "Store the mean value of the signal/window" );
  add_param( "META" , "min" , "" , "Store the minimum value of the signal/window" );
  add_param( "META" , "max" , "" , "Store the maximum value of the signal/window" );
  add_param( "META" , "range" , "" , "Store the signal range over the interval/window" );
  add_param( "META" , "other" , "arousal" , "Use other annotations to derive metadata" );
  add_param( "META" , "flatten" , "" , "Flatten other annotations before overlap-based calculations" );
  add_param( "META" , "flag" , "" , "Store whether any matching other annotation exists after applying look= and windowing" );
  add_param( "META" , "overlap" , "" , "Alias for flag with look=overlap" );
  add_param( "META" , "complete-overlap" , "" , "Store whether the interval is completely spanned by another annotation" );
  add_param( "META" , "whole-other" , "" , "Store whether the interval completely spans another annotation" );
  add_param( "META" , "count" , "" , "Store the number of matching other annotations after applying look= and windowing" );
  add_param( "META" , "gap" , "" , "Store signed interval-gap in seconds to the selected other annotation" );
  add_param( "META" , "gap-start" , "" , "Store signed start-to-start gap in seconds to the selected other annotation" );
  add_param( "META" , "gap-stop" , "" , "Store signed stop-to-stop gap in seconds to the selected other annotation" );
  add_param( "META" , "gap-midpoint" , "" , "Store signed midpoint-to-midpoint gap in seconds to the selected other annotation" );
  add_param( "META" , "w" , "0.5" , "Expand the interval symmetrically by this many seconds before evaluating" );
  add_param( "META" , "w-left" , "0.5" , "Expand the interval left by this many seconds" );
  add_param( "META" , "w-right" , "0.5" , "Expand the interval right by this many seconds" );
  add_param( "META" , "expr" , "#conf*dur#" , "Expression evaluated per instance using existing metadata fields as variables (also: dur)" );
  add_param( "META" , "copy-md" , "spo2_nadir" , "Copy this metadata field from the selected other annotation (requires other= and look=)" );
  add_param( "META" , "look" , "next" , "How to find related annotations: any, overlap, next, prev, nearest, next-start, next-stop, next-midpoint, prev-start, prev-stop, or prev-midpoint" );
  add_param( "META" , "prefer" , "longest" , "Tie-break when multiple candidates match: first, last, or longest (default: longest for any/overlap, first otherwise)" );

  //
  // ESPAN
  //

  add_cmd( "annot" , "ESPAN" , "Epoch annotation coverage" );
  add_verb( "ESPAN" ,
	    "ESPAN summarizes, epoch by epoch, how much time is covered by selected annotations.\n"
	    "\n"
	    "It is useful when you want annotation coverage expressed on the same epoch grid used by\n"
	    "other Luna analyses." );
  add_param( "ESPAN" , "annot" , "spindle" , "Annotations to summarize by epoch" );
  add_param( "ESPAN" , "sec" , "T" , "Emit spanned seconds per epoch" );
  add_param( "ESPAN" , "pct" , "T" , "Emit proportion of the epoch spanned" );
  add_param( "ESPAN" , "cnt" , "T" , "Emit the count of overlapping annotation instances" );
  add_param( "ESPAN" , "has" , "T" , "Emit a 0/1 flag for any overlap in the epoch" );
  add_param( "ESPAN" , "verbose" , "" , "Emit original and clipped per-instance overlaps" );

  add_table( "ESPAN" , "E" , "Per-epoch summary across all selected annotations" );
  add_var( "ESPAN" , "E" , "SEC" , "Seconds spanned by any selected annotation in the epoch [sec]" , VT_REAL );
  add_var( "ESPAN" , "E" , "PCT" , "Proportion of the epoch spanned [pct]" , VT_REAL );
  add_var( "ESPAN" , "E" , "HAS" , "Epoch has any selected annotation overlap (1/0) [has]" , VT_BOOLEAN );
  add_var( "ESPAN" , "E" , "CNT" , "Count of overlapping annotation instances across all selected annotations [cnt]" , VT_INTEGER );

  add_table( "ESPAN" , "E,ANNOT" , "Per-epoch summary within annotation class" );
  add_var( "ESPAN" , "E,ANNOT" , "SEC" , "Seconds spanned by this annotation in the epoch [sec]" , VT_REAL );
  add_var( "ESPAN" , "E,ANNOT" , "PCT" , "Proportion of the epoch spanned by this annotation [pct]" , VT_REAL );
  add_var( "ESPAN" , "E,ANNOT" , "HAS" , "This annotation overlaps the epoch (1/0) [has]" , VT_BOOLEAN );
  add_var( "ESPAN" , "E,ANNOT" , "CNT" , "Count of overlapping instances of this annotation [cnt]" , VT_INTEGER );

  add_table( "ESPAN" , "E,ANNOT,INST" , "Verbose per-instance overlaps within epoch [verbose]" );
  add_var( "ESPAN" , "E,ANNOT,INST" , "START" , "Original annotation start time (seconds)" , VT_REAL );
  add_var( "ESPAN" , "E,ANNOT,INST" , "STOP" , "Original annotation stop time (seconds)" , VT_REAL );
  add_var( "ESPAN" , "E,ANNOT,INST" , "DUR" , "Original annotation duration (seconds)" , VT_REAL );
  add_var( "ESPAN" , "E,ANNOT,INST" , "XSTART" , "Clipped overlap start within the epoch (seconds)" , VT_REAL );
  add_var( "ESPAN" , "E,ANNOT,INST" , "XSTOP" , "Clipped overlap stop within the epoch (seconds)" , VT_REAL );
  add_var( "ESPAN" , "E,ANNOT,INST" , "XDUR" , "Clipped overlap duration within the epoch (seconds)" , VT_REAL );

  //
  // A2S
  //

  add_cmd( "annot" , "A2S" , "Annotation-to-signal" );
  add_verb( "A2S" ,
	    "A2S creates a derived signal from annotations.\n"
	    "\n"
	    "Typically this means generating a 0/1 or otherwise annotation-driven time series that can be\n"
	    "used by later signal-based commands." );
  add_param( "A2S" , "annot" , "spindle" , "Annotations to convert to signals" );
  add_param( "A2S" , "sr" , "100" , "Sample rate of the derived signal (may be fractional, e.g. 0.2, if sr x record duration is an integer)" );
  add_param( "A2S" , "label" , "SPINDLE" , "Output signal label(s); defaults to the annotation names" );
  add_param( "A2S" , "numeric-inst" , "" , "Use numeric instance IDs as signal values instead of 0/1" );

  //
  // REMAP
  //

  add_cmd( "annot" , "REMAP" , "Remap annotations" );
  add_url( "REMAP" , "annotations/#remap" );
  add_verb( "REMAP" ,
	    "REMAP applies annotation label remappings after annotations have already been loaded.\n"
	    "\n"
	    "It reads one or more remapping files, updates annotation class names in memory and tracks the\n"
	    "old-to-new mapping so the changes can be inspected later via ALIASES." );
  add_param( "REMAP" , "file" , "remap.txt" , "One or more remapping definition files" );
  add_param( "REMAP" , "remap-col" , "" , "Require a leading 'remap' column in the input file" );
  add_param( "REMAP" , "optional-remap-col" , "" , "Allow, but do not require, a leading 'remap' column" );
  add_param( "REMAP" , "allow-spaces" , "T" , "Allow quoted space-delimited as well as tab-delimited fields" );
  add_param( "REMAP" , "verbose" , "" , "Log parsed remappings and remapped annotations" );

  //
  // MAKE-ANNOTS
  //

  add_cmd( "annot" , "MAKE-ANNOTS" , "Make annotations" );
  add_url( "MAKE-ANNOTS" , "annotations/#make-annots" );
  add_verb( "MAKE-ANNOTS" ,
	    "MAKE-ANNOTS is a multi-mode utility for creating new annotations from existing annotations or epochs.\n"
	    "\n"
	    "The main modes are:\n"
	    "  expr        Combine two annotations using A|B, A*B, A+B or A-B\n"
	    "  left/right  Grouped operations using comma-delimited annotation lists\n"
	    "  epoch       Create one flattened background annotation across unmasked epochs\n"
	    "  epoch-num   Create one distinct annotation class per unmasked epoch\n"
	    "  split       Break an annotation into epoch-bounded fragments\n"
	    "  flatten     Collapse overlapping intervals within one annotation\n"
	    "  complement  Create the inverse of one or more annotations across the record\n"
	    "  pool        Pool intervals across multiple annotations, optionally flattening overlaps\n"
	    "  w / w-left / w-right\n"
	    "              Expand annotations into windows around existing intervals\n"
	    "  midpoint / start / stop\n"
	    "              Reduce intervals to 0-duration markers\n"
	    "\n"
	    "In general, annot names the new annotation class to create. Some modes operate on\n"
	    "existing annotations via orig-annot, split, flatten, complement, pool or pool-flatten;\n"
	    "the expr mode instead uses expr to define a binary annotation set operation.\n"
	    "Grouped operations use left, right and op=union|intersection|keep|drop;\n"
	    "match=any|start|end optionally changes overlap matching for keep/drop." );
  add_param( "MAKE-ANNOTS" , "annot" , "NEW" , "Name of the annotation class to create" );
  add_param( "MAKE-ANNOTS" , "expr" , "A|B" , "Binary set expression: A|B, A*B, A+B or A-B" );
  add_param( "MAKE-ANNOTS" , "left" , "A,B,C" , "Grouped expr-mode left-hand annotation classes" );
  add_param( "MAKE-ANNOTS" , "right" , "D,E,F" , "Grouped expr-mode right-hand annotation classes" );
  add_param( "MAKE-ANNOTS" , "op" , "keep" , "Grouped operation: union, intersection, keep or drop" );
  add_param( "MAKE-ANNOTS" , "match" , "any" , "For grouped keep/drop: match any overlap, or an event start/end within the right group" );
  add_param( "MAKE-ANNOTS" , "ch" , "C3" , "Assign this channel label to created annotations in expr mode" );
  add_param( "MAKE-ANNOTS" , "epoch" , "EPOCH" , "Create annotations spanning each unmasked epoch" );
  add_param( "MAKE-ANNOTS" , "epoch-num" , "EPOCH" , "Create one distinct annotation class per unmasked epoch" );
  add_param( "MAKE-ANNOTS" , "w" , "1,5,10" , "For epoch mode, create symmetric edge windows of these durations (seconds)" );
  add_param( "MAKE-ANNOTS" , "collapse-edges" , "" , "In epoch mode, collapse left/right edge windows into one class" );
  add_param( "MAKE-ANNOTS" , "edge" , "EDGE" , "Base label for edge-window annotations in epoch mode" );
  add_param( "MAKE-ANNOTS" , "s" , "1" , "Sequence increment for edge-window instance labels" );
  add_param( "MAKE-ANNOTS" , "split" , "OLD" , "Split an annotation into epoch-bounded pieces" );
  add_param( "MAKE-ANNOTS" , "flatten" , "OLD" , "Flatten overlapping intervals from an existing annotation" );
  add_param( "MAKE-ANNOTS" , "complement" , "A,B" , "Create the complement of one or more annotations across the record" );
  add_param( "MAKE-ANNOTS" , "pool" , "A,B" , "Pool intervals from multiple annotations without flattening" );
  add_param( "MAKE-ANNOTS" , "pool-flatten" , "A,B" , "Pool intervals from multiple annotations and flatten overlaps" );
  add_param( "MAKE-ANNOTS" , "orig-annot" , "OLD" , "Source annotation class for windowing or point-reduction modes" );
  add_param( "MAKE-ANNOTS" , "w-left" , "2" , "Expand source annotations left by this many seconds" );
  add_param( "MAKE-ANNOTS" , "w-right" , "2" , "Expand source annotations right by this many seconds" );
  add_param( "MAKE-ANNOTS" , "midpoint" , "" , "Reduce each source annotation to a 0-duration midpoint marker" );
  add_param( "MAKE-ANNOTS" , "start" , "" , "Reduce each source annotation to a 0-duration start marker" );
  add_param( "MAKE-ANNOTS" , "stop" , "" , "Reduce each source annotation to a 0-duration stop marker" );


  //
  // DAYS
  //

  add_cmd( "actig" , "DAYS" , "Create day and clock-time annotations for multi-day recordings" );
  add_url( "DAYS" , "annotations/#days" );
  add_verb( "DAYS" ,
	    "DAYS creates annotations marking calendar days and clock-time periods across\n"
	    "the recording. Designed for multi-day recordings such as actigraphy.\n"
	    "\n"
	    "Day annotations (day01, day02, ...) span from the recording start to the first\n"
	    "day boundary, then each subsequent 24-hour period. By default days start at\n"
	    "noon; use anchor to change (e.g. anchor=0 for midnight-to-midnight).\n"
	    "\n"
	    "With the hours option, hourly annotations (00h..23h) are added, each spanning\n"
	    "the corresponding clock hour across all days. With halves, AM and PM annotations\n"
	    "are created spanning midnight-to-noon and noon-to-midnight respectively.\n"
	    "With weekend, each anchored day window that begins on Saturday or Sunday also\n"
	    "receives a weekend annotation.\n"
	    "\n"
	    "With bin, arbitrary-duration clock-time bins are created (e.g. bin=15m gives\n"
	    "96 bins b00..b95 per day cycle). Duration can be specified in seconds (s),\n"
	    "minutes (m), or hours (h); default unit is seconds.\n"
	    "\n"
	    "With window, named clock-time intervals are created that repeat each day\n"
	    "(e.g. window=evening:16:00-20:00). Multiple windows are comma-separated.\n"
	    "Windows may cross midnight (e.g. window=night:22:00-06:00). If no label is\n"
	    "given, windows are named W1, W2, etc." );

  add_param( "DAYS" , "days" , "T" , "Whether to create day annotations (default: T); set days=F to suppress" );
  add_param( "DAYS" , "anchor" , "12" , "Hour (0-23) at which a new day begins (default: 12 = noon)" );
  add_param( "DAYS" , "prefix" , "day" , "Prefix for day annotation labels (default: day)" );
  add_param( "DAYS" , "hours" , "" , "Also create hourly annotations (00h, 01h, ..., 23h)" );
  add_param( "DAYS" , "hour-prefix" , "" , "Prefix for hourly annotation labels" );
  add_param( "DAYS" , "bin" , "" , "Create clock-time bin annotations of given duration; suffix s/m/h for seconds/minutes/hours (e.g. 15m, 2h, 900s)" );
  add_param( "DAYS" , "bin-prefix" , "b" , "Prefix for bin annotation labels (default: b)" );
  add_param( "DAYS" , "window" , "" , "Create named clock-window annotations repeating each day; format: [label:]HH:MM-HH:MM, comma-separated for multiple" );
  add_param( "DAYS" , "halves" , "" , "Also create AM and PM annotations" );
  add_param( "DAYS" , "weekend" , "" , "Also create weekend annotations for anchored day windows starting on Saturday/Sunday" );
  add_param( "DAYS" , "weekend-label" , "WEEKEND" , "Label for weekend annotations (default: WEEKEND)" );
  add_param( "DAYS" , "verbose" , "" , "Output day-level details to the output database" );


  //
  // ACTIG
  //

  add_cmd( "actig" , "ACTIG" , "Actigraphy nonparametric metrics and wake/sleep scoring" );
  add_url( "ACTIG" , "annotations/#actig" );
  add_verb( "ACTIG" ,
	    "ACTIG computes standard nonparametric circadian rhythm metrics\n"
	    "and optionally performs wake/sleep scoring from an activity signal.\n"
	    "Gaps (non-wear, bad data) are handled automatically: run MASK and\n"
	    "RE before ACTIG to mark bad intervals. Epochs with insufficient\n"
	    "samples (< gap-min-pct of expected) are flagged as gaps and\n"
	    "excluded from all calculations. Gap runs are annotated as G (score) or GP (score-period).\n"
	    "\n"
	    "Nonparametric metrics (always computed):\n"
	    "  IS   Interdaily stability (0=random, 1=perfectly regular)\n"
	    "  IV   Intradaily variability (~0=smooth, >1=fragmented)\n"
	    "  L5   Mean activity in the least active 5h window\n"
	    "  M10  Mean activity in the most active 10h window\n"
	    "  RA   Relative amplitude: (M10-L5)/(M10+L5)\n"
	    "\n"
	    "Wake/sleep scoring methods (with score option):\n"
	    "  luna       Generic robust scorer (default): device- and epoch-size-\n"
	    "             agnostic; uses log-transform, robust normalization,\n"
	    "             local smoothing (smooth), burst density (burst), and\n"
	    "             run-length persistence rules (min-sleep, max-gap, min-wake).\n"
	    "             Works with any activity metric (ENMO, counts, MESA, etc.).\n"
	    "             Optional diagnostic channels (channels): adds _Z, _L, _D,\n"
	    "             _CS, _SW signals to the EDF for visual inspection.\n"
	    "  cole       Cole-Kripke (1992) weighted moving average; requires\n"
	    "             epoch=60 and counts-per-minute activity signal.\n"
	    "  threshold  Simple threshold on raw activity level.\n"
	    "\n"
	    "Fragmentation metrics (with score or prescored option):\n"
	    "  SFI        Sleep fragmentation index: sleep->wake transitions per hour sleep\n"
	    "  SFI_ACT    Actigraphy-style FI = MI_ACT + FI_ACT\n"
	    "  MI_ACT     Movement index: % wake epochs within the sleep period\n"
	    "  FI_ACT     Fragmentation index: % sleep bouts that are <=1 epoch\n"
	    "  TP_SW_S/W  P(sleep->wake) within the sleep/wake period (Bayesian MLE)\n"
	    "  TP_WS_S/W  P(wake->sleep) within the sleep/wake period (Bayesian MLE)\n"
	    "  TRANS_ENT  Shannon conditional entropy H(X_t|X_{t-1}) (bits)\n"
	    "  RL_ENT     Run-length entropy of bout-length distribution (bits)\n"
	    "All fragmentation metrics are restricted to within the sleep period (SP)\n"
	    "or wake period (WP). The period is defined by sleep-period/wake-period\n"
	    "annotations if present; otherwise empirically as the first-to-last sleep\n"
	    "epoch span for SP and its complement for WP.\n"
	    "\n"
	    "With prescored, ACTIG uses existing epoch annotations instead of\n"
	    "activity-based scoring. Empty value defaults to S/W epoch labels;\n"
	    "specify prescored=sleep-epoch-label,wake-epoch-label to override.\n"
	    "sleep-period/wake-period annotations (default SP/WP) are used separately\n"
	    "to define the sleep/wake windows for fragmentation.\n"
	    "With score, ACTIG creates W (wake), S (sleep), and G (gap)\n"
	    "annotations by default (override with wake= / sleep= / gap-out=).\n"
	    "With score-period, ACTIG creates WP/SP period-window annotations only,\n"
	    "suppressing all metric output. Coarser defaults produce contiguous blocks\n"
	    "suitable for use as sleep-period/wake-period in a subsequent ACTIG score run.\n"
	    "Per-day summaries include VALID_MIN, VALID_PCT, INCLUDED, and an\n"
	    "optional day-level QC layer. INCLUDED remains coverage-only\n"
	    "(valid minutes >= day-min-valid). Cross-day averages use INCLUDED\n"
	    "days that are not QC_DAY_EXCLUDED." );

  add_param( "ACTIG" , "sig" , "Activity" , "Activity signal to analyze. Required for score and score-period modes. "
	     "Omit (or leave as default sig=*) when using pre-existing S/W annotations (prescored or implicit prescored). "
	     "If Luna injects sig=* as its default, ACTIG treats this as 'no signal specified'." );
  add_param( "ACTIG" , "epoch" , "60" , "Epoch length in seconds for binning (default: 60)" );
  add_param( "ACTIG" , "bin" , "60" , "NP metric bin size in minutes (default: 60)" );
  add_param( "ACTIG" , "np-full-days" , "T" , "Restrict NP metrics to complete 24 h recording days, dropping any trailing partial day (default: T)" );
  add_param( "ACTIG" , "sum" , "" , "Use sum (not mean) when binning epochs" );
  add_param( "ACTIG" , "l" , "5" , "Window size in hours for least-active metric (default: 5)" );
  add_param( "ACTIG" , "m" , "10" , "Window size in hours for most-active metric (default: 10)" );
  add_param( "ACTIG" , "score" , "" , "Perform wake/sleep scoring; writes S/W epoch annotations" );
  add_param( "ACTIG" , "score-period" , "" , "Score and write SP/WP period-window annotations only; suppresses all metric output. Uses coarser defaults (smooth=30, min-sleep=60, max-gap=10, min-wake=20) suited for defining sleep/wake period windows." );
  add_param( "ACTIG" , "prescored" , "" , "Use existing epoch annotations as sleep/wake instead of scoring. Empty => S,W (default epoch labels); else sleep-epoch,wake-epoch labels." );
  add_param( "ACTIG" , "sleep-period" , "SP" , "Annotation label for sleep-period windows restricting fragmentation metrics (default: SP)" );
  add_param( "ACTIG" , "wake-period"  , "WP" , "Annotation label for wake-period windows restricting fragmentation metrics (default: WP)" );
  add_param( "ACTIG" , "tp-lambda" , "1.0" , "Bayesian smoothing λ for transition probability estimates; λ=1 is a uniform prior avoiding zero-count issues (default: 1.0)" );
  add_param( "ACTIG" , "method" , "luna" , "Scoring method: luna (default), cole, or threshold" );
  add_param( "ACTIG" , "thresh" , "" , "Activity threshold for threshold method (default: median of valid epochs)" );
  add_param( "ACTIG" , "thresh-smooth" , "0" , "Threshold method: half-width in minutes of triangular smoothing window applied before threshold (0 = no smoothing)" );
  add_param( "ACTIG" , "cole-thresh" , "1.0" , "Wake/sleep cutoff for Cole-Kripke score (default: 1.0)" );
  add_param( "ACTIG" , "smooth" , "1/30" , "Luna method: smoothing window in minutes (default: 1 for score, 30 for score-period)" );
  add_param( "ACTIG" , "burst" , "3/10" , "Luna method: burst-density window in minutes (default: 3 for score, 10 for score-period)" );
  add_param( "ACTIG" , "burst-z" , "0.5" , "Luna method: z-score threshold to count an epoch as a burst (default: 0.5)" );
  add_param( "ACTIG" , "quiet-z" , "-0.5" , "Luna method: smoothed z-score below which candidate sleep is triggered (default: -0.5)" );
  add_param( "ACTIG" , "active-frac" , "0.20" , "Luna method: max burst-density fraction allowed for candidate sleep (default: 0.20)" );
  add_param( "ACTIG" , "min-sleep" , "5/60" , "Luna method: minimum sleep run duration in minutes (default: 5 for score, 60 for score-period); asymmetrically larger than min-wake to avoid quiet-rest-as-sleep artifact" );
  add_param( "ACTIG" , "max-gap" , "1/10" , "Luna method: max within-sleep non-sleep gap to fill in minutes (default: 1 for score, 10 for score-period)" );
  add_param( "ACTIG" , "min-wake" , "1/20" , "Luna method: consecutive wake minutes required to end a sleep bout (default: 1 for score, 20 for score-period); kept small to sensitively detect wake during sleep" );
  add_param( "ACTIG" , "channels" , "" , "Luna method: add diagnostic EDF channels (_Z, _L, _D, _CS, _SW) to the EDF" );
  add_param( "ACTIG" , "wake" , "W/WP" , "Label for wake annotations (default: W for score, WP for score-period)" );
  add_param( "ACTIG" , "sleep" , "S/SP" , "Label for sleep annotations (default: S for score, SP for score-period)" );
  add_param( "ACTIG" , "gap-out" , "G/GP" , "Label for gap annotations (default: G for score, GP for score-period)" );
  add_param( "ACTIG" , "day-anchor" , "12" , "Hour (0-23) at which per-day boundaries occur (default: 12 = noon)" );
  add_param( "ACTIG" , "gap-min-pct" , "50" , "Min % of expected samples per epoch to be considered valid (default: 50)" );
  add_param( "ACTIG" , "day-min-valid" , "960" , "Min valid minutes per day for inclusion in cross-day averages (default: 960 = 16h)" );
  add_param( "ACTIG" , "qc-day" , "T" , "Enable day-level QC pass after scoring (default: T)" );
  add_param( "ACTIG" , "qc-exclude-flat" , "T" , "Enable flatline-style technical exclusion flag (default: T)" );
  add_param( "ACTIG" , "qc-exclude-lowvar" , "T" , "Enable collapsed-variability technical exclusion flag (default: T)" );
  add_param( "ACTIG" , "qc-exclude-nearfloor" , "T" , "Enable near-floor technical exclusion flag (default: T)" );
  add_param( "ACTIG" , "qc-warn-implausible" , "T" , "Enable combined plausibility warning (default: T)" );
  add_param( "ACTIG" , "qc-warn-longsleep" , "T" , "Enable long-sleep warning (default: T)" );
  add_param( "ACTIG" , "qc-warn-highsleep" , "T" , "Enable high sleep-fraction warning (default: T)" );
  add_param( "ACTIG" , "qc-exclude-out" , "QC_EXCLUDED" , "Annotation label for signal-quality QC-excluded day windows; empty disables" );
  add_param( "ACTIG" , "qc-exclude-allsleep" , "T" , "Exclude days where scored sleep fraction >= qc-allsleep-th (default: T)" );
  add_param( "ACTIG" , "qc-exclude-allwake"  , "T" , "Exclude days where scored wake fraction >= qc-allwake-th (default: T)" );
  add_param( "ACTIG" , "qc-allsleep-th" , "0.98" , "Sleep fraction threshold for all-sleep exclusion (default: 0.98)" );
  add_param( "ACTIG" , "qc-allwake-th"  , "0.98" , "Wake fraction threshold for all-wake exclusion (default: 0.98)" );
  add_param( "ACTIG" , "qc-extreme-out" , "QC_EXTREME" , "Annotation label for extreme sleep/wake ratio exclusions; empty disables" );
  add_param( "ACTIG" , "qc-flat-frac-th" , "0.80" , "Flatline flag threshold: fraction of adjacent valid epoch pairs with abs(delta) <= qc-flat-delta-th" );
  add_param( "ACTIG" , "qc-flat-delta-th" , "0.0" , "Flatline flag delta threshold on adjacent valid epochs" );
  add_param( "ACTIG" , "qc-lowvar-frac-th" , "0.80" , "Low-variability flag threshold on fraction of valid epochs in a rolling low-variability state" );
  add_param( "ACTIG" , "qc-lowvar-cv-th" , "0.05" , "Low-variability flag threshold on day-level coefficient of variation" );
  add_param( "ACTIG" , "qc-nearfloor-frac-th" , "0.85" , "Near-floor flag threshold on fraction of valid epochs near the day-specific lower tail" );
  add_param( "ACTIG" , "qc-nearfloor-q-th" , "0.05" , "Quantile used to define the day-specific near-floor reference (default: P05)" );
  add_param( "ACTIG" , "qc-min-active-epochs" , "24" , "Minimum active epochs required to avoid low-structure technical flags" );
  add_param( "ACTIG" , "qc-warn-sleep-pct" , "0.85" , "Warning threshold on SCORE_SLEEP_PCT expressed as a 0..1 fraction" );
  add_param( "ACTIG" , "qc-warn-longsleep-h" , "16" , "Warning threshold on longest sleep bout in hours" );
  add_param( "ACTIG" , "qc-warn-max-sleep-h" , "20" , "Higher warning threshold on extremely long sleep bout in hours" );
  add_param( "ACTIG" , "qc-warn-low-wakeruns" , "1" , "Warning threshold on daily wake-run count" );
  add_param( "ACTIG" , "np-step" , "1" ,
	     "Sliding-window step size in minutes for L5/M10 onset search (default: 1). "
	     "Must divide 60 evenly (e.g. 1, 2, 3, 4, 5, 6, 10, 12, 15, 20, 30, 60). "
	     "Finer steps give sub-hour onset precision from the 1-hour-binned profile." );
  add_param( "ACTIG" , "np-traditional" , "" ,
	     "Revert to traditional 60-minute onset search step (integer-hour onsets, HH:00:00). "
	     "Equivalent to np-step=60." );
  add_param( "ACTIG" , "verbose" , "" ,
	     "Print detailed diagnostic log output: settings, NP metric values, luna algorithm "
	     "parameters, per-block diagnostics (luna diag), and per-day QC summaries. "
	     "By default these are suppressed to keep log output clean." );
  add_param( "ACTIG" , "investigate" , "" ,
	     "Signal prescreen mode: print a diagnostic report of the signal distribution, "
	     "zero-run structure, luna scoring simulation (expected z-score for zero epochs), "
	     "day QC flag likelihood, and suggested scoring parameters. "
	     "Exits after the report; no metrics or annotations are produced. "
	     "Requires sig=<channel>." );

  add_table( "ACTIG" , "" , "Individual-level output" );
  add_var( "ACTIG" , "" , "NP_IS" , "Interdaily stability" , VT_REAL );
  add_var( "ACTIG" , "" , "NP_IV" , "Intradaily variability" , VT_REAL );
  add_var( "ACTIG" , "" , "NP_RA" , "Relative amplitude: (M-L)/(M+L)" , VT_REAL );
  add_var( "ACTIG" , "" , "NP_L5" , "Mean activity in the least-active 5h window" , VT_REAL );
  add_var( "ACTIG" , "" , "NP_L5_ONSET" , "Clock time of L5 window onset (HH:MM:SS; sub-hour precision with default np-step=1)" , VT_TEXT );
  add_var( "ACTIG" , "" , "NP_L5_ONSET_MIN" , "L5 onset in decimal minutes from midnight (0=00:00, 120=02:00, 1380=23:00); use for regression/correlation" , VT_REAL );
  add_var( "ACTIG" , "" , "NP_M10" , "Mean activity in the most-active 10h window" , VT_REAL );
  add_var( "ACTIG" , "" , "NP_M10_ONSET" , "Clock time of M10 window onset (HH:MM:SS)" , VT_TEXT );
  add_var( "ACTIG" , "" , "NP_M10_ONSET_MIN" , "M10 onset in decimal minutes from midnight" , VT_REAL );
  add_var( "ACTIG" , "" , "NP_NE" , "Epoch bin count used for NP metrics (including gaps)" , VT_INTEGER );
  add_var( "ACTIG" , "" , "NP_NE_VALID" , "Valid (non-gap) epoch bin count used for NP metrics" , VT_INTEGER );
  add_var( "ACTIG" , "" , "NP_NE_GAP" , "Gap epoch bin count used for NP metrics" , VT_INTEGER );
  add_var( "ACTIG" , "" , "NP_NBINS" , "NP bin count used for NP metrics (including gaps)" , VT_INTEGER );
  add_var( "ACTIG" , "" , "NP_NBINS_VALID" , "Valid NP bin count used for NP metrics" , VT_INTEGER );
  add_var( "ACTIG" , "" , "NP_NDAYS" , "Number of complete recording days" , VT_INTEGER );
  add_var( "ACTIG" , "" , "SCORE_TST_MIN" , "Total sleep time (minutes, valid epochs only)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_TWT_MIN" , "Total wake time (minutes, valid epochs only)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_GAP_MIN" , "Total gap time (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_SLEEP_PCT" , "Sleep % of valid (non-gap) scored epochs" , VT_REAL );
  add_var( "ACTIG" , "" , "DAY_N" , "Total number of days" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DAY_N_INCLUDED" , "Days meeting day-min-valid threshold (coverage-only)" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DAY_N_EXCLUDED" , "Days below day-min-valid threshold (coverage-only)" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DAY_N_QC_OK" , "Days included after QC with no warnings" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DAY_N_QC_EXCLUDED" , "Days excluded after applying coverage + day QC" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DAY_N_QC_WARN" , "Days included after QC but flagged with warnings" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DAY_N_INCLUDED_POSTQC" , "Days contributing to cross-day averages after coverage + QC filtering" , VT_INTEGER );
  add_var( "ACTIG" , "" , "SCORE_TST_DAYAVG_MIN" , "Mean TST across post-QC included days (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_TWT_DAYAVG_MIN" , "Mean TWT across post-QC included days (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_TST_SP_DAYAVG_MIN" , "Mean TST within SP (sleep period) window across post-QC included days (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_TWT_SP_DAYAVG_MIN" , "Mean TWT within SP (sleep period) window across post-QC included days (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_TST_WP_DAYAVG_MIN" , "Mean TST within WP (wake period) window across post-QC included days (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_TWT_WP_DAYAVG_MIN" , "Mean TWT within WP (wake period) window across post-QC included days (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "SCORE_SLEEP_PCT_DAYAVG" , "Mean sleep % across post-QC included days" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_SFI"            , "Day-averaged SFI: sleep->wake transitions per hour sleep (within S period)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_MI_ACT"         , "Day-averaged movement index: % wake epochs within the sleep period" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_FI_ACT"         , "Day-averaged fragmentation index: % sleep bouts <=1 epoch within S period" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_SFI_ACT"        , "Day-averaged actigraphy FI: MI_ACT + FI_ACT" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_WAKE_BOUT_MED_MIN" , "Day-averaged median wake bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_WAKE_BOUT_P90_MIN" , "Day-averaged P90 wake bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_WAKE_BOUT_MAX_MIN" , "Day-averaged maximum wake bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_SLEEP_BOUT_MED_MIN" , "Day-averaged median sleep bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_SLEEP_BOUT_P10_MIN" , "Day-averaged P10 sleep bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_SLEEP_BOUT_MAX_MIN" , "Day-averaged maximum sleep bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_TRANS_ENT_S"    , "Day-averaged conditional transition entropy H(X_t|X_{t-1}) within S period (bits)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_RL_ENT_SE_S"    , "Day-averaged run-length entropy of sleep bouts within S period (bits)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_RL_ENT_WE_S"    , "Day-averaged run-length entropy of wake bouts within S period (bits)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_TP_SW_S"        , "Day-averaged P(sleep->wake) within S period (Bayesian ML estimator)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_TP_WS_S"        , "Day-averaged P(wake->sleep) within S period (Bayesian ML estimator)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_N"              , "Number of days contributing to S-period fragmentation day-averages" , VT_INTEGER );
  add_var( "ACTIG" , "" , "FRAG_TRANS_ENT_W"    , "Day-averaged conditional transition entropy H(X_t|X_{t-1}) within W period (bits)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_RL_ENT_SE_W"    , "Day-averaged run-length entropy of sleep bouts within W period (bits)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_RL_ENT_WE_W"    , "Day-averaged run-length entropy of wake bouts within W period (bits)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_TP_SW_W"        , "Day-averaged P(sleep->wake) within W period (Bayesian ML estimator)" , VT_REAL );
  add_var( "ACTIG" , "" , "FRAG_TP_WS_W"        , "Day-averaged P(wake->sleep) within W period (Bayesian ML estimator)" , VT_REAL );

  add_table( "ACTIG" , "DAY" , "Per-day output (day-anchor boundaries)" );
  add_var( "ACTIG" , "DAY" , "SCORE_TST_MIN" , "Daily total sleep time (minutes, all epochs)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "SCORE_TWT_MIN" , "Daily total wake time (minutes, all epochs)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "SCORE_TST_SP_MIN" , "Daily TST within SP (sleep period) window (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "SCORE_TWT_SP_MIN" , "Daily TWT within SP (sleep period) window (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "SCORE_TST_WP_MIN" , "Daily TST within WP (wake period) window — nap sleep (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "SCORE_TWT_WP_MIN" , "Daily TWT within WP (wake period) window (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "SCORE_GAP_MIN" , "Daily within-record gap time (minutes); EDF+D holes excluded" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "VALID_MIN" , "Daily valid (non-gap) minutes" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "VALID_PCT" , "Daily valid % of total day duration" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "INCLUDED" , "1 if day meets day-min-valid threshold, 0 otherwise" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_DAY_OK" , "1 if day is included after QC and has no warnings" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_DAY_EXCLUDED" , "1 if day is excluded after applying coverage + day QC" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_DAY_WARN" , "1 if day remains included but is flagged with warnings" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_TECH_FLAG_N" , "Number of technical day-QC flags triggered" , VT_INTEGER );
  add_var( "ACTIG" , "DAY" , "SCORE_SLEEP_PCT" , "Daily sleep % (of valid scored epochs)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_SFI"            , "Daily SFI: sleep->wake transitions per hour sleep (within S period)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_SFI_N"          , "Daily sleep->wake transition count within S period" , VT_INTEGER );
  add_var( "ACTIG" , "DAY" , "FRAG_SFI_ACT"        , "Daily actigraphy FI: MI_ACT + FI_ACT" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_MI_ACT"         , "Daily movement index: % wake epochs within S period" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_FI_ACT"         , "Daily fragmentation index: % sleep bouts <=1 epoch within S period" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_WAKE_BOUT_N"    , "Daily wake bout count within S period" , VT_INTEGER );
  add_var( "ACTIG" , "DAY" , "FRAG_WAKE_BOUT_MED_MIN" , "Daily median wake bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_WAKE_BOUT_P90_MIN" , "Daily P90 wake bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_WAKE_BOUT_MAX_MIN" , "Daily maximum wake bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_SLEEP_BOUT_MED_MIN" , "Daily median sleep bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_SLEEP_BOUT_P10_MIN" , "Daily P10 sleep bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_SLEEP_BOUT_MAX_MIN" , "Daily maximum sleep bout duration within S period (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_TRANS_ENT_S"   , "Daily conditional transition entropy H(X_t|X_{t-1}) within S period (bits)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_RL_ENT_SE_S"   , "Daily run-length entropy of sleep bouts within S period (bits)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_RL_ENT_WE_S"   , "Daily run-length entropy of wake bouts within S period (bits)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_TP_SW_S"       , "Daily P(sleep->wake) within S period (Bayesian ML estimator)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_TP_WS_S"       , "Daily P(wake->sleep) within S period (Bayesian ML estimator)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_TRANS_ENT_W"   , "Daily conditional transition entropy H(X_t|X_{t-1}) within W period (bits)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_RL_ENT_SE_W"   , "Daily run-length entropy of sleep bouts within W period (bits)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_RL_ENT_WE_W"   , "Daily run-length entropy of wake bouts within W period (bits)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_TP_SW_W"       , "Daily P(sleep->wake) within W period (Bayesian ML estimator)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "FRAG_TP_WS_W"       , "Daily P(wake->sleep) within W period (Bayesian ML estimator)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "SCORE_EPOCH_N"      , "Daily valid (non-gap) epoch count" , VT_INTEGER );
  add_var( "ACTIG" , "DAY" , "SCORE_WAKE_EPOCH_N" , "Daily wake epoch count" , VT_INTEGER );
  add_var( "ACTIG" , "DAY" , "QC_FLAT_FRAC" , "Daily fraction of adjacent valid epoch pairs with minimal change" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_LOWVAR_CV" , "Daily coefficient of variation of valid raw activity" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_NEARFLOOR_FRAC" , "Daily fraction of valid epochs near the day-specific lower tail" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_ACTIVE_EPOCH_N" , "Daily active-structure epoch count based on within-day activity reference" , VT_INTEGER );
  add_var( "ACTIG" , "DAY" , "QC_LONGEST_QUIET_RUN_MIN" , "Daily longest contiguous run of near-floor epochs (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_LONGEST_LOWVAR_RUN_MIN" , "Daily longest contiguous rolling low-variability run (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_ACT_MED" , "Daily median raw activity across valid epochs" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_ACT_MAD" , "Daily MAD of raw activity across valid epochs" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_ACT_SD" , "Daily SD of raw activity across valid epochs" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_ACT_P05" , "Daily P05 raw activity across valid epochs" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_ACT_P95" , "Daily P95 raw activity across valid epochs" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_LONGEST_SLEEP_BOUT_MIN" , "Daily longest contiguous sleep bout (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_LONGEST_WAKE_BOUT_MIN" , "Daily longest contiguous wake bout (minutes)" , VT_REAL );
  add_var( "ACTIG" , "DAY" , "QC_FLAG_FLAT" , "Daily technical flag: flatline-like activity" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_FLAG_LOWVAR" , "Daily technical flag: collapsed variability and low active structure" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_FLAG_NEARFLOOR" , "Daily technical flag: near-floor day with low active structure" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_WARN_HIGHSLEEP"   , "Daily warning: high sleep fraction" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_WARN_LONGSLEEP"   , "Daily warning: very long sleep bout" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_WARN_LOWWAKERUNS" , "Daily warning: too few wake runs" , VT_BOOLEAN );
  add_var( "ACTIG" , "DAY" , "QC_WARN_IMPLAUSIBLE" , "Daily warning: implausible combined sleep pattern (possible non-wear)" , VT_BOOLEAN );

  add_param( "ACTIG" , "debt" , "" , "Compute local sleep debt relative to a target night" );
  add_param( "ACTIG" , "debt-target" , "" ,
	     "Target night: 1-based day number or date (YYYY-MM-DD or DD.MM.YY); required with debt" );
  add_param( "ACTIG" , "debt-recent" , "2" ,
	     "Number of nights immediately before target forming the 'recent' window (default: 2)" );
  add_param( "ACTIG" , "debt-base" , "7" ,
	     "Number of nights before the recent window forming the baseline (default: 7)" );
  add_param( "ACTIG" , "debt-min-base" , "3" ,
	     "Minimum valid baseline nights for DEBT_TST_DELTA / DEBT_TST_REL (default: 3)" );
  add_param( "ACTIG" , "debt-min-z" , "5" ,
	     "Minimum valid baseline nights for z-scores and DEBT_INDEX (default: 5)" );
  add_param( "ACTIG" , "debt-w" , "0.5" ,
	     "Weight given to TST in DEBT_INDEX (0=fragmentation only, 1=TST only; default: 0.5)" );

  add_var( "ACTIG" , "" , "DEBT_MAPPED"     , "1 if debt-target was within the recording, 0 if outside (outputs skipped)" , VT_BOOLEAN );
  add_var( "ACTIG" , "" , "DEBT_TARGET_DAY" , "Target day number (1-based) used for debt calculation" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DEBT_N_RECENT"   , "Valid included nights in the recent window" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DEBT_N_BASE"     , "Valid included nights in the baseline window" , VT_INTEGER );
  add_var( "ACTIG" , "" , "DEBT_TST_RECENT" , "Mean TST (min) over recent nights" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_TST_BASE"   , "Median TST (min) over baseline nights" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_FRAG_RECENT", "Mean SFI over recent nights (sleep->wake transitions per hour)" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_FRAG_BASE"  , "Median SFI over baseline nights" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_TST_DELTA"  , "Baseline median TST minus recent mean TST (min; positive = deficit); needs debt-min-base" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_TST_REL"    , "Fractional TST deficit: DELTA / baseline median (0..1); needs debt-min-base" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_TST_Z"      , "Z-score of recent mean TST vs baseline distribution (negative = deprived); needs debt-min-z" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_FRAG_Z"     , "Z-score of recent mean SFI vs baseline distribution (positive = more fragmented); needs debt-min-z" , VT_REAL );
  add_var( "ACTIG" , "" , "DEBT_INDEX"      , "Composite debt: w*(-TST_Z) + (1-w)*FRAG_Z; higher = more deprived; needs debt-min-z" , VT_REAL );

  add_param( "ACTIG" , "norm" , "" ,
	     "Z-score target night against all other valid nights (alternative to debt when no prior baseline is available)" );
  add_param( "ACTIG" , "norm-target" , "" ,
	     "Target night for norm: 1-based day number or date (YYYY-MM-DD or DD.MM.YY); defaults to debt-target if set" );
  add_param( "ACTIG" , "norm-min" , "5" ,
	     "Minimum valid reference nights required to emit norm Z-scores (default: 5)" );
  add_param( "ACTIG" , "norm-w" , "0.5" ,
	     "Weight given to TST in NORM_INDEX (0=fragmentation only, 1=TST only; default: 0.5)" );

  add_var( "ACTIG" , "" , "NORM_MAPPED"     , "1 if norm-target was within the recording, 0 if outside (outputs skipped)" , VT_BOOLEAN );
  add_var( "ACTIG" , "" , "NORM_TARGET_DAY" , "Target day number (1-based) used for norm calculation" , VT_INTEGER );
  add_var( "ACTIG" , "" , "NORM_N"          , "Number of valid reference nights (all valid non-target nights)" , VT_INTEGER );
  add_var( "ACTIG" , "" , "NORM_TST"        , "Target night TST (min)" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_FRAG"       , "Target night SFI (sleep->wake transitions per hour)" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_TST_MN"     , "Mean TST (min) of reference nights; needs norm-min" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_TST_SD"     , "SD of TST (min) across reference nights; needs norm-min" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_TST_Z"      , "Z-score of target TST vs all other valid nights (negative = short); needs norm-min" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_FRAG_MN"    , "Mean SFI of reference nights; needs norm-min" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_FRAG_SD"    , "SD of SFI across reference nights; needs norm-min" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_FRAG_Z"     , "Z-score of target SFI vs all other valid nights (positive = more fragmented); needs norm-min" , VT_REAL );
  add_var( "ACTIG" , "" , "NORM_INDEX"      , "Composite norm: w*(-TST_Z) + (1-w)*FRAG_Z; higher = more deprived; needs norm-min" , VT_REAL );


  //
  // S2A
  //

  //
  // S2C
  //

  add_param( "S2C" , "sig" , "C3,C4" , "Signal(s) to analyze" );
  add_param( "S2C" , "seed" , "C3" , "Segmenting seed signal(s); defaults to sig" );
  add_param( "S2C" , "all-by-all" , "" , "Compare all sig channels against all seg channels" );

  add_param( "S2C" , "waves" , "waves" , "Base label for created cycle annotations" );
  add_param( "S2C" , "add-channel-inst-label" , "" , "Add channel names to instance IDs" );
  add_param( "S2C" , "add-channel-class-label" , "" , "Add channel names to class labels" );
  add_param( "S2C" , "half-waves" , "" , "Annotate POS/NEG half-waves; exact boolean tokens enable/disable; other values set base label (e.g. NREM)" );
  add_param( "S2C" , "peak-points" , "PEAK" , "Add 0-duration POS/NEG peak-point annotations with this base label" );
  add_param( "S2C" , "waves-bins" , "bins" , "Annotate 12 phase bins (B01..B12) using the cycle warp" );
  add_param( "S2C" , "waves-bins-class" , "" , "With waves-bins, write one class per bin ({label}_B01..{label}_B12) instead of instance IDs" );
  add_param( "S2C" , "rise-fall" , "ISO" , "Annotate RISE (trough-to-peak) and FALL (peak-to-trough) segments; boolean, or a base label" );

  add_param( "S2C" , "pos2neg" , "" , "Segment on POS->NEG zero-crossings (default POS->NEG)" );

  add_param( "S2C" , "t-min" , "2.0" , "Minimum interpolated cycle duration (seconds); also defaults each half-wave minimum to half this value" );
  add_param( "S2C" , "t-max" , "20.0" , "Maximum interpolated cycle duration (seconds); also defaults each half-wave maximum to half this value" );
  add_param( "S2C" , "t-min-neg" , "1.0" , "Minimum negative half-wave duration (seconds)" );
  add_param( "S2C" , "t-max-neg" , "10.0" , "Maximum negative half-wave duration (seconds)" );
  add_param( "S2C" , "t-min-pos" , "1.0" , "Minimum positive half-wave duration (seconds)" );
  add_param( "S2C" , "t-max-pos" , "10.0" , "Maximum positive half-wave duration (seconds)" );
  add_param( "S2C" , "no-halfwave-t" , "" , "Disable automatic half-wave duration defaults" );

  add_param( "S2C" , "mag-percentile" , "0.8" , "Minimum percentile of cycle magnitude (0-1)" );
  add_param( "S2C" , "mag-z" , "0.5" , "Minimum z-score of cycle magnitude" );

  add_param( "S2C" , "bootstrap" , "" , "Enable bootstrap SE/CI for mean grids" );
  add_param( "S2C" , "bootstrap-n" , "1000" , "Number of bootstrap resamples" );
  add_param( "S2C" , "bootstrap-ci" , "0.95" , "Bootstrap CI level" );

  add_param( "S2C" , "lag-window" , "0" , "Lag window half-width in seconds (0=full cycle)" );
  add_param( "S2C" , "lag-abs" , "" , "Use absolute value for lag peak search" );

  add_param( "S2C" , "emit-per-cycle" , "" , "Emit per-cycle metrics" );

  add_param( "S2C" , "amp-bins" , "10" , "Number of amplitude bins for density matrices" );

  add_param( "S2C" , "time-domain" , "" , "Emit time-domain grid and window metrics" );
  add_param( "S2C" , "time-window" , "100" , "Time-window width in seconds" );
  add_param( "S2C" , "time-bin" , "1" , "Time bin size in seconds" );
  add_param( "S2C" , "time-min-n" , "1" , "Minimum N per time bin" );
  add_param( "S2C" , "time-lock" , "pos" , "Time-lock anchor: pos or neg" );
  add_param( "S2C" , "emit-td-grid" , "" , "Emit time-domain SEC and SECxAMP grids" );
  add_param( "S2C" , "emit-td-summary" , "" , "Emit time-domain TD_* summary metrics" );

  add_param( "S2C" , "emit-ph-grid" , "" , "Emit phase-bin (PH) mean waveform" );
  add_param( "S2C" , "emit-ph-amp" , "" , "Emit phase-by-amplitude density matrix" );

  add_param( "S2C" , "emit-seed" , "" , "Emit SEED-level summary statistics" );
  add_param( "S2C" , "emit-sig" , "" , "Emit SEEDxSIG summary statistics" );
  add_param( "S2C" , "emit-asym" , "" , "Emit asymmetry metrics (DUR_RATIO/AMP_ASYM/SLOPE_ASYM/SHARP_ASYM)" );

  add_param( "S2C" , "emit-se" , "" , "Emit SE variables in bootstrap outputs" );
  add_param( "S2C" , "emit-mad" , "" , "Emit MAD variables" );
  add_param( "S2C" , "emit-asymm" , "" , "Alias for emit-asym" );
  add_param( "S2C" , "emit-asymmetry" , "" , "Alias for emit-asym" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // EXPRESSIONS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // --eval
  //

  add_cmd( "helpers" , "--eval" , "Evaluate expressions from stdin (or --eval-verbose)" );
  add_param( "--eval" , "{expr}" , "2+2" , "Evaluate expression (via stdin)" );

  //
  // EVAL
  //

  add_cmd( "expr" , "EVAL" , "Annotation expressions" );
  add_url( "EVAL" , "evals/#eval" );
  add_verb( "EVAL" ,
	    "EVAL creates a new annotation track by evaluating a Boolean expression over existing\n"
	    "annotations. It can work epoch-by-epoch, or in interval mode where new intervals are\n"
	    "constructed from contiguous true regions across the annotation timeline.\n"
	    "\n"
	    "Use annot to name the new annotation class in epoch mode, or interval to switch into\n"
	    "interval mode and name the derived interval annotation. globals can be used to maintain\n"
	    "running accumulator variables while the expression is evaluated." );
  add_param( "EVAL" , "annot" , "N2_OR_REM" , "Name of the new annotation class in epoch mode" );
  add_param( "EVAL" , "interval" , "A3" , "Use interval mode and name the derived interval annotation class" );
  add_param( "EVAL" , "expr" , "\"A && B\"" , "Annotation expression to evaluate" );
  add_param( "EVAL" , "globals" , "N,TOTAL" , "Accumulator variables to maintain while evaluating the expression" );

  //
  // TRANS
  //

  add_cmd( "expr" , "TRANS" , "Signal expressions" );
  add_url( "TRANS" , "evals/#trans" );
  add_verb( "TRANS" ,
	    "TRANS evaluates an expression over one or more signals. In signal mode it creates or\n"
	    "updates a channel; in annotation mode it creates a new annotation track from the true\n"
	    "regions of the expression.\n"
	    "\n"
	    "Set sig to an existing or new channel label to write a signal, or set sig=* together\n"
	    "with annot to emit annotations instead. All referenced signals must share a sampling rate." );
  add_param( "TRANS" , "sig" , "C3_DENOISED" , "Target signal label, or * to switch to annotation mode" );
  add_param( "TRANS" , "annot" , "AROUSAL_LIKE" , "Name of the new annotation class when sig=*" );
  add_param( "TRANS" , "expr" , "\"C3_M2 > 75\"" , "Signal expression to evaluate" );
  add_param( "TRANS" , "verbose" , "" , "Print additional progress information" );

  //
  // DERIVE
  //

  add_cmd( "expr" , "DERIVE" , "Per-record derived variables" );
  add_url( "DERIVE" , "evals/#derive" );
  add_verb( "DERIVE" ,
	    "DERIVE evaluates an expression once over the full record and writes the requested\n"
	    "accumulator variables as per-record outputs. It is intended for deriving observation-level\n"
	    "metrics from existing annotations and their meta-data, rather than creating new annotations.\n"
	    "\n"
	    "Use var to name the accumulator variables you want to expose in the output. req can be used\n"
	    "to require specific annotation meta-data fields before instances contribute, and if an epoch\n"
	    "mask is present then any/all/start control how annotations are filtered against that mask." );
  add_param( "DERIVE" , "expr" , "\"SUM = SUM + DUR\"" , "Expression to evaluate over the whole record" );
  add_param( "DERIVE" , "var" , "SUM,N" , "Accumulator variables to output" );
  add_param( "DERIVE" , "req" , "sp.meta" , "Require these annotation meta-data fields before including an instance" );
  add_param( "DERIVE" , "any" , "" , "Keep annotations with any overlap with an unmasked region (default)" );
  add_param( "DERIVE" , "all" , "" , "Only keep annotations fully contained in unmasked regions" );
  add_param( "DERIVE" , "start" , "" , "Keep annotations that start in an unmasked region" );
  add_table( "DERIVE" , "" , "Per-record derived outputs" );
  add_var( "DERIVE" , "" , "REQN" , "Number of annotation instances that satisfied req filters" , VT_INTEGER );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // EPOCHS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // EPOCH
  //

  add_cmd( "epoch" , "EPOCH" , "Define epochs" );
  add_url ( "EPOCH" , "epochs/#epoch" );
  add_verb( "EPOCH" ,
	    "EPOCH defines the epoch grid for subsequent epoch-based analyses. It supports standard\n"
	    "fixed-length epochs, generic epochs built from annotations, contiguous-segment epochs,\n"
	    "and table/dump modes that report the current epoch structure without changing it.\n"
	    "\n"
	    "In standard mode, set the epoch duration and increment, optionally with an offset or by\n"
	    "aligning to the first matching annotation. In generic mode, annot defines the source\n"
	    "annotations and options such as fixed, midpoint/start/stop, w, shift, trunc and flatten\n"
	    "control how annotation-derived epochs are constructed." );

  add_param( "EPOCH" , "len" , "30" , "Epoch length (seconds), defaults to 30" );
  add_param( "EPOCH" , "dur" , "30" , "Same as len" );
  add_param( "EPOCH" , "inc" , "30" , "Epoch increment (seconds), defaults to len (i.e. no overlap)" );
  add_param( "EPOCH" , "epoch" , "30,15" , "Same as len=30 inc=15" );
  add_param( "EPOCH" , "offset" , "22:00:00" , "Epoch start offset in seconds or clock time" );
  add_param( "EPOCH" , "align" , "N1,N2,N3,R,W,?,L,U,M" , "Align epochs to the next eligible annotation. In EDF+D, skip starts in gaps and use the default grid when no usable anchor remains ahead." );
  add_param( "EPOCH" , "splice" , "" , "Define standard epochs while splicing out EDF+D gaps" );
  add_param( "EPOCH" , "splice-gaps" , "" , "Same as splice" );
  add_param( "EPOCH" , "require" , "10" , "Stop processing that EDF if there are not at least N epochs" );
  add_param( "EPOCH" , "verbose" , "" , "Output epoch-level information" );
  add_param( "EPOCH" , "dump" , "" , "Report the current epoch table without changing epochs" );
  add_param( "EPOCH" , "table" , "" , "Same as dump" );
  add_param( "EPOCH" , "masked" , "" , "In dump/table mode, include masked as well as unmasked epochs" );
  add_param( "EPOCH" , "clear" , "" , "Unepoch all signals" );
  add_param( "EPOCH" , "min" , "" , "Print only the number of epochs to stdout" );
  add_param( "EPOCH" , "contig" , "" , "Create one epoch per contiguous valid data segment" );
  add_param( "EPOCH" , "annot" , "spindle" , "Create generic epochs from these source annotations" );
  add_param( "EPOCH" , "fixed" , "5" , "For generic epochs, impose a fixed epoch duration in seconds" );
  add_param( "EPOCH" , "only-one" , "" , "With fixed generic epochs, add at most one epoch per annotation" );
  add_param( "EPOCH" , "else" , "OTHER" , "Create a complementary annotation/epoch set for regions not matched by annot" );
  add_param( "EPOCH" , "midpoint" , "" , "For generic epochs, center the window on the annotation midpoint" );
  add_param( "EPOCH" , "start" , "" , "For generic epochs, center the window on the annotation start" );
  add_param( "EPOCH" , "stop" , "" , "For generic epochs, center the window on the annotation stop" );
  add_param( "EPOCH" , "w" , "0.5" , "For generic epochs, symmetric window size around the chosen anchor point" );
  add_param( "EPOCH" , "w-before" , "0.25" , "For generic epochs, left window size around the chosen anchor point" );
  add_param( "EPOCH" , "w-after" , "0.75" , "For generic epochs, right window size around the chosen anchor point" );
  add_param( "EPOCH" , "shift" , "0.25" , "For generic epochs, shift the resulting window by this many seconds" );
  add_param( "EPOCH" , "trunc" , "0.1" , "For generic epochs, truncate this many seconds from the end" );
  add_param( "EPOCH" , "flatten" , "F" , "For generic epochs, keep overlapping/contiguous epochs separate" );
  add_param( "EPOCH" , "debug" , "" , "Verbose debug logging for generic epoch construction" );

  add_table( "EPOCH" , "" , "Epoch-level summaries" );
  add_var( "EPOCH" , "" , "DUR" , "Epoch duration (seconds)" , VT_REAL );
  add_var( "EPOCH" , "" , "INC" , "Epoch increment (seconds)" , VT_REAL );
  add_var( "EPOCH" , "" , "NE" , "Number of epochs" , VT_INTEGER );
  add_var( "EPOCH" , "" , "NE_MASKED" , "Number of masked epochs when masked epochs are included" , VT_INTEGER );
  add_var( "EPOCH" , "" , "FIXED_DUR" , "Fixed epoch duration in seconds, or 0 for variable-length generic epochs" , VT_REAL );  // TYPE? emitter casts epoch_length() to (int) - truncates non-integer epoch durations
  add_var( "EPOCH" , "" , "GENERIC" , "0/1 indicator that generic rather than standard epochs are in use" , VT_BOOLEAN );
  add_var( "EPOCH" , "" , "CONTIG" , "0/1 indicator that epochs were defined from contiguous valid-data segments" , VT_BOOLEAN );
  add_var( "EPOCH" , "" , "OFFSET" , "Epoch offset from EDF start (seconds)" , VT_REAL );
  add_var( "EPOCH" , "" , "TOT_DUR" , "Total epoch duration" , VT_REAL );
  add_var( "EPOCH" , "" , "TOT_PCT" , "Percent of record epoched" , VT_REAL );
  add_var( "EPOCH" , "" , "TOT_REC" , "Total record duration" , VT_REAL );
  add_var( "EPOCH" , "" , "TOT_SPANNED" , "Total duration spanned by epoch" , VT_REAL );
  add_var( "EPOCH" , "" , "TOT_UNSPANNED" , "Total record duration not spanned by any epoch" , VT_REAL );

  add_table( "EPOCH" , "E" , "Per-epoch interval information [verbose]" );
  add_var( "EPOCH" , "E" , "E1" , "Current epoch number (which may differ from E if the EDF has been restructured)" , VT_INTEGER );
  add_var( "EPOCH" , "E" , "EMASK" , "0/1 indicator that this epoch is currently masked [masked dump mode]" , VT_BOOLEAN );
  add_var( "EPOCH" , "E" , "HMS" , "Clock-time for epoch start (hh:mm:ss)" , VT_TEXT );
  add_var( "EPOCH" , "E" , "LABEL" , "Epoch label" , VT_TEXT );
  add_var( "EPOCH" , "E" , "INTERVAL" , "String label of epoch interval (seconds)" , VT_TEXT );
  add_var( "EPOCH" , "E" , "DUR" , "Epoch duration (seconds)" , VT_REAL );
  add_var( "EPOCH" , "E" , "MID" , "Midpoint of epoch (seconds elapsed from EDF start)" , VT_REAL );
  add_var( "EPOCH" , "E" , "START" , "Start of epoch (seconds elapsed from EDF start)" , VT_REAL );
  add_var( "EPOCH" , "E" , "STOP" , "Stop of epoch (seconds elapsed from EDF start)" , VT_REAL );
  add_var( "EPOCH" , "E" , "TP" , "Interval in time-points" , VT_TEXT );

  //
  // EPOCH-ANNOT
  //

  add_cmd( "epoch" , "EPOCH-ANNOT" , "Load epoch annotations" );
  add_url( "EPOCH-ANNOT" , "epochs/#epoch-annot" );  
  add_verb( "EPOCH-ANNOT" ,
	    "EPOCH-ANNOT reads one label per epoch from a simple text file and maps those values onto\n"
	    "the current epoch grid as epoch-level annotations. The file must contain exactly one row per\n"
	    "total epoch in the current EDF, and optional recodes can rename labels as they are loaded.\n"
	    "\n"
	    "This is useful for attaching staging or other epoch-wise labels after epochs have already\n"
	    "been defined." );
  add_param( "EPOCH-ANNOT" , "file" , "annots/id1.epochs" , "File path/name to read annotations from [required]" );
  add_param( "EPOCH-ANNOT" , "recode" , "NREM1=N1,NREM2=N2" , "Comma-delimited list of recodings (from=to)");

  /////////////////////////////////////////////////////////////////////////////////
  //
  // MASKS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // MASK
  //

  add_cmd( "mask" , "MASK" , "Standard epoch mask" );
  add_url( "MASK" , "masks/#mask" );
  add_verb( "MASK" ,
	    "MASK modifies the standard epoch mask used by Luna. It supports annotation-based and\n"
	    "expression-based masking, direct epoch/time selections, random and stability-based\n"
	    "selection, and utilities that trim or reshape the current mask.\n"
	    "\n"
	    "Most forms operate in one of three modes: mask matching epochs, unmask matching epochs,\n"
	    "or force the whole mask from the match result. Annotation selectors also support OR/AND\n"
	    "logic, instance-value filters, and complete-overlap matching with a leading '+'." );

  add_param( "MASK" , "if"    , "NREM2" , "Mask NREM2 epochs, unmask all others" );
  add_param( "MASK" , "if-any" , "N2,REM" , "Mask matching epochs and unmask all others, using OR logic" );
  add_param( "MASK" , "if-all" , "N2,REM" , "Mask matching epochs and unmask all others, using AND logic" );
  add_param( "MASK" , "ifnot" , "NREM2" , "Unmask NREM2 epochs, mask all others" );
  add_param( "MASK" , "ifnot-any" , "N2,REM" , "Unmask epochs lacking any of these annotations, mask all others" );
  add_param( "MASK" , "ifnot-all" , "N2,REM" , "Unmask epochs lacking all of these annotations, mask all others" );
  add_param( "MASK" , "expr" , "A>2" , "Mask epochs with A>2, unmask all others" );
  add_param( "MASK" , "not-expr" , "A>2" , "Unmask epochs with A>2, mask all others" );

  add_param( "MASK" , "mask-if" , "NREM2" , "Mask NREM2 epochs" );
  add_param( "MASK" , "mask-if-any" , "N2,REM" , "Mask epochs matching any of these annotations" );
  add_param( "MASK" , "mask-if-all" , "N2,REM" , "Mask epochs matching all of these annotations" );
  add_param( "MASK" , "mask-ifnot" , "NREM2" , "Mask non-NREM2 epochs" );
  add_param( "MASK" , "mask-ifnot-any" , "N2,REM" , "Mask epochs lacking any of these annotations" );
  add_param( "MASK" , "mask-ifnot-all" , "N2,REM" , "Mask epochs lacking all of these annotations" );
  add_param( "MASK" , "mask-expr" , "A>2" , "Mask epochs with A>2" );

  add_param( "MASK" , "unmask-if" , "NREM2" , "Unmask NREM2 epochs" );
  add_param( "MASK" , "unmask-if-any" , "N2,REM" , "Unmask epochs matching any of these annotations" );
  add_param( "MASK" , "unmask-if-all" , "N2,REM" , "Unmask epochs matching all of these annotations" );
  add_param( "MASK" , "unmask-ifnot" , "NREM2" , "Unmask non-NREM2 epochs" );
  add_param( "MASK" , "unmask-ifnot-any" , "N2,REM" , "Unmask epochs lacking any of these annotations" );
  add_param( "MASK" , "unmask-ifnot-all" , "N2,REM" , "Unmask epochs lacking all of these annotations" );
  add_param( "MASK" , "unmask-expr" , "A>2" , "Unmask epochs with A>2" );

  add_param( "MASK" , "none" , "" ,  "Clear mask (i.e. unmask all)" );
  add_param( "MASK" , "clear" , "" , "Clear mask (i.e. unmask all)" );
  add_param( "MASK" , "include-all" , "" , "Clear mask (i.e. unmask all)" );

  add_param( "MASK" , "all" , "" , "Mask all epochs" );
  add_param( "MASK" , "total" , "" , "Mask all epochs" );
  add_param( "MASK" , "exclude-all" , "" , "Mask all epochs" );

  add_param( "MASK" , "epoch" , "1-10" , "Select epochs 1 to 10" );
  add_param( "MASK" , "mask-epoch" , "1-10" , "Mask epochs 1 to 10, leaving all others unchanged" );
  add_param( "MASK" , "sec" , "60-120" , "Select epochs overlapping this interval" );
  add_param( "MASK" , "hms" , "8:00-9:00" , "Select epochs overlapping this interval" );
  add_param( "MASK" , "dhms" , "d1-22:00:00-d1-23:00:00" , "Select epochs overlapping this date/time interval" );

  add_param( "MASK" , "random" , "20" , "Select 20 random (currently unmasked) epochs" );
  add_param( "MASK" , "random-from" , "20,N2,N3" , "Select random epochs from epochs containing one or more annotations" );

  add_param( "MASK" , "flip" , "" , "Reverse all masks" );
  add_param( "MASK" , "leading" , "W" , "Remove all leading epochs matching W" );
  add_param( "MASK" , "trailing" , "W" , "Remove all trailing epochs matching W" );
  add_param( "MASK" , "mask-leading" , "W" , "Mask leading epochs matching one or more annotations" );
  add_param( "MASK" , "mask-trailing" , "W" , "Mask trailing epochs matching one or more annotations" );
  add_param( "MASK" , "unmask-leading" , "W" , "Unmask epochs after trimming leading matches" );
  add_param( "MASK" , "unmask-trailing" , "W" , "Unmask epochs before trimming trailing matches" );
  add_param( "MASK" , "leading-trailing" , "W" , "Mask leading and trailing epochs matching one or more annotations" );
  add_param( "MASK" , "mask-leading-trailing" , "W" , "Same as leading-trailing" );
  add_param( "MASK" , "unmask-leading-trailing" , "W" , "Unmask the interior bounded by leading/trailing matches" );
  add_param( "MASK" , "flanked" , "REM,2" , "Select only REM epochs flanked by 2+ REM epochs before/after" );
  add_param( "MASK" , "regional" , "1,2" , "Retain epochs only if enough flanking epochs are unmasked" );
  add_param( "MASK" , "unmask-interior" , "" , "Unmask the contiguous interior between masked leading/trailing regions" );
  add_param( "MASK" , "first" , "100" , "Retain only the first N epochs" );
  add_param( "MASK" , "trim" , "W,10" , "Trim leading/trailing epochs with this annotation, optionally allowing N edge epochs" );
  add_param( "MASK" , "retain" , "N2,N3,REM" , "Retain only epochs containing one or more of these epoch annotations" );
  add_param( "MASK" , "stable-unique" , "10,N2,N3" , "Retain runs of at least X epochs with a stable unique annotation set" );
  add_param( "MASK" , "stable-any" , "10,N2,N3" , "Retain runs of at least X epochs containing any of these annotations" );
  
  // MASK / EMASK 
  
  add_table( "MASK" , "" , "Mask-operation summaries" );
  add_table( "MASK" , "EMASK" , "Mask-operation summaries by mask expression/label" );
  add_var( "MASK" , "", "N_MATCHES" , "Number of epochs that match the condition (e.g. having annotation A)" , VT_INTEGER);
  add_var( "MASK" , "", "N_MASK_SET" , "Number of previously unmasked epochs that were masked by this operation" , VT_INTEGER);
  add_var( "MASK" , "", "N_MASK_UNSET" , "Number of previously masked epochs that were unmasked by this operation" , VT_INTEGER);
  add_var( "MASK" , "", "N_UNCHANGED" , "Number of epochs whose mask status was not changed by this operation" , VT_INTEGER);
  add_var( "MASK" , "", "N_RETAINED" , "Number of epochs retained after this operation" , VT_INTEGER);
  add_var( "MASK" , "", "N_TOTAL" , "Total number of epochs" , VT_INTEGER);
  add_var( "MASK" , "", "MASK_MODE" , "Mask mode" , VT_TEXT );
  add_var( "MASK" , "", "MATCH_LOGIC" , "Match logic" , VT_TEXT );
  add_var( "MASK" , "", "MATCH_TYPE" , "Match type" , VT_TEXT );
  add_var( "MASK" , "EMASK", "N_MATCHES" , "Number of epochs that match the condition (e.g. having annotation A)" , VT_INTEGER);
  add_var( "MASK" , "EMASK", "N_MASK_SET" , "Number of previously unmasked epochs that were masked by this operation" , VT_INTEGER);
  add_var( "MASK" , "EMASK", "N_MASK_UNSET" , "Number of previously masked epochs that were unmasked by this operation" , VT_INTEGER);
  add_var( "MASK" , "EMASK", "N_UNCHANGED" , "Number of epochs whose mask status was not changed by this operation" , VT_INTEGER);
  add_var( "MASK" , "EMASK", "N_RETAINED" , "Number of epochs retained after this operation" , VT_INTEGER);
  add_var( "MASK" , "EMASK", "N_TOTAL" , "Total number of epochs" , VT_INTEGER);
  add_var( "MASK" , "EMASK", "MASK_MODE" , "Mask mode" , VT_TEXT );
  add_var( "MASK" , "EMASK", "MATCH_LOGIC" , "Match logic" , VT_TEXT );
  add_var( "MASK" , "EMASK", "MATCH_TYPE" , "Match type" , VT_TEXT );

  //
  // DUMP-MASK
  //

  add_cmd( "mask" , "DUMP-MASK" , "Dump the standard mask" );
  add_url( "DUMP-MASK" , "masks/#dump-mask" );
  add_verb( "DUMP-MASK" ,
	    "DUMP-MASK writes the current standard epoch mask at the epoch level. It can also create\n"
	    "a new annotation track that marks masked or unmasked epochs for later inspection.\n"
	    "\n"
	    "By default it writes epoch-level output; output can be suppressed if you only want the\n"
	    "derived annotation." );
  add_param( "DUMP-MASK" , "annot" , "MASK" , "Create an annotation marking masked or unmasked epochs" );
  add_param( "DUMP-MASK" , "annot-unmasked" , "T" , "When creating annot, mark unmasked rather than masked epochs" );
  add_param( "DUMP-MASK" , "output" , "F" , "Suppress standard output and only create the annotation" );

  add_table( "DUMP-MASK" , "E" , "Epoch-level mask tabulation" );
  add_var( "DUMP-MASK" , "E" , "EMASK" , "Mask status: 0=unmasked (included), 1=masked (excluded)" , VT_BOOLEAN );

  //
  // RE
  //

  add_cmd( "mask"   , "RE" , "Restructure on standard mask" );
  add_url( "RE" , "masks/#restructure" );
  add_verb( "RE" ,
	    "RE physically restructures the in-memory EDF by removing data excluded by the current\n"
	    "standard epoch mask, then resetting the mask on the retained data.\n"
	    "\n"
	    "This converts logical masking into a smaller working dataset and can optionally preserve\n"
	    "caches and require a minimum number of epochs after restructuring." );
  add_param( "RE" , "verbose" , "" , "Verbose restructure logging" );
  add_param( "RE" , "preserve-cache" , "T" , "Preserve cached data across the restructure" );
  add_param( "RE" , "require" , "100" , "Set the empty flag if fewer than this many epochs remain" );

  add_table( "RE" , "" , "Restructured data duration" );
  add_var( "RE" , "" , "DUR1" , "Duration pre-restructuring (secs)" , VT_REAL);
  add_var( "RE" , "" , "DUR2" , "Duration post-restructuring (secs)" , VT_REAL);
  add_var( "RE" , "" , "NR1" , "Number of records pre-restructuring" , VT_INTEGER);
  add_var( "RE" , "" , "NR2" , "Number of records post-restructuring" , VT_INTEGER);
  add_var( "RE" , "" , "NA" , "Number of annotation channels after restructuring" , VT_INTEGER );
  add_var( "RE" , "" , "NS" , "Number of data channels after restructuring" , VT_INTEGER );

  //
  // RESTRUCTURE
  //

  add_cmd( "mask"   , "RESTRUCTURE" , "Restructure on standard mask" );
  add_url( "RESTRUCTURE" , "masks/#restructure" );
  add_verb( "RESTRUCTURE" ,
	    "RESTRUCTURE is the long-form alias for RE. It removes masked data from the in-memory EDF,\n"
	    "resets the standard mask on the retained data, and reports the pre/post record durations and\n"
	    "channel counts.\n"
	    "\n"
	    "Use this when downstream commands should operate only on retained data rather than consulting\n"
	    "the standard mask dynamically." );
  add_param( "RESTRUCTURE" , "verbose" , "" , "Verbose restructure logging" );
  add_param( "RESTRUCTURE" , "preserve-cache" , "T" , "Preserve cached data across the restructure" );
  add_param( "RESTRUCTURE" , "require" , "100" , "Set the empty flag if fewer than this many epochs remain" );

  add_table( "RESTRUCTURE" , "" , "Restructured data duration" );
  add_var( "RESTRUCTURE" , "" , "DUR1" , "Duration pre-restructuring (secs)" , VT_REAL);
  add_var( "RESTRUCTURE" , "" , "DUR2" , "Duration post-restructuring (secs)" , VT_REAL);
  add_var( "RESTRUCTURE" , "" , "NR1" , "Number of records pre-restructuring" , VT_INTEGER);
  add_var( "RESTRUCTURE" , "" , "NR2" , "Number of records post-restructuring" , VT_INTEGER);
  add_var( "RESTRUCTURE" , "" , "NA" , "Number of annotation channels after restructuring" , VT_INTEGER );
  add_var( "RESTRUCTURE" , "" , "NS" , "Number of data channels after restructuring" , VT_INTEGER );

  //
  // CHEP
  //

  add_cmd( "mask" , "CHEP" , "Channel-epoch masks" );
  add_url( "CHEP" , "masks/#chep" );
  add_verb( "CHEP" ,
	    "CHEP manages the channel-by-epoch mask, which tracks bad data at finer resolution than the\n"
	    "standard epoch mask. It can load or save CHEP files, mark whole channels as bad, collapse the\n"
	    "channel-epoch mask into the standard epoch mask, or promote heavily affected channels to whole-\n"
	    "channel masks or drops.\n"
	    "\n"
	    "Use sig to restrict the channels considered for collapse and reporting. dump writes the CHEP\n"
	    "grid to the standard output tables; otherwise CHEP still prints a console summary." );
  add_param( "CHEP" , "sig" , "C3,C4" , "Restrict CHEP operations and reporting to these signals" );
  add_param( "CHEP" , "clear" , "" , "Clear CHEP mask" );
  add_param( "CHEP" , "load" , "file.txt" , "Load CHEP from file.txt" );
  add_param( "CHEP" , "bad-channels" , "C3,C5" , "Manually specify bad channels" );
  add_param( "CHEP" , "epochs" , "0.1,2" , "Promote epochs to the standard mask if enough channels are CHEP-masked" );
  add_param( "CHEP" , "channels" , "0.5,10" , "Promote heavily masked channels to whole-channel CHEP masks" );
  add_param( "CHEP" , "drop-channels" , "0.5,10" , "Drop heavily masked channels from the EDF" );
  add_param( "CHEP" , "black-and-white" , "" , "When collapsing channels, also clear CHEP masks from channels that pass" );
  add_param( "CHEP" , "dump" , "" , "Write current CHEP mask to output" );
  add_param( "CHEP" , "save" , "file.txt" , "Write CHEP mask to file.txt" );

  // CHEP output....  
  add_table( "CHEP" , "CH" , "CHEP mask channel-wise summaries" );
  add_var( "CHEP" , "CH" , "CHEP" , "Masked epochs" , VT_INTEGER );

  add_table( "CHEP" , "E" , "CHEP mask epoch-wise summaries" );
  add_var( "CHEP" , "E" , "CHEP" , "Masked channels" , VT_INTEGER );

  add_table( "CHEP" , "CH,E" , "CHEP mask" );
  add_var( "CHEP" , "CH,E" , "CHEP" , "CHannel/EPoch mask" , VT_BOOLEAN );

  //
  // CHEP-MASK
  //

  add_cmd( "artifact" , "CHEP-MASK" , "CHannel/EPoch outlier detection" );
  add_url( "CHEP-MASK" , "artifacts/#chep-mask" );
  add_verb( "CHEP-MASK" ,
            "Detect channel-by-epoch outliers and add them to the CHEP mask.\n"
            "CHEP-MASK computes Hjorth features per channel and epoch, then applies one or "
            "more iterative thresholds within-channel across epochs (ep-th), within-epoch "
            "across channels (ch-th), and/or globally across all channel-epoch pairs "
            "(chep-th). The *0 forms ignore any existing CHEP mask during that stage." );
  add_param( "CHEP-MASK" , "sig" , "C3,C4,F3,F4" , "Signals to include in CHEP outlier detection [required]" );
  add_param( "CHEP-MASK" , "ep-th" , "3,2.5" , "Iterative within-channel across-epoch Hjorth threshold(s)" );
  add_param( "CHEP-MASK" , "ep-th0" , "3,2.5" , "As ep-th, but ignore any existing CHEP mask during this stage" );
  add_param( "CHEP-MASK" , "ch-th" , "3" , "Iterative within-epoch across-channel Hjorth threshold(s)" );
  add_param( "CHEP-MASK" , "ch-th0" , "3" , "As ch-th, but ignore any existing CHEP mask during this stage" );
  add_param( "CHEP-MASK" , "chep-th" , "3" , "Iterative global channel-epoch Hjorth threshold(s)" );
  add_param( "CHEP-MASK" , "chep-th0" , "3" , "As chep-th, but ignore any existing CHEP mask during this stage" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // FREEZES & CACHES
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // FREEZE
  //

  add_cmd( "freeze" , "FREEZE" , "Create a named freeze" );
  add_verb( "FREEZE" ,
	    "FREEZE stores a named snapshot of the current in-memory EDF so that later commands can\n"
	    "branch, experiment, and return to that state with THAW.\n"
	    "\n"
	    "The freeze name can be provided as a bare single argument or via tag=name." );
  add_param( "FREEZE" , "{tag}" , "baseline" , "Name of the freeze snapshot" );
  add_param( "FREEZE" , "tag" , "baseline" , "Name of the freeze snapshot" );

  //
  // THAW
  //

  add_cmd( "freeze" , "THAW" , "Restore a named freeze" );
  add_verb( "THAW" ,
	    "THAW replaces the current in-memory EDF with a previously frozen snapshot.\n"
	    "\n"
	    "The freeze name can be provided as a bare single argument or via tag=name. Options control\n"
	    "whether the snapshot is removed after thawing, whether caches are preserved, and whether a\n"
	    "missing freeze should halt immediately under strict mode." );
  add_param( "THAW" , "{tag}" , "baseline" , "Name of the freeze snapshot to restore" );
  add_param( "THAW" , "tag" , "baseline" , "Name of the freeze snapshot to restore" );
  add_param( "THAW" , "remove" , "T" , "Remove the freeze after restoring it" );
  add_param( "THAW" , "preserve-cache" , "T" , "Preserve caches when restoring the frozen EDF" );
  add_param( "THAW" , "strict" , "T" , "Halt if the requested freeze cannot be restored" );

  //
  // CLEAN-FREEZER
  //

  add_cmd( "freeze" , "CLEAN-FREEZER" , "Empty the freezer" );
  add_verb( "CLEAN-FREEZER" ,
	    "CLEAN-FREEZER removes all currently stored freeze snapshots.\n"
	    "\n"
	    "This only affects the internal freezer; it does not change the current in-memory EDF." );

  //
  // CACHE
  //

  add_cmd( "freeze" , "CACHE" , "Cache operations" );
  add_verb( "CACHE" ,
	    "CACHE manages Luna's internal caches. It can record selected command output into a named\n"
	    "cache, clear all caches, load or import caches from disk, or dump a chosen cache for\n"
	    "inspection.\n"
	    "\n"
	    "record configures writer-based caching of future output into a named cache. dump inspects an\n"
	    "existing cache of a specified type, while load/import restore cache contents from saved data." );
  add_param( "CACHE" , "cache" , "PSD1" , "Name of the cache to create, use, or import into" );
  add_param( "CACHE" , "record" , "PSD,PSD,CH,B" , "Record output from command,variable,{strata} into cache" );
  add_param( "CACHE" , "text" , "" , "When recording, use a text/string cache" );
  add_param( "CACHE" , "str" , "" , "Alias for text" );
  add_param( "CACHE" , "uppercase-keys" , "" , "Uppercase cached keys when recording" );
  add_param( "CACHE" , "clear" , "" , "Clear all caches" );
  add_param( "CACHE" , "load" , "cache.txt" , "Load caches from a previously saved cache file" );
  add_param( "CACHE" , "import" , "out.txt" , "Import cache values from long-format output" );
  add_param( "CACHE" , "factors" , "CH,B" , "When importing, specify which factors are present" );
  add_param( "CACHE" , "v" , "PSD" , "When importing, limit to these variables" );
  add_param( "CACHE" , "cmd" , "PSD" , "When importing, prefix variable names as cmd:var (e.g. for PSC)" );
  add_param( "CACHE" , "dump" , "" , "Dump a cache to stdout" );
  add_param( "CACHE" , "int" , "C1" , "Dump this integer cache" );
  add_param( "CACHE" , "num" , "C1" , "Dump this numeric cache" );
  add_param( "CACHE" , "tp" , "C1" , "Dump this time-point cache" );
  add_param( "CACHE" , "test" , "" , "Run internal cache test code" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // CANONICAL SIGNALS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // CANONICAL
  //

  add_cmd( "canon" , "CANONICAL" , "Canonicalize signals" );
  add_url( "CANONICAL" , "canonical/" );
  add_verb( "CANONICAL" ,
	    "CANONICAL maps EDF channels onto canonical signal definitions and standardizes the resulting\n"
	    "signals according to the current canonical rule engine.\n"
	    "\n"
	    "It reads one or more rule files from file, optionally restricts which canonical targets are\n"
	    "applied via inc/exc, and can run in dry-run mode with check. Options also control grouping,\n"
	    "whether non-canonical originals are dropped, whether prefiltering fields are retained, and\n"
	    "whether to dump the parsed rule templates without applying them." );
  add_param( "CANONICAL" , "file" , "csfile.txt" , "Canonical signal definition file" );
  add_param( "CANONICAL" , "inc" , "csEEG,csEOG" , "Only apply these canonical targets" );
  add_param( "CANONICAL" , "exc" , "csEMG" , "Exclude these canonical targets" );
  add_param( "CANONICAL" , "group" , "GRP1" , "Optional group filter applied within the rule file(s)" );
  add_param( "CANONICAL" , "prefix" , "defs/" , "Prefix to prepend to relative rule-file paths" );
  add_param( "CANONICAL" , "dump" , "" , "Dump parsed rule templates without applying them" );
  add_param( "CANONICAL" , "drop-originals" , "T" , "Drop non-canonical original signals after processing" );
  add_param( "CANONICAL" , "check" , "T" , "Dry-run mode: validate mappings without modifying the EDF" );
  add_param( "CANONICAL" , "verbose" , "" , "Verbose canonicalization logging" );
  add_param( "CANONICAL" , "prefiltering" , "T" , "Retain prefiltering header fields on canonical signals" );

  add_table( "CANONICAL" , "" , "Canonical signal summaries" );
  add_var( "CANONICAL" , "" , "CS_SET" , "Number of canonical signals set" , VT_INTEGER );
  add_var( "CANONICAL" , "" , "CS_NOT" , "Number of canonical signals not set" , VT_INTEGER );
  add_var( "CANONICAL" , "" , "USED_CH" , "Number of used EDF channels" , VT_INTEGER );
  add_var( "CANONICAL" , "" , "UNUSED_CH" , "Number of unused EDF channels" , VT_INTEGER );

  add_table( "CANONICAL" , "CS" , "Canonical signal information" );
  add_var( "CANONICAL" , "CS" , "DEFINED" , "Is canonical signal present/defined?" , VT_BOOLEAN );
  add_var( "CANONICAL" , "CS" , "SIG" , "Primary signal" , VT_TEXT );
  add_var( "CANONICAL" , "CS" , "REF" , "Reference signal" , VT_TEXT );

  add_table( "CANONICAL" , "CH" , "EDF channel information" );
  add_var( "CANONICAL" , "CH" , "DROPPED" , "Original channel dropped" , VT_BOOLEAN );
  add_var( "CANONICAL" , "CH" , "USED" , "0/1 indicator that this channel was used in constructing canonical signals" , VT_BOOLEAN );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // MANIPULATIONS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // SIGNALS
  //

  add_cmd( "manip" , "SIGNALS" , "Retain/remove specific EDF channels" );
  add_url( "SIGNALS" , "manipulations/#signals" );
  add_verb( "SIGNALS" ,
	    "SIGNALS keeps, drops, or picks channels from the current EDF. It can also require that\n"
	    "certain channels exist, or rename a picked channel after resolving alternatives.\n"
	    "\n"
	    "Use keep/drop for explicit inclusion or exclusion, pick to choose the first available\n"
	    "channel from an ordered list, and req when missing requested channels should flag the EDF." );
  add_param( "SIGNALS" , "drop" , "EMG,ECG" , "Drop channels EMG and ECG" );
  add_param( "SIGNALS" , "keep" , "C3,C4" , "Drop all channels except C3 and C4" );
  add_param( "SIGNALS" , "pick" , "C3,C3-M2,C4" , "Pick the first available channel from this ordered list" );
  add_param( "SIGNALS" , "req" , "C3,C4" , "Require these channels to exist, otherwise flag the EDF" );
  add_param( "SIGNALS" , "rename" , "EEG" , "Rename the picked channel to this label" );

  //
  // COPY
  //

  add_cmd( "manip" , "COPY" , "Duplicate one or more EDF channels" );
  add_url( "COPY" , "manipulations/#copy" );
  add_verb( "COPY" ,
	    "COPY duplicates one or more signals to new channel labels.\n"
	    "\n"
	    "Use tag or pretag to derive new labels from each source channel, or new to provide one\n"
	    "explicit destination label when copying a single input signal." );
  add_param( "COPY" , "sig" , "C3,C4" , "List of channels to duplicate" );
  add_param( "COPY" , "tag" , "_COPY" , "Append this tag to each copied channel label" );
  add_param( "COPY" , "pretag" , "cp_" , "Prepend this tag to each copied channel label" );
  add_param( "COPY" , "new" , "C3_COPY" , "Explicit new label, only valid when copying one signal" );
  add_param( "COPY" , "silent" , "" , "Suppress copy-operation logging" );

  //
  // RESAMPLE
  //

  add_cmd( "manip" , "RESAMPLE" , "Resample signal(s)" );
  add_url( "RESAMPLE" , "manipulations/#resample" );
  add_verb( "RESAMPLE" ,
	    "RESAMPLE changes the sampling rate of one or more signals.\n"
	    "\n"
	    "It supports multiple conversion methods, can be restricted to downsampling only, and can\n"
	    "optionally allow upsampling only above a given original sample-rate threshold." );
  add_param( "RESAMPLE" , "sig" , "C3,C4" , "List of channels to resample" );
  add_param( "RESAMPLE" , "sr" , "200" , "New sampling rate (Hz) [required]" );
  add_param( "RESAMPLE" , "downsample" , "" , "Only downsample; do not upsample lower-rate signals" );
  add_param( "RESAMPLE" , "upsample-if" , "100" , "Allow upsampling only for signals already at or above this rate" );
  add_param( "RESAMPLE" , "best" , "" , "Use the best-quality sinc resampler" );
  add_param( "RESAMPLE" , "medium" , "" , "Use the medium-quality sinc resampler" );
  add_param( "RESAMPLE" , "fastest" , "" , "Use the fastest sinc resampler" );
  add_param( "RESAMPLE" , "linear" , "" , "Use linear interpolation" );
  add_param( "RESAMPLE" , "zoh" , "" , "Use zero-order hold interpolation" );
  add_param( "RESAMPLE" , "method" , "medium" , "Resampling method: best, medium, fastest, linear or zoh" );

  //
  // REFERENCE
  //

  add_cmd( "manip" , "REFERENCE" , "Re-reference signals" );
  add_url( "REFERENCE" , "manipulations/#reference" );
  add_verb( "REFERENCE" ,
	    "REFERENCE subtracts one or more reference channels from the target signals.\n"
	    "\n"
	    "It can either update signals in place or create new referenced channels, and pairwise mode\n"
	    "supports one-to-one referencing across matching signal/reference lists.  With make=, it instead\n"
	    "creates one channel equal to the negative average of ref= channels." );
  add_param( "REFERENCE" , "sig" , "C3,C4" , "List of signals to re-reference" );
  add_param( "REFERENCE" , "ref" , "A1,A2" , "Signal(s) providing the reference [required]" );
  add_param( "REFERENCE" , "make" , "FPz" , "Create one channel as the negative average of ref= signals" );
  add_param( "REFERENCE" , "new" , "C3_A2" , "Create new referenced channel(s) with these label(s)" );
  add_param( "REFERENCE" , "pairwise" , "" , "Apply references pairwise across sig and ref lists" );
  add_param( "REFERENCE" , "sr" , "200" , "Sampling rate for newly created referenced channels" );

  //
  // DEREFERENCE
  //

  add_cmd( "manip" , "DEREFERENCE" , "De-reference signals" );
  add_url( "DEREFERENCE" , "manipulations/#dereference" );
  add_verb( "DEREFERENCE" ,
	    "DEREFERENCE removes a previously applied reference by adding the reference signal back.\n"
	    "\n"
	    "The parameter surface mirrors REFERENCE: operate in place or create new channels, and use\n"
	    "pairwise mode when sig and ref should be matched one-to-one." );
  add_param( "DEREFERENCE" , "sig" , "C3-A2" , "List of de-referenced signals" );
  add_param( "DEREFERENCE" , "ref" , "A2" , "Reference signal(s) to add back [required]" );
  add_param( "DEREFERENCE" , "new" , "C3" , "Create new de-referenced channel(s) with these label(s)" );
  add_param( "DEREFERENCE" , "pairwise" , "" , "Apply references pairwise across sig and ref lists" );
  add_param( "DEREFERENCE" , "sr" , "200" , "Sampling rate for newly created de-referenced channels" );

  //
  // uV
  //

  add_cmd( "manip" , "uV" , "Rescale units to uV" );
  add_url( "uV" , "manipulations/#uv" );
  add_verb( "uV" ,
	    "uV rescales one or more signals so their physical units are microvolts.\n"
	    "\n"
	    "Only standard voltage conversions supported by the EDF header units are applied." );
  add_param( "uV" , "sig" , "C3,C4" , "List of signals to convert" );

  //
  // mV
  //

  add_cmd( "manip" , "mV" , "Rescale units to mV" );
  add_url( "mV" , "manipulations/#mv" );
  add_verb( "mV" ,
	    "mV rescales one or more signals so their physical units are millivolts.\n"
	    "\n"
	    "Only standard voltage conversions supported by the EDF header units are applied." );
  add_param( "mV" , "sig" , "C3,C4" , "List of signals to convert" );

  //
  // FLIP
  //

  add_cmd( "manip" , "FLIP" , "Flip signal polarity" );
  add_url( "FLIP" , "manipulations/#flip" );
  add_verb( "FLIP" ,
	    "FLIP multiplies one or more signals by -1, reversing their polarity.\n"
	    "\n"
	    "The command reports which channels were flipped." );
  add_param( "FLIP" , "sig" , "C3,C4" , "List of signals to flip" );

  add_table( "FLIP" , "CH" , "Tracking flipped channels" );
  add_var( "FLIP" , "CH" , "FLIP" , "Channel flipped" , VT_BOOLEAN );

  //
  // ZC
  //

  add_cmd( "manip" , "ZC" , "Mean-center signals" );
  add_url( "ZC" , "manipulations/#zc" );
  add_verb( "ZC" ,
	    "ZC removes the mean from one or more signals.\n"
	    "\n"
	    "By default it works across the full signal; add epoch to mean-center each epoch separately." );
  add_param( "ZC" , "sig" , "C3,C4" , "List of signals to mean-center" );
  add_param( "ZC" , "epoch" , "" , "Mean-center each epoch separately" );

  //
  // ROBUST-NORM
  //

  add_cmd( "manip" , "ROBUST-NORM" , "Robust normalization" );
  add_url( "ROBUST-NORM" , "manipulations/#robust-norm" );
  add_verb( "ROBUST-NORM" ,
	    "ROBUST-NORM robustly centers and scales signals, optionally epoch-wise.\n"
	    "\n"
	    "It supports simple de-meaning, IQR normalization, winsorization, a second standardization\n"
	    "pass, and independent control over centering and scaling." );
  add_param( "ROBUST-NORM" , "sig" , "C3,C4" , "List of signals to normalize" );
  add_param( "ROBUST-NORM" , "epoch" , "" , "Normalize each epoch separately" );
  add_param( "ROBUST-NORM" , "simple-demean" , "" , "Only subtract the mean, without scaling" );
  add_param( "ROBUST-NORM" , "IQR" , "" , "Use IQR-based normalization" );
  add_param( "ROBUST-NORM" , "center" , "F" , "Median-centering (default T, or F with simple-demean)" );
  add_param( "ROBUST-NORM" , "scale" , "F" , "Robust (IQR-based SD) scaling (default T, or F with simple-demean)" );
  add_param( "ROBUST-NORM" , "winsor" , "0.005" , "Winsorize each tail at this proportion (percentiles p and 1-p; default: none)" );
  add_param( "ROBUST-NORM" , "second-norm" , "T" , "Apply a second (mean/SD) normalization after winsorization (default F)" );
  add_param( "ROBUST-NORM" , "silent" , "T" , "Suppress normalization logging" );

  //
  // COMBINE
  //

  add_cmd( "manip" , "COMBINE" , "Combine channels" );
  add_url( "COMBINE" , "manipulations/#combine" );
  add_verb( "COMBINE" ,
	    "COMBINE creates a new signal from two or more input channels.\n"
	    "\n"
	    "Exactly one of sum, mean, or median names the new output channel. allow-missing relaxes the\n"
	    "requirement that all requested input channels be present." );
  add_param( "COMBINE" , "sig" , "C3,C4" , "Input channels to combine" );
  add_param( "COMBINE" , "sum" , "EEG_SUM" , "Create this new channel as the sum of sig" );
  add_param( "COMBINE" , "mean" , "EEG_MEAN" , "Create this new channel as the mean of sig" );
  add_param( "COMBINE" , "median" , "EEG_MED" , "Create this new channel as the median of sig" );
  add_param( "COMBINE" , "allow-missing" , "" , "Allow only a subset of requested channels to be present" );

  //
  // SCALE
  //

  add_cmd( "manip" , "SCALE" , "Rescale a channel" );
  add_url( "SCALE" , "manipulations/#scale" );
  add_verb( "SCALE" ,
	    "SCALE updates one or more signals using explicit min/max scaling and/or clipping.\n"
	    "\n"
	    "Use min-max to set a new scale range, clip-min and clip-max to clamp values, or combine\n"
	    "those operations in one pass." );
  add_param( "SCALE" , "sig" , "C3,C4" , "Signals to rescale" );
  add_param( "SCALE" , "min-max" , "-100,100" , "Set a new min/max scale for the signal" );
  add_param( "SCALE" , "clip-min" , "-500" , "Clip values below this threshold" );
  add_param( "SCALE" , "clip-max" , "500" , "Clip values above this threshold" );

  //
  // LOG
  //

  add_cmd( "manip" , "LOG" , "Log-transform one or more signals" );
  add_url( "LOG" , "manipulations/#log" );
  add_verb( "LOG" ,
	    "LOG applies a natural log transform to one or more signals: log(x + offset).\n"
	    "\n"
	    "Values below zero are clamped to 0 before the transform with a warning.\n"
	    "\n"
	    "The additive offset can be set in two ways:\n"
	    "\n"
	    " offset=<c>  use a fixed constant (e.g. offset=1 gives log(x+1), the standard\n"
	    "             choice for count or activity data). Recommended for actigraphy.\n"
	    "\n"
	    " eps=<p>     data-driven: offset = 0.1 x the p-th percentile of the signal\n"
	    "             (default p=0.01, i.e. 1st percentile). Suitable for spectral power\n"
	    "             or other strictly positive data. Falls back to 1e-12 if the\n"
	    "             percentile is zero or non-finite (e.g. when >p% of values are 0).\n"
	    "\n"
	    "offset= takes priority over eps= if both are given." );
  add_param( "LOG" , "sig"    , "activity" , "Signals to transform" );
  add_param( "LOG" , "offset" , "1"        , "Fixed additive constant before log (e.g. 1 for log(x+1))" );
  add_param( "LOG" , "eps"    , "0.01"     , "Data-driven offset: 0.1 x this percentile of signal (ignored if offset= given)" );

  //
  // SHIFT
  //

  add_cmd( "manip" , "SHIFT" , "Shift a signal" );
  add_url( "SHIFT" , "manipulations/#shift" );
  add_verb( "SHIFT" ,
	    "SHIFT circularly shifts one or more signals by a given number of sample points.\n"
	    "\n"
	    "Use no-wrap to shift with zero filling instead of wrapping values around the ends." );
  add_param( "SHIFT" , "sig" , "C3,C4" , "Signals to shift" );
  add_param( "SHIFT" , "sp" , "100" , "Shift amount in sample points" );
  add_param( "SHIFT" , "no-wrap" , "" , "Do not wrap shifted samples around the signal edges" );

  //
  // SCRAMBLE
  //

  add_cmd( "manip" , "SCRAMBLE" , "Scramble a signal" );
  add_url( "SCRAMBLE" , "manipulations/#scramble" );
  add_verb( "SCRAMBLE" ,
	    "SCRAMBLE randomly permutes all sample values within a signal.\n"
	    "\n"
	    "The operation is applied independently to each selected signal across the whole trace." );
  add_param( "SCRAMBLE" , "sig" , "C3,C4" , "Signals to scramble" );

  //
  // RECORD-SIZE
  //

  add_cmd( "manip" , "RECORD-SIZE" , "Change EDF record size" );
  add_url( "RECORD-SIZE" , "manipulations/#record-size" );
  add_verb( "RECORD-SIZE" ,
	    "RECORD-SIZE changes the in-memory EDF record duration. By default it writes a restructured EDF; "
	    "use continue to keep the restructured EDF in memory for later commands." );
  add_param( "RECORD-SIZE" , "dur" , "1" , "New EDF record/block size" );
  add_param( "RECORD-SIZE" , "edf-dir" , "edfs/" , "Folder for writing new EDFs" );
  add_param( "RECORD-SIZE" , "edf-tag" , "rec1" , "Tag added to new EDFs" );
  add_param( "RECORD-SIZE" , "sample-list" , "s2.lst" , "Generate a sample-list pointing to the new EDFs" );
  add_param( "RECORD-SIZE" , "continue" , "" , "Keep the restructured EDF in memory; do not write a new EDF" );
  add_param( "RECORD-SIZE" , "no-problem" , "" , "Do not set the problem flag after writing the new EDF" );

  add_table( "RECORD-SIZE" , "" , "Restructured data duration" );
  add_var( "RECORD-SIZE", "" , "NR1" , "Pre-restructure number of records" , VT_INTEGER );
  add_var( "RECORD-SIZE", "" , "NR2" , "Post-restructure number of records" , VT_INTEGER );
  add_var( "RECORD-SIZE", "" , "DUR1" , "Pre-restructure duration (seconds)" , VT_REAL );
  add_var( "RECORD-SIZE", "" , "DUR2" , "Post-restructure duration (seconds)" , VT_REAL );

  //
  // EDF-MINUS
  //

  add_cmd( "manip" , "EDF-MINUS" , "Realign EDF records" );
  add_url( "EDF-MINUS" , "manipulations/#edf-minus" );
  add_verb( "EDF-MINUS" ,
	    "EDF-MINUS writes a new EDF after retaining and optionally realigning selected segments,\n"
	    "signals, annotations, and epochs.\n"
	    "\n"
	    "It supports annotation-based requirements and alignments, segment retention policies, signal\n"
	    "subsetting, output filename control, and optional clock-time formatting for written annotations." );
  add_param( "EDF-MINUS" , "out" , "subj1-minus" , "Output filename root [required]" );
  add_param( "EDF-MINUS" , "sig" , "C3,C4" , "Restrict output to these signals" );
  add_param( "EDF-MINUS" , "max-sr" , "1024" , "Maximum allowed sample rate in the output" );
  add_param( "EDF-MINUS" , "align" , "N1,N2" , "Realign retained segments to these annotations" );
  add_param( "EDF-MINUS" , "unaligned" , "" , "Do not perform annotation-based alignment" );
  add_param( "EDF-MINUS" , "dur" , "30" , "Alignment unit in seconds" );
  add_param( "EDF-MINUS" , "require" , "N2,N3,REM" , "Require retained segments to overlap these annotations" );
  add_param( "EDF-MINUS" , "require-whole" , "N2,N3" , "Require whole-annotation overlap for retained segments" );
  add_param( "EDF-MINUS" , "require-dur" , "30" , "Require at least this much overlap in seconds" );
  add_param( "EDF-MINUS" , "prefix" , "A_" , "Prefix applied to written annotation labels" );
  add_param( "EDF-MINUS" , "policy" , "all" , "Segment inclusion policy" );
  add_param( "EDF-MINUS" , "segments" , "all" , "Which retained segments to keep in the output" );
  add_param( "EDF-MINUS" , "hms" , "" , "Write annotations using clock-time formatting" );
  add_param( "EDF-MINUS" , "dhms" , "" , "Write annotations using date/time formatting" );
  add_table( "EDF-MINUS" , "" , "EDF-MINUS summary" );
  add_var( "EDF-MINUS" , "" , "OKAY" , "0/1 indicator that EDF-MINUS completed successfully" , VT_BOOLEAN );
  add_var( "EDF-MINUS" , "" , "MSG" , "Failure message if EDF-MINUS could not proceed" , VT_TEXT );
  add_table( "EDF-MINUS" , "SEG" , "Segment-level EDF-MINUS output" );
  add_var( "EDF-MINUS" , "SEG" , "ORIG" , "Original segment interval" , VT_TEXT );
  add_var( "EDF-MINUS" , "SEG" , "EDIT" , "Edited segment interval" , VT_TEXT );
  add_var( "EDF-MINUS" , "SEG" , "INCLUDED" , "0/1 indicator that this segment was retained" , VT_BOOLEAN );
  add_var( "EDF-MINUS" , "SEG" , "DUR_ORIG" , "Original segment duration (seconds)" , VT_REAL );
  add_var( "EDF-MINUS" , "SEG" , "DUR_EDIT" , "Edited segment duration (seconds)" , VT_REAL );
  add_table( "EDF-MINUS" , "SEG,ANNOT" , "Per-segment annotation counts" );
  add_var( "EDF-MINUS" , "SEG,ANNOT" , "N_ALIGN" , "Number of alignment annotations in this segment" , VT_INTEGER );
  add_var( "EDF-MINUS" , "SEG,ANNOT" , "N_REQ" , "Number of required annotations in this segment" , VT_INTEGER );
  add_var( "EDF-MINUS" , "SEG,ANNOT" , "N_ALL" , "Total number of this annotation in this segment" , VT_INTEGER );

  //
  // ANON
  //

  add_cmd( "manip" , "ANON" , "Strip ID information" );
  add_url( "ANON" , "manipulations/#anon" );
  add_verb( "ANON" ,
	    "ANON anonymizes the EDF header by clearing or replacing identifying fields.\n"
	    "\n"
	    "By default it nulls the EDF ID and resets the start date. insert-id uses the sample-list ID,\n"
	    "and root generates sequential anonymized IDs under a supplied prefix." );
  add_param( "ANON" , "insert-id" , "" , "Set the EDF ID from the sample-list ID" );
  add_param( "ANON" , "root" , "anon" , "Generate sequential anonymized IDs using this root" );

  //
  // SET-HEADERS
  //

  add_cmd( "manip" , "SET-HEADERS" , "Set EDF headers" );
  add_url( "SET-HEADERS" , "manipulations/#set-headers" );
  add_verb( "SET-HEADERS" ,
	    "SET-HEADERS directly assigns selected EDF header values, either globally or for a selected\n"
	    "set of signals.\n"
	    "\n"
	    "Use sig to target per-channel header fields such as transducer, unit, and prefiltering;\n"
	    "record-level fields such as id and start-date apply to the EDF as a whole." );
  add_param( "SET-HEADERS" , "id" , "subj1" , "Set the EDF patient/recording ID" );
  add_param( "SET-HEADERS" , "recording-info" , "Startdate X X X X" , "Set the EDF recording-info field" );
  add_param( "SET-HEADERS" , "start-date" , "01.01.85" , "Set the EDF start date" );
  add_param( "SET-HEADERS" , "start-time" , "22.00.00" , "Set the EDF start time" );
  add_param( "SET-HEADERS" , "sig" , "C3,C4" , "Signals whose per-channel header fields should be updated" );
  add_param( "SET-HEADERS" , "transducer" , "EEG" , "Set the transducer type for sig" );
  add_param( "SET-HEADERS" , "physical-dimension" , "uV" , "Set the physical dimension for sig" );
  add_param( "SET-HEADERS" , "unit" , "uV" , "Alias for physical-dimension" );
  add_param( "SET-HEADERS" , "prefiltering" , "0.3-35Hz" , "Set the prefiltering field for sig" );

  //
  // SET-VAR
  //

  add_cmd( "manip" , "SET-VAR" , "Set Luna variables" );
  add_url( "SET-VAR" , "manipulations/#set-var" );
  add_verb( "SET-VAR" ,
	    "SET-VAR evaluates a single expression and stores the result as an individual-level Luna\n"
	    "variable for the current EDF.\n"
	    "\n"
	    "The command takes a single key=value assignment, where the right-hand side is parsed as an\n"
	    "expression and the left-hand side is the variable name to store." );
  add_param( "SET-VAR" , "{var=expr}" , "AGE=45" , "Set an individual-level variable from an expression" );

  //
  // SET-TIMESTAMPS
  //

  add_cmd( "manip" , "SET-TIMESTAMPS" , "Set EDF time-stamps" );
  add_url( "SET-TIMESTAMPS" , "manipulations/#set-timestamps" );
  add_verb( "SET-TIMESTAMPS" ,
	    "SET-TIMESTAMPS replaces the EDF record time-stamps from a file containing one elapsed-time\n"
	    "value per EDF record.\n"
	    "\n"
	    "This converts the dataset to EDF+D timing internally, rebuilds the discontinuous timeline,\n"
	    "and regenerates the in-memory time-track annotations." );
  add_param( "SET-TIMESTAMPS" , "file" , "timestamps.txt" , "File containing one elapsed-time value per EDF record" );

  //
  // RENAME
  //

  add_cmd( "manip" , "RENAME" , "Rename channels" );
  add_url( "RENAME" , "manipulations/#rename" );
  add_verb( "RENAME" ,
	    "RENAME changes one or more signal labels.\n"
	    "\n"
	    "Mappings can come from sig/new on the command line or from a two-column tab-delimited file.\n"
	    "Alternatively, selected signals can be renamed by adding or removing leading/trailing text." );
  add_param( "RENAME" , "sig" , "C3,C4" , "Signals to rename" );
  add_param( "RENAME" , "new" , "EEG1,EEG2" , "New labels corresponding to sig" );
  add_param( "RENAME" , "file" , "rename.tsv" , "Two-column tab-delimited old/new rename file" );
  add_param( "RENAME" , "add-leading" , "_" , "Single text value to prepend to each selected signal label" );
  add_param( "RENAME" , "add-trailing" , "_ref" , "Single text value to append to each selected signal label" );
  add_param( "RENAME" , "remove-leading" , "_" , "Leading text, or comma-delimited alternatives, to remove when present" );
  add_param( "RENAME" , "remove-trailing" , "_ref" , "Trailing text, or comma-delimited alternatives, to remove when present" );
  add_param( "RENAME" , "prepend" , "_" , "Alias for add-leading" );
  add_param( "RENAME" , "append" , "_ref" , "Alias for add-trailing" );
  add_param( "RENAME" , "drop-leading" , "_" , "Alias for remove-leading" );
  add_param( "RENAME" , "drop-trailing" , "_ref" , "Alias for remove-trailing" );

  //
  // ENFORCE-SR
  //

  add_cmd( "manip" , "ENFORCE-SR" , "Require a sample rate" );
  add_url( "ENFORCE-SR" , "manipulations/#enforce-sr" );
  add_verb( "ENFORCE-SR" ,
	    "ENFORCE-SR drops signals that do not satisfy sample-rate constraints.\n"
	    "\n"
	    "It can enforce compatibility with a requested EDF record duration and/or keep only channels\n"
	    "whose sample rates fall within a specified range." );
  add_param( "ENFORCE-SR" , "sig" , "C3,C4" , "Signals to test against the sample-rate constraints" );
  add_param( "ENFORCE-SR" , "dur" , "1" , "Require signals to fit an integer number of samples into this record duration" );
  add_param( "ENFORCE-SR" , "sr" , "100,256" , "Only retain signals with sample rates inside this range" );

  //
  // MINMAX
  //

  add_cmd( "manip" , "MINMAX" , "Set digital/physical min/max" );
  add_url( "MINMAX" , "manipulations/#minmax" );
  add_verb( "MINMAX" ,
	    "MINMAX harmonizes physical min/max ranges across signals, with optional clipping.\n"
	    "\n"
	    "With no min/max values it standardizes PMIN/PMAX across the selected channels; with min and/or\n"
	    "max it clips and updates the header ranges, with force extending ranges when needed." );
  add_param( "MINMAX" , "sig" , "C3,C4" , "Signals whose min/max ranges should be harmonized" );
  add_param( "MINMAX" , "min" , "-500" , "Clip or set the physical minimum" );
  add_param( "MINMAX" , "max" , "500" , "Clip or set the physical maximum" );
  add_param( "MINMAX" , "force" , "" , "Force expansion of ranges rather than only clipping inward" );

  //
  // TIME-TRACK
  //

  add_cmd( "manip" , "TIME-TRACK" , "Add a time-track signal" );
  add_url( "TIME-TRACK" , "manipulations/#time-track" );
  add_verb( "TIME-TRACK" ,
	    "TIME-TRACK adds an EDF+ time-track annotation channel to the current EDF.\n"
	    "\n"
	    "This is useful before writing EDF+ output when an explicit time-track is required." );

  //
  // SCALE
  //

  //
  // RECTIFY
  //

  add_cmd( "manip" , "RECTIFY" , "Rectify signals" );
  add_url( "RECTIFY" , "manipulations/#rectify" );
  add_verb( "RECTIFY" ,
	    "RECTIFY replaces each sample with its absolute value.\n"
	    "\n"
	    "The operation is applied independently to each selected signal." );
  add_param( "RECTIFY" , "sig" , "C3,C4" , "Signals to rectify" );

  //
  // REVERSE
  //

  add_cmd( "manip" , "REVERSE" , "Reverse a signal" );
  add_url( "REVERSE" , "manipulations/#reverse" );
  add_verb( "REVERSE" ,
	    "REVERSE flips one or more signals in the time domain.\n"
	    "\n"
	    "The command reports which channels were reversed." );
  add_param( "REVERSE" , "sig" , "C3,C4" , "Signals to reverse in time" );
  add_table( "REVERSE" , "CH" , "Tracking reversed channels" );
  add_var( "REVERSE" , "CH" , "REVERSE" , "Channel reversed" , VT_BOOLEAN );

  //
  // MOVING-AVERAGE
  //

  add_cmd( "manip" , "MOVING-AVERAGE" , "Moving average or median" );
  add_url( "MOVING-AVERAGE" , "manipulations/#moving-average" );
  add_verb( "MOVING-AVERAGE" ,
	    "MOVING-AVERAGE smooths signals using a centered moving average, moving median, or triangular\n"
	    "kernel.\n"
	    "\n"
	    "The half-window is specified in seconds. Add epoch to smooth each epoch independently rather\n"
	    "than across the full signal." );
  add_param( "MOVING-AVERAGE" , "sig" , "C3,C4" , "Signals to smooth" );
  add_param( "MOVING-AVERAGE" , "hw" , "0.5" , "Half-window size in seconds" );
  add_param( "MOVING-AVERAGE" , "median" , "" , "Use a moving median instead of a mean" );
  add_param( "MOVING-AVERAGE" , "tri" , "" , "Use a triangular moving average" );
  add_param( "MOVING-AVERAGE" , "lwr" , "0" , "Triangular-kernel lower-bound parameter" );
  add_param( "MOVING-AVERAGE" , "epoch" , "" , "Apply smoothing separately within each epoch" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // ALIGNMENT
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // EDF
  //

  // add_cmd( "align" , "EDF" , "Convert EDF+D data to EDF/EDF+C by dropping discontinuities" );

  //
  // ALIGN-EPOCHS
  //

  // add_cmd( "align" , "ALIGN-EPOCHS" , "Align epochs to an external epoch scheme" );

  //
  // ALIGN-ANNOTS
  //

  // add_cmd( "align" , "ALIGN-ANNOTS" , "Align annotations to the current EDF timeline" );

  //
  // INSERT
  //

  add_cmd( "manip" , "INSERT" , "Align and splice signals from a secondary EDF, with clock-drift estimation" );
  add_verb( "INSERT" ,
            "INSERT estimates the timing correction needed to align a secondary EDF to the current EDF,\n"
            "using one or more similar signal pairs. It reports quality metrics first, then the waveform\n"
            "shift, header-derived offset, and final net offset correction, and can optionally splice the\n"
            "secondary signals into the primary timeline. For a longer worked example, see the INSERT\n"
            "vignette in the Luna documentation." );
  add_param( "INSERT" , "edf" , "other.edf" ,
             "Secondary EDF to align against the current EDF" );
  add_param( "INSERT" , "pairs" , "C3,C3" ,
             "Signal pairs used for alignment, as sig1,sig2[,sig1,sig2,...]" );
  add_param( "INSERT" , "start" , "900" ,
             "Window-search start time in seconds; default is the middle 80% heuristic start" );
  add_param( "INSERT" , "end" , "25200" ,
             "Window-search stop time in seconds; default is the middle 80% heuristic end" );
  add_param( "INSERT" , "len" , "300" ,
             "Window length in seconds for local alignment estimation" );
  add_param( "INSERT" , "inc" , "60" ,
             "Window increment in seconds between successive alignment windows" );
  add_param( "INSERT" , "steps" , "1000" ,
             "Maximum number of windows to evaluate" );
  add_param( "INSERT" , "min-peak" , "0.3" ,
             "Minimum median per-window cross-correlation peak required for a window to be accepted" );
  add_param( "INSERT" , "filt-low" , "0.5" ,
             "Lower edge of the in-memory band-pass filter applied before alignment" );
  add_param( "INSERT" , "filt-high" , "15" ,
             "Upper edge of the in-memory band-pass filter applied before alignment" );
  add_param( "INSERT" , "no-filter" , "" ,
             "Disable pre-alignment band-pass filtering" );
  add_param( "INSERT" , "verbose" , "" ,
             "Emit per-window and per-pair alignment diagnostics" );
  add_param( "INSERT" , "full-search" , "" ,
             "Mutually exclusive with offset-range/offset-margin: search the full valid per-window lag space" );
  add_param( "INSERT" , "offset-range" , "-120,120" ,
             "Explicit absolute search interval in seconds for the secondary-vs-primary offset; does not use EDF header start times as the center" );
  add_param( "INSERT" , "offset-margin" , "120" ,
             "Mutually exclusive with offset-range: use EDF header start times to estimate the expected offset, then search +/- this many seconds around that value" );
  add_param( "INSERT" , "auto-try" , "" ,
             "Automatically try a short list of window lengths from 30 s up to the current len, keeping start fixed and using inc=len/5" );
  add_param( "INSERT" , "try-start" , "900,1200" ,
             "Optionally try multiple window start times in seconds and choose the best fit by a composite of R2, accepted-window fraction, and xcorr peak quality" );
  add_param( "INSERT" , "try-len" , "60,100,180" ,
             "Optionally try multiple window lengths in seconds and choose the best fit" );
  add_param( "INSERT" , "try-inc" , "5,30,60" ,
             "Optionally try multiple window increments in seconds and choose the best fit" );
  add_param( "INSERT" , "insert" , "" ,
             "After estimating offset and drift, splice the secondary EDF into the primary EDF in memory" );
  add_param( "INSERT" , "sig" , "*" ,
             "Signals to splice from the secondary EDF when using insert mode" );
  add_param( "INSERT" , "annot" , "" ,
             "Optional annotation label(s) to splice from the secondary EDF when using insert mode" );
  add_param( "INSERT" , "offset" , "0" ,
             "Manual constant shift in seconds when using direct insert mode without estimation" );
  add_param( "INSERT" , "drift" , "0" ,
             "Manual linear drift term when using direct insert mode" );
  add_param( "INSERT" , "secs" , "1" ,
             "Denominator for manual drift, so drift/seconds gives seconds of shift per second" );
  add_param( "INSERT" , "warn-r2" , "0.5" ,
             "Emit a warning if the fitted drift regression R2 falls below this value" );
  add_param( "INSERT" , "warn-p-ok" , "0.5" ,
             "Emit a warning if fewer than this fraction of windows pass the alignment-quality gate" );
  add_param( "INSERT" , "warn-peak" , "0.35" ,
             "Emit a warning if the median per-window matched-window correlation falls below this value" );
  add_param( "INSERT" , "no-warn" , "" ,
             "Suppress summary alignment-quality warnings" );
  add_param( "INSERT" , "fit-outlier-sd" , "3" ,
             "Residual SD threshold for removing drift-fit outlier windows" );
  add_param( "INSERT" , "fit-outlier-passes" , "2" ,
             "Number of residual outlier-removal passes for drift fitting; use 0 to disable" );
  add_table( "INSERT" , "" ,
             "Summary alignment fit across all accepted windows" );
  add_var( "INSERT" , "" , "OKAY" ,
           "1 if the summary alignment quality passed warning thresholds, else 0" , VT_BOOLEAN );
  add_var( "INSERT" , "" , "N_WIN_ALL" ,
           "Total number of windows evaluated before xcorr quality gating" , VT_INTEGER );
  add_var( "INSERT" , "" , "N_WIN" ,
           "Number of accepted windows used in the summary fit" , VT_INTEGER );
  add_var( "INSERT" , "" , "N_OUTLIER" ,
           "Number of windows removed as regression outliers" , VT_INTEGER );
  add_var( "INSERT" , "" , "N_FIT" ,
           "Number of accepted windows retained for the final drift fit after outlier removal" , VT_INTEGER );
  add_var( "INSERT" , "" , "P_OK" ,
           "Proportion of evaluated windows that passed the alignment-quality threshold" , VT_REAL );
  add_var( "INSERT" , "" , "MEDIAN_SEC" ,
           "Median waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "MEAN_SEC" ,
           "Mean waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "MIN_SEC" ,
           "Minimum waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "MAX_SEC" ,
           "Maximum waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "RANGE_SEC" ,
           "Range of waveform shifts in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "P10_SEC" ,
           "10th percentile waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "P25_SEC" ,
           "25th percentile waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "P75_SEC" ,
           "75th percentile waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "P90_SEC" ,
           "90th percentile waveform shift in seconds across accepted windows" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_MEDIAN_SEC" ,
           "Median waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_MEAN_SEC" ,
           "Mean waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_MIN_SEC" ,
           "Minimum waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_MAX_SEC" ,
           "Maximum waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_RANGE_SEC" ,
           "Range of waveform shifts in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_P10_SEC" ,
           "10th percentile waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_P25_SEC" ,
           "25th percentile waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_P75_SEC" ,
           "75th percentile waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_P90_SEC" ,
           "90th percentile waveform shift in seconds across windows retained for the final drift fit" , VT_REAL );
  add_var( "INSERT" , "" , "MEDIAN_PEAK" ,
           "Median per-window matched-window correlation magnitude across all evaluated windows" , VT_REAL );
  add_var( "INSERT" , "" , "MEAN_PEAK" ,
           "Mean per-window matched-window correlation magnitude across all evaluated windows" , VT_REAL );
  add_var( "INSERT" , "" , "MIN_PEAK" ,
           "Minimum per-window matched-window correlation magnitude across all evaluated windows" , VT_REAL );
  add_var( "INSERT" , "" , "MAX_PEAK" ,
           "Maximum per-window matched-window correlation magnitude across all evaluated windows" , VT_REAL );
  add_var( "INSERT" , "" , "INTERCEPT" ,
           "Fitted start-of-record waveform shift in seconds" , VT_REAL );
  add_var( "INSERT" , "" , "SLOPE" ,
           "Fitted drift slope in seconds per second" , VT_REAL );
  add_var( "INSERT" , "" , "SLOPE_HR" ,
           "Fitted drift slope in seconds per hour" , VT_REAL );
  add_var( "INSERT" , "" , "R2" ,
           "R-squared for the fitted offset-versus-time regression" , VT_REAL );
  add_var( "INSERT" , "" , "IMPLIED_SR" ,
           "Implied secondary sample rate from the fitted drift" , VT_REAL );
  add_var( "INSERT" , "" , "HDR_OFFSET" ,
           "Header-derived offset in seconds from the EDF start times alone" , VT_REAL );
  add_var( "INSERT" , "" , "HDR_OFFSET_VALID" ,
           "1 if both EDF start times were valid and HDR_OFFSET was available, else 0" , VT_BOOLEAN );
  add_var( "INSERT" , "" , "TOTAL_OFFSET" ,
           "Net offset correction in seconds after combining header_offset and fitted start_shift" , VT_REAL );
  add_var( "INSERT" , "" , "USED_START_SEC" ,
           "Window start time in seconds used for the selected fit" , VT_REAL );
  add_var( "INSERT" , "" , "USED_LEN_SEC" ,
           "Window length in seconds used for the selected fit" , VT_REAL );
  add_var( "INSERT" , "" , "USED_INC_SEC" ,
           "Window increment in seconds used for the selected fit" , VT_REAL );
  add_var( "INSERT" , "" , "AUTO_TUNED" ,
           "1 if auto-try or try-start/try-len/try-inc selected the final window settings, else 0" , VT_BOOLEAN );
  add_var( "INSERT" , "" , "FIT_OUTLIER_SD" ,
           "Residual SD threshold used for drift-fit outlier removal" , VT_REAL );
  add_var( "INSERT" , "" , "FIT_OUTLIER_PASSES" ,
           "Number of residual outlier-removal passes used for drift fitting" , VT_INTEGER );

  add_table( "INSERT" , "WIN" ,
             "Per-window offset estimates and quality flags" );
  add_var( "INSERT" , "WIN" , "OK" ,
           "1 if the window passed the alignment-quality threshold, else 0" , VT_BOOLEAN );
  add_var( "INSERT" , "WIN" , "PEAK" ,
           "Median matched-window correlation magnitude across signal pairs for this window" , VT_REAL );
  add_var( "INSERT" , "WIN" , "SP" ,
           "Estimated offset in sample points for this window" , VT_INTEGER );
  add_var( "INSERT" , "WIN" , "SEC" ,
           "Estimated waveform shift in seconds for this window" , VT_REAL );
  add_var( "INSERT" , "WIN" , "TOT_SEC" ,
           "Estimated net offset correction in seconds for this window after combining waveform_shift and header_offset" , VT_REAL );
  add_var( "INSERT" , "WIN" , "DSEC" ,
           "Change in waveform shift in seconds relative to the first accepted window" , VT_REAL );
  add_var( "INSERT" , "WIN" , "T1_SEC" ,
           "Matched primary time in seconds for this window" , VT_REAL );
  add_var( "INSERT" , "WIN" , "T2_SEC" ,
           "Secondary window start time in seconds" , VT_REAL );
  add_var( "INSERT" , "WIN" , "T1_HMS" ,
           "Matched primary wall-clock time for this window, when EDF headers are valid" , VT_TEXT );
  add_var( "INSERT" , "WIN" , "T2_HMS" ,
           "Secondary wall-clock time for this window, when EDF headers are valid" , VT_TEXT );
  add_var( "INSERT" , "WIN" , "FIT_USED" ,
           "1 if the window was used in the drift fit before outlier removal, else 0" , VT_BOOLEAN );
  add_var( "INSERT" , "WIN" , "FIT_OUTLIER" ,
           "1 if the window was removed as a drift-fit outlier, 0 if retained, -1 if not fit" , VT_BOOLEAN );

  add_table( "INSERT" , "CHS" ,
             "Per-signal-pair drift fits" );
  add_var( "INSERT" , "CHS" , "INTERCEPT" ,
           "Per-pair fitted start-of-record waveform shift in seconds" , VT_REAL );
  add_var( "INSERT" , "CHS" , "SLOPE" ,
           "Per-pair fitted drift slope in seconds per second" , VT_REAL );
  add_var( "INSERT" , "CHS" , "SLOPE_HR" ,
           "Per-pair fitted drift slope in seconds per hour" , VT_REAL );
  add_var( "INSERT" , "CHS" , "IMPLIED_SR" ,
           "Per-pair implied secondary sample rate from the fitted drift" , VT_REAL );
  add_var( "INSERT" , "CHS" , "N_OUTLIER" ,
           "Number of outlier windows removed from the per-pair fit" , VT_INTEGER );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // OUTPUTS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // WRITE
  //

  if ( edf_t::has_lsf() )
    {
      add_cmd( "output" , "WRITE-LSF" , "Write a Luna Signal Format recording" );
      add_verb( "WRITE-LSF" , "Write selected signals to a versioned .lsf directory bundle with Parquet sample columns. "
                "Applies the same mask/restructure step as WRITE. Annotations remain external. "
                "Requires LSF=1 at build time; existing output paths are refused." );
      add_param( "WRITE-LSF" , "out" , "recording.lsf" , "Output bundle path (.lsf is appended if absent)" );
      add_param( "WRITE-LSF" , "sig" , "C3,C4" , "Select data channels using normal signal selectors" );
      add_param( "WRITE-LSF" , "channels" , "C4,C3" , "Select data channels in explicit output order" );
      add_param( "WRITE-LSF" , "sample-list" , "lsf.lst" , "Append the completed recording to a sample list" );
      add_param( "WRITE-LSF" , "with-annots" , "" , "Include external annotation paths in the sample list" );
      add_table( "WRITE-LSF", "", "Summary from the implicit pre-write restructure step" );
      add_var( "WRITE-LSF", "", "NR1", "Record count before restructuring", VT_INTEGER );
      add_var( "WRITE-LSF", "", "NR2", "Record count after restructuring", VT_INTEGER );
      add_var( "WRITE-LSF", "", "DUR1", "Duration before restructuring (seconds)", VT_REAL );
      add_var( "WRITE-LSF", "", "DUR2", "Duration after restructuring (seconds)", VT_REAL );
      add_var( "WRITE-LSF", "", "NS", "Retained data channel count", VT_INTEGER );
      add_var( "WRITE-LSF", "", "NA", "Retained annotation channel count", VT_INTEGER );
    }

  add_cmd( "output" , "WRITE" , "Write a new EDF file" );
  add_url( "WRITE" , "outputs/#write" );
  add_verb( "WRITE" ,
            "Write the current in-memory EDF to disk after any prior masking, restructuring, "
            "channel changes, or annotation edits.\n"
            "This command can write a renamed copy, optionally append it to a sample list, "
            "and force EDF/EDF+C style output when needed." );
  add_param( "WRITE" , "edf" , "subj1_v2" , "Explicit output root (subj1_v2.edf, or subj1_v2.edfz with edfz)" );
  add_param( "WRITE" , "edf-dir" , "edfs/" , "Output folder for the written EDF" );
  add_param( "WRITE" , "edf-tag" , "v2" , "Append this tag to the existing EDF root name" );
  add_param( "WRITE" , "edfz" , "subj1_v2" , "Write indexed EDFZ: edfz=<root> sets its name; bare edfz or edfz=T uses edf/edf-dir/edf-tag naming; suffix is .edfz" );
  add_param( "WRITE" , "sample-list" , "v2.lst" , "Append the written EDF to this sample list" );
  add_param( "WRITE" , "with-annots" , "" , "When appending to sample-list, also append linked annotation files" );
  add_param( "WRITE" , "force-edf" , "" , "Force EDF/EDF+C style output after restructuring" );
  add_param( "WRITE" , "null-starttime" , "" , "With force-edf, zero the start time in the written EDF" );
  add_param( "WRITE" , "EDF+D" , "" , "Preserve EDF+D style output even for quasi-continuous data" );
  add_param( "WRITE" , "channels" , "C3,C4,EOG-L" , "Write only these channels, in this order" );
  
  add_table( "WRITE", "" , "Summary from the implicit pre-WRITE restructure step" );
  add_var( "WRITE", "" , "NR1" , "Number of EDF records before restructuring" , VT_INTEGER );
  add_var( "WRITE", "" , "NR2" , "Number of EDF records after restructuring" , VT_INTEGER );
  add_var( "WRITE", "" , "DUR1" , "Duration before restructuring (seconds)" , VT_REAL );
  add_var( "WRITE", "" , "DUR2" , "Duration after restructuring (seconds)" , VT_REAL );

  //
  // MATRIX
  //

  add_cmd( "output" , "MATRIX" , "Dump signals to a file" );
  add_url( "MATRIX" , "outputs/#matrix" );
  add_verb( "MATRIX" ,
            "Write one or more uniformly sampled signals to a tabular matrix file, optionally "
            "with epoch-level or interval annotation indicators.\n"
            "This is intended for exporting aligned signal matrices for downstream analysis rather "
            "than for writing a new EDF." );
  add_param( "MATRIX" , "file" , "signals.txt" , "Output filename [required]" );
  add_param( "MATRIX" , "sig" , "C3,C4" , "Signals to export; all selected signals must share a sampling rate" );
  add_param( "MATRIX" , "annot" , "N2,SPINDLE" , "Add requested interval or epoch annotations to the matrix output" );
  add_param( "MATRIX" , "head" , "10" , "Only write the first N unmasked epochs" );
  add_param( "MATRIX" , "min" , "" , "Minimal output with signals only" );
  add_param( "MATRIX" , "minimal" , "" , "Alias for min" );
  add_param( "MATRIX" , "format2" , "" , "Write the alternate multi-row matrix format" );

  //
  // DUMP-RECORDS
  //

  add_cmd( "output" , "DUMP-RECORDS" , "Dump records to standard output" );
  add_url( "DUMP-RECORDS" , "outputs/#dump-records" );
  add_verb( "DUMP-RECORDS" ,
            "Print a verbose record-by-record dump of annotations and sample values.\n"
            "This is primarily a diagnostic view of the current EDF timeline rather than a "
            "structured writer output command." );
  add_param( "DUMP-RECORDS" , "no-signals" , "" , "Do not show signal data" );
  add_param( "DUMP-RECORDS" , "no-annots" , "" , "Do not show annotation information" );

  //
  // RECS
  //

  add_cmd( "output" , "RECS" , "Dump EDF record structure" );
  add_url( "RECS" , "outputs/#recs" );
  add_verb( "RECS" ,
            "Print a compact record-level view of the EDF timeline, including retained record "
            "indices, intervals, and any epochs spanned by each record." );

  //
  // SEGMENTS
  //

  add_cmd( "output" , "SEGMENTS" , "Report on contiguous segments in an EDF/EDF+" );
  add_url( "SEGMENTS" , "outputs/#segments" );
  add_verb( "SEGMENTS" ,
            "Summarize contiguous retained data segments and gaps in the current EDF timeline.\n"
            "For EDF+D files this reports each continuous run of records, and it can optionally "
            "add segment/gap annotations or flag the largest segments." );
  add_param( "SEGMENTS" , "annot" , "" , "Create DISC-SEGMENT and DISC-GAP annotations" );
  add_param( "SEGMENTS" , "largest" , "LARGEST_SEG" , "Create an annotation marking the largest segment(s)" );
  add_param( "SEGMENTS" , "requires-min" , "10" , "With largest, only annotate segments at least this many minutes long" );

  add_table( "SEGMENTS" , "" , "Segment and gap summary" );
  add_var( "SEGMENTS" , "" , "NSEGS" , "Number of contiguous segments" , VT_INTEGER );
  add_var( "SEGMENTS" , "" , "NGAPS" , "Number of discontinuity gaps" , VT_INTEGER );
  add_var( "SEGMENTS" , "" , "LARGEST" , "Duration of the largest segment (seconds)" , VT_REAL );

  add_table( "SEGMENTS" , "SEG" , "Information on each segment" );
  add_var( "SEGMENTS" , "SEG" , "DUR_HR" , "Segment duration (hours)" , VT_REAL );
  add_var( "SEGMENTS" , "SEG" , "DUR_MIN" , "Segment duration (minutes)" , VT_REAL );
  add_var( "SEGMENTS" , "SEG" , "DUR_SEC" , "Segment duration (seconds)" , VT_REAL );

  add_var( "SEGMENTS" , "SEG" , "START" , "Segment start (seconds)" , VT_REAL );
  add_var( "SEGMENTS" , "SEG" , "START_HMS" , "Segment start (hh:mm:ss)" , VT_TEXT );
    
  add_var( "SEGMENTS" , "SEG" , "STOP" , "Segment stop (seconds)" , VT_REAL );
  add_var( "SEGMENTS" , "SEG" , "STOP_HMS" , "Segment stop (hh:mm:ss)" , VT_TEXT );

  add_table( "SEGMENTS" , "GAP" , "Information on each discontinuity gap" );
  add_var( "SEGMENTS" , "GAP" , "DUR_HR" , "Gap duration (hours)" , VT_REAL );
  add_var( "SEGMENTS" , "GAP" , "DUR_MIN" , "Gap duration (minutes)" , VT_REAL );
  add_var( "SEGMENTS" , "GAP" , "DUR_SEC" , "Gap duration (seconds)" , VT_REAL );
  add_var( "SEGMENTS" , "GAP" , "START" , "Gap start (seconds)" , VT_REAL );
  add_var( "SEGMENTS" , "GAP" , "START_HMS" , "Gap start (hh:mm:ss)" , VT_TEXT );
  add_var( "SEGMENTS" , "GAP" , "STOP" , "Gap stop (seconds)" , VT_REAL );
  add_var( "SEGMENTS" , "GAP" , "STOP_HMS" , "Gap stop (hh:mm:ss)" , VT_TEXT );

  //
  // ALIGN-SCAN
  //

  add_cmd( "output" , "ALIGN-SCAN" , "Scan for epoch/record/staging alignment edge cases" );
  add_param( "ALIGN-SCAN" , "annots"  , "N1,N2,N3,R,W" , "Staging annotation labels to check (default: N1,N2,N3,R,W,?,L,U,M)" );
  add_param( "ALIGN-SCAN" , "minimal" , ""              , "Use minimal label set: N1,N2,N3,R,W" );
  add_param( "ALIGN-SCAN" , "annot"        , "T"       , "Add derived issue annotations (default: on; use annot=F to disable)" );
  add_param( "ALIGN-SCAN" , "annot-prefix" , "align_"  , "Prefix for derived issue and record annotations" );
  add_param( "ALIGN-SCAN" , "annot-epoch"  , ""        , "Also annotate epochs with the annotation class <annot-prefix>EPOCH" );
  add_param( "ALIGN-SCAN" , "annot-rec"    , ""        , "Also annotate retained EDF records with the annotation class <annot-prefix>REC" );
  add_param( "ALIGN-SCAN" , "verbose" , ""             , "Also emit per-epoch (E) and per-annotation-event (ANNOT/ANNN) tables" );

  add_table( "ALIGN-SCAN" , "" , "Alignment summary" );

  add_var( "ALIGN-SCAN" , "" , "OK"               , "1 = no issues; 0 = warnings detected" , VT_BOOLEAN );

  add_var( "ALIGN-SCAN" , "" , "EDF_TYPE"         , "EDF type string (EDF, EDF+C, EDF+D)" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "" , "REC_DUR"          , "EDF record duration (seconds)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "NRECS"            , "Number of retained records" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "TOT_DUR"          , "Total retained duration (seconds)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "NSEGS"            , "Number of contiguous segments" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "NGAPS"            , "Number of discontinuity gaps" , VT_INTEGER );

  add_var( "ALIGN-SCAN" , "" , "EPOCH_DUR"          , "Epoch duration (seconds)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_INC"          , "Epoch step (seconds)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_OFFSET"       , "Effective epoch grid offset (seconds)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_N"            , "Number of epochs" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_AUTO"         , "1 = default 30s epoch was applied by this command" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_ALIGN_ACTIVE" , "1 = EPOCH align annotation alignment is active" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_GENERIC"      , "1 = generic (variable-length, annotation-derived) epochs" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_CONTIG"       , "1 = contiguous epochs (EPOCH contig)" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_OVERLAPPING"  , "1 = standard epochs that overlap (step shorter than duration)" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_GAP_SPANNING" , "1 = some epochs span EDF+D gaps" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_NONSTANDARD"  , "1 = generic, contiguous or gap-spanning epochs (some checks not applicable)" , VT_BOOLEAN );

  add_var( "ALIGN-SCAN" , "" , "ANN_FOUND"    , "Annotation labels present in file" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "" , "ANN_MISSING"  , "Annotation labels absent from file" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "" , "ANN_N"        , "Total staging annotation instances" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "ANN_STARTS"   , "Distinct annotation start time-points" , VT_INTEGER );

  add_var( "ALIGN-SCAN" , "" , "REC_DIVIDES_EPOCH"   , "1 = record duration evenly divides epoch duration" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_ON_REC"         , "Epochs whose start falls on a record boundary" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_OFF_REC"        , "Epochs whose start falls mid-record" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_ON_REC_PCT"     , "Percentage of epochs starting on a record boundary" , VT_REAL );

  add_var( "ALIGN-SCAN" , "" , "ANN_AT_EPOCH"          , "Annotation starts coinciding with an epoch start" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "ANN_OFF_EPOCH"         , "Annotation starts falling between epoch starts" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "ANN_OFF_EPOCH_EDF_TAIL", "Subset of ANN_OFF_EPOCH that start on the next theoretical epoch boundary after the last full epoch and extend beyond the EDF end" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "ANN_AT_EPOCH_PCT"      , "Percentage of annotation starts on an epoch boundary" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "ALIGN_OFFSET"          , "First epoch start with EPOCH align, in seconds from EDF start (0 if no epoch)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "ALIGN_WOULD_FIX_DRIFT" , "1 = running EPOCH align would resolve all annotation drift" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "ALIGN_WOULD_FIX_N"     , "Annotation starts that would fall on an epoch boundary after EPOCH align" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "ALIGN_WOULD_FIX_PCT"   , "Percentage of annotation starts that would fall on an epoch boundary after EPOCH align" , VT_REAL );
  add_var( "ALIGN-SCAN" , "" , "ALIGN_WOULD_FIX_ALL"   , "1 = all annotation starts would fall on epoch boundaries after EPOCH align" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "SUGGEST_EPOCH_ALIGN"   , "1 = EPOCH align is suggested (drift present and align would reduce it)" , VT_BOOLEAN );

  add_var( "ALIGN-SCAN" , "" , "EPOCH_ONE_STAGE"   , "Epochs with a single unambiguous stage label" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_NO_STAGE"    , "Epochs with no overlapping stage annotation" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "EPOCH_MULTI_STAGE" , "Epochs spanning >1 distinct stage label (annotation boundary mid-epoch)" , VT_INTEGER );

  add_var( "ALIGN-SCAN" , "" , "REC_AMBIG" , "Records shared between epochs with different stage labels (MASK/RE ambiguity)" , VT_INTEGER );

  add_var( "ALIGN-SCAN" , "" , "ANN_IN_GAP"   , "Annotations falling entirely within an EDF+D gap" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "" , "ANN_SPAN_GAP" , "Annotations spanning a segment/gap boundary" , VT_INTEGER );

  add_var( "ALIGN-SCAN" , "" , "WARN_REC_NOT_DIV"   , "1 = epoch size is not an exact multiple of record size" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "WARN_EPOCH_OFF_REC" , "1 = some epoch starts are not on record boundaries" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "WARN_STAGE_DRIFT"   , "1 = some annotation starts fall between epoch boundaries" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "WARN_STAGE_DRIFT_EDF_TAIL" , "1 = at least one off-epoch annotation is an end-of-EDF tail case, where the final annotation extends beyond the EDF end because no last full epoch exists" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "WARN_MULTI_STAGE"   , "1 = some epochs span >1 stage label" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "" , "WARN_GAP_ANNS"      , "1 = some annotations fall in or span EDF+D gaps" , VT_BOOLEAN );

  add_table( "ALIGN-SCAN" , "ANNOT" , "Per-label alignment summary" );
  add_var( "ALIGN-SCAN" , "ANNOT" , "ANN_N"            , "Annotation instances with this label" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "ANNOT" , "ANN_AT_EPOCH"     , "Starts coinciding with an epoch start" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "ANNOT" , "ANN_OFF_EPOCH"    , "Starts falling between epoch starts" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "ANNOT" , "ANN_AT_EPOCH_PCT" , "Percentage of starts on an epoch boundary" , VT_REAL );
  add_var( "ALIGN-SCAN" , "ANNOT" , "MEAN_OFF_SEC"     , "Mean offset (seconds) from the nearest epoch boundary, for off-epoch starts" , VT_REAL );
  add_var( "ALIGN-SCAN" , "ANNOT" , "MAX_OFF_SEC"      , "Maximum offset (seconds) from the nearest epoch boundary" , VT_REAL );
  add_var( "ALIGN-SCAN" , "ANNOT" , "EPOCH_SINGLE"     , "Epochs where this is the only stage label (standard epochs only)" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "ANNOT" , "EPOCH_MULTI"      , "Epochs where this label appears with other stage labels (standard epochs only)" , VT_INTEGER );

  add_table( "ALIGN-SCAN" , "E" , "Per-epoch detail (verbose only)" );
  add_var( "ALIGN-SCAN" , "E" , "START"     , "Epoch start (seconds from EDF start)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "E" , "STOP"      , "Epoch stop (seconds from EDF start)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "E" , "START_HMS" , "Epoch start (hh:mm:ss)" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "E" , "STOP_HMS"  , "Epoch stop (hh:mm:ss)" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "E" , "STAGE"     , "Stage label(s) overlapping this epoch (. if none)" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "E" , "N_STAGES"  , "Number of distinct stage labels overlapping this epoch" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "E" , "ON_REC"    , "1 = epoch start falls on a record boundary" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "E" , "REC_START" , "First EDF record overlapping this epoch" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "E" , "REC_STOP"  , "Last EDF record overlapping this epoch" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "E" , "NRECS"     , "Number of EDF records spanned by this epoch" , VT_INTEGER );

  add_table( "ALIGN-SCAN" , "ANNOT,ANNN" , "Per-annotation-event detail (verbose only)" );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "START"     , "Annotation start (seconds from EDF start)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "STOP"      , "Annotation stop (seconds from EDF start)" , VT_REAL );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "START_HMS" , "Annotation start (hh:mm:ss)" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "STOP_HMS"  , "Annotation stop (hh:mm:ss)" , VT_TEXT );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "AT_EPOCH"  , "1 = annotation start coincides with an epoch start" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "EDF_TAIL_TRUNC" , "1 = annotation starts on the next theoretical epoch boundary after the last full epoch, but extends beyond the EDF end" , VT_BOOLEAN );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "EPOCH"     , "Epoch number (1-based) if AT_EPOCH=1, else -1" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "OFF_SEC"   , "Offset (seconds) from nearest epoch boundary" , VT_REAL );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "REC_START" , "First EDF record overlapping this annotation" , VT_INTEGER );
  add_var( "ALIGN-SCAN" , "ANNOT,ANNN" , "REC_STOP"  , "Last EDF record overlapping this annotation" , VT_INTEGER );

  //
  // HEAD
  //

  add_cmd( "output" , "HEAD" , "Show a short interval of signal data" );
  add_url( "HEAD" , "outputs/#head" );
  add_verb( "HEAD" ,
            "Print a small sample-by-sample window from one or more signals, usually from a "
            "single epoch.\n"
            "This is a quick inspection tool for checking signal values and timing, not a "
            "structured export format." );
  add_param( "HEAD" , "sig" , "C3,C4" , "Signals to display; all selected signals must share a sampling rate" );
  add_param( "HEAD" , "epoch" , "1" , "Epoch number to display (1-based)" );
  add_param( "HEAD" , "sec" , "2" , "Only show this many seconds from the start of the epoch" );

  //
  // SEDF
  //

  add_cmd( "output" , "SEDF" , "Generate a summary EDF" );
  add_url( "SEDF" , "outputs/#sedf" );
  add_verb( "SEDF" ,
            "Create a per-epoch summary EDF from one or more input signals.\n"
            "For EEG-like channels this writes Hjorth activity, mobility, and complexity as new "
            "summary channels; for other channel types it writes per-epoch mean, minimum, and "
            "maximum. The output is a continuous .sedf file with one sample per epoch." );
  add_param( "SEDF" , "sig" , "C3,C4,EMG" , "Signals to summarize [required]" );
  add_param( "SEDF" , "sedf-dir" , "sedf/" , "Output folder for written .sedf files" );
  add_param( "SEDF" , "sample-list" , "sedf.lst" , "Append the written .sedf file to this sample list" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // FIR FILTERS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // --fir
  //

  add_cmd( "helpers" , "--fir" , "Design FIR (--fir-design)" );
  add_cmd( "helpers" , "--filter-design" , "Design and summarize filters (--filter-design; same as --fir-design)" );
  add_param( "--fir" , "fs" , "fs=256" , "Sampling rate" );
  add_param( "--fir" , "bandpass", "bandpass=0.3,35", "Band-pass filter between 0.3 and 35 Hz" );
  add_param( "--fir" , "lowpass" , "lowpass=35", "Low-pass filter with cutoff of 35 Hz" );
  add_param( "--fir" , "highpass" , "highpass=0.3", "High-pass filter with cutoff of 0.3 Hz" );
  add_param( "--fir" , "bandstop", "bandstop=55,65", "Band-stop filter between 0.3 and 35 Hz" );
  add_param( "--fir" , "ripple", "0.01", "Ripple (proportion); can be two values for bandpass filters)" );
  add_param( "--fir" , "tw" , "1" , "Transition width (in Hz)" );
  add_param( "--fir" , "file" , "coef.txt" , "Read FIR coefficients from a file" );
  add_param( "--fir" , "order" , "10" , "Fix FIR order" );
  add_param( "--fir" , "rectangular" , "" , "Specify a rectangular window" );
  add_param( "--fir" , "bartlett" , "" , "Specify a Bartlett window" );
  add_param( "--fir" , "hann" , "" , "Specify a Hann window" );
  add_param( "--fir" , "blackman" , "" , "Specify a Blackman window" );

  add_table( "--fir" , "" , "FIR design parameters" );
  add_var( "--fir" , "" , "FIR" , "Label for FIR filter (constructed from input parameters)" , VT_TEXT );
  add_var( "--fir" , "" , "FS" , "Sampling rate (from fs input parameter)" , VT_REAL );
  add_var( "--fir" , "" , "NTAPS" , "Filter order (number of taps)" , VT_INTEGER );

  add_table( "--fir" , "F,FIR" , "Frequency response characteristics" );
  add_var( "--fir" , "F,FIR" , "MAG" , "Magnitude" , VT_REAL );
  add_var( "--fir" , "F,FIR" , "MAG_DB" , "Magnitude (dB)" , VT_REAL );
  add_var( "--fir" , "F,FIR" , "PHASE" , "Phase" , VT_REAL );

  add_table( "--fir" , "FIR,SEC" , "Impulse response" );
  add_var( "--fir" , "FIR,SEC" , "IR" , "Impulse response" , VT_REAL );

  //
  // FILTER
  //

  add_cmd( "filter" , "FILTER" , "Filter one or more signals" );
  add_url( "FILTER" , "fir-filters/#filter" );
  add_verb( "FILTER" ,
            "Apply one filtering mode in place to one or more signals.\n"
            "FILTER chooses among: a Kaiser-window FIR design "
            "(the default for bandpass/lowpass/highpass/bandstop when order is absent), a fixed-order "
            "windowed FIR design (order + optional window + one band specification), an "
            "external FIR coefficient file (file), a narrow-band Gaussian filter (ngaus), "
            "or an IIR Butterworth/Chebyshev filter (butterworth or chebyshev + one band "
            "specification). The filtered signal replaces the original channel." );
  add_param( "FILTER" , "sig" , "C3,C4" , "Signals to filter [required]" );
  add_param( "FILTER" , "bandpass" , "0.3,35" , "Band-pass filter with lower and upper cutoff frequencies" );
  add_param( "FILTER" , "lowpass"  , "35"  , "Low-pass filter cutoff frequency" );
  add_param( "FILTER" , "highpass" , "0.3" , "High-pass filter cutoff frequency" );
  add_param( "FILTER" , "bandstop" , "55,65" , "Band-stop filter with lower and upper cutoff frequencies" );
  add_param( "FILTER" , "kaiser" , "" , "Select the Kaiser-window FIR design" );
  add_param( "FILTER" , "ripple" , "0.01,0.01" , "Kaiser ripple (default 0.01). Use one value for both edges, or lower,upper for a two-edge filter." );
  add_param( "FILTER" , "tw" , "0.15,5" , "Kaiser transition width in Hz. Use one value or lower,upper. Default is half each cutoff, limited to 0.05–5 Hz and at most half the band width for bands wider than 0.1 Hz." );
  add_param( "FILTER" , "order" , "100" , "Fixed FIR order when not using Kaiser-window design" );
  add_param( "FILTER" , "file" , "coef.txt" , "Read FIR coefficients from this external file" );
  add_param( "FILTER" , "rectangular" , "" , "Use a rectangular FIR window" );
  add_param( "FILTER" , "bartlett" , "" , "Use a Bartlett FIR window" );
  add_param( "FILTER" , "hann" , "" , "Use a Hann FIR window" );
  add_param( "FILTER" , "blackman" , "" , "Use a Blackman FIR window" );
  add_param( "FILTER" , "fft" , "T" , "Use FFT-based FIR convolution (default T)" );
  add_param( "FILTER" , "fft-block" , "60000" , "Override the automatic FIR FFT block size with this many output samples per block. The automatic size targets a 65,536-point FFT and grows for longer kernels. Set 0 for the whole-recording FFT." );
  add_param( "FILTER" , "fix-nyquist" , "0.5" , "Clamp upper transition frequencies below Nyquist by this amount (Hz)" );
  add_param( "FILTER" , "ngaus" , "13,2" , "Use a narrow-band Gaussian filter centered at freq with this FWHM" );
  add_param( "FILTER" , "butterworth" , "4" , "Butterworth IIR digital order (positive integer, even for band-pass and band-stop)" );
  add_param( "FILTER" , "chebyshev" , "4,0.5" , "Chebyshev type I IIR digital order and positive ripple factor epsilon (passband ripple in dB is 10 log10(1 + epsilon^2); even order for band-pass and band-stop)" );
  add_param( "FILTER" , "timing" , "" , "Log per-channel extraction, filtering, and signal update times in seconds, and the FIR FFT and block lengths" );
  add_param( "FILTER" , "silent" , "" , "Suppress filtering progress messages" );

  //
  // FILTER-DESIGN
  //

  const std::vector<std::string> filter_design_cmds = { "FILTER-DESIGN" , "FIR-DESIGN" };
  for ( const std::string & cmd : filter_design_cmds )
    {
      add_cmd( "filter" , cmd , "Design and summarize a filter" );
      add_url( cmd , "fir-filters/#filter-design" );
      add_verb( cmd ,
		"Design one filter and emit its impulse and frequency response summaries.\n"
		"Supported modes are: a Kaiser-window FIR design "
		"(fs + ripple + tw + one band specification), a fixed-order windowed FIR design "
		"(fs + order + optional window + one band specification), summarizing an "
		"external FIR coefficient file (fs + file), or a narrow Gaussian frequency-domain "
		"filter (fs + ngaus, with optional dur or n). IIR Butterworth/Chebyshev filters "
		"are not summarized by this command." );
      add_param( cmd , "fs" , "200" , "Sampling rate used to design and evaluate the filter [required]" );
      add_param( cmd , "bandpass" , "0.3,35" , "Band-pass filter with lower and upper cutoff frequencies" );
      add_param( cmd , "lowpass"  , "35" , "Low-pass filter cutoff frequency" );
      add_param( cmd , "highpass" , "0.3" , "High-pass filter cutoff frequency" );
      add_param( cmd , "bandstop" , "55,65" , "Band-stop filter with lower and upper cutoff frequencies" );
      add_param( cmd , "ripple" , "0.02" , "Kaiser-window ripple specification" );
      add_param( cmd , "tw" , "1" , "Kaiser-window transition width (Hz)" );
      add_param( cmd , "order" , "100" , "Fixed FIR order when not using Kaiser-window design" );
      add_param( cmd , "file" , "coef.txt" , "Read FIR coefficients from this external file and summarize them" );
      add_param( cmd , "rectangular" , "" , "Use a rectangular FIR window" );
      add_param( cmd , "bartlett" , "" , "Use a Bartlett FIR window" );
      add_param( cmd , "hann" , "" , "Use a Hann FIR window" );
      add_param( cmd , "blackman" , "" , "Use a Blackman FIR window" );
      add_param( cmd , "fix-nyquist" , "0.5" , "Clamp upper transition frequencies below Nyquist by this amount (Hz)" );
      add_param( cmd , "ngaus" , "13,2" , "Summarize a narrow Gaussian frequency-domain filter centered at freq with this FWHM" );
      add_param( cmd , "dur" , "300" , "Optional duration in seconds used to set N for ngaus summaries when n is not specified" );
      add_param( cmd , "n" , "2048" , "Number of samples used for ngaus summaries; overrides dur; defaults to 2048 if neither n nor dur is specified" );

      add_table( cmd , "FIR" , "Filter design parameters" );
      add_var( cmd , "FIR" , "TYPE" , "Filter type" , VT_TEXT );
      add_var( cmd , "FIR" , "FS" , "Sampling rate used to evaluate the filter" , VT_REAL );
      add_var( cmd , "FIR" , "NTAPS" , "Number of FIR taps for FIR filters" , VT_INTEGER );
      add_var( cmd , "FIR" , "N" , "Number of samples used for narrow Gaussian summaries" , VT_INTEGER );
      add_var( cmd , "FIR" , "FC" , "Center frequency for narrow Gaussian summaries" , VT_REAL );
      add_var( cmd , "FIR" , "FWHM" , "Full-width at half maximum for narrow Gaussian summaries" , VT_REAL );

      add_table( cmd , "F,FIR" , "Frequency-response characteristics" );
      add_var( cmd , "F,FIR" , "MAG" , "Magnitude response" , VT_REAL );
      add_var( cmd , "F,FIR" , "MAG_DB" , "Magnitude response (dB)" , VT_REAL );
      add_var( cmd , "F,FIR" , "PHASE" , "Phase response" , VT_REAL );

      add_table( cmd , "FIR,SEC" , "Impulse and step response" );
      add_var( cmd , "FIR,SEC" , "IR" , "Impulse-response coefficient" , VT_REAL );
      add_var( cmd , "FIR,SEC" , "SR" , "Step response" , VT_REAL );

      add_table( cmd , "FIR,TAP" , "FIR window coefficients" );
      add_var( cmd , "FIR,TAP" , "W" , "Window weight for this tap" , VT_REAL );
    }

  /////////////////////////////////////////////////////////////////////////////////
  //
  // ARTIFACTS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // EDGER
  //

  add_cmd( "artifact" , "EDGER" , "Flag likely leading/trailing artifact" );
  add_url( "EDGER" , "artifacts/#edger" );
  add_verb( "EDGER" ,
            "Detect likely artifactual leading and trailing portions of a recording.\n"
            "EDGER summarizes epoch-level Hjorth features, finds sustained outlier-heavy "
            "regions near the start or end of the night, and can either report the inferred "
            "lights-off/on boundaries or convert them into the standard epoch mask." );

  add_param( "EDGER" , "sig" , "C3,C4" , "Signals to use" );
  add_param( "EDGER" , "cache" , "c1" , "Cache lights-off/on for subsequent hypnograms" );
  add_param( "EDGER" , "only-start" , "" , "Only trim the start" );
  add_param( "EDGER" , "only-end" , "" , "Only trim the end" );
  add_param( "EDGER" , "th" , "3" , "Hjorth outlier threshold in SD units" );
  add_param( "EDGER" , "allow" , "20" , "Do not allow more than 20 epochs (10 mins) 'good' data at either end (default)" );
  add_param( "EDGER" , "req" , "10" , "By default, require equivalent of 10 epochs of bad data to be flagged" );
  add_param( "EDGER" , "w" , "9" , "By default, smoothing window (total window, in epochs) - otherwise, 4 epochs either side (w=9)" );
  add_param( "EDGER" , "all" , "" , "Use all epochs to norm metrics (default: sleep only)" );
  add_param( "EDGER" , "wake" , "" , "Use only wake epochs to norm metrics (default: sleep only)" );
  add_param( "EDGER" , "h2" , "" , "Include second Hjorth parameter (default is not to)" );
  add_param( "EDGER" , "epoch" , "" , "Emit epoch-level output (same as verbose)" );
  add_param( "EDGER" , "verbose" , "" , "Emit epoch-level output" );
  add_param( "EDGER" , "mask" , "" , "Set epoch mask based, for subsequent RE" );

  add_table( "EDGER" , "" , "Individual-level summaries" );
  add_var( "EDGER" , "" , "EOFF", "Epoch for lights off, if set (i.e. leading period trimming)" , VT_INTEGER );
  add_var( "EDGER" , "" , "LOFF", "Clock-time for lights off, if set (i.e. leading period trimming)" , VT_TEXT );
  add_var( "EDGER" , "" , "EON" , "Epoch for lights on, if set (i.e. trailing period trimming)" , VT_INTEGER );
  add_var( "EDGER" , "" , "LON" , "Clock-time for lights on, if set (i.e. leading period trimming)" , VT_TEXT );

  add_table( "EDGER" , "CH" , "Individual-level summaries" );
  add_var( "EDGER" , "CH" , "EOFF", "Epoch for lights off, if set based on this channel" , VT_INTEGER );
  add_var( "EDGER" , "CH" , "EON" , "Epoch for lights on, if set, based on this channel" , VT_INTEGER );

  add_table( "EDGER" , "CH,E" , "Individual-level summaries" );
  add_var( "EDGER" , "CH,E" , "H1", "First Hjorth statistic" , VT_REAL );
  add_var( "EDGER" , "CH,E" , "H2", "Second Hjorth statistic (if h2 set)" , VT_REAL );
  add_var( "EDGER" , "CH,E" , "H3", "Third Hjorth statistic" , VT_REAL );
  add_var( "EDGER" , "CH,E" , "FLAG", "Indicator of whether epoch is bad (0=good/1=bad)" , VT_BOOLEAN );
  add_var( "EDGER" , "CH,E" , "STAT", "Smoothed bad-epoch indicator" , VT_REAL );
  add_var( "EDGER" , "CH,E" , "XON", "Primary statistic to determine lights on (trailing artifact)" , VT_REAL );
  add_var( "EDGER" , "CH,E" , "XOFF", "Primary statistic to determine lights off (leading artifact)" , VT_REAL );
  add_var( "EDGER" , "CH,E" , "TRIM", "Indicator (0/1) for whether this epoch should be trimmed" , VT_BOOLEAN );

  //
  // ARTIFACTS
  //

  add_cmd( "artifact" , "ARTIFACTS" , "Detect EEG artifacts following Buckelmueller et al." );
  add_url( "ARTIFACTS" , "artifacts/#artifacts" );
  add_verb( "ARTIFACTS" ,
            "Apply the epoch-level Buckelmuller et al. artifact detector to one or more EEG "
            "signals.\n"
            "This compares each epoch's delta and beta power to local moving averages, flags "
            "outlier epochs, and optionally converts those detections into the standard mask." );
  add_param( "ARTIFACTS" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "ARTIFACTS" , "verbose" , "" , "Report epoch-level statistics" );
  add_param( "ARTIFACTS" , "epoch" , "" , "Alias for verbose epoch-level statistics" );
  add_param( "ARTIFACTS" , "no-mask" , "" , "Do not set mask for outlier epochs" );

  add_table( "ARTIFACTS" , "CH" , "Per-channel output" );
  add_var( "ARTIFACTS" , "CH" , "FLAGGED_EPOCHS" , "Number of epochs failing" , VT_INTEGER );
  add_var( "ARTIFACTS" , "CH" , "ALTERED_EPOCHS" , "Number of epochs actually masked" , VT_INTEGER );
  add_var( "ARTIFACTS" , "CH" , "TOTAL_EPOCHS" , "Number of epochs tested" , VT_INTEGER );


  add_table( "ARTIFACTS" , "CH,E" , "Per-channel per-epoch output [verbose]" );
  add_var( "ARTIFACTS" , "CH,E" , "DELTA" , "Delta power" , VT_REAL );
  add_var( "ARTIFACTS" , "CH,E" , "DELTA_AVG" , "Local average delta power" , VT_REAL );
  add_var( "ARTIFACTS" , "CH,E" , "DELTA_FAC" , "Relative delta factor" , VT_REAL );

  add_var( "ARTIFACTS" , "CH,E" , "BETA" , "Beta power" , VT_REAL );
  add_var( "ARTIFACTS" , "CH,E" , "BETA_AVG" , "Local average beta power" , VT_REAL );
  add_var( "ARTIFACTS" , "CH,E" , "BETA_FAC" , "Relative beta factor" , VT_REAL );

  add_var( "ARTIFACTS" , "CH,E" , "DELTA_MASK" , "Masked based on delta power?" , VT_BOOLEAN );
  add_var( "ARTIFACTS" , "CH,E" , "BETA_MASK" , "Masked based on beta power?" , VT_BOOLEAN );
  add_var( "ARTIFACTS" , "CH,E" , "MASK" , "Is this epoch masked?" , VT_BOOLEAN );

  //
  // SUPPRESS-ECG
  //

  add_cmd( "artifact" , "SUPPRESS-ECG" , "Detect/remove cardiac-contamination from the EEG" );
  add_url( "SUPPRESS-ECG" , "artifacts/#suppress-ecg" );
  add_verb( "SUPPRESS-ECG" ,
            "Estimate and suppress ECG contamination in EEG channels using an ECG reference.\n"
            "The command detects R peaks in the ECG channel, builds an average artifact "
            "template around those peaks, optionally masks epochs with unreliable heart-rate "
            "estimates, and subtracts the estimated cardiac artifact from each target signal." );
  add_param( "SUPPRESS-ECG" , "sig" , "C3,C4" , "Target EEG signals to correct" );
  add_param( "SUPPRESS-ECG" , "ecg" , "ECG" , "ECG reference channel used to detect cardiac peaks [required]" );
  add_param( "SUPPRESS-ECG" , "sr" , "125" , "Working sample rate for the ECG and target EEG channels" );
  add_param( "SUPPRESS-ECG" , "no-suppress" , "" , "Do not alter any EEG channels" );
  add_param( "SUPPRESS-ECG" , "mask-bad-epochs" , "" , "Mask epochs with invalid ECG-derived heart-rate estimates" );
  
  add_table( "SUPPRESS-ECG" , "" , "Individual-level summaries" );
  add_var( "SUPPRESS-ECG" , "" , "BPM" , "Mean heart rate (bpm)" , VT_REAL );
  add_var( "SUPPRESS-ECG" , "" , "BPM_L95" , "Lower 95% confidence interval for mean HR" , VT_REAL );
  add_var( "SUPPRESS-ECG" , "" , "BPM_U95" , "Upper 95% confidence interval for mean HR" , VT_REAL );
  add_var( "SUPPRESS-ECG" , "" , "BPM_N_REMOVED" , "Number of epochs flagged as having invalid HR estimates" , VT_INTEGER );
  add_var( "SUPPRESS-ECG" , "" , "BPM_PCT_REMOVED" , "Proportion of epochs flagged as having invalid HR estimates" , VT_REAL );
  add_var( "SUPPRESS-ECG" , "" , "P_INV" , "Proportion of R-peaks suggesting an inverted ECG" , VT_REAL );
  add_var( "SUPPRESS-ECG" , "" , "ECG_INVERTED" , "ECG treated as inverted (P_INV > 0.5)" , VT_BOOLEAN );

  add_table( "SUPPRESS-ECG" , "E" , "Epoch-level metrics" );
  add_var( "SUPPRESS-ECG" , "E" , "BPM" , "HR for this epoch" , VT_REAL );
  add_var( "SUPPRESS-ECG" , "E" , "BPM_MASK" , "Was this epoch invalid?" , VT_BOOLEAN );
  
  add_table( "SUPPRESS-ECG" , "CH" , "Channel-level metrics" );
  add_var( "SUPPRESS-ECG" , "CH" , "ART_RMS" , "Root mean square of correction signature" , VT_REAL );
  
  add_table( "SUPPRESS-ECG" , "CH,SP" , "Details of artifact signature" );
  add_var( "SUPPRESS-ECG" , "CH,SP" , "ART" , "Estimated artifact template value at each sample point in the correction window" , VT_REAL );

  //
  // ALTER
  //

  add_cmd( "artifact" , "ALTER" , "Regression- or EMD-based artifact correction" );
  add_url( "ALTER" , "artifacts/#alter" ); 
  add_verb( "ALTER" ,
            "Correct artifact-contaminated signals using one or more reference channels.\n"
            "ALTER either fits a segment-wise regression model to remove variance explained by "
            "the corrector channels, or runs an EMD-based correction mode that removes selected "
            "components before reconstructing the target signal." );
  add_param( "ALTER" , "sig" , "C3,C4" , "Signals for analysis" );
  add_param( "ALTER" , "corr" , "EOG-R,EOG-L" , "Template signal(s)" );
  add_param( "ALTER" , "emd" , "1" , "Use EMD-based correction mode (non-zero integer)" );
  add_param( "ALTER" , "th" , "0.9" , "EMD correlation threshold for removing components" );
  add_param( "ALTER" , "emd-corr" , "" , "Run EMD of corrector channels" );

  add_param( "ALTER" , "segment-sec" , "4" , "Segment size" );
  add_table( "ALTER" , "NC" , "EMD correction summaries" );
  add_var( "ALTER" , "NC" , "REMOVED" , "Number of segments where this many components were removed" , VT_INTEGER );

  //
  // LINE-DENOISE
  //

  add_cmd( "artifact" , "LINE-DENOISE" , "Remove line noise from signals" );
  add_url( "LINE-DENOISE" , "artifacts/#line-denoise" );
  add_verb( "LINE-DENOISE" ,
            "Remove line noise by interpolating over narrow spectral bands around one or more "
            "target frequencies.\n"
            "The denoiser can run on whole signals or epoch by epoch, replacing the amplitude "
            "in the noise band with the mean amplitude of neighboring frequency bins while "
            "retaining the original phase." );
  add_param( "LINE-DENOISE" , "sig" , "C3,C4" , "Signals to denoise [required]" );
  add_param( "LINE-DENOISE" , "f" , "50,100" , "Target line-noise frequencies to suppress [required]" );
  add_param( "LINE-DENOISE" , "w" , "1,1" , "Noise-band and neighboring-band widths in Hz" );
  add_param( "LINE-DENOISE" , "epoch" , "" , "Run the denoiser separately within each epoch" );

  //
  // QC
  //

  add_cmd( "artifact" , "QC" , "Multi-domain signal quality control for PSG recordings" );
  add_url( "QC" , "artifacts/#qc" );
  add_verb( "QC" ,
            "Run signal quality control across one or more PSG signal domains: respiratory "
            "(resp), SpO2/oximetry (oxy), EEG (eeg), EMG (emg), ECG/EKG (ecg), and EOG (eog).\n"
            "\n"
            "For each domain, QC evaluates per-epoch artifact criteria including flatline "
            "detection, clipping, extreme amplitude excursions, spectral anomalies (high-frequency "
            "contamination, spectral peakedness), Hjorth parameter outliers, and for ECG, "
            "RR interval / heart-rate implausibility. Each criterion flags individual epochs; "
            "channel-level BAD is declared when the proportion of bad epochs or the longest "
            "contiguous bad run exceeds configurable thresholds.\n"
            "\n"
            "Line noise is evaluated in all domains except RESP and OXY, but is tracked "
            "separately (LN_BAD) and does not contribute to the primary BAD flag — line noise "
            "is typically trivially removable by filtering. R-peak detection for ECG is performed "
            "once on the whole signal and per-epoch metrics are then derived from that global "
            "peak list.\n"
            "\n"
            "Output includes a cross-domain CH x DOMAIN summary, a per-domain per-channel "
            "summary with individual proportion flags, and optionally per-epoch window-level "
            "statistics (epoch option). Epoch-spanning bad-interval annotations are emitted "
            "by default." );

  // --- Signal group assignment ---
  add_param( "QC" , "resp" , "THOR,ABD"  , "Assign channel(s) to the respiratory domain" );
  add_param( "QC" , "oxy"  , "SpO2"      , "Assign channel(s) to the SpO2/oximetry domain" );
  add_param( "QC" , "eeg"  , "C3,C4"     , "Assign channel(s) to the EEG domain" );
  add_param( "QC" , "emg"  , "lchin"     , "Assign channel(s) to the EMG domain" );
  add_param( "QC" , "ecg"  , "ECG1"      , "Assign channel(s) to the ECG domain" );
  add_param( "QC" , "eog"  , "LOC,ROC"   , "Assign channel(s) to the EOG domain" );

  // --- General options ---
  add_param( "QC" , "epoch"        , ""   , "Emit per-epoch (WIN-level) metrics for all active domains" );
  add_param( "QC" , "annot"        , "QC" , "Annotation prefix; by default emits per-channel annotations (QC_<CH>)" );
  add_param( "QC" , "annot-domain" , "QC" , "Emit per-domain annotations instead (QC_<DOMAIN>); no channel suffix" );
  add_param( "QC" , "annot-show"   , "F"  , "Set F to suppress all QC annotations" );

  // --- Respiratory (RESP) parameters ---
  add_param( "QC" , "resp-min-sr"        , "32"   , "Minimum sample rate for respiratory channels (Hz)" );
  add_param( "QC" , "resp-win"           , "120"  , "Analysis window size (sec)" );
  add_param( "QC" , "resp-inc"           , "10"   , "Analysis window step (sec)" );
  add_param( "QC" , "resp-snr-th"        , "10"   , "SNR threshold separating respiratory signal from noise windows" );
  add_param( "QC" , "resp-th"            , "0.1"  , "Maximum permitted proportion of noise-level windows" );
  add_param( "QC" , "resp-p1-lwr"        , "0.1"  , "Lower bound of respiratory signal frequency band (Hz)" );
  add_param( "QC" , "resp-p1-upr"        , "1"    , "Upper bound of respiratory signal frequency band (Hz)" );
  add_param( "QC" , "resp-p2-lwr"        , "1"    , "Lower bound of respiratory noise frequency band (Hz)" );
  add_param( "QC" , "resp-p2-upr"        , "10"   , "Upper bound of respiratory noise frequency band (Hz)" );
  add_param( "QC" , "resp-flat-floor"    , ""     , "Amplitude floor for flatline detection" );
  add_param( "QC" , "resp-flat-prop"     , ""     , "Proportion of near-zero derivatives that flags a flatline window" );
  add_param( "QC" , "resp-clip-prop"     , ""     , "Proportion of clipped samples that flags a clipping window" );
  add_param( "QC" , "resp-jump-th"       , ""     , "MAD multiplier for jump artifact detection" );
  add_param( "QC" , "resp-flag-prop", "0.5"  , "Channel flagged if this fraction of epochs are flagged" );
  add_param( "QC" , "resp-flag-run"       , "3600"  , "Channel flagged if contiguous flagged-epoch run >= this many seconds" );
  add_param( "QC" , "resp-add-channel"   , ""     , "Add a noise-estimate waveform as a new EDF channel" );

  // --- SpO2 / oximetry (OXY) parameters ---
  add_param( "QC" , "oxy-min-sr"         , "1"    , "Minimum sample rate for SpO2 channels (Hz)" );
  add_param( "QC" , "oxy-win"            , "30"   , "Analysis window size (sec)" );
  add_param( "QC" , "oxy-inc"            , "30"   , "Analysis window step (sec)" );
  add_param( "QC" , "oxy-range-lo"       , "50"   , "Lower bound of physiologically valid SpO2 range (%)" );
  add_param( "QC" , "oxy-range-hi"       , "100"  , "Upper bound of physiologically valid SpO2 range (%)" );
  add_param( "QC" , "oxy-range-prop"     , "0.05" , "Epoch flagged if this fraction of samples are out of range" );
  add_param( "QC" , "oxy-flat-th"        , "95"   , "Flatline detection: constant-value threshold (%)" );
  add_param( "QC" , "oxy-flat-k"         , "3"    , "Flatline detection: minimum run length (epochs)" );
  add_param( "QC" , "oxy-jump-th"        , "10"   , "Maximum permitted epoch-to-epoch SpO2 change (%)" );
  add_param( "QC" , "oxy-invalid-floor"  , "1"    , "Values at or below this are treated as missing/invalid (%)" );
  add_param( "QC" , "oxy-missing-prop"   , "0.1"  , "Epoch flagged if this fraction of samples are missing" );
  add_param( "QC" , "oxy-flag-prop" , "0.5"  , "Channel flagged if this fraction of epochs are flagged" );
  add_param( "QC" , "oxy-flag-run"        , "3600"  , "Channel flagged if contiguous flagged-epoch run >= this many seconds" );

  // --- EEG parameters ---
  add_param( "QC" , "eeg-min-sr"         , "100"  , "Minimum sample rate for EEG channels (Hz)" );
  add_param( "QC" , "eeg-win"            , "30"   , "Analysis window size (sec)" );
  add_param( "QC" , "eeg-inc"            , "30"   , "Analysis window step (sec)" );
  add_param( "QC" , "eeg-flat-th"        , "2"    , "Flatline: epoch flagged if SD < threshold (µV)" );
  add_param( "QC" , "eeg-flat-prop"      , "0.8"  , "Flatline: epoch flagged if this proportion of sample-to-sample derivatives are near-zero" );
  add_param( "QC" , "eeg-flat-eps"       , "1e-4" , "Flatline: near-zero derivative threshold (µV/sample)" );
  add_param( "QC" , "eeg-clip-prop"      , "0.01" , "Clipping: epoch flagged if this proportion of samples are at ADC limits" );
  add_param( "QC" , "eeg-amp-th"         , "500"  , "Extreme amplitude: threshold (µV)" );
  add_param( "QC" , "eeg-amp-prop"       , "0.05" , "Extreme amplitude: epoch flagged if this fraction of samples exceed threshold" );
  add_param( "QC" , "eeg-hf-lo"          , "20"   , "HF contamination: power band lower bound (Hz)" );
  add_param( "QC" , "eeg-hf-hi"          , "40"   , "HF contamination: power band upper bound (Hz)" );
  add_param( "QC" , "eeg-sig-lo"         , "0.5"  , "HF contamination: reference signal band lower bound (Hz)" );
  add_param( "QC" , "eeg-sig-hi"         , "20"   , "HF contamination: reference signal band upper bound (Hz)" );
  add_param( "QC" , "eeg-hf-th"          , "1.5"  , "HF contamination: epoch flagged if P[HF] / P[signal] exceeds threshold" );
  add_param( "QC" , "eeg-ln-bw"          , "2"    , "Line noise: ± Hz bandwidth around 50 and 60 Hz" );
  add_param( "QC" , "eeg-ln-lo"          , "0.5"  , "Line noise: broadband reference lower bound (Hz)" );
  add_param( "QC" , "eeg-ln-hi"          , "40"   , "Line noise: broadband reference upper bound (Hz)" );
  add_param( "QC" , "eeg-ln-th"          , "0.3"  , "Line noise: epoch flagged if max(P50,P60) / P[broadband] > threshold (tracked separately; does not affect FLAGGED)" );
  add_param( "QC" , "eeg-peak-th"        , "15"   , "Spectral peakedness (SPK): epoch flagged if total variation of detrended log-PSD residuals exceeds threshold" );
  add_param( "QC" , "eeg-kurt-th"        , "5"    , "Spectral kurtosis (KURT): epoch flagged if excess kurtosis of detrended log-PSD residuals exceeds threshold" );
  add_param( "QC" , "eeg-hjorth-lo"      , "0.5"  , "Hjorth pre-filter: IIR Butterworth bandpass lower cutoff (Hz)" );
  add_param( "QC" , "eeg-hjorth-hi"      , "40"   , "Hjorth pre-filter: IIR Butterworth bandpass upper cutoff (Hz)" );
  add_param( "QC" , "eeg-hjorth-ord"     , "2"    , "Hjorth pre-filter: positive even Butterworth digital order" );
  add_param( "QC" , "eeg-hjorth-z"       , "10"   , "Hjorth outlier: epoch flagged if |robust z-score| of activity or complexity exceeds threshold" );
  add_param( "QC" , "eeg-flag-prop"       , "0.5"  , "Channel flagged if this fraction of epochs are flagged" );
  add_param( "QC" , "eeg-flag-run"        , "3600"  , "Channel flagged if contiguous flagged-epoch run >= this many seconds" );

  // --- EMG parameters ---
  add_param( "QC" , "emg-min-sr"         , "100"  , "Minimum sample rate for EMG channels (Hz)" );
  add_param( "QC" , "emg-win"            , "30"   , "Analysis window size (sec)" );
  add_param( "QC" , "emg-inc"            , "30"   , "Analysis window step (sec)" );
  add_param( "QC" , "emg-flat-th"        , "0.5"  , "Flatline: epoch flagged if SD < threshold (µV)" );
  add_param( "QC" , "emg-flat-prop"      , "0.8"  , "Flatline: epoch flagged if this proportion of derivatives are near-zero" );
  add_param( "QC" , "emg-flat-eps"       , "1e-4" , "Flatline: near-zero derivative threshold (µV/sample)" );
  add_param( "QC" , "emg-clip-prop"      , "0.01" , "Clipping: epoch flagged if this proportion of samples are at ADC limits" );
  add_param( "QC" , "emg-rms-th"         , "150"  , "High RMS: epoch flagged if broadband RMS exceeds threshold (µV)" );
  add_param( "QC" , "emg-imp-n"          , "5"    , "Impulse artifact: minimum count of samples with |z| above threshold" );
  add_param( "QC" , "emg-imp-z"          , "8"    , "Impulse artifact: z-score threshold" );
  add_param( "QC" , "emg-ln-bw"          , "2"    , "Line noise: ± Hz bandwidth around 50 and 60 Hz" );
  add_param( "QC" , "emg-ln-lo"          , "10"   , "Line noise: broadband reference lower bound (Hz)" );
  add_param( "QC" , "emg-ln-hi"          , "100"  , "Line noise: broadband reference upper bound (Hz; Nyquist-capped)" );
  add_param( "QC" , "emg-ln-th"          , "0.3"  , "Line noise: epoch flagged if P[line] / P[broadband] > threshold (tracked separately; does not affect FLAGGED)" );
  add_param( "QC" , "emg-flag-prop"       , "0.5"  , "Channel flagged if this fraction of epochs are flagged" );
  add_param( "QC" , "emg-flag-run"        , "3600"  , "Channel flagged if contiguous flagged-epoch run >= this many seconds" );

  // --- ECG parameters ---
  add_param( "QC" , "ecg-min-sr"         , "128"  , "Minimum sample rate for ECG channels (Hz)" );
  add_param( "QC" , "ecg-win"            , "30"   , "Analysis window size (sec)" );
  add_param( "QC" , "ecg-inc"            , "30"   , "Analysis window step (sec)" );
  add_param( "QC" , "ecg-flat-th"        , "0.02" , "Flatline: epoch flagged if SD < threshold (mV)" );
  add_param( "QC" , "ecg-flat-prop"      , "0.8"  , "Flatline: epoch flagged if this proportion of derivatives are near-zero" );
  add_param( "QC" , "ecg-flat-eps"       , "1e-4" , "Flatline: near-zero derivative threshold (mV/sample)" );
  add_param( "QC" , "ecg-clip-prop"      , "0.01" , "Clipping: epoch flagged if this proportion of samples are at ADC limits" );
  add_param( "QC" , "ecg-hr-min"         , "25"   , "HR plausibility: minimum heart rate estimated from clean RR intervals (bpm)" );
  add_param( "QC" , "ecg-hr-max"         , "220"  , "HR plausibility: maximum heart rate estimated from clean RR intervals (bpm)" );
  add_param( "QC" , "ecg-rr-min"         , "300"  , "RR plausibility: minimum plausible RR interval (ms)" );
  add_param( "QC" , "ecg-rr-max"         , "2000" , "RR plausibility: maximum plausible RR interval (ms)" );
  add_param( "QC" , "ecg-rr-prop"        , "0.2"  , "RR plausibility: epoch flagged if this fraction of RR intervals fall outside the plausible range" );
  add_param( "QC" , "ecg-min-beats"      , "5"    , "Beat detection: epoch flagged if fewer than this many R-peaks are found" );
  add_param( "QC" , "ecg-ln-bw"          , "2"    , "Line noise: ± Hz bandwidth around 50 and 60 Hz" );
  add_param( "QC" , "ecg-sig-lo"         , "5"    , "Line noise: cardiac signal band lower bound for denominator (Hz)" );
  add_param( "QC" , "ecg-sig-hi"         , "25"   , "Line noise: cardiac signal band upper bound for denominator (Hz)" );
  add_param( "QC" , "ecg-ln-th"          , "0.4"  , "Line noise: epoch flagged if max(P50,P60) / P[cardiac band] > threshold (tracked separately; does not affect FLAGGED)" );
  add_param( "QC" , "ecg-flag-prop"       , "0.5"  , "Channel flagged if this fraction of epochs are flagged" );
  add_param( "QC" , "ecg-flag-run"        , "3600"  , "Channel flagged if contiguous flagged-epoch run >= this many seconds" );
  add_param( "QC" , "ecg-add-peaks"       , ""      , "Add a point annotation (Rpk_<ch>) for each detected R-peak (for visual QC)" );

  // --- EOG parameters ---
  add_param( "QC" , "eog-min-sr"         , "32"   , "Minimum sample rate for EOG channels (Hz)" );
  add_param( "QC" , "eog-win"            , "30"   , "Analysis window size (sec)" );
  add_param( "QC" , "eog-inc"            , "30"   , "Analysis window step (sec)" );
  add_param( "QC" , "eog-flat-th"        , "3"    , "Flatline: epoch flagged if SD < threshold (µV)" );
  add_param( "QC" , "eog-flat-prop"      , "0.8"  , "Flatline: epoch flagged if this proportion of derivatives are near-zero" );
  add_param( "QC" , "eog-flat-eps"       , "1e-4" , "Flatline: near-zero derivative threshold (µV/sample)" );
  add_param( "QC" , "eog-clip-prop"      , "0.01" , "Clipping: epoch flagged if this proportion of samples are at ADC limits" );
  add_param( "QC" , "eog-amp-th"         , "700"  , "Extreme amplitude: threshold (µV)" );
  add_param( "QC" , "eog-amp-prop"       , "0.05" , "Extreme amplitude: epoch flagged if this fraction of samples exceed threshold" );
  add_param( "QC" , "eog-hf-lo"          , "20"   , "HF contamination: power band lower bound (Hz)" );
  add_param( "QC" , "eog-hf-hi"          , "40"   , "HF contamination: power band upper bound (Hz)" );
  add_param( "QC" , "eog-sig-lo"         , "0.3"  , "HF contamination: reference signal band lower bound (Hz)" );
  add_param( "QC" , "eog-sig-hi"         , "20"   , "HF contamination: reference signal band upper bound (Hz)" );
  add_param( "QC" , "eog-hf-th"          , "1.5"  , "HF contamination: epoch flagged if P[HF] / P[signal] exceeds threshold" );
  add_param( "QC" , "eog-ln-bw"          , "2"    , "Line noise: ± Hz bandwidth around 50 and 60 Hz" );
  add_param( "QC" , "eog-ln-lo"          , "0.3"  , "Line noise: broadband reference lower bound (Hz)" );
  add_param( "QC" , "eog-ln-hi"          , "40"   , "Line noise: broadband reference upper bound (Hz)" );
  add_param( "QC" , "eog-ln-th"          , "0.3"  , "Line noise: epoch flagged if max(P50,P60) / P[broadband] > threshold (tracked separately; does not affect FLAGGED)" );
  add_param( "QC" , "eog-hjorth-lo"      , "0.5"  , "Hjorth pre-filter: IIR Butterworth bandpass lower cutoff (Hz)" );
  add_param( "QC" , "eog-hjorth-hi"      , "20"   , "Hjorth pre-filter: IIR Butterworth bandpass upper cutoff (Hz)" );
  add_param( "QC" , "eog-hjorth-ord"     , "2"    , "Hjorth pre-filter: positive even Butterworth digital order" );
  add_param( "QC" , "eog-hjorth-z"       , "10"   , "Hjorth outlier: epoch flagged if |robust z-score| of activity or complexity exceeds threshold" );
  add_param( "QC" , "eog-flag-prop"       , "0.5"  , "Channel flagged if this fraction of epochs are flagged" );
  add_param( "QC" , "eog-flag-run"        , "3600"  , "Channel flagged if contiguous flagged-epoch run >= this many seconds" );

  // --- Output tables ---

  // Cross-domain summary (one row per channel per domain)
  add_table( "QC" , "CH,DOMAIN" , "Cross-domain channel QC summary" );
  add_var( "QC" , "CH,DOMAIN" , "FLAGGED"      , "Channel flagged in this domain (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,DOMAIN" , "N_FLAG_EPOCH" , "Number of bad epochs" , VT_INTEGER );
  add_var( "QC" , "CH,DOMAIN" , "MAX_FLAG_RUN" , "Longest contiguous run of bad epochs (sec)" , VT_REAL );
  add_var( "QC" , "CH,DOMAIN" , "LN_FLAG"      , "Channel flagged for line noise in this domain (0/1); EEG/EMG/ECG/EOG only" , VT_BOOLEAN );
  add_var( "QC" , "CH,DOMAIN" , "MAX_LN_RUN"  , "Longest contiguous run of line-noise epochs (sec); EEG/EMG/ECG/EOG only" , VT_REAL );

  // RESP per-channel summary
  add_table( "QC" , "CH,RESP" , "Per-channel respiratory QC summary" );
  add_var( "QC" , "CH,RESP" , "N_VALID_WIN"  , "Number of valid (non-artifact) windows" , VT_INTEGER );
  add_var( "QC" , "CH,RESP" , "P_VALID_WIN"  , "Proportion of valid windows" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "P_NOISE1"     , "Proportion of windows with SNR below threshold" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "P_NOISE2"     , "Proportion of windows with elevated noise-band power" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "P_NOISE3"     , "Proportion of windows failing both SNR and noise-band criteria" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "P_FLAG_EPOCH"  , "Proportion of bad epochs" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "P_FLAT"       , "Proportion of flatline epochs" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "P_CLIP"       , "Proportion of clipped epochs" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "P_JUMP"       , "Proportion of jump-artifact epochs" , VT_REAL );
  add_var( "QC" , "CH,RESP" , "FLAGGED"       , "Channel flagged (0/1)" , VT_BOOLEAN );

  // RESP per-window output [epoch]
  add_table( "QC" , "CH,RESP,WIN" , "Per-window respiratory QC metrics [epoch]" );
  add_var( "QC" , "CH,RESP,WIN" , "P1"        , "Respiratory band power estimate" , VT_REAL );
  add_var( "QC" , "CH,RESP,WIN" , "SNR"       , "Signal-to-noise ratio for this window" , VT_REAL );
  add_var( "QC" , "CH,RESP,WIN" , "CRIT"      , "Noise criteria value" , VT_REAL );
  add_var( "QC" , "CH,RESP,WIN" , "FLAT"      , "Flatline flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,RESP,WIN" , "CLIP"      , "Clipping flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,RESP,WIN" , "JUMP"      , "Jump artifact flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,RESP,WIN" , "FLAG_EPOCH" , "Window flagged as bad (0/1)" , VT_BOOLEAN );

  // SpO2/OXY per-channel summary
  add_table( "QC" , "CH,OXY" , "Per-channel SpO2 QC summary" );
  add_var( "QC" , "CH,OXY" , "RESCALED"     , "Signal was auto-rescaled from 0-1 to 0-100 (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,OXY" , "P_FLAG_EPOCH"  , "Proportion of bad epochs" , VT_REAL );
  add_var( "QC" , "CH,OXY" , "P_RANGE"      , "Proportion of epochs with out-of-range values" , VT_REAL );
  add_var( "QC" , "CH,OXY" , "P_FLAT"       , "Proportion of flatline epochs" , VT_REAL );
  add_var( "QC" , "CH,OXY" , "P_JUMP"       , "Proportion of jump-artifact epochs" , VT_REAL );
  add_var( "QC" , "CH,OXY" , "P_MISSING"    , "Proportion of epochs with excessive missing/invalid data" , VT_REAL );
  add_var( "QC" , "CH,OXY" , "FLAGGED"       , "Channel flagged (0/1)" , VT_BOOLEAN );

  // SpO2/OXY per-window output [epoch]
  add_table( "QC" , "CH,OXY,WIN" , "Per-window SpO2 QC metrics [epoch]" );
  add_var( "QC" , "CH,OXY,WIN" , "RANGE"     , "Out-of-range flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,OXY,WIN" , "FLAT"      , "Flatline flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,OXY,WIN" , "JUMP"      , "Jump artifact flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,OXY,WIN" , "MISSING"   , "Excessive missing/invalid data flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,OXY,WIN" , "FLAG_EPOCH" , "Window flagged as bad (0/1)" , VT_BOOLEAN );

  // EEG per-channel summary
  add_table( "QC" , "CH,EEG" , "Per-channel EEG QC summary" );
  add_var( "QC" , "CH,EEG" , "FLAGGED"      , "Channel flagged (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG" , "N_FLAG_EPOCH" , "Number of bad epochs" , VT_INTEGER );
  add_var( "QC" , "CH,EEG" , "PROP_FLAG"    , "Proportion of bad epochs" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "MAX_FLAG_RUN" , "Longest contiguous bad run (sec)" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "P_FLAT"      , "Proportion of flatline epochs" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "P_CLIP"      , "Proportion of clipped epochs" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "P_AMP"       , "Proportion of extreme-amplitude epochs" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "P_HF"        , "Proportion of high-frequency contamination epochs" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "P_PEAK"      , "Proportion of epochs flagged by spectral peakedness (SPK or KURT)" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "P_HJORTH"    , "Proportion of Hjorth outlier epochs" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "P_LN"        , "Proportion of line-noise epochs (tracked separately; does not affect FLAGGED)" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "MAX_LN_RUN"  , "Longest contiguous line-noise run (sec)" , VT_REAL );
  add_var( "QC" , "CH,EEG" , "LN_FLAG"      , "Channel flagged for excessive line noise (0/1)" , VT_BOOLEAN );

  // EEG per-window output [epoch]
  add_table( "QC" , "CH,EEG,WIN" , "Per-window EEG QC metrics [epoch]" );
  add_var( "QC" , "CH,EEG,WIN" , "SD"        , "Epoch standard deviation (µV)" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "DERIV"     , "Proportion of near-zero sample-to-sample derivatives" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "HF_RATIO"  , "Ratio of HF band power to signal band power" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "LN_RATIO"  , "Ratio of line-noise band power to broadband power" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "SPK"       , "Spectral peakedness: total variation of detrended log-PSD residuals (2-28 Hz)" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "KURT"      , "Spectral kurtosis: excess kurtosis of detrended log-PSD residuals (2-28 Hz)" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "ACT"       , "Hjorth activity on bandpass-filtered signal" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "CPLX"      , "Hjorth complexity on bandpass-filtered signal" , VT_REAL );
  add_var( "QC" , "CH,EEG,WIN" , "FLAT"      , "Flatline flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG,WIN" , "CLIP"      , "Clipping flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG,WIN" , "AMP"       , "Extreme amplitude flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG,WIN" , "HF"        , "High-frequency contamination flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG,WIN" , "LN"        , "Line noise flag (0/1; does not contribute to BAD_EPOCH)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG,WIN" , "PEAK"      , "Spectral peakedness flag: SPK or KURT threshold exceeded (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG,WIN" , "HJORTH"    , "Hjorth outlier flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EEG,WIN" , "FLAG_EPOCH" , "Epoch flagged as bad (0/1); excludes LN" , VT_BOOLEAN );

  // EMG per-channel summary
  add_table( "QC" , "CH,EMG" , "Per-channel EMG QC summary" );
  add_var( "QC" , "CH,EMG" , "FLAGGED"      , "Channel flagged (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EMG" , "N_FLAG_EPOCH" , "Number of bad epochs" , VT_INTEGER );
  add_var( "QC" , "CH,EMG" , "PROP_FLAG"    , "Proportion of bad epochs" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "MAX_FLAG_RUN" , "Longest contiguous bad run (sec)" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "P_FLAT"      , "Proportion of flatline epochs" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "P_CLIP"      , "Proportion of clipped epochs" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "P_HI_RMS"   , "Proportion of high broadband RMS epochs" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "P_IMP"       , "Proportion of impulse-artifact epochs" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "P_LN"        , "Proportion of line-noise epochs (tracked separately; does not affect FLAGGED)" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "MAX_LN_RUN"  , "Longest contiguous line-noise run (sec)" , VT_REAL );
  add_var( "QC" , "CH,EMG" , "LN_FLAG"      , "Channel flagged for excessive line noise (0/1)" , VT_BOOLEAN );

  // EMG per-window output [epoch]
  add_table( "QC" , "CH,EMG,WIN" , "Per-window EMG QC metrics [epoch]" );
  add_var( "QC" , "CH,EMG,WIN" , "SD"        , "Epoch standard deviation (µV)" , VT_REAL );
  add_var( "QC" , "CH,EMG,WIN" , "DERIV"     , "Proportion of near-zero sample-to-sample derivatives" , VT_REAL );
  add_var( "QC" , "CH,EMG,WIN" , "RMS"       , "Epoch broadband RMS (µV)" , VT_REAL );
  add_var( "QC" , "CH,EMG,WIN" , "LN_RATIO"  , "Ratio of line-noise band power to broadband power" , VT_REAL );
  add_var( "QC" , "CH,EMG,WIN" , "FLAT"      , "Flatline flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EMG,WIN" , "CLIP"      , "Clipping flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EMG,WIN" , "HI_RMS"    , "High broadband RMS flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EMG,WIN" , "HI_LN"     , "Line noise flag (0/1; does not contribute to BAD_EPOCH)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EMG,WIN" , "IMP"       , "Impulse artifact flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EMG,WIN" , "FLAG_EPOCH" , "Epoch flagged as bad (0/1); excludes line noise" , VT_BOOLEAN );

  // ECG per-channel summary
  add_table( "QC" , "CH,ECG" , "Per-channel ECG QC summary" );
  add_var( "QC" , "CH,ECG" , "N_PEAKS"     , "Total R-peaks detected in the full signal" , VT_INTEGER );
  add_var( "QC" , "CH,ECG" , "FLAGGED"      , "Channel flagged (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,ECG" , "N_FLAG_EPOCH" , "Number of bad epochs" , VT_INTEGER );
  add_var( "QC" , "CH,ECG" , "PROP_FLAG"    , "Proportion of bad epochs" , VT_REAL );
  add_var( "QC" , "CH,ECG" , "MAX_FLAG_RUN" , "Longest contiguous bad run (sec)" , VT_REAL );
  add_var( "QC" , "CH,ECG" , "P_FLAT"      , "Proportion of flatline epochs" , VT_REAL );
  add_var( "QC" , "CH,ECG" , "P_CLIP"      , "Proportion of clipped epochs" , VT_REAL );
  add_var( "QC" , "CH,ECG" , "P_RR"        , "Proportion of epochs with RR/HR implausibility or insufficient beats" , VT_REAL );
  add_var( "QC" , "CH,ECG" , "P_LN"        , "Proportion of line-noise epochs (tracked separately; does not affect FLAGGED)" , VT_REAL );
  add_var( "QC" , "CH,ECG" , "MAX_LN_RUN"  , "Longest contiguous line-noise run (sec)" , VT_REAL );
  add_var( "QC" , "CH,ECG" , "LN_FLAG"      , "Channel flagged for excessive line noise (0/1)" , VT_BOOLEAN );

  // ECG per-window output [epoch]
  add_table( "QC" , "CH,ECG,WIN" , "Per-window ECG QC metrics [epoch]" );
  add_var( "QC" , "CH,ECG,WIN" , "NP"        , "Number of R-peaks in this epoch (from whole-signal detection)" , VT_INTEGER );
  add_var( "QC" , "CH,ECG,WIN" , "HR"        , "Mean heart rate estimated from clean (in-range) RR intervals (bpm)" , VT_REAL );
  add_var( "QC" , "CH,ECG,WIN" , "RR"        , "Mean RR interval across all beats in epoch (ms)" , VT_REAL );
  add_var( "QC" , "CH,ECG,WIN" , "P_RR"      , "Proportion of RR intervals outside plausible range [ecg-rr-min, ecg-rr-max]" , VT_REAL );
  add_var( "QC" , "CH,ECG,WIN" , "FLAT"      , "Flatline flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,ECG,WIN" , "CLIP"      , "Clipping flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,ECG,WIN" , "RR_FLAG"    , "RR/HR implausibility or insufficient beat count flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,ECG,WIN" , "LN"        , "Line noise flag (0/1; does not contribute to BAD_EPOCH)" , VT_BOOLEAN );
  add_var( "QC" , "CH,ECG,WIN" , "FLAG_EPOCH" , "Epoch flagged as bad (0/1); excludes line noise" , VT_BOOLEAN );

  // EOG per-channel summary
  add_table( "QC" , "CH,EOG" , "Per-channel EOG QC summary" );
  add_var( "QC" , "CH,EOG" , "FLAGGED"      , "Channel flagged (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EOG" , "N_FLAG_EPOCH" , "Number of bad epochs" , VT_INTEGER );
  add_var( "QC" , "CH,EOG" , "PROP_FLAG"    , "Proportion of bad epochs" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "MAX_FLAG_RUN" , "Longest contiguous bad run (sec)" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "P_FLAT"      , "Proportion of flatline epochs" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "P_CLIP"      , "Proportion of clipped epochs" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "P_AMP"       , "Proportion of extreme-amplitude epochs" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "P_HF"        , "Proportion of high-frequency contamination epochs" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "P_HJORTH"    , "Proportion of Hjorth outlier epochs" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "P_LN"        , "Proportion of line-noise epochs (tracked separately; does not affect FLAGGED)" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "MAX_LN_RUN"  , "Longest contiguous line-noise run (sec)" , VT_REAL );
  add_var( "QC" , "CH,EOG" , "LN_FLAG"      , "Channel flagged for excessive line noise (0/1)" , VT_BOOLEAN );

  // EOG per-window output [epoch]
  add_table( "QC" , "CH,EOG,WIN" , "Per-window EOG QC metrics [epoch]" );
  add_var( "QC" , "CH,EOG,WIN" , "SD"        , "Epoch standard deviation (µV)" , VT_REAL );
  add_var( "QC" , "CH,EOG,WIN" , "DERIV"     , "Proportion of near-zero sample-to-sample derivatives" , VT_REAL );
  add_var( "QC" , "CH,EOG,WIN" , "HF_RATIO"  , "Ratio of HF band power to signal band power" , VT_REAL );
  add_var( "QC" , "CH,EOG,WIN" , "LN_RATIO"  , "Ratio of line-noise band power to broadband power" , VT_REAL );
  add_var( "QC" , "CH,EOG,WIN" , "ACT"       , "Hjorth activity on bandpass-filtered signal" , VT_REAL );
  add_var( "QC" , "CH,EOG,WIN" , "CPLX"      , "Hjorth complexity on bandpass-filtered signal" , VT_REAL );
  add_var( "QC" , "CH,EOG,WIN" , "FLAT"      , "Flatline flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EOG,WIN" , "CLIP"      , "Clipping flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EOG,WIN" , "AMP"       , "Extreme amplitude flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EOG,WIN" , "HF"        , "High-frequency contamination flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EOG,WIN" , "LN"        , "Line noise flag (0/1; does not contribute to BAD_EPOCH)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EOG,WIN" , "HJORTH"    , "Hjorth outlier flag (0/1)" , VT_BOOLEAN );
  add_var( "QC" , "CH,EOG,WIN" , "FLAG_EPOCH" , "Epoch flagged as bad (0/1); excludes line noise" , VT_BOOLEAN );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // HYPNOGRAMS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // STAGE
  //

  add_cmd( "hypno" , "STAGE" , "Output sleep stages per epoch" );
  add_url( "STAGE" , "hypnograms/#stage" );
  add_verb( "STAGE" ,
            "Resolve sleep staging annotations and emit a simple per-epoch stage table.\n"
            "STAGE is the lightweight hypnogram view: it can derive stages from loaded "
            "annotations or from an external file, optionally force regeneration, and either "
            "print epoch rows or write a simple .eannot-style stage series." );
  add_param( "STAGE" , "file" , "stages.txt" , "Read stage labels from an external file instead of annotations" );
  add_param( "STAGE" , "N1" , "NREM1" , "Annotation label used for N1 sleep" );
  add_param( "STAGE" , "N2" , "NREM2" , "Annotation label used for N2 sleep" );
  add_param( "STAGE" , "N3" , "NREM3" , "Annotation label used for N3 sleep" );
  add_param( "STAGE" , "N4" , "NREM4" , "Annotation label used for N4 sleep" );
  add_param( "STAGE" , "R" , "REM" , "Annotation label used for REM sleep" );
  add_param( "STAGE" , "W" , "W" ,  "Annotation label used for wake" );
  add_param( "STAGE" , "L" , "LIGHTS_ON" ,  "Annotation label used for lights-on / lights markers" );
  add_param( "STAGE" , "?" , "-9" , "Annotation label used for unknown or other epochs" );
  add_param( "STAGE" , "force" , "" , "Rebuild sleep staging annotations even if they already exist" );
  add_param( "STAGE" , "eannot" , "stages.eannot" , "Write stages to a Luna .eannot-style file" );
  add_param( "STAGE" , "min" , "" , "Minimal stage output to stdout in .eannot style" );

  add_table( "STAGE" , "E" , "Stage annotations per-epoch" );
  add_var( "STAGE" , "E" , "CLOCK_TIME" , "Clock time (hh:mm:ss)" , VT_TEXT );
  add_var( "STAGE" , "E" , "MINS" , "Elapsed time from start of EDF (minutes)" , VT_REAL );
  add_var( "STAGE" , "E" , "START_SEC" , "Start time (seconds since start of EDF)" , VT_REAL );
  add_var( "STAGE" , "E" , "STAGE" , "Sleep stage (text value)" , VT_TEXT );
  add_var( "STAGE" , "E" , "OSTAGE" , "Original stage label (before modifications)" , VT_TEXT );
  add_var( "STAGE" , "E" , "STAGE_N" , "Numeric encoding of sleep stage" , VT_INTEGER );

  //
  // HYPNO
  //

  add_cmd( "hypno" , "HYPNO" , "Sleep macro-architecture summaries" );
  add_url( "HYPNO" , "hypnograms/#hypno" );
  add_verb( "HYPNO" ,
            "Construct a full hypnogram summary from epoch-level sleep stages.\n"
            "HYPNO reports whole-night macro-architecture metrics such as total sleep, sleep "
            "latency, REM latency, wake after sleep onset, sleep efficiency, cycle counts, and "
            "timing landmarks such as lights off, sleep onset, midpoint, final wake, and "
            "lights on. It also provides stage-level summaries, optional epoch-level state "
            "annotations, NREM-cycle summaries, bout tables, and transition matrices when those "
            "views are requested." );

  add_param( "HYPNO" , "file" , "stages.txt" , "Optionally, read stages from file" );
  add_param( "HYPNO" , "N1" , "NREM1"  , "Annotation label used for N1 sleep" );
  add_param( "HYPNO" , "N2" , "NREM2" , "Annotation label used for N2 sleep" );
  add_param( "HYPNO" , "N3" , "NREM3" , "Annotation label used for N3 sleep" );
  add_param( "HYPNO" , "N4" , "NREM4" , "Annotation label used for N4 sleep" );
  add_param( "HYPNO" , "R" , "REM" , "Annotation label used for REM sleep" );
  add_param( "HYPNO" , "W" , "W" , "Annotation label used for wake" );
  add_param( "HYPNO" , "L" , "LIGHTS_ON" , "Annotation label used for lights markers" );
  add_param( "HYPNO" , "?" , "-9" , "Annotation label used for unknown/other" );
  add_param( "HYPNO" , "force" , "" , "Rebuild sleep staging annotations even if they already exist" );
  add_param( "HYPNO" , "epoch" , "" , "Emit epoch-level hypnogram outputs" );
  add_param( "HYPNO" , "verbose" , "T" , "Control cycle and transition outputs (default T)" );
  add_param( "HYPNO" , "trans3" , "T" , "Emit NR/R/W PRE/POST transition strata (default T)" );
  add_param( "HYPNO" , "trans5" , "F" , "Emit N1/N2/N3/R/W PRE/POST transition strata (default F)" );
  add_param( "HYPNO" , "annot" , "hyp_" , "Add hypnogram-derived annotations with this optional prefix" );
  add_param( "HYPNO" , "annot-cycles" , "hyp_" , "Legacy alias for annot" );
  add_param( "HYPNO" , "pc-out" , "" , "Write one HYPNO-PC feature line per individual" );
  add_param( "HYPNO" , "pc-proj" , "" , "Project a saved HYPNO-PC model" );


  add_table( "HYPNO" , "" , "Individual-level output" );
  add_var( "HYPNO" , "" , "TRT" , "Total recording time (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "TIB" , "Time in bed (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "TGT" , "Total gap time in discontinuous recordings (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "TST" , "Total sleep time (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "TST_PER" , "Persistent total sleep time (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "TWT" , "Total wake time (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "WASO" , "Wake after sleep onset (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "FWT" , "Final wake time before lights on (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "LOT" , "Lights-on stage duration (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "LOST" , "Minutes of sleep relabeled as lights-on" , VT_REAL );
  add_var( "HYPNO" , "" , "SPT" , "Sleep period time excluding final wake (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "SPT_PER" , "Persistent sleep period time (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "PRE" , "Pre-sleep wake duration before first sleep epoch (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "POST" , "Post-sleep wake duration after final wake (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "OTHR" , "Unknown or other stage duration (minutes)" , VT_REAL );
  add_var( "HYPNO" , "" , "CONF" , "Number of epochs with conflicting stage assignments" , VT_INTEGER );
  add_var( "HYPNO" , "" , "SHORT" , "Indicator that the sleep period was constrained as too short" , VT_BOOLEAN );
  add_var( "HYPNO" , "" , "FIXED_SLEEP" , "Epochs fixed while enforcing persistent sleep rules" , VT_INTEGER );
  add_var( "HYPNO" , "" , "FIXED_WAKE" , "Epochs fixed due to excessive WASO" , VT_INTEGER );
  add_var( "HYPNO" , "" , "FIXED_LIGHTS" , "Epochs fixed due to lights-on handling" , VT_INTEGER );
  add_var( "HYPNO" , "" , "SINS" , "Indicator that the study starts in sleep" , VT_BOOLEAN );
  add_var( "HYPNO" , "" , "EINS" , "Indicator that the study ends in sleep" , VT_BOOLEAN );

  add_var( "HYPNO" , "" , "T0_START" , "Recording start, hrs since prior midnight " , VT_REAL );
  add_var( "HYPNO" , "" , "T1_LIGHTS_OFF" , "Lights off, hrs since prior midnight" , VT_REAL );
  add_var( "HYPNO" , "" , "T2_SLEEP_ONSET" , "Sleep onset, hrs since prior midnight" , VT_REAL );
  add_var( "HYPNO" , "" , "T3_SLEEP_MIDPOINT" , "Sleep midpoint, hrs since prior midnight" , VT_REAL );
  add_var( "HYPNO" , "" , "T4_FINAL_WAKE" , "Final wake, hrs since prior midnight" , VT_REAL );
  add_var( "HYPNO" , "" , "T5_LIGHTS_ON" , "Lights on, hrs since prior midnight" , VT_REAL );
  add_var( "HYPNO" , "" , "T6_STOP" , "Study stop, hrs since prior midnight" , VT_REAL );

  add_var( "HYPNO" , "" , "E0_START" , "Recording start, elapsed time" , VT_REAL );
  add_var( "HYPNO" , "" , "E1_LIGHTS_OFF" , "Lights off, elapsed time" , VT_REAL );
  add_var( "HYPNO" , "" , "E2_SLEEP_ONSET" , "Sleep onset, elapsed time" , VT_REAL );  // TYPE? emitted as string via Helper::dbl2str(x,3)
  add_var( "HYPNO" , "" , "E3_SLEEP_MIDPOINT" , "Sleep midpoint, elapsed time" , VT_REAL );  // TYPE? emitted as string via Helper::dbl2str(x,3)
  add_var( "HYPNO" , "" , "E4_FINAL_WAKE" , "Final wake, elapsed time" , VT_REAL );  // TYPE? emitted as string via Helper::dbl2str(x,3)
  add_var( "HYPNO" , "" , "E5_LIGHTS_ON" , "Lights on, elapsed time" , VT_REAL );  // TYPE? emitted as string via Helper::dbl2str(x,3)
  add_var( "HYPNO" , "" , "E6_STOP" , "Study stop, elapsed time" , VT_REAL );  // TYPE? emitted as string via Helper::dbl2str(x,3)


  add_var( "HYPNO" , "" , "HMS0_START" , "Recording start, clock time" , VT_TEXT );
  add_var( "HYPNO" , "" , "HMS1_LIGHTS_OFF" , "Lights off, clock time" , VT_TEXT );
  add_var( "HYPNO" , "" , "HMS2_SLEEP_ONSET" , "Sleep onset, clock time" , VT_TEXT );
  add_var( "HYPNO" , "" , "HMS3_SLEEP_MIDPOINT" , "Sleep midpoint, clock time" , VT_TEXT );
  add_var( "HYPNO" , "" , "HMS4_FINAL_WAKE" , "Final wake, clock time" , VT_TEXT );
  add_var( "HYPNO" , "" , "HMS5_LIGHTS_ON" , "Lights on, clock time" , VT_TEXT );
  add_var( "HYPNO" , "" , "HMS6_STOP" , "Study stop, clock time" , VT_TEXT );
  
  
  add_var( "HYPNO" , "" , "SE" , "Sleep efficiency" , VT_REAL );
  add_var( "HYPNO" , "" , "SME" , "Sleep efficiency (alternate defn.)" , VT_REAL );
  add_var( "HYPNO" , "" , "SOL" , "Sleep latency (minutes from lights off)" , VT_REAL );
  add_var( "HYPNO" , "" , "SOL_PER" , "Persistent sleep latency (mins from lights off)" , VT_REAL );
  add_var( "HYPNO" , "" , "REM_LAT" , "REM latency (minutes from onset of sleep)" , VT_REAL );
  add_var( "HYPNO" , "" , "REM_LAT2" , "REM latency (excluding wake)" , VT_REAL );
  add_var( "HYPNO" , "" , "NREMC" , "Number of sleep cycles" , VT_INTEGER );
  add_var( "HYPNO" , "" , "NREMC_MINS" , "Mean duration of each sleep cycle" , VT_REAL );

  add_var( "HYPNO" , "" , "SFI"  , "Sleep Fragmentation Index: transitions to W per minute TST" , VT_REAL );
  add_var( "HYPNO" , "" , "SFI1" , "Sleep Fragmentation Index (N1-inclusive): transitions to W or N1 per minute TST" , VT_REAL );
  add_var( "HYPNO" , "" , "HYPC_COMPATIBLE" , "HYPNO-PC model compatibility" , VT_BOOLEAN );
  add_var( "HYPNO" , "" , "HYPC_N_MISSING" , "Missing HYPNO-PC features" , VT_INTEGER );
  add_var( "HYPNO" , "" , "TI_S" , "Sleep Transition Index" , VT_REAL );
  add_var( "HYPNO" , "" , "TI_S3" , "Sleep Transition Index, 3-stage classification" , VT_REAL );
  add_var( "HYPNO" , "" , "TI_RNR" , "Sleep Transition Index: REM-NREM only" , VT_REAL );
  add_var( "HYPNO" , "" , "RUNS" , "Lempel-Ziv style run complexity metric on 5-stage scoring" , VT_REAL );
  add_var( "HYPNO" , "" , "RUNS3" , "Lempel-Ziv style run complexity metric on 3-stage scoring" , VT_REAL );
  add_var( "HYPNO" , "" , "LZW" , "Normalized LZW complexity on 5-stage scoring" , VT_REAL );
  add_var( "HYPNO" , "" , "LZW3" , "Normalized LZW complexity on 3-stage scoring" , VT_REAL );
  
  add_table( "HYPNO" , "SS" , "Stage-stratified output" );
  add_var( "HYPNO" , "SS" , "MINS" , "Stage duration (mins)" , VT_REAL );
  add_var( "HYPNO" , "SS" , "PCT" , "Stage duration (% of TST)" , VT_REAL );
  add_var( "HYPNO" , "SS" , "DENS" , "Stage duration as a proportion of sleep period time" , VT_REAL );
  add_var( "HYPNO" , "SS" , "BOUT_N" , "Number of bouts" , VT_INTEGER );
  add_var( "HYPNO" , "SS" , "BOUT_MX" , "Maximum bout duration (minutes)" , VT_REAL );
  add_var( "HYPNO" , "SS" , "BOUT_MN" , "Mean bout duration" , VT_REAL );
  add_var( "HYPNO" , "SS" , "BOUT_MD" , "Median bout duration" , VT_REAL );
  add_var( "HYPNO" , "SS" , "BOUT_05" , "Stage duration in bouts at least 5 minutes long" , VT_REAL );
  add_var( "HYPNO" , "SS" , "BOUT_10" , "Stage duration (only bouts 10+ mins)" , VT_REAL );
  add_var( "HYPNO" , "SS" , "TA" , "Median epoch timing (vs all from sleep onset-offset)" , VT_REAL);
  add_var( "HYPNO" , "SS" , "TS" , "Median epoch timing (vs elapsed sleep from sleep onset-offset)" , VT_REAL);
  

  add_table( "HYPNO" , "C" , "NREM cycle-level output" );
  add_var( "HYPNO" , "C" , "NREMC_START" , "First epoch number of this NREM cycle" , VT_INTEGER );
  add_var( "HYPNO" , "C" , "NREMC_MINS" , "Total duration of this cycle (mins)" , VT_REAL );
  add_var( "HYPNO" , "C" , "NREMC_NREM_MINS" , "Duration of NREM in this cycle (mins)" , VT_REAL );
  add_var( "HYPNO" , "C" , "NREMC_REM_MINS" , "Duration of REM in this cycle (mins)" , VT_REAL );
  add_var( "HYPNO" , "C" , "NREMC_OTHER_MINS" , "Minutes of wake and unscored epochs" , VT_REAL );
  add_var( "HYPNO" , "C" , "NREMC_N" , "Total number of epochs in this cycle" , VT_INTEGER );


  add_table( "HYPNO", "N" , "Bouts" ); 
  add_var( "HYPNO" , "N" , "STAGE" , "Stage label for this bout" , VT_TEXT );
  add_var( "HYPNO" , "N" , "FIRST_EPOCH" , "First epoch" , VT_INTEGER );
  add_var( "HYPNO" , "N" , "LAST_EPOCH" , "Last epoch" , VT_INTEGER );
  add_var( "HYPNO" , "N" , "START" , "Start (clocktime)" , VT_TEXT );
  add_var( "HYPNO" , "N" , "STOP" , "Stop (clocktime) [ end of last epoch ]" , VT_TEXT );
  add_var( "HYPNO" , "N" , "MINS" , "Bout duration (minutes)" , VT_REAL );
  

  add_table( "HYPNO" , "E" , "Epoch-level output" );
  add_var( "HYPNO" , "E" , "CLOCK_HOURS" , "Start time of epoch (hours since midnight)" , VT_REAL );  // TYPE? emitted as string via as_numeric_string() - dbl2str or NA if invalid
  add_var( "HYPNO" , "E" , "CLOCK_TIME" , "Start time of epoch (hh:mm:ss)" , VT_TEXT );
  add_var( "HYPNO" , "E" , "MINS" , "Elapsed minutes" , VT_REAL );
  add_var( "HYPNO" , "E" , "AFTER_GAP" , "Indicator that this epoch immediately follows a discontinuity gap" , VT_BOOLEAN );
  add_var( "HYPNO" , "E" , "START_SEC" , "Start time (seconds since start of EDF)" , VT_REAL );
  add_var( "HYPNO" , "E" , "STAGE" , "Text description of sleep stage" , VT_TEXT );
  add_var( "HYPNO" , "E" , "OSTAGE" , "Original stage label (pre any modifications)" , VT_TEXT );
  add_var( "HYPNO" , "E" , "STAGE_N" , "Numeric encoding of sleep stage" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "CONFLICT" , "Stages overlapping this epoch, if more than one (e.g. N1,N2); such epochs are set to unknown" , VT_TEXT );
  add_var( "HYPNO" , "E" , "PERSISTENT_SLEEP" , "Flag to indicate persistent sleep" , VT_BOOLEAN );
  add_var( "HYPNO" , "E" , "SPT" , "Indicator that this epoch lies within the sleep period time window" , VT_BOOLEAN );
  add_var( "HYPNO" , "E" , "PRE" , "Indicator that this epoch is before sleep onset" , VT_BOOLEAN );
  add_var( "HYPNO" , "E" , "POST" , "Indicator that this epoch is after final wake" , VT_BOOLEAN );
  add_var( "HYPNO" , "E" , "WASO" , "Flag to indicate wake after sleep onset" , VT_BOOLEAN );
  add_var( "HYPNO" , "E" , "E_N1" , "Cumulative elapsed N1 sleep (minutes)" , VT_REAL );
  add_var( "HYPNO" , "E" , "E_N2" , "Cumulative elapsed N2 sleep (minutes)" , VT_REAL );
  add_var( "HYPNO" , "E" , "E_N3" , "Cumulative elapsed N3 sleep (minutes)" , VT_REAL );
  add_var( "HYPNO" , "E" , "E_REM" , "Cumulative elapsed REM (minutes)" , VT_REAL );
  add_var( "HYPNO" , "E" , "E_SLEEP" , "Cumulative elapsed sleep (minutes)" , VT_REAL );
  add_var( "HYPNO" , "E" , "E_WAKE" , "Cumulative elapsed wake (minutes)" , VT_REAL );
  add_var( "HYPNO" , "E" , "E_WASO" , "Cumulative elapsed WASO (minutes)" , VT_REAL );
  add_var( "HYPNO" , "E" , "PCT_E_N1" , "Cumulative elapsed N1 as proportion of total N1 sleep" , VT_REAL );
  add_var( "HYPNO" , "E" , "PCT_E_N2" , "Cumulative elapsed N2 as proportion of total N2 sleep" , VT_REAL );
  add_var( "HYPNO" , "E" , "PCT_E_N3" , "Cumulative elapsed N3 as proportion of total N3 sleep" , VT_REAL );
  add_var( "HYPNO" , "E" , "PCT_E_REM" , "Cumulative elapsed REM as proportion of total REM sleep" , VT_REAL );
  add_var( "HYPNO" , "E" , "PCT_E_SLEEP" , "Cumulative elapsed sleep as proportion of total sleep" , VT_REAL );
  add_var( "HYPNO" , "E" , "FLANKING" , "Minimum number of similarly staged epochs forward or backward" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "FLANKING_ALL" , "Total number of similarly staged epochs in this contiguous run" , VT_INTEGER );

  add_var( "HYPNO" , "E" , "N2_WGT" , "Score to indicate ascending versus descending N2 sleep" , VT_REAL );
  add_var( "HYPNO" , "E" , "NEAREST_WAKE" , "Number of epochs (forward or backwards) since nearest wake epoch" , VT_INTEGER );


  add_var( "HYPNO" , "E" , "CYCLE" , "Cycle number, if this epoch is in a sleep cycle" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "CYCLE_POS_ABS" , "Absolute position of this epoch in the current NREM cycle (mins)" , VT_REAL );
  add_var( "HYPNO" , "E" , "CYCLE_POS_REL" , "Relative position of this epoch in the current NREM cycle (0-1)" , VT_REAL );
  add_var( "HYPNO" , "E" , "PERIOD" , "Cycle period: NREMP or REMP, or missing if not in a cycle" , VT_TEXT );

  add_var( "HYPNO" , "E" , "TR_NR2R" , "Number of epochs from this NREM epoch to a REM transition" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TOT_NR2R" , "Total number of contiguous NREM epochs followed by REM" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TR_NR2W" , "Number of epochs from this NREM epoch to a wake transition" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TOT_NR2W" , "Total number of contiguous NREM epochs followed by wake" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TR_R2W" , "Number of epochs from this REM epoch to a wake transition" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TOT_R2W" , "Total number of contiguous REM epochs followed by wake" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TR_R2NR" , "Number of epochs from this REM epoch to a NREM transition" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TOT_R2NR" , "Total number of contiguous REM epochs followed by NREM" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TR_W2R" , "Number of epochs from this wake epoch to a REM transition" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TOT_W2R" , "Total number of contiguous wake epochs followed by REM" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TR_W2NR" , "Number of epochs from this wake epoch to a NREM transition" , VT_INTEGER );
  add_var( "HYPNO" , "E" , "TOT_W2NR" , "Total number of contiguous wake epochs followed by NREM" , VT_INTEGER );

  
  add_table( "HYPNO" , "PRE,POST" , "Stage transitions" );
  add_var( "HYPNO", "PRE,POST" , "N" , "Number of transitions" , VT_INTEGER );
  add_var( "HYPNO", "PRE,POST" , "N_PRE" , "Total transitions with this PRE stage" , VT_INTEGER );
  add_var( "HYPNO", "PRE,POST" , "N_POST" , "Total transitions with this POST stage" , VT_INTEGER );
  add_var( "HYPNO", "PRE,POST" , "P" , "Overall proportion of transitions in this cell" , VT_REAL );
  add_var( "HYPNO" , "PRE,POST" , "P_POST_COND_PRE" , "P( S+1 | S )" , VT_REAL );
  add_var( "HYPNO" , "PRE,POST" , "P_PRE_COND_POST" , "P( S | S+1 )" , VT_REAL );

  add_table( "HYPNO" , "TRANS5,PRE,POST" , "Five-state stage transitions" );
  add_var( "HYPNO", "TRANS5,PRE,POST" , "N" , "Number of transitions" , VT_INTEGER );
  add_var( "HYPNO", "TRANS5,PRE,POST" , "N_PRE" , "Total transitions with this PRE stage" , VT_INTEGER );
  add_var( "HYPNO", "TRANS5,PRE,POST" , "N_POST" , "Total transitions with this POST stage" , VT_INTEGER );
  add_var( "HYPNO", "TRANS5,PRE,POST" , "P" , "Overall proportion of transitions in this cell" , VT_REAL );
  add_var( "HYPNO" , "TRANS5,PRE,POST" , "P_POST_COND_PRE" , "P( S+1 | S )" , VT_REAL );
  add_var( "HYPNO" , "TRANS5,PRE,POST" , "P_PRE_COND_POST" , "P( S | S+1 )" , VT_REAL );

  //
  // EPDYN
  //

  add_cmd( "hypno" , "EPDYN" , "Summarize epoch-level outputs by NREM cycles" );
  add_url( "EPDYN" , "dynamics/#epdyn" );
  add_verb( "EPDYN" ,
            "Run the generic quantile-dynamics analysis on epoch-level variables, usually to "
            "summarize how a measure changes across sleep cycles or normalized sleep time.\n"
            "EPDYN reads one or more epoch-level tabular outputs, groups rows by epoch and any "
            "requested factors, and then derives quantile-profile summaries across the night." );
  add_param( "EPDYN" , "inputs" , "psd1.db" , "One or more input epoch-level tables" );
  add_param( "EPDYN" , "vars" , "PSD" , "Variables to include from the input files" );
  add_param( "EPDYN" , "facs" , "CH,B" , "Factor columns that define separate dynamics profiles" );
  add_param( "EPDYN" , "no-id" , "T" , "Ignore the ID column when matching rows to the current EDF" );

  //
  // EVTDYN
  //

  add_cmd( "trans" , "EVTDYN" , "Summarize event timing and event-level properties" );
  add_verb( "EVTDYN" ,
	    "Run event-level dynamics summaries for one or more annotation classes. "
	    "EVTDYN summarizes event density, overnight timing, recurrence, clustered "
	    "and train-like expression, and optional numeric annotation properties. "
	    "Background defaults to all masked (unmasked) epochs; use bg= to restrict "
	    "to specific annotation intervals, or bg-none=T to ignore the mask entirely. "
	    "If HYPNO has been run, stage-stratified metrics (N2/N3, ASC/DSC, cycles) "
	    "are added when hypno=T (default); these are independent of the background." );
  add_param( "EVTDYN" , "annot" , "SP" , "Annotation class or classes containing events" );
  add_param( "EVTDYN" , "vars" , "AMP,FFT,DUR" , "Numeric annotation properties to summarize" );
  add_param( "EVTDYN" , "bg" , "N2,N3" , "Restrict background to these annotation intervals (intersected with mask)" );
  add_param( "EVTDYN" , "bg-none" , "T" , "Use all epochs as background, ignoring any mask" );
  add_param( "EVTDYN" , "hypno" , "F" , "Disable stage-stratified metrics (N2/N3, ASC/DSC, cycles); does not affect background" );
  add_param( "EVTDYN" , "anchor" , "MID" , "Event anchor for timing metrics: MID (default), START, or STOP" );
  add_param( "EVTDYN" , "corr" , "AMP,FFT" , "Compute pairwise correlations within this set of vars" );
  add_param( "EVTDYN" , "corr1" , "AMP" , "Left-side vars for cross-set pairwise correlations (paired with corr2)" );
  add_param( "EVTDYN" , "corr2" , "FFT,DUR" , "Right-side vars for cross-set pairwise correlations (paired with corr1)" );
  add_param( "EVTDYN" , "verbose" , "" , "Emit extra per-variable diagnostic output to the log" );
  add_param( "EVTDYN" , "winsor" , "0.01" , "Winsorize event-level properties before property summaries" );
  add_param( "EVTDYN" , "z" , "" , "Z-score event-level properties before property summaries" );
  add_param( "EVTDYN" , "log" , "" , "Log-transform event-level properties before property summaries" );
  add_param( "EVTDYN" , "rank" , "" , "Rank-transform event-level properties before property summaries" );
  add_param( "EVTDYN" , "cluster" , "10" , "Maximum lag in seconds for clustered-event summaries" );
  add_param( "EVTDYN" , "train-gap" , "10" , "Maximum within-train gap in seconds" );
  add_param( "EVTDYN" , "train-min" , "3" , "Minimum number of events in a train" );
  add_param( "EVTDYN" , "refractory" , "0,3" , "Lag window in seconds for refractory-window log2 observed/expected ratio" );
  add_param( "EVTDYN" , "excitatory" , "4,9" , "Lag window in seconds for excitatory-window log2 observed/expected ratio" );
  add_param( "EVTDYN" , "lag-min" , "1" , "Lower bound in seconds for lag histogram window (default 1s; defines bin range and OE denominator)" );
  add_param( "EVTDYN" , "lag-max" , "60" , "Upper bound in seconds for lag histogram window" );
  add_param( "EVTDYN" , "lag-log" , "20" , "Number of log-spaced bins over [lag-min, lag-max] (default 20; set 0 to use lag-lin instead)" );
  add_param( "EVTDYN" , "lag-lin" , "59" , "Number of linear bins over [lag-min, lag-max]; used only if lag-log=0 (default: lag-max - lag-min)" );
  add_param( "EVTDYN" , "lag-hist" , "F" , "Set F to suppress per-bin lag histogram output (LAG stratum; on by default)" );
  add_param( "EVTDYN" , "min-n" , "5" , "Minimum number of events required to compute any metrics (default 5)" );
  add_param( "EVTDYN" , "min-seg-n" , "3" , "Minimum events per subgroup for group-comparison metrics (default 3)" );
  add_param( "EVTDYN" , "min-bg-min" , "1" , "Minimum background duration in minutes required to compute metrics (default 1)" );
  add_param( "EVTDYN" , "min-seg-bg-min" , "5" , "Minimum background per subgroup in minutes for density-ratio metrics (default 5)" );
  add_table( "EVTDYN" , "DYN,ANNOT,CH" , "Event-level dynamics summaries" );
  add_table( "EVTDYN" , "DYN,ANNOT,CH,LAG" , "Per-bin consecutive-pair lag histogram" );
  add_table( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "Event-level property dynamics summaries" );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "N" , "Number of events in eligible background" , VT_INTEGER );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "MINS" , "Eligible background duration in minutes" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "DENS" , "Event density per minute of eligible background" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "TB" , "Median event timing within eligible background (0=start, 1=end)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "TA" , "Median event timing versus all elapsed sleep-period time" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "TS" , "Median event timing versus elapsed sleep time" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "EARLY_LATE_LR" , "Log2 ratio of early- versus late-night event counts" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "ISI_MD" , "Median within-background inter-event interval in seconds" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "REFR_OBS_EXP" , "Log2 observed/expected ratio in refractory window" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "EXCIT_OBS_EXP" , "Log2 observed/expected ratio in excitatory window" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "LAG_PEAK_T" , "Lag at peak bin of consecutive-pair lag histogram in seconds" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "LAG_PEAK_H" , "Log2 height of lag histogram peak versus flat-baseline expectation" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,LAG" , "LAG_N" , "Number of consecutive pairs in this lag bin" , VT_INTEGER );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,LAG" , "LAG_OE" , "Log2 observed/expected count in this lag bin versus flat baseline" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "CLST_FRAC" , "Proportion of events near another event (clustered)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "TRAIN_FRAC" , "Proportion of events occurring within a train" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "TRAIN_LEN_MN" , "Mean number of events per train" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "TRAIN_DENS" , "Event-train density per minute of eligible background" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "CYCLE_SLOPE" , "Linear slope of event density across NREM cycles" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "WCYC_TB" , "Median within-cycle relative position of events (0=cycle start, 1=cycle end; background-restricted)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "WCYC_EARLY_LATE_LR" , "Log2 ratio of early- versus late-half-cycle event density (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "N2_N3_LR" , "Log2 ratio of N2 versus N3 event density" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "N2_ASC_DSC_DIFF" , "Ascending minus descending N2 event-density difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH" , "N2_ASC_DSC_LR" , "Log2 ratio of ascending versus descending N2 event density" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "MEAN" , "Mean event-level property value" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "MEDIAN" , "Median event-level property value" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "SD" , "SD of event-level property values" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "TIME_CORR" , "Correlation between event timing and event-level property" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "TIME_BETA" , "Slope of event-level property regressed on event timing" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "EARLY_LATE_DIFF" , "Early- minus late-night mean property difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "N2_N3_DIFF" , "N2 minus N3 mean property difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "CYCLE_SLOPE" , "Linear slope of mean property across NREM cycles" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "WCYC_CORR" , "Correlation of property with within-cycle relative position (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "WCYC_BETA" , "Slope of property regressed on within-cycle relative position (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "WCYC_EARLY_LATE_DIFF" , "Early- minus late-half-cycle mean property difference (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "CLST_SOL_DIFF" , "Clustered minus solitary mean property difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR" , "N2_ASC_DSC_DIFF" , "Ascending minus descending N2 mean property difference" , VT_REAL );
  add_table( "EVTDYN" , "DYN,ANNOT,CH,VAR1,VAR2" , "Pairwise event-level property correlations (corr / corr1+corr2)" );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR1,VAR2" , "CORR" , "Pearson correlation between two event-level properties (matched by event)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,CH,VAR1,VAR2" , "N" , "Number of events with valid values for both properties" , VT_INTEGER );

  // same tables for annotations not tied to a channel (no CH factor)
  add_table( "EVTDYN" , "DYN,ANNOT" , "Event-level dynamics summaries" );
  add_table( "EVTDYN" , "DYN,ANNOT,LAG" , "Per-bin consecutive-pair lag histogram" );
  add_table( "EVTDYN" , "DYN,ANNOT,VAR" , "Event-level property dynamics summaries" );
  add_var( "EVTDYN" , "DYN,ANNOT" , "N" , "Number of events in eligible background" , VT_INTEGER );
  add_var( "EVTDYN" , "DYN,ANNOT" , "MINS" , "Eligible background duration in minutes" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "DENS" , "Event density per minute of eligible background" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "TB" , "Median event timing within eligible background (0=start, 1=end)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "TA" , "Median event timing versus all elapsed sleep-period time" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "TS" , "Median event timing versus elapsed sleep time" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "EARLY_LATE_LR" , "Log2 ratio of early- versus late-night event counts" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "ISI_MD" , "Median within-background inter-event interval in seconds" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "REFR_OBS_EXP" , "Log2 observed/expected ratio in refractory window" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "EXCIT_OBS_EXP" , "Log2 observed/expected ratio in excitatory window" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "LAG_PEAK_T" , "Lag at peak bin of consecutive-pair lag histogram in seconds" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "LAG_PEAK_H" , "Log2 height of lag histogram peak versus flat-baseline expectation" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,LAG" , "LAG_N" , "Number of consecutive pairs in this lag bin" , VT_INTEGER );
  add_var( "EVTDYN" , "DYN,ANNOT,LAG" , "LAG_OE" , "Log2 observed/expected count in this lag bin versus flat baseline" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "CLST_FRAC" , "Proportion of events near another event (clustered)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "TRAIN_FRAC" , "Proportion of events occurring within a train" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "TRAIN_LEN_MN" , "Mean number of events per train" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "TRAIN_DENS" , "Event-train density per minute of eligible background" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "CYCLE_SLOPE" , "Linear slope of event density across NREM cycles" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "WCYC_TB" , "Median within-cycle relative position of events (0=cycle start, 1=cycle end; background-restricted)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "WCYC_EARLY_LATE_LR" , "Log2 ratio of early- versus late-half-cycle event density (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "N2_N3_LR" , "Log2 ratio of N2 versus N3 event density" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "N2_ASC_DSC_DIFF" , "Ascending minus descending N2 event-density difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT" , "N2_ASC_DSC_LR" , "Log2 ratio of ascending versus descending N2 event density" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "MEAN" , "Mean event-level property value" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "MEDIAN" , "Median event-level property value" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "SD" , "SD of event-level property values" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "TIME_CORR" , "Correlation between event timing and event-level property" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "TIME_BETA" , "Slope of event-level property regressed on event timing" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "EARLY_LATE_DIFF" , "Early- minus late-night mean property difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "N2_N3_DIFF" , "N2 minus N3 mean property difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "CYCLE_SLOPE" , "Linear slope of mean property across NREM cycles" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "WCYC_CORR" , "Correlation of property with within-cycle relative position (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "WCYC_BETA" , "Slope of property regressed on within-cycle relative position (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "WCYC_EARLY_LATE_DIFF" , "Early- minus late-half-cycle mean property difference (pooled across cycles)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "CLST_SOL_DIFF" , "Clustered minus solitary mean property difference" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR" , "N2_ASC_DSC_DIFF" , "Ascending minus descending N2 mean property difference" , VT_REAL );
  add_table( "EVTDYN" , "DYN,ANNOT,VAR1,VAR2" , "Pairwise event-level property correlations (corr / corr1+corr2)" );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR1,VAR2" , "CORR" , "Pearson correlation between two event-level properties (matched by event)" , VT_REAL );
  add_var( "EVTDYN" , "DYN,ANNOT,VAR1,VAR2" , "N" , "Number of events with valid values for both properties" , VT_INTEGER );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // STAGING
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // SOAP
  //

  add_cmd( "stage" , "SOAP" , "Single-observation accuracies and probabilities" );
  add_url( "SOAP" , "suds/#soap" );
  add_verb( "SOAP" ,
            "Fit a single-channel SOAP model against existing staging and report "
            "agreement, posterior probabilities, and stage summaries.\n\n"
            "SOAP builds an epoch-level feature set from the signal, reduces that "
            "feature space to a smaller set of components, and then uses an LDA/QDA "
            "classifier to predict stage probabilities from the observed staging. "
            "It is primarily a within-record evaluation tool: how well can one "
            "signal recover the manual scoring already present in this EDF?" );

  add_param( "SOAP" , "sig" , "C3,C4" , "Run SOAP separately for these signal(s)" );
  add_param( "SOAP" , "model" , "_1" , "SOAP model to load" );
  add_param( "SOAP" , "read-weights" , "weights.txt" , "Read pre-computed model weights" );
  add_param( "SOAP" , "write-weights" , "weights.txt" , "Write model weights for reuse" );
  add_param( "SOAP" , "force-reload" , "" , "Force model reload before fitting" );
  add_param( "SOAP" , "epoch" , "" , "Emit epoch-level posterior output" );
  add_param( "SOAP" , "3-class" , "" , "Pool N1/N2/N3 into a single NREM class" );
  add_param( "SOAP" , "trim" , "10" , "Trim leading/trailing wake before fitting" );
  add_param( "SOAP" , "segment-sec" , "4" , "Welch segment length (seconds)" );
  add_param( "SOAP" , "segment-overlap" , "2" , "Welch segment overlap (seconds)" );
  add_param( "SOAP" , "pc" , "0.01" , "ANOVA p-value threshold for retaining components" );
  add_param( "SOAP" , "all-c" , "" , "Retain all components" );
  add_param( "SOAP" , "within" , "1.5" , "Within/total variance threshold for components" );
  add_param( "SOAP" , "th" , "5,3" , "Trainer epoch outlier thresholds" );
  add_param( "SOAP" , "robust" , "0.1" , "Use robust scaling, optionally with winsorization" );
  add_param( "SOAP" , "self-prob" , "0.9" , "Require this posterior for self-classification" );
  add_param( "SOAP" , "self-kappa" , "0.5" , "Require this self-classification kappa" );
  add_param( "SOAP" , "th-hjorth" , "5" , "Hjorth outlier threshold for target epochs" );
  add_param( "SOAP" , "norm-X" , "T" , "Standardize predictor features" );
  add_param( "SOAP" , "norm-U" , "F" , "Standardize singular vectors" );
  add_param( "SOAP" , "best-guess" , "F" , "Use hard calls rather than weighted posteriors" );
  add_param( "SOAP" , "ignore-prior" , "" , "Ignore existing target-stage priors" );
  add_param( "SOAP" , "flat-priors" , "" , "Use flat priors" );
  add_param( "SOAP" , "fixed-priors" , "0.2,0.2,0.2,0.2,0.2" , "Specify fixed stage priors" );
  add_param( "SOAP" , "feature-matrix" , "" , "Dump the predictor matrix to stdout" );
  add_param( "SOAP" , "dump-features" , "soap.features" , "Write the predictor matrix to a file" );
  add_param( "SOAP" , "dump-stage-assocs" , "soap.assocs" , "Write feature/stage associations" );
  add_param( "SOAP" , "dump-svd" , "soap.svd" , "Write SVD components to a file" );
  add_param( "SOAP" , "trans" , "30" , "Summarize transition-centered posteriors in new epochs" );
  add_param( "SOAP" , "req-left" , "2" , "Required stable epochs before a transition" );
  add_param( "SOAP" , "req-right" , "2" , "Required stable epochs after a transition" );
  add_param( "SOAP" , "left" , "6" , "Epochs to show before each transition" );
  add_param( "SOAP" , "right" , "6" , "Epochs to show after each transition" );
  
  add_table( "SOAP" , "CH" , "Overall accuracies" );
  add_var( "SOAP" , "CH" , "NSS" , "Number of distinct observed stages" , VT_INTEGER );
  add_var( "SOAP" , "CH" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "SOAP" , "CH" , "ACC3" , "Accuracy, 3-class" , VT_REAL );
  add_var( "SOAP" , "CH" , "F1" , "F1 metric" , VT_REAL );
  add_var( "SOAP" , "CH" , "F13" , "F1 metric, 3-class" , VT_REAL );
  add_var( "SOAP" , "CH" , "F1_WGT" , "F1 metric, weighted" , VT_REAL );
  add_var( "SOAP" , "CH" , "K" , "Kappa" , VT_REAL );
  add_var( "SOAP" , "CH" , "K3" , "Kappa, 3-class" , VT_REAL );
  add_var( "SOAP" , "CH" , "MCC" , "Matthews correlation coef" , VT_REAL );
  add_var( "SOAP" , "CH" , "MCC3" , "Matthews correlation coef, 3-class" , VT_REAL );
  add_var( "SOAP" , "CH" , "PREC" , "Precision" , VT_REAL );
  add_var( "SOAP" , "CH" , "PREC3" , "Precision, 3-class" , VT_REAL );  
  add_var( "SOAP" , "CH" , "RECALL" , "Recall" , VT_REAL );
  add_var( "SOAP" , "CH" , "RECALL3" , "Recall, 3-class" , VT_REAL );
  add_var( "SOAP" , "CH" , "RECALL_WGT" , "Recall, weighted" , VT_REAL );
  add_var( "SOAP" , "CH" , "PREC_WGT" , "Precision, weighted" , VT_REAL );
  
  add_table( "SOAP" , "CH,E" , "Epoch-level output" );
  add_var( "SOAP" , "CH,E" , "DISC" , "Discordant epoch" , VT_BOOLEAN );
  add_var( "SOAP" , "CH,E" , "DISC3" , "Discordant epoch, 3-class" , VT_BOOLEAN );
  add_var( "SOAP" , "CH,E" , "INC" , "Epoch included" , VT_BOOLEAN );
  add_var( "SOAP" , "CH,E" , "PP_N1" , "N1 posterior probability" , VT_REAL );
  add_var( "SOAP" , "CH,E" , "PP_N2" , "N2 posterior probability" , VT_REAL );
  add_var( "SOAP" , "CH,E" , "PP_N3" , "N3 posterior probability" , VT_REAL );
  add_var( "SOAP" , "CH,E" , "PP_NR" , "NR posterior probability" , VT_REAL );
  add_var( "SOAP" , "CH,E" , "PP_R" , "REM posterior probability" , VT_REAL );
  add_var( "SOAP" , "CH,E" , "PP_W" , "Wake posterior probability" , VT_REAL );
  add_var( "SOAP" , "CH,E" , "PRED" , "Predicted stage" , VT_TEXT );
  add_var( "SOAP" , "CH,E" , "PRIOR" , "Original stage" , VT_TEXT );
  
  add_table( "SOAP" , "CH,SS" , "Stage-level output" );
  add_var( "SOAP" , "CH,SS" , "DUR_OBS" , "Observed stage duration (for included epochs)" , VT_REAL );
  add_var( "SOAP" , "CH,SS" , "DUR_PRD" , "Predicted stage duration (for included epochs)" , VT_REAL );
  add_var( "SOAP" , "CH,SS" , "F1" , "Stage-specific F1" , VT_REAL );
  add_var( "SOAP" , "CH,SS" , "PREC" , "Stage-specific precision" , VT_REAL );
  add_var( "SOAP" , "CH,SS" , "RECALL" , "Stage-specific recall" , VT_REAL );

  add_table( "SOAP" , "CH,VAR" , "PSC info" );
  add_var( "SOAP" , "CH,VAR" , "INC" , "Component included" , VT_BOOLEAN );
  add_var( "SOAP" , "CH,VAR" , "PV" , "1-way ANOVA p-value for association w/ observed stage" , VT_REAL );
  add_var( "SOAP" , "CH,VAR" , "WMAX" , "Between/within-stage variance ratio (max over stages) [with bw check]" , VT_REAL );

  add_table( "SOAP" , "CH,ETYPE" , "Epoch-type accuracy" );
  add_var( "SOAP" , "CH,ETYPE" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "SOAP" , "CH,ETYPE" , "N" , "Epoch count" , VT_INTEGER );

  add_table( "SOAP" , "CH,ETYPE,SS" , "Stage-specific epoch-type accuracy" );
  add_var( "SOAP" , "CH,ETYPE,SS" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "SOAP" , "CH,ETYPE,SS" , "N" , "Epoch count" , VT_INTEGER );

  add_table( "SOAP" , "CH,NSS,PRED,OBS" , "Confusion matrix" );
  add_table( "SOAP" , "CH,OFFSET,TTYPE" , "Transition-centered summaries [trans]" );
  add_var( "SOAP" , "CH,OFFSET,TTYPE" , "N" , "Number of transitions contributing at this offset" , VT_INTEGER );
  add_table( "SOAP" , "CH,OFFSET,SS,TTYPE" , "Transition-centered posteriors [trans]" );
  add_var( "SOAP" , "CH,OFFSET,SS,TTYPE" , "PP" , "Mean posterior probability for this stage at this offset" , VT_REAL );
  add_var( "SOAP" , "CH,NSS,PRED,OBS" , "N" , "Number" , VT_INTEGER );
  add_var( "SOAP" , "CH,NSS,PRED,OBS" , "P" , "Proportion" , VT_REAL );

  //
  // POPS
  //

  add_cmd( "stage" , "POPS" , "Population-based staging" );
  add_url( "POPS" , "staging/#pops" );
  add_verb( "POPS" ,
            "Run the lower-level POPS staging engine on the current EDF using a "
            "feature specification and model library.\n\n"
            "POPS is the population model. It derives a larger multi-feature "
            "representation from the EDF, applies a pre-specified feature set and "
            "trained LightGBM model, and can optionally layer in elapsed-sleep "
            "priors and SOAP-style post-processing. In addition to stage calls, it "
            "can emit model diagnostics such as confusion tables, feature "
            "definitions, SHAP values, and channel-equivalent summaries." );

  add_param( "POPS" , "train" , "" , "Build POPS training datasets" );
  add_param( "POPS" , "features" , "m1.ftr" , "Feature specification file" );
  add_param( "POPS" , "data" , "pops/lib/^" , "Filename for binary training files" );
  add_param( "POPS" , "model" , "m1.model" , "LGBM model file to write to or read from" );
  add_param( "POPS" , "continue-model" , "m0.model" , "POPS training: existing compatible LGBM model to extend; use the original feature/config setup, and iterations= is the number of added boosting rounds" );
  add_param( "POPS" , "config" , "m1.config" , "LGBM configuration file" );
  add_param( "POPS" , "path" , "." , "Base path for POPS resources" );
  add_param( "POPS" , "lib" , "s2a" , "POPS library root" );
  add_param( "POPS" , "force-reload" , "" , "Force re-reading the POPS specs" );
  add_param( "POPS" , "ignore-obs-staging" , "" , "Ignore existing observed staging" );
  add_param( "POPS" , "ignore-lights" , "F" , "Ignore lights off/on boundaries and treat observed L epochs as wake" );
  add_param( "POPS" , "apply-ranges" , "T" , "Apply library-specific feature ranges" );
  add_param( "POPS" , "apply-priors" , "F" , "Apply elapsed-sleep priors from the library" );
  add_param( "POPS" , "priors-c" , "0.001" , "Intercept term for elapsed-sleep priors" );
  add_param( "POPS" , "priors-rolling" , "T" , "Use rolling elapsed-sleep priors" );
  add_param( "POPS" , "priors-weighted" , "T" , "Use weighted elapsed-sleep prior counts" );
  add_param( "POPS" , "priors-es-min" , "20" , "Elapsed-sleep prior bin width (minutes)" );
  add_param( "POPS" , "priors-es-max" , "380" , "Maximum elapsed-sleep prior time (minutes)" );
  add_param( "POPS" , "priors-nr-min" , "10" , "NREM prior bin width (minutes)" );
  add_param( "POPS" , "priors-nr-max" , "60" , "Maximum NREM prior time (minutes)" );
  add_param( "POPS" , "priors-nr-allow" , "5" , "Allowed non-NREM duration within NREM priors" );
  add_param( "POPS" , "inc-vars" , "SIG_STATS,SPINDLE" , "Restrict POPS predictors to these variables" );
  add_param( "POPS" , "exc-vars" , "ARTIFACT" , "Exclude these predictors" );
  add_param( "POPS" , "soap" , "0.5" , "Enable SOAP-style probability updates" );
  add_param( "POPS" , "soap-nc" , "10" , "Number of components in SOAP updates" );
  add_param( "POPS" , "soap-lwr" , "1" , "Lower SOAP likelihood bound" );
  add_param( "POPS" , "soap-upr" , "100" , "Upper SOAP likelihood bound" );
  add_param( "POPS" , "soap-steps" , "100" , "Number of SOAP likelihood steps" );
  add_param( "POPS" , "soap-grid" , "0.8" , "Run a SOAP confidence grid search" );
  add_param( "POPS" , "verbose" , "" , "Emit feature-definition/QC, channel-equivalence and error-type diagnostics; raw feature matrices still require an explicit output-features option" );
  add_param( "POPS" , "output-features" , "" , "Emit the raw stage-1 epoch-by-feature matrix (E,CODA=0,COL; FTR and X values)" );
  add_param( "POPS" , "coda-output-features" , "" , "Emit the raw CODA epoch-by-feature matrix (E,CODA=1,COL; FTR and X values)" );
  add_param( "POPS" , "stage-assoc" , "F" , "Run stage-association summaries" );
  add_param( "POPS" , "pops-SHAP" , "" , "Emit SHAP values for the stage-1 POPS model only" );
  add_param( "POPS" , "coda-SHAP" , "" , "Emit SHAP values for the CODA model only" );
  add_param( "POPS" , "pops-importance" , "" , "Emit intrinsic LightGBM gain/split feature importance for the stage-1 POPS model (no SHAP)" );
  add_param( "POPS" , "coda-importance" , "" , "Emit intrinsic LightGBM gain/split feature importance for the CODA model (no SHAP)" );
  add_param( "POPS" , "epoch-SHAP" , "" , "Emit epoch-level SHAP values" );
  add_param( "POPS" , "SHAP-epoch" , "" , "Alias for epoch-SHAP" );
  add_param( "POPS" , "3-class" , "" , "Pool N1/N2/N3 into a single NREM class" );
  add_param( "POPS" , "trim" , "10" , "Trim leading/trailing wake" );
  add_param( "POPS" , "fft-median" , "T" , "Use median Welch aggregation" );
  add_param( "POPS" , "lwr" , "0.5" , "Lower frequency bound" );
  add_param( "POPS" , "upr" , "45" , "Upper frequency bound" );
  add_param( "POPS" , "segment-sec" , "4" , "Welch segment length (seconds)" );
  add_param( "POPS" , "segment-overlap" , "2" , "Welch segment overlap (seconds)" );
  add_param( "POPS" , "iid-weights" , "w1,w2" , "Individual-level trainer weights" );
  add_param( "POPS" , "dump-weights" , "weights.txt" , "Write fitted model weights" );
  add_param( "POPS" , "fix" , "W,R,N1,N2,N3" , "Sample a fixed number of epochs per class" );
  add_param( "POPS" , "alias" , "CEN|C3" , "Specify channel aliases" );
  add_param( "POPS" , "equiv" , "CEN|C3,C3_N" , "Specify channel-equivalent mappings" );
  add_param( "POPS" , "posteriors" , "pops-out.txt" , "POPS-CODA: file of stage-1 posteriors for standalone CODA training or posterior-file CODA prediction (destrat POPS -r E format; PRIOR required for training, optional for prediction; START/STOP copied through if present)" );
  add_param( "POPS" , "train-coda" , "coda.mod" , "POPS-CODA: explicit output model file for standalone CODA training (legacy override; otherwise coda[=<file>] with lib=ROOT defaults to ROOT.coda.mod)" );
  add_param( "POPS" , "coda" , "coda.mod" , "POPS-CODA: apply the second-stage CODA model in the original POPS/RUN-POPS scoring path, or name the output model for standalone CODA training from posteriors=" );
  add_param( "POPS" , "pre-coda" , "F" , "With coda=, also emit stage-1 results as CODA=0; final CODA results are CODA=1" );
  add_param( "POPS" , "predict-coda" , "" , "POPS-CODA: stage-2-only rescoring with the model resolved as <lib>.coda.mod (default lib=s2a); uses posteriors= file if given, otherwise reads attached EDF posterior channels (default PP_W/PP_R/PP_N1/PP_N2/PP_N3 or PP_NR)" );
  add_param( "POPS" , "resolution" , "30|5" , "Posterior stream resolution: 30-second epochs (default) or 5-second stride/native posterior rows" );
  add_param( "POPS" , "emit-pp" , "" , "Emit PP_* posterior channels/signals to the in-memory EDF using the active stream (stage-1 unless CODA rescoring is requested)" );
  add_param( "POPS" , "smooth-pp" , "T" , "resolution=5 only: apply the 7-tap symmetric output-smoothing kernel that cancels any exactly-epoch-period ripple in the combined posterior stream (default T; set F for diagnostic comparison)" );
  add_param( "POPS" , "posterior-channels" , "E|CODA|BOTH" , "Add posterior channels to the in-memory EDF after scoring: stage-1 POPS (E), CODA, or BOTH; requires one 30s EDF record per epoch and skips any channel that already exists" );
  add_param( "POPS" , "posterior-prefix" , "PP or PP,CP" , "Prefix for emitted posterior output; one token applies to both, or give STG1_PREFIX,CODA_PREFIX to separate stage-1 and CODA channel sets" );
  add_param( "POPS" , "weights" , "" , "Direct inverse posterior-calibration weights, W,R,N1,N2,N3; overrides optional <lib>.wgts and applies to the final five-state POPS or CODA stream" );
  add_param( "POPS" , "unweighted" , "F" , "Disable inverse posterior-weight correction from either weights= or an optional <lib>.wgts file" );
  add_param( "POPS" , "coda-config" , "coda.conf" , "POPS-CODA: LightGBM config file for CODA training (default: built-in)" );
  add_param( "POPS" , "coda-iter" , "200" , "POPS-CODA: number of LightGBM iterations for CODA training (default 200)" );
  add_param( "POPS" , "early-stopping" , "10" , "POPS / POPS-CODA: validation-loss patience in boosting rounds (default 10; 0 disables early stopping); overrides early_stopping=N in the LightGBM config file" );
  add_param( "POPS" , "coda-context" , "20" , "POPS-CODA: context window in epochs (default 20)" );
  add_param( "POPS" , "coda-min-contiguous" , "0" , "POPS-CODA: require at least this many contiguous valid epochs to include a subject in CODA training (default 0 = no filter)" );
  add_param( "POPS" , "coda-min-stage-minutes" , "5" , "POPS-CODA: minimum minutes per stage before including a subject in training; one value applies to all stages, or provide W,R,NR for 3-class / W,R,N1,N2,N3 for 5-class training (default 5)" );
  add_param( "POPS" , "coda-min-kappa" , "0.2" , "POPS-CODA: require stage-1 hard calls vs PRIOR kappa of at least this value per subject before training (default 0.2)" );
  add_param( "POPS" , "coda-valid-n" , "0" , "POPS-CODA: randomly select this many additional screened-good subjects into validation (default 0)" );
  add_param( "POPS" , "coda-weights" , "1,1.5,1.5,1,1" , "POPS-CODA: class weights for training in W,R,N1,N2,N3 order (or W,R,NR for 3-class); defaults upweight R and N1/NR" );
  add_param( "POPS" , "coda-lambda" , "2" , "POPS-CODA: denominator smoothing for rel-elapsed features (default 2)" );
  add_param( "POPS" , "coda-augment" , "T" , "POPS-CODA training: enable recording-protocol augmentation (default T; validation is never augmented)" );
  add_param( "POPS" , "coda-augment-n" , "1" , "POPS-CODA training: augmented representations per training recording (default 1)" );
  add_param( "POPS" , "coda-augment-seed" , "1" , "POPS-CODA training: deterministic recording-augmentation seed" );
  add_param( "POPS" , "coda-augment-pre-prob" , "0.33" , "POPS-CODA training: PREPEND_WAKE augmentation probability" );
  add_param( "POPS" , "coda-augment-trunc-prob" , "0.34" , "POPS-CODA training: TRUNCATE_END augmentation probability" );
  add_param( "POPS" , "coda-augment-post-prob" , "0.33" , "POPS-CODA training: APPEND_WAKE augmentation probability" );
  add_param( "POPS" , "coda-augment-wake-min" , "15" , "POPS-CODA training: minimum added wake minutes" );
  add_param( "POPS" , "coda-augment-wake-max" , "120" , "POPS-CODA training: maximum added wake minutes" );
  add_param( "POPS" , "coda-augment-wake-chunk" , "5" , "POPS-CODA training: empirical wake donor chunk length in minutes" );
  add_param( "POPS" , "coda-augment-trunc-min-frac" , "0.60" , "POPS-CODA training: minimum retained fraction for end truncation" );
  add_param( "POPS" , "coda-augment-trunc-max-frac" , "0.95" , "POPS-CODA training: maximum retained fraction for end truncation" );
  add_param( "POPS" , "coda-augment-trunc-min-minutes" , "120" , "POPS-CODA training: minimum retained duration for end truncation" );
  add_param( "POPS" , "coda-no-future" , "" , "POPS-CODA: disable future-context features" );
  add_param( "POPS" , "coda-no-require-all-stages" , "" , "POPS-CODA: do not require every effective stage to be present within each training subject" );
  add_param( "POPS" , "coda-broad-stage-qc" , "" , "POPS-CODA: when checking stage presence/duration, group N1+N2+N3 as a single NREM bucket (W, R, NREM must each meet the minimum) rather than requiring each of the 5 stages individually" );
  add_param( "POPS" , "validation" , "ids.txt" , "POPS / POPS-CODA: file listing subject IDs to hold out for model validation" );
  add_param( "POPS" , "hold-outs" , "ids.txt" , "POPS / POPS-CODA: alias for validation= when specifying held-out subject IDs" );

  add_table( "POPS" , "" , "POPS metrics" );
  add_var( "POPS" , "" , "NE_OKAY" , "Number of usable epochs" , VT_INTEGER );
  add_var( "POPS" , "" , "NE_FLAGGED" , "Number of flagged epochs" , VT_INTEGER );
  add_var( "POPS" , "" , "OK" , "Whether scoring succeeded" , VT_BOOLEAN );
  add_var( "POPS" , "" , "MSG" , "Reason scoring could not complete" , VT_TEXT );
  add_var( "POPS", "" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "POPS", "" , "ACC3" , "Accuracy for 3-class model" , VT_REAL );
  add_var( "POPS", "" , "K" , "Kappa statistic" , VT_REAL );
  add_var( "POPS", "" , "K3" , "Kappa for 3-class model" , VT_REAL );
  add_var( "POPS", "" , "F1" , "F1 statistic" , VT_REAL );
  add_var( "POPS", "" , "F13" , "F1 for 3-class model" , VT_REAL );
  add_var( "POPS", "" , "F1_WGT" , "F1 weighted" , VT_REAL );
  add_var( "POPS", "" , "CONF" , "Mean confidence (max. posterior)" , VT_REAL );
  add_var( "POPS", "" , "MCC" , "Matthews correlation coefficient" , VT_REAL );
  add_var( "POPS", "" , "MCC3" , "Matthews correlation coefficient, 3-class" , VT_REAL );
  add_var( "POPS", "" , "PREC" , "Precision" , VT_REAL );
  add_var( "POPS", "" , "PREC_WGT" , "Precision, weighted" , VT_REAL );
  add_var( "POPS", "" , "PREC3" , "Precision, 3-class" , VT_REAL );
  add_var( "POPS", "" , "RECALL" , "Recall" , VT_REAL );
  add_var( "POPS", "" , "RECALL3" , "Recall, 3-class" , VT_REAL );
  add_var( "POPS", "" , "RECALL_WGT" , "Recall,weighted" , VT_REAL );
  add_var( "POPS", "" , "SLP_LAT_OBS" , "Observed sleep latency" , VT_REAL );
  add_var( "POPS", "" , "SLP_LAT_PRD" , "Predicted sleep latency" , VT_REAL );
  add_var( "POPS", "" , "REM_LAT_OBS" , "Observed REM latency" , VT_REAL );
  add_var( "POPS", "" , "REM_LAT_PRD" , "Predicted REM latency" , VT_REAL );
  
  
 
  add_table( "POPS" , "E" , "POPS predictions" );
  add_var( "POPS" , "E" , "FLAG" , "-1/0/1/2 excluded/match/disc5/disc3" , VT_INTEGER );
  add_var( "POPS" , "E" , "CONF" , "Confidence score" , VT_REAL );
  add_var( "POPS" , "E" , "PP_N1" , "Posterior probability of N1" , VT_REAL );
  add_var( "POPS" , "E" , "PP_N2" , "Posterior probability of N2" , VT_REAL );
  add_var( "POPS" , "E" , "PP_N3" , "Posterior probability of N3" , VT_REAL );
  add_var( "POPS" , "E" , "PP_R" , "Posterior probability of REM" , VT_REAL );
  add_var( "POPS" , "E" , "PP_W" , "Posterior probability of wake" , VT_REAL );
  add_var( "POPS" , "E" , "PRED", "Predicted stage" , VT_TEXT );
  add_var( "POPS" , "E" , "PRIOR" , "Observed stage (if known)" , VT_TEXT );
  add_var( "POPS" , "E" , "PRIOR30" , "Observed 30-second stage for this posterior row" , VT_TEXT );
  add_var( "POPS" , "E" , "START" , "Start time (hh:mm:ss)" , VT_TEXT );
  add_var( "POPS" , "E" , "STOP" , "Stop time (hh:mm:ss)" , VT_TEXT);
  
  add_table( "POPS" , "SS" , "Sleep-stage summaries" );
  add_var( "POPS" , "SS" , "OBS" , "Observed stage duration (for included epochs)" , VT_REAL);
  add_var( "POPS" , "SS" , "ORIG" , "Observed stage duration (all epochs)" , VT_REAL);
  add_var( "POPS" , "SS" , "PRF" , "Predicted stage duration, weighted" , VT_REAL );
  add_var( "POPS" , "SS" , "PR1" , "Predicted stage duration, based on most likely" , VT_REAL );
  add_var( "POPS" , "SS" , "F1" , "F1 statistic" , VT_REAL );
  add_var( "POPS" , "SS" , "RECALL" , "Recall" , VT_REAL );
  add_var( "POPS" , "SS" , "PREC" , "Precision" , VT_REAL );

  add_table( "POPS" , "SPEC" , "Feature definitions [verbose or output-features]" );
  add_var( "POPS" , "SPEC" , "COL" , "One-based final model-input column, if included" , VT_INTEGER );
  add_var( "POPS" , "SPEC" , "FTR" , "Feature label (metadata; not a row key)" , VT_TEXT );
  add_var( "POPS" , "SPEC" , "BLOCK" , "Block label" , VT_TEXT );
  add_var( "POPS" , "SPEC" , "INC" , "Included?" , VT_BOOLEAN );
  add_var( "POPS" , "SPEC" , "LABEL_ORIG" , "Original feature label" , VT_TEXT );
  add_var( "POPS" , "SPEC" , "LEVEL" , "Level (1/2)" , VT_INTEGER );
  add_var( "POPS" , "SPEC" , "ROOT" , "Root label" , VT_TEXT );

  add_table( "POPS" , "ETYPE" , "Error type [verbose]" );
  add_var( "POPS" , "ETYPE" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "POPS" , "ETYPE" , "N" , "Count" , VT_INTEGER );

  add_table( "POPS" , "SS,ETYPE" , "Stage-specific error type [verbose]" );
  add_var( "POPS" , "SS,ETYPE" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "POPS" , "SS,ETYPE" , "N" , "Count" , VT_INTEGER );

  add_table( "POPS" , "CODA,SS,COL" , "Model SHAP values; CODA=0 stage-1 POPS, CODA=1 CODA" );
  add_var( "POPS" , "CODA,SS,COL" , "FTR" , "Feature label (metadata; not a row key)" , VT_TEXT );
  add_var( "POPS" , "CODA,SS,COL" , "SHAP" , "Mean absolute SHAP value" , VT_REAL );

  add_table( "POPS" , "CODA,COL" , "Intrinsic LightGBM feature importance; CODA=0 stage-1 POPS, CODA=1 CODA" );
  add_var( "POPS" , "CODA,COL" , "FTR" , "Feature label (metadata; not a row key)" , VT_TEXT );
  add_var( "POPS" , "CODA,COL" , "RANK" , "Rank by total gain (1 = highest)" , VT_INTEGER );
  add_var( "POPS" , "CODA,COL" , "GAIN" , "Total LightGBM split gain" , VT_REAL );
  add_var( "POPS" , "CODA,COL" , "GAIN_PCT" , "Percentage of the model's total LightGBM split gain" , VT_REAL );
  add_var( "POPS" , "CODA,COL" , "SPLIT" , "Number of LightGBM splits using the feature" , VT_INTEGER );

  add_table( "POPS" , "CODA,E,SS,COL" , "Epoch-level model SHAP values" );
  add_var( "POPS" , "CODA,E,SS,COL" , "FTR" , "Feature label (metadata; not a row key)" , VT_TEXT );
  add_var( "POPS" , "CODA,E,SS,COL" , "SHAP" , "SHAP value" , VT_REAL );
  set_compressed( "POPS" , tfac_t( "CODA,E,SS,COL" ) );

  add_table( "POPS" , "CODA,E,COL" , "Raw model feature matrix [output-features]" );
  add_var( "POPS" , "CODA,E,COL" , "FTR" , "Feature label (metadata; not a row key)" , VT_TEXT );
  add_var( "POPS" , "CODA,E,COL" , "X" , "Feature value" , VT_REAL );
  set_compressed( "POPS" , tfac_t( "CODA,E,COL" ) );
  
  add_table( "POPS" , "PRED,OBS" , "Confusion matrix" );
  add_var( "POPS" , "PRED,OBS" , "N" , "Count" , VT_INTEGER );
  add_var( "POPS" , "PRED,OBS" , "P" , "Proportion" , VT_REAL );
  add_var( "POPS" , "PRED,OBS" , "P_COND_OBS" , "Proportion conditional on observed stage" , VT_REAL );
  add_var( "POPS" , "PRED,OBS" , "P_COND_PRED" , "Proportion conditional on predicted stage" , VT_REAL );


  add_table( "POPS" , "CHEQ" , "Channel-equivalent stats" );
  add_var( "POPS", "CHEQ" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "POPS", "CHEQ" , "ACC3" , "Accuracy for 3-class model" , VT_REAL );
  add_var( "POPS", "CHEQ" , "K" , "Kappa statistic" , VT_REAL );
  add_var( "POPS", "CHEQ" , "K3" , "Kappa for 3-class model" , VT_REAL );
  add_var( "POPS", "CHEQ" , "F1" , "F1 statistic" , VT_REAL );
  add_var( "POPS", "CHEQ" , "F13" , "F1 for 3-class model" , VT_REAL );
  add_var( "POPS", "CHEQ" , "F1_WGT" , "F1 weighted" , VT_REAL );
  add_var( "POPS", "CHEQ" , "CONF" , "Mean confidence (max. posterior)" , VT_REAL );
  add_var( "POPS", "CHEQ" , "MCC" , "Matthews correlation coefficient" , VT_REAL );
  add_var( "POPS", "CHEQ" , "MCC3" , "Matthews correlation coefficient, 3-class" , VT_REAL );
  add_var( "POPS", "CHEQ" , "PREC" , "Precision" , VT_REAL );
  add_var( "POPS", "CHEQ" , "PREC_WGT" , "Precision, weighted" , VT_REAL );
  add_var( "POPS", "CHEQ" , "PREC3" , "Precision, 3-class" , VT_REAL );
  add_var( "POPS", "CHEQ" , "RECALL" , "Recall" , VT_REAL );
  add_var( "POPS", "CHEQ" , "RECALL3" , "Recall, 3-class" , VT_REAL );
  add_var( "POPS", "CHEQ" , "RECALL_WGT" , "Recall,weighted" , VT_REAL );
  add_var( "POPS", "CHEQ" , "REM_LAT_OBS" , "Observed REM latency" , VT_REAL );
  add_var( "POPS", "CHEQ" , "REM_LAT_PRD" , "Predicted REM latency" , VT_REAL );
  add_var( "POPS", "CHEQ" , "SLP_LAT_OBS" , "Observed sleep latency" , VT_REAL );
  add_var( "POPS", "CHEQ" , "SLP_LAT_PRD" , "Predicted sleep latency" , VT_REAL );
  
  add_table( "POPS" , "E,CHEQ" , "POPS predictions" );
  add_var( "POPS" , "E,CHEQ" , "FLAG" , "-1/0/1/2 excluded/match/disc5/disc3" , VT_INTEGER );
  add_var( "POPS" , "E,CHEQ" , "CONF" , "Confidence score" , VT_REAL );
  add_var( "POPS" , "E,CHEQ" , "PP_N1" , "Posterior probability of N1" , VT_REAL );
  add_var( "POPS" , "E,CHEQ" , "PP_N2" , "Posterior probability of N2" , VT_REAL );
  add_var( "POPS" , "E,CHEQ" , "PP_N3" , "Posterior probability of N3" , VT_REAL );
  add_var( "POPS" , "E,CHEQ" , "PP_R" , "Posterior probability of REM" , VT_REAL );
  add_var( "POPS" , "E,CHEQ" , "PP_W" , "Posterior probability of wake" , VT_REAL );
  add_var( "POPS" , "E,CHEQ" , "PRED", "Predicted stage" , VT_TEXT );
  add_var( "POPS" , "E,CHEQ" , "PRIOR" , "Observed stage (if known)" , VT_TEXT );
  add_var( "POPS" , "E,CHEQ" , "START" , "Start time (hh:mm:ss)" , VT_TEXT );
  add_var( "POPS" , "E,CHEQ" , "STOP" , "Stop time (hh:mm:ss)" , VT_TEXT);
  
  add_table( "POPS" , "SS,CHEQ" , "Sleep-stage summaries" );
  add_var( "POPS" , "SS,CHEQ" , "OBS" , "Observed stage duration (for included epochs)" , VT_REAL);
  add_var( "POPS" , "SS,CHEQ" , "ORIG" , "Observed stage duration (all epochs)" , VT_REAL);
  add_var( "POPS" , "SS,CHEQ" , "PRF" , "Predicted stage duration, weighted" , VT_REAL );
  add_var( "POPS" , "SS,CHEQ" , "PR1" , "Predicted stage duration, based on most likely" , VT_REAL );
  add_var( "POPS" , "SS,CHEQ" , "F1" , "F1 statistic" , VT_REAL );
  add_var( "POPS" , "SS,CHEQ" , "RECALL" , "Recall" , VT_REAL );
  add_var( "POPS" , "SS,CHEQ" , "PREC" , "Precision" , VT_REAL );

  add_table( "POPS" , "COL,CHEQ" , "Feature QC [verbose]" );
  add_var( "POPS" , "COL,CHEQ" , "FTR" , "Feature label (metadata; not a row key)" , VT_TEXT );
  add_var( "POPS" , "COL,CHEQ" , "BAD" , "Number of bad epochs" , VT_INTEGER );
  add_var( "POPS" , "COL,CHEQ" , "DROPPED" , "Feature completely dropped" , VT_BOOLEAN );
  add_var( "POPS" , "COL,CHEQ" , "PROP" , "Proportion of bad epochs" , VT_REAL );


  add_table( "POPS" , "ETYPE,CHEQ" , "Error type" );
  add_var( "POPS" , "ETYPE,CHEQ" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "POPS" , "ETYPE,CHEQ" , "N" , "Count" , VT_INTEGER );

  add_table( "POPS" , "ETYPE,CHEQ,SS" , "Error type" );
  add_var( "POPS" , "ETYPE,CHEQ,SS" , "ACC" , "Accuracy" , VT_REAL );
  add_var( "POPS" , "ETYPE,CHEQ,SS" , "N" , "Count" , VT_INTEGER );

  add_table( "POPS" , "PRED,OBS,CHEQ" , "Confusion matrix" );
  add_var( "POPS" , "PRED,OBS,CHEQ" , "N" , "Count" , VT_INTEGER );
  add_var( "POPS" , "PRED,OBS,CHEQ" , "P" , "Proportion" , VT_REAL );
  add_var( "POPS" , "PRED,OBS,CHEQ" , "P_COND_OBS" , "Proportion conditional on observed stage" , VT_REAL );
  add_var( "POPS" , "PRED,OBS,CHEQ" , "P_COND_PRED" , "Proportion conditional on predicted stage" , VT_REAL );

  //
  // REBASE
  //

  add_cmd( "stage" , "REBASE" , "Translate staging between epoch lengths" );
  add_url( "REBASE" , "staging/#rebase" );
  add_verb( "REBASE" ,
            "Use SOAP posteriors to translate existing staging from the current "
            "epoch definition to a new epoch duration.\n\n"
            "REBASE assumes an explicit prior EPOCH command has already set the "
            "source epoching. It fits a SOAP model in that space, projects "
            "posteriors onto the requested duration, and reports stage summaries "
            "for the rebased epochs." );
  add_param( "REBASE" , "dur" , "30" , "Target epoch duration in seconds" );
  add_param( "REBASE" , "model" , "_1" , "SOAP model to load" );
  add_param( "REBASE" , "sig" , "C4_M1" , "Signal to use for SOAP re-basing" );
  add_param( "REBASE" , "segment-sec" , "4" , "Welch segment length (seconds)" );
  add_param( "REBASE" , "segment-overlap" , "2" , "Welch segment overlap (seconds)" );
  add_table( "REBASE" , "SS" , "Rebased stage summaries" );
  add_var( "REBASE" , "SS" , "DUR_OBS" , "Observed stage duration (mins, included epochs)" , VT_REAL );
  add_var( "REBASE" , "SS" , "DUR_PRD" , "Predicted stage duration (mins, included epochs)" , VT_REAL );

  add_table( "REBASE" , "E" , "Epoch-level output (rebased epochs)" );
  add_var( "REBASE" , "E" , "DISC" , "Discordant epoch" , VT_BOOLEAN );
  add_var( "REBASE" , "E" , "DISC3" , "Discordant epoch, 3-class" , VT_BOOLEAN );
  add_var( "REBASE" , "E" , "INC" , "Epoch included" , VT_BOOLEAN );
  add_var( "REBASE" , "E" , "PP_N1" , "N1 posterior probability" , VT_REAL );
  add_var( "REBASE" , "E" , "PP_N2" , "N2 posterior probability" , VT_REAL );
  add_var( "REBASE" , "E" , "PP_N3" , "N3 posterior probability" , VT_REAL );
  add_var( "REBASE" , "E" , "PP_NR" , "NR posterior probability" , VT_REAL );
  add_var( "REBASE" , "E" , "PP_R" , "REM posterior probability" , VT_REAL );
  add_var( "REBASE" , "E" , "PP_W" , "Wake posterior probability" , VT_REAL );
  add_var( "REBASE" , "E" , "PRED" , "Predicted stage" , VT_TEXT );
  add_var( "REBASE" , "E" , "PRIOR" , "Original stage" , VT_TEXT );

  add_table( "REBASE" , "VAR" , "PSC info" );
  add_var( "REBASE" , "VAR" , "INC" , "Component included" , VT_BOOLEAN );
  add_var( "REBASE" , "VAR" , "PV" , "1-way ANOVA p-value for association w/ observed stage" , VT_REAL );

  //
  // PLACE
  //

  add_cmd( "stage" , "PLACE" , "Localize staged epochs on the EDF timeline" );
  add_url( "PLACE" , "staging/#place" );
  add_verb( "PLACE" ,
            "Use SOAP to align an external stage sequence to the EDF timeline.\n\n"
            "PLACE searches over integer epoch offsets, and optionally smaller "
            "micro-shifts, to find where a supplied stage list best fits the EDF. "
            "It reports overlap statistics and kappa-based fit summaries for each "
            "candidate alignment plus the best overall match." );
  add_param( "PLACE" , "stages" , "stages.eannot" , "External stage sequence to place" );
  add_param( "PLACE" , "model" , "_1" , "SOAP model to load" );
  add_param( "PLACE" , "sig" , "C4_M1" , "Signal to use for SOAP placement" );
  add_param( "PLACE" , "3-class" , "" , "Pool N1/N2/N3 into a single NREM class" );
  add_param( "PLACE" , "nr" , "" , "Alias for 3-class placement" );
  add_param( "PLACE" , "out" , "placed.eannot" , "Write the best-fit placed stages" );
  add_param( "PLACE" , "offset" , "0" , "Fix the placement offset in epochs" );
  add_param( "PLACE" , "micro-shift" , "1,30" , "Search smaller temporal shifts: unit,max" );
  add_param( "PLACE" , "edf-overlap" , "0.1" , "Required minimum EDF overlap fraction" );
  add_param( "PLACE" , "stg-overlap" , "0.5" , "Required minimum stage-file overlap fraction" );
  add_param( "PLACE" , "prefix" , "PLACED" , "Prefix for generated annotations" );
  add_table( "PLACE" , "" , "Best placement summary" );
  add_var( "PLACE" , "" , "OFFSET" , "Best offset in epochs" , VT_INTEGER );
  add_var( "PLACE" , "" , "K" , "Best 5-stage kappa" , VT_REAL );
  add_var( "PLACE" , "" , "OLAP_N" , "Number of overlapping epochs" , VT_INTEGER );
  add_var( "PLACE" , "" , "OLAP_EDF" , "Fraction of EDF epochs overlapped" , VT_REAL );
  add_var( "PLACE" , "" , "OLAP_STG" , "Fraction of supplied stages overlapped" , VT_REAL );
  add_var( "PLACE" , "" , "START_EDF" , "First matched EDF epoch" , VT_INTEGER );
  add_var( "PLACE" , "" , "STOP_EDF" , "Last matched EDF epoch" , VT_INTEGER );
  add_var( "PLACE" , "" , "START_STG" , "First matched staged epoch" , VT_INTEGER );
  add_var( "PLACE" , "" , "STOP_STG" , "Last matched staged epoch" , VT_INTEGER );
  add_table( "PLACE" , "OFFSET" , "Placement scan across offsets" );
  add_var( "PLACE" , "OFFSET" , "FIT" , "Whether a valid fit was obtained" , VT_BOOLEAN );
  add_var( "PLACE" , "OFFSET" , "NS" , "Number of supplied staged epochs used" , VT_INTEGER );
  add_var( "PLACE" , "OFFSET" , "NE" , "Number of EDF epochs used" , VT_INTEGER );
  add_var( "PLACE" , "OFFSET" , "SS" , "Observed stage set at that offset" , VT_TEXT );
  add_var( "PLACE" , "OFFSET" , "OLAP_N" , "Number of overlapping epochs" , VT_INTEGER );
  add_var( "PLACE" , "OFFSET" , "OLAP_EDF" , "Fraction of EDF epochs overlapped" , VT_REAL );
  add_var( "PLACE" , "OFFSET" , "OLAP_STG" , "Fraction of supplied stages overlapped" , VT_REAL );
  add_var( "PLACE" , "OFFSET" , "K" , "5-stage kappa at that offset" , VT_REAL );
  add_var( "PLACE" , "OFFSET" , "S" , "5-stage kappa scaled to the best fit" , VT_REAL );
  add_var( "PLACE" , "OFFSET" , "K3" , "3-stage kappa at that offset" , VT_REAL );
  add_var( "PLACE" , "OFFSET" , "S3" , "3-stage kappa scaled to the best fit" , VT_REAL );
  add_table( "PLACE" , "MS,OFFSET" , "Placement scan with micro-shifts" );
  add_var( "PLACE" , "MS,OFFSET" , "FIT" , "Whether a valid fit was obtained" , VT_BOOLEAN );
  add_var( "PLACE" , "MS,OFFSET" , "NS" , "Number of supplied staged epochs used" , VT_INTEGER );
  add_var( "PLACE" , "MS,OFFSET" , "NE" , "Number of EDF epochs used" , VT_INTEGER );
  add_var( "PLACE" , "MS,OFFSET" , "SS" , "Observed stage set at that offset" , VT_TEXT );
  add_var( "PLACE" , "MS,OFFSET" , "OLAP_N" , "Number of overlapping epochs" , VT_INTEGER );
  add_var( "PLACE" , "MS,OFFSET" , "OLAP_EDF" , "Fraction of EDF epochs overlapped" , VT_REAL );
  add_var( "PLACE" , "MS,OFFSET" , "OLAP_STG" , "Fraction of supplied stages overlapped" , VT_REAL );
  add_var( "PLACE" , "MS,OFFSET" , "K" , "5-stage kappa at that shift" , VT_REAL );
  add_var( "PLACE" , "MS,OFFSET" , "S" , "5-stage kappa scaled to the best fit" , VT_REAL );
  add_var( "PLACE" , "MS,OFFSET" , "K3" , "3-stage kappa at that shift" , VT_REAL );
  add_var( "PLACE" , "MS,OFFSET" , "S3" , "3-stage kappa scaled to the best fit" , VT_REAL );

  //
  // RUN-POPS
  //

  add_cmd( "stage" , "RUN-POPS" , "High-level POPS wrapper" );
  add_url( "RUN-POPS" , "staging/#run-pops" );
  add_verb( "RUN-POPS" ,
            "Run the standard Luna POPS preprocessing and scoring pipeline in one "
            "command.\n\n"
            "For lib=s2a (and other classical POPS models), RUN-POPS copies the "
            "requested signals, optionally re-references them, resamples to 128 Hz, "
            "band-pass filters, normalizes, optionally runs EDGER, and then invokes "
            "POPS with the assembled temporary signals.\n\n"
            "For lib=hyp1 (SleepFM-embedding features), RUN-POPS instead maps up to "
            "10 sig= channels onto the model's Z0..Z9 slots (warning and truncating "
            "if more than 10 are given); optional re-referencing (ref=) still applies "
            "to a temporary copy first, but resampling, filtering, and normalization "
            "are skipped -- SleepFM does its own anti-aliased resampling and "
            "per-window standardization internally and was not trained on filtered "
            "input, so filter= has no effect for this model. When no ref= is given, "
            "channels are aliased straight to the original signals with no temporary "
            "copy made at all. As further models are added, RUN-POPS will gain one "
            "hard-coded branch per model along these lines.\n\n"
            "Resolution=5 keeps the standard 30-second staging summaries but also "
            "supports a 5-second posterior stream for PP_* emission / HDSTATS by "
            "running staggered 30-second POPS windows every 5 seconds (for lib=hyp1, "
            "SleepFM's own 300-second embedding windows are phase-shifted in step, "
            "6 offsets covering all 5-second strides). Edge regions are filled by "
            "zero-order hold and marked with an annotation. Requires a 5-class model.\n\n"
            "By default, RUN-POPS emits only the final combined scoring stream: "
            "recording/stage summaries, one E-level posterior stream and its "
            "confusion table. With coda=, that stream is CODA's result; pre-coda "
            "adds the stage-1 result under CODA=0 while CODA remains CODA=1. "
            "Feature, channel-equivalence and error-type diagnostics require verbose; "
            "raw feature matrices require explicit output-features options." );
  add_param( "RUN-POPS" , "sig" , "C3,C4" , "Primary EEG signal(s) (up to 10, for lib=hyp1)" );
  add_param( "RUN-POPS" , "ref" , "M2,M1" , "Reference signal(s), matching sig length" );
  add_param( "RUN-POPS" , "args" , "trim=10 3-class" , "Additional arguments passed to POPS" );
  add_param( "RUN-POPS" , "ignore-obs" , "F" , "Ignore existing observed staging" );
  add_param( "RUN-POPS" , "ignore-lights" , "F" , "Ignore lights off/on boundaries and observed L epochs; skip EDGER" );
  add_param( "RUN-POPS" , "lib" , "s2a" , "POPS library root (e.g. currently s2a or hyp1)" );
  add_param( "RUN-POPS" , "path" , "." , "Base path for POPS resources" );
  add_param( "RUN-POPS" , "filter" , "T" , "Band-pass filter copied signals before POPS (no effect for lib=hyp1)" );
  add_param( "RUN-POPS" , "fft-block" , "0" , "Override the automatic FIR FFT block size for the preprocessing band-pass filter. Set 0 for the whole-recording FFT." );
  add_param( "RUN-POPS" , "edger" , "T" , "Run EDGER on the copied signals" );
  add_param( "RUN-POPS" , "resolution" , "30|5" , "Posterior stream resolution: 30-second epochs (default) or 5-second stride/native posterior rows" );
  add_param( "RUN-POPS" , "emit-pp" , "" , "Emit PP_* posterior channels/signals to the in-memory EDF using the active stream (stage-1 unless CODA rescoring is requested)" );
  add_param( "RUN-POPS" , "smooth-pp" , "T" , "resolution=5 only: apply the 7-tap symmetric output-smoothing kernel that cancels any exactly-epoch-period ripple in the combined posterior stream (default T; set F for diagnostic comparison)" );
  add_param( "RUN-POPS" , "prefix" , "PP" , "Channel prefix for emitted posterior output signals" );
  add_param( "RUN-POPS" , "add-nrem123" , "T" , "Add individual N1/N2/N3 posterior channels when emitting 5-second PP signals" );
  add_param( "RUN-POPS" , "add-nrem" , "F" , "Add summed NR=N1+N2+N3 posterior channel when emitting 5-second PP signals" );
  add_param( "RUN-POPS" , "coda" , "coda.mod" , "Apply POPS-CODA second-stage rescoring model; if no file is given and lib=ROOT then uses ROOT.coda.mod under path=" );
  add_param( "RUN-POPS" , "pre-coda" , "F" , "With coda=, retain the stage-1 stream as CODA=0 alongside final CODA=1 output" );
  add_param( "RUN-POPS" , "verbose" , "" , "Emit feature-definition/QC, channel-equivalence and error-type diagnostics; raw feature matrices remain opt-in" );
  add_param( "RUN-POPS" , "output-features" , "" , "Emit the raw stage-1 epoch-by-feature matrix (E,CODA=0,COL; FTR and X values)" );
  add_param( "RUN-POPS" , "coda-output-features" , "" , "Emit the raw CODA epoch-by-feature matrix (E,CODA=1,COL; FTR and X values)" );
  add_param( "RUN-POPS" , "pops-SHAP" , "" , "Emit SHAP values for the stage-1 POPS model only" );
  add_param( "RUN-POPS" , "coda-SHAP" , "" , "Emit SHAP values for the CODA model only" );
  add_param( "RUN-POPS" , "pops-importance" , "" , "Emit intrinsic LightGBM gain/split importance for the stage-1 POPS model (no SHAP)" );
  add_param( "RUN-POPS" , "coda-importance" , "" , "Emit intrinsic LightGBM gain/split importance for the CODA model (no SHAP)" );
  add_param( "RUN-POPS" , "epoch-SHAP" , "" , "Emit epoch-level SHAP values" );
  add_param( "RUN-POPS" , "SHAP-epoch" , "" , "Alias for epoch-SHAP" );
  add_param( "RUN-POPS" , "coda-context" , "20" , "CODA context window in epochs (default 20)" );
  add_param( "RUN-POPS" , "coda-min-contiguous" , "0" , "CODA training: require at least this many contiguous valid epochs to include a subject (default 0 = no filter)" );
  add_param( "RUN-POPS" , "coda-weights" , "1,1.5,1.5,1,1" , "CODA training class weights in W,R,N1,N2,N3 order (or W,R,NR for 3-class); defaults upweight R and N1/NR" );
  add_param( "RUN-POPS" , "coda-lambda" , "2" , "CODA denominator smoothing for rel-elapsed features (default 2)" );
  add_param( "RUN-POPS" , "coda-augment" , "T" , "CODA training: enable recording-protocol augmentation" );
  add_param( "RUN-POPS" , "coda-augment-n" , "1" , "CODA training: augmented representations per training recording" );
  add_param( "RUN-POPS" , "coda-augment-seed" , "1" , "CODA training: deterministic recording-augmentation seed" );
  add_param( "RUN-POPS" , "coda-augment-pre-prob" , "0.33" , "CODA training: PREPEND_WAKE probability" );
  add_param( "RUN-POPS" , "coda-augment-trunc-prob" , "0.34" , "CODA training: TRUNCATE_END probability" );
  add_param( "RUN-POPS" , "coda-augment-post-prob" , "0.33" , "CODA training: APPEND_WAKE probability" );
  add_param( "RUN-POPS" , "coda-augment-wake-min" , "15" , "CODA training: minimum added wake minutes" );
  add_param( "RUN-POPS" , "coda-augment-wake-max" , "120" , "CODA training: maximum added wake minutes" );
  add_param( "RUN-POPS" , "coda-augment-wake-chunk" , "5" , "CODA training: donor wake chunk length in minutes" );
  add_param( "RUN-POPS" , "coda-augment-trunc-min-frac" , "0.60" , "CODA training: minimum retained fraction for end truncation" );
  add_param( "RUN-POPS" , "coda-augment-trunc-max-frac" , "0.95" , "CODA training: maximum retained fraction for end truncation" );
  add_param( "RUN-POPS" , "coda-augment-trunc-min-minutes" , "120" , "CODA training: minimum retained duration for end truncation" );
  add_param( "RUN-POPS" , "coda-no-future" , "" , "Disable future-context features in CODA" );
  add_param( "RUN-POPS" , "posterior-channels" , "E|CODA|BOTH" , "Compatibility override for POPS posterior export stream selection" );
  add_param( "RUN-POPS" , "posterior-prefix" , "PP or PP,CP" , "Forwarded to POPS: prefix for posterior emission to the in-memory EDF" );
  add_param( "RUN-POPS" , "weights" , "" , "Forwarded direct inverse posterior-calibration weights, W,R,N1,N2,N3; overrides optional <lib>.wgts" );
  add_param( "RUN-POPS" , "unweighted" , "F" , "Disable inverse posterior-weight correction from either weights= or an optional <lib>.wgts file" );

  // Reuse output definitions for alternate strata and nested commands.
  const auto copy_output_table = [this]( const std::string &target , const std::string &names ,
                                         const std::string &source , const tfac_t &factors )
  {
    const tfac_t destination( names );
    if ( otables[target].count( destination ) == 0 )
      add_table( target , names , otables.at( source ).at( factors ) ,
                 ofacs.at( source ).at( factors ) , is_hidden_table( source , factors ) );
    for ( const auto &var : ovars.at( source ).at( factors ) )
      if ( ovars[target][destination].count( var.first ) == 0 )
        add_var( target , names , var.first , var.second ,
                 otypes.at( source ).at( factors ).at( var.first ) ,
                 is_hidden_var( source , factors , var.first ) );
  };

  copy_output_table( "POPS" , "COL" , "POPS" , tfac_t( "COL,CHEQ" ) );
  copy_output_table( "POPS" , "MDL" , "POPS" , tfac_t( "" ) );
  for ( const std::string factors : { "" , "E" , "SS" , "PRED,OBS" , "ETYPE" , "SS,ETYPE" } )
    copy_output_table( "POPS" , factors.empty() ? "CODA" : "CODA," + factors ,
                       "POPS" , tfac_t( factors ) );
  add_var( "POPS" , "CODA,E" , "PP_NR" , "Posterior probability of NREM" , VT_REAL );

  for ( const auto &table : otables.at( "EDGER" ) )
    copy_output_table( "POPS" , table.first.fac.empty() ? "" : table.first.as_string() ,
                       "EDGER" , table.first );
  for ( const auto &table : otables.at( "POPS" ) )
    copy_output_table( "RUN-POPS" , table.first.fac.empty() ? "" : table.first.as_string() ,
                       "POPS" , table.first );

  //
  // EVAL-STAGES
  //

  add_cmd( "stage" , "EVAL-STAGES" , "Evaluate staging against a reference" );
  add_url( "EVAL-STAGES" , "staging/#eval-stages" );
  add_verb( "EVAL-STAGES" ,
            "Evaluate the current staging against an external stage file using the "
            "same summary machinery as POPS.\n\n"
            "This command is useful when you already have a stage sequence and want "
            "agreement metrics, stage summaries, confusion tables, and related "
            "diagnostics without rerunning a full staging model." );
  add_param( "EVAL-STAGES" , "file" , "stages.eannot" , "Reference stage file to compare against" );

  //
  // HDSTATS
  //

  add_cmd( "stage" , "HDSTATS" , "Hypnodensity signal analysis" );
  add_verb( "HDSTATS" ,
	    "Analyze hypnodensity signals (posterior-probability EDF channels) along five "
	    "conceptual domains: (A) mixedness/spread of the posterior, (B) instability/"
	    "motion over time, (C) transition structure near likely state boundaries, and "
	    "(D) long-range organization, and (E) context via user-defined annotation strata.  The primary distinction "
	    "preserved is stable mixed/intermediate states vs. transient instability." );
  add_param( "HDSTATS" , "W"          , "PP_W"   , "Channel name for wake posterior" );
  add_param( "HDSTATS" , "N1"         , "PP_N1"  , "Channel name for N1 posterior" );
  add_param( "HDSTATS" , "N2"         , "PP_N2"  , "Channel name for N2 posterior" );
  add_param( "HDSTATS" , "N3"         , "PP_N3"  , "Channel name for N3 posterior" );
  add_param( "HDSTATS" , "NR"         , "PP_NR"  , "Channel name for NREM posterior (used by emit-nr-pp)" );
  add_param( "HDSTATS" , "R"          , "PP_R"   , "Channel name for REM posterior" );
  add_param( "HDSTATS" , "VALID"      , ""       , "Channel name for the posterior validity flag (default inferred from the posterior channel prefix, e.g. PP_INVALID)" );
  add_param( "HDSTATS" , "weights"    , ""       , "Apply inverse class-weight correction before HDSTATS calculations; five positive values in W,R,N1,N2,N3 order" );
  add_param( "HDSTATS" , "update-pp"  , "F"      , "With weights=, also update the selected posterior channels in memory; invalid samples are unchanged" );
  add_param( "HDSTATS" , "emit-nr-pp" , "F"      , "Create NR by summing available N1/N2/N3 posterior channels" );
  add_param( "HDSTATS" , "emit-stats" , "T"      , "Emit the normal HDSTATS summaries and tables" );
  add_param( "HDSTATS" , "3state"     , "T"      , "Also compute 3-state (W/NREM/R) summaries" );
  add_param( "HDSTATS" , "window"     , "60"     , "Transition window half-width (seconds)" );
  add_param( "HDSTATS" , "lag"        , "30"     , "Lag for the longer-lag PS metric (seconds)" );
  add_param( "HDSTATS" , "longrange"  , "T"      , "Long-range statistics" );
  add_param( "HDSTATS" , "lr-lags"    , "600,1800,3600,5400" , "Long-range lags (seconds)" );
  add_param( "HDSTATS" , "lr-windows" , "1800,3600" , "Long-range windows (seconds)" );
  add_param( "HDSTATS" , "lr-min-duration" , "16200" , "Strict duration minimum (seconds)" );
  add_param( "HDSTATS" , "gap-aware" , "T" , "Gap-aware long-range mode" );
  add_param( "HDSTATS" , "fail-on-empty" , "F" , "Fail if no long-range values" );
  add_param( "HDSTATS" , "fixed" , "" , "Cap the core at exactly N hours from its start (sustained onset for spt and primary-island, or recording start for core-mode=recording); SPT cannot extend past the cutoff, core-flank-pre/post are retained where available, and recordings or selected islands without the full core are excluded" );
  add_param( "HDSTATS" , "core-mode" , "spt" , "Analysis-window core: spt (sustained sleep onset to final sleep), primary-island (run SPT detection within the largest qualifying soft-sleep island and keep flanks within that island), recording (whole recording, no flanks) or annot (one positive-duration lights_out interval or one ordered pair of zero-duration lights_out/lights_on markers; no default flanks; fixed= not yet supported)" );
  add_param( "HDSTATS" , "core-island-min" , "3600" , "primary-island: minimum soft sleep mass (seconds) for a candidate island; default 3600s (60 min)" );
  add_param( "HDSTATS" , "core-island-min-mins" , "" , "primary-island minimum soft sleep mass (minutes); alias for core-island-min, mutually exclusive with it" );
  add_param( "HDSTATS" , "core-gap" , "7200" , "primary-island: maximum physical gap (seconds) retained within a core window; wake and invalid samples are bridgeable; default 7200s (120 min)" );
  add_param( "HDSTATS" , "core-gap-mins" , "" , "primary-island maximum physical gap (minutes); alias for core-gap, mutually exclusive with it" );
  add_param( "HDSTATS" , "core-qc" , "F" , "Emit CORE_QC primary-island and split-night diagnostics without changing the selected core-mode" );
  add_param( "HDSTATS" , "core-flank" , "300" , "Analysis-window flank around the core (seconds); default 300s (5 min) on each side, but 0 with fixed= or core-mode=annot unless explicitly set" );
  add_param( "HDSTATS" , "core-flank-mins" , "" , "Analysis-window flank (minutes); alias for core-flank, mutually exclusive with it" );
  add_param( "HDSTATS" , "core-flank-pre" , "300" , "Pre-core flank (seconds); defaults to core-flank (or 0 with fixed= or core-mode=annot)" );
  add_param( "HDSTATS" , "core-flank-pre-mins" , "" , "Pre-core flank (minutes); alias for core-flank-pre, mutually exclusive with it" );
  add_param( "HDSTATS" , "core-flank-post" , "300" , "Post-core flank (seconds); defaults to core-flank (or 0 with fixed= or core-mode=annot)" );
  add_param( "HDSTATS" , "core-flank-post-mins" , "" , "Post-core flank (minutes); alias for core-flank-post, mutually exclusive with it" );
  add_param( "HDSTATS" , "stable-min" , "30"     , "Minimum contiguous flank duration (seconds) for a stable-to-stable transition" );
  add_param( "HDSTATS" , "stable-ps"  , "0.05"   , "Per-sample PS must be below this to qualify as stable-core" );
  add_param( "HDSTATS" , "stable-conf", "0.70"   , "Per-sample confidence threshold to qualify as stable-core" );
  add_param( "HDSTATS" , "conf-th"    , "0.8"    , "Confidence threshold for FRAC_LOW_CONF" );
  add_param( "HDSTATS" , "min-shift"  , "0.10"   , "Minimum left/right posterior shift to accept a boundary transition" );
  add_param( "HDSTATS" , "shift-win"  , "30"     , "Left/right support window (seconds) for boundary-transition detection" );
  add_param( "HDSTATS" , "bout-min"            , "120"  , "Minimum bout duration (seconds), used for BOUT/BOUT_TRANS and the SEC-aligned profiles; bouts are detected on their settled core but measured on the run (each end extended to its dominant-stage boundary when within window+bout-smooth of the core)" );
  add_param( "HDSTATS" , "bout-intrusion-max"  , "60"   , "Absolute ceiling (seconds) on any single intrusion (instability, or a brief foray into another stage) absorbed into a bout, measured between run extents" );
  add_param( "HDSTATS" , "bout-intrusion-frac" , "0.08" , "An intrusion must also be <= this fraction of the smaller flanking run/chain to be absorbed; tolerance scales with how established the bout already is" );
  add_param( "HDSTATS" , "bout-smooth"         , "15"   , "Centered moving-average half-window (seconds) applied to PS/CONF before the bout stability test only (0=off)" );
  add_param( "HDSTATS" , "hd-metrics" , "T"      , "Emit HD_ hypnodensity analogs of selected HYPNO metrics" );
  add_param( "HDSTATS" , "pre-post-wake" , "F"   , "Also report wake before sleep onset (WPRE) and after final wake (WPOST) wherever WASO is reported (SS, VAR and BOUT levels), and label W-dominant <root>_bout annotations outside the SPT as WPRE/WPOST instead of W (bouts assigned by majority overlap); WASO (wake within the SPT) is always reported when an SPT is defined, with every W metric repeated for it: SS amounts and per-stage summaries, long-range ACF (SS) and SLOPE/COM/T50/WITHIN_SD/BETWEEN_SD (VAR), BOUT, and the WASO bout-annotation label; thin zones are throttled by the usual minimums (min-samples, lag pairs, timing mass)" );
  add_param( "HDSTATS" , "hd-smooth"  , "30"     , "Smoothing window (seconds) for soft sleep/REM trajectories" );
  add_param( "HDSTATS" , "hd-onset-win" , "10"   , "Forward integration window (minutes) for sustained sleep/REM entry" );
  add_param( "HDSTATS" , "hd-sleep-mass-th" , "0.60" , "Mean sleep probability threshold for sustained sleep entry" );
  add_param( "HDSTATS" , "hd-rem-mass-th" , "0.30" , "Mean REM probability threshold for sustained REM entry" );
  add_param( "HDSTATS" , "hd-offset-win" , "10"  , "Backward integration window (minutes) for final sustained sleep" );
  add_param( "HDSTATS" , "hd-offset-mass-th" , "0.60" , "Mean sleep probability threshold for final sustained sleep" );
  add_param( "HDSTATS" , "min-samples" , "20"    , "Minimum samples required to emit STABLE summaries" );
  add_param( "HDSTATS" , "annot"      , ""       , "Annotation class to stratify output by" );
  add_param( "HDSTATS" , "min-events"  , "3"      , "Minimum events required to emit aligned transition profile" );
  add_param( "HDSTATS" , "emit-all-trans", "F"   , "Compatibility option: all directed TRANS and BOUT_TRANS pairs now always include zero counts/densities for unobserved directions" );
  add_param( "HDSTATS" , "emit-annots", ""       , "Emit detected transitions, bouts and stable runs as <root>_trans, <root>_bout_trans, <root>_bout, <root>_stable (plus _event point classes, and _3_ variants if 3state) annotations (a bare emit-annots uses root hd); replaces any same-named classes from a prior run" );
  add_param( "HDSTATS" , "emit-annots-by-type", "F" , "Encode transition type in the emitted annotation class name" );
  add_param( "HDSTATS" , "emit-spt", "hd"      , "Emit <root>_spt, <root>_sleep_onset, <root>_final_wake, and flanked <root>_lights_out/_lights_on annotations; fixed= also emits <root>_fixed; replaces any same-named classes from a prior run (F disables)" );
  add_param( "HDSTATS" , "emit-cycles", "F"   , "Emit soft-ultradian <root>_cycle annotations (including initial partials, flagged partial) and <root>_phase quarters D1/D2/L1/L2 from U_PHASE; cycle phase_start/phase_stop are radians (T uses root hd)" );
  add_param( "HDSTATS" , "ultradian" , "T"       , "Compute the soft ultradian depth trajectory, phase and amplitude (U_* metrics)" );
  add_param( "HDSTATS" , "ultra-fwhm" , "600"     , "Gaussian smoothing FWHM (seconds) for the ultradian depth trajectory" );
  add_param( "HDSTATS" , "ultra-prominence" , "1" , "Hysteretic prominence required to commit an ultradian peak/trough" );
  add_param( "HDSTATS" , "ultra-min-sleep-support" , "0.25" , "Minimum Gaussian-weighted local sleep mass [0,1] for ultradian depth to be defined" );
  add_param( "HDSTATS" , "ultra-weights" , "0,-1,1,2,-2" , "Ultradian depth weights in W,N1,N2,N3,R order" );
  add_param( "HDSTATS" , "ultra-condition" , "T"  , "Emit joint time + harmonic-phase fits (UVAR table)" );
  add_param( "HDSTATS" , "ultra-condition-weighted" , "F" , "Weight the UVAR fits by U_AMP (sensitivity analysis)" );
  add_param( "HDSTATS" , "ultra-condition-max" , "12" , "Maximum standardized UVAR design condition number for a fit to be reported" );
  add_param( "HDSTATS" , "ultra-regions" , "T"    , "Emit means within the four ultradian phase quarters (UQ,UMETRIC table)" );
  add_param( "HDSTATS" , "emit-ultradian" , "F"   , "Add U_PHASE (-1 if undefined), U_PHASE_VALID and U_AMP EDF signals; with emit-stats=F, only these are produced" );
  add_param( "HDSTATS" , "ultra-diagnostics" , "F" , "With emit-ultradian, also add U_DEPTH and U_AMP_RAW EDF signals" );
  add_param( "HDSTATS" , "pc-out", ""          , "Write one HDSTATS-PC feature line per individual, recording the explicitly given HDSTATS options that can change feature values (all except output-only, emit-*, annot, channel-name and PC I/O options)" );
  add_param( "HDSTATS" , "pc-proj", ""         , "Project a legacy or self-contained JSON (V1/V2/V3) HDSTATS-PC model as named PC scores and loading-selected feature contributions; a sibling PANEL.desc.json next to the model, if present, is applied automatically; the model's recorded HDSTATS fit settings are printed once, with any differences from this run noted (projection always proceeds)" );
  add_param( "HDSTATS" , "model-desc", "F"      , "With pc-proj=, emit optional appended HDSTATS-PC model descriptions and associations" );
  add_param( "HDSTATS" , "pc-min-loading", "0.10" , "Minimum absolute oriented loading for linked PC feature contributions" );
  add_param( "HDSTATS" , "pc-all", "F"         , "With pc-proj=, also emit all ordinary HDSTATS metrics" );
  add_param( "HDSTATS" , "qc", "F"             , "Emit operational and fit diagnostics under QC=1" );
  add_param( "HDSTATS" , "emit-sigs"  , ""       , "Emit per-sample PS/H/CONF (and PS3/H3/CONF3 if 3state) as new EDF signals under this channel-name prefix" );
  add_param( "HDSTATS" , "emit-hypnogram", ""    , "Emit hard-called stage runs, pooled to 30s epochs, as annotations (N1/N2/N3/R/W), optionally under this prefix" );
  add_param( "HDSTATS" , "verbose"    , ""       , "Emit the per-sample TIME table" );

  add_cmd( "stage" , "--hdstats-pc" , "Build an HDSTATS PCA model" );
  add_cmd( "stage" , "--hdstats-pc-desc" , "Print the HDSTATS-PC component registry as TSV" );
  add_param( "--hdstats-pc-desc" , "model" , "" , "Fitted V3 HDSTATS-PC reference model used to report oriented loadings" );
  add_param( "--hdstats-pc-desc" , "min-loading" , "0.10" , "Minimum absolute oriented loading to list for each PC" );
  add_cmd( "stage" , "--hdstats-desc" , "Print a fitted HDSTATS-PC JSON model and optional reviewed descriptor in human-readable form" );
  add_param( "--hdstats-desc" , "model" , "" , "Self-contained HDSTATS-PC JSON model (V1/V2/V3); a sibling PANEL.desc.json next to it, if present, is applied automatically" );
  add_param( "--hdstats-desc" , "desc" , "" , "Optional descriptor JSON to preview instead of (applied after, so it wins over) any sibling PANEL.desc.json" );
  add_param( "--hdstats-desc" , "min-loading" , "0.10" , "Minimum absolute oriented loading to list for each component" );
  add_param( "--hdstats-pc" , "data" , "all.txt" , "HDSTATS-PC feature lines" );
  add_param( "--hdstats-pc" , "model" , "hdstats-pc.txt" , "Output PCA model" );
  add_param( "--hdstats-pc" , "spec" , "" , "Required HDSTATS-PC v2 JSON layout and feature-group specification" );
  add_param( "--hdstats-pc" , "rotate" , "T" , "Deterministic group-quartimax rotation within retained panel subspaces; F retains ordinary PCA" );
  add_param( "--hdstats-pc" , "pc-select" , "" , "Optional JSON selection of PCA axes; the stage they are selected from is set by pc-select-stage" );
  add_param( "--hdstats-pc" , "pc-select-stage" , "pre-rotation" , "Selection stage for pc-select=: pre-rotation selects original PCA axes before rotation (default, unchanged); post-rotation selects final rotated discovery PCs after fitting and rotating the full panel, without rotating again" );
  add_param( "--hdstats-pc" , "nc" , "1" , "Default components retained per panel" );
  add_param( "--hdstats-pc" , "nc-ambiguity" , "" , "Override components for posterior ambiguity" );
  add_param( "--hdstats-pc" , "nc-instability-stability" , "" , "Override components for instability and stability" );
  add_param( "--hdstats-pc" , "nc-transitions" , "" , "Override components for transitions" );
  add_param( "--hdstats-pc" , "nc-sleep-architecture" , "" , "Override components for sleep architecture and stage timing" );
  add_param( "--hdstats-pc" , "nc-ultradian" , "" , "Override components for ultradian dynamics" );
  add_param( "--hdstats-pc" , "nc-overnight" , "" , "Override components for overnight organization" );
  add_param( "--hdstats-pc" , "nc-stage-w" , "" , "Override components for wake stage" );
  add_param( "--hdstats-pc" , "nc-stage-n1" , "" , "Override components for N1 stage" );
  add_param( "--hdstats-pc" , "nc-stage-n2" , "" , "Override components for N2 stage" );
  add_param( "--hdstats-pc" , "nc-stage-n3" , "" , "Override components for N3 stage" );
  add_param( "--hdstats-pc" , "nc-stage-r" , "" , "Override components for REM stage" );
  add_param( "--hdstats-pc" , "corr-matrix" , "" , "Optional per-panel TSV Pearson correlation matrices" );

  add_cmd( "hypno" , "--hypno-pc" , "Build a HYPNO PCA model" );
  add_param( "--hypno-pc" , "data" , "all.hypc" , "HYPNO-PC feature lines" );
  add_param( "--hypno-pc" , "model" , "hypno-pc.txt" , "Output PCA model" );
  add_param( "--hypno-pc" , "nc" , "10" , "Components" );
  add_param( "--hypno-pc" , "corr-matrix" , "" , "Optional TSV Pearson correlation matrix across PCA features" );

  add_table( "HYPNO-PC" , "" , "HYPNO PCA model" );
  add_var( "HYPNO-PC" , "" , "N" , "People used" , VT_INTEGER );
  add_var( "HYPNO-PC" , "" , "N_INPUT" , "Input people" , VT_INTEGER );
  add_var( "HYPNO-PC" , "" , "N_FEATURES" , "Features" , VT_INTEGER );
  add_var( "HYPNO-PC" , "" , "N_COMPONENTS" , "Components" , VT_INTEGER );
  add_table( "HYPNO-PC" , "FTR" , "Feature scaling" );
  add_var( "HYPNO-PC" , "FTR" , "MEAN" , "Reference mean" , VT_REAL );
  add_var( "HYPNO-PC" , "FTR" , "SD" , "Reference SD" , VT_REAL );
  add_table( "HYPNO-PC" , "PC" , "Component summary" );
  add_var( "HYPNO-PC" , "PC" , "W" , "Singular value" , VT_REAL );
  add_var( "HYPNO-PC" , "PC" , "VE" , "Variance explained" , VT_REAL );
  add_var( "HYPNO-PC" , "PC" , "CVE" , "Cumulative variance explained" , VT_REAL );
  add_table( "HYPNO-PC" , "PC,FTR" , "Component loadings" );
  add_var( "HYPNO-PC" , "PC,FTR" , "LOADING" , "Feature loading" , VT_REAL );

  // emit_state() — which carries every var below except HD_SPT-family, HD_MINS/
  // HD_PCT/HD_DENS, and the validity counts — always emits an NSS level (5, and
  // also 3 when 3state is on), unconditionally, so every table below that depends
  // on it genuinely always includes NSS. There is no bare/NSS-less variant.
  const std::vector<std::string> hdstats_top_tables = { "NSS", "ANNOT,NSS" };
  // HD_SPT-family / HD_MINS / HD_PCT / HD_DENS come from write_hd_hypno_metrics(),
  // called once before any NSS/ANNOT stratification and gated on hm != NULL —
  // hm is only ever non-NULL for the single unstratified top-level pass, so these
  // only ever populate under bare "SS", never NSS- or ANNOT-stratified.
  const std::vector<std::string> hdstats_ss_tables = { "SS" };
  // Bare (unstratified-by-STABLE) contexts: top-level plus per-stage (SS), crossed
  // with NSS/ANNOT wherever emit_state()'s SS loop actually runs.
  const std::vector<std::string> hdstats_bare_tables = {
    "NSS", "ANNOT,NSS", "NSS,SS", "ANNOT,NSS,SS"
  };
  const std::vector<std::string> hdstats_region_tables = {
    "STABLE,NSS",
    "STABLE,ANNOT,NSS",
    "STABLE,NSS,SS",
    "STABLE,ANNOT,NSS,SS"
  };
  const std::vector<std::string> hdstats_trans_tables = {
    "NSS,TRANS",
    "ANNOT,NSS,TRANS"
  };
  const std::vector<std::string> hdstats_bout_trans_tables = {
    "NSS,BOUT_TRANS",
    "ANNOT,NSS,BOUT_TRANS"
  };
  const std::vector<std::string> hdstats_bout_tables = {
    "NSS,BOUT",
    "ANNOT,NSS,BOUT"
  };
  const std::vector<std::string> hdstats_mix_tables = {
    "NSS,MIX",
    "ANNOT,NSS,MIX"
  };
  // MIX HD_DENS uses the physical analysis duration in the global pass.
  // Annotation-specific mixing remains minutes-only and is excluded from PC.
  const std::vector<std::string> hdstats_mix_bare_tables = {
    "NSS,MIX"
  };
  const std::vector<std::string> hdstats_trans_sec_tables = {
    "NSS,TRANS,SEC",
    "ANNOT,NSS,TRANS,SEC"
  };
  const std::vector<std::string> hdstats_bout_sec_tables = {
    "NSS,BOUT_TRANS,SEC",
    "ANNOT,NSS,BOUT_TRANS,SEC"
  };
  auto add_hdstats_var = [&]( const std::vector<std::string> & tables ,
			      const std::string & var ,
			      const std::string & desc ,
			      const vtype_t type )
    {
      for ( int i = 0 ; i < (int)tables.size() ; i++ )
	add_var( "HDSTATS" , tables[i] , var , desc , type );
    };

  add_table( "HDSTATS" , ""                 , "Sleep timing (HD_*) and channel-validity summary, unstratified" );
  add_table( "HDSTATS" , "NSS"              , "Overall HDSTATS summary, by state representation (5/3)" );
  add_table( "HDSTATS" , "ANNOT,NSS"        , "Overall HDSTATS summary, by annotation level and state representation" );
  add_var(   "HDSTATS" , ""                 , "HD_TRT"       , "Physical recording duration (minutes)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_WIN"       , "Analysis-window duration including flanks (minutes)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_SPT"       , "Sleep period time (minutes)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_SME"       , "Sleep maintenance efficiency (sleep mass / HD_SPT)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_WASO"      , "Wake after sleep onset (minutes)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_SOL"       , "Sleep latency from analysis-window start to official SPT onset (minutes)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_REM_LAT"   , "REM latency (minutes from sleep onset)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_REM_LAT2"  , "REM latency excluding wake (minutes)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_TWT"       , "Expected wake time (minutes)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_FIXED_AVAILABLE_HOURS", "Recording hours available after sustained sleep onset (fixed= only)" , VT_REAL );
  add_var(   "HDSTATS" , ""                 , "HD_FIXED_OK", "1 if the requested fixed analysis window is available, otherwise 0 (fixed= only)" , VT_BOOLEAN );
  add_table( "HDSTATS" , "PC" , "Named HDSTATS-PC scores and semantics" );
  add_var( "HDSTATS" , "PC" , "SCORE" , "Semantically oriented component score (NA if unavailable)" , VT_REAL );
  add_table( "HDSTATS" , "PC,FTR" , "Curated signed standardized feature contributions" );
  add_var( "HDSTATS" , "PC,FTR" , "VAL" , "Oriented loading times standardized feature value (NA if score unavailable)" , VT_REAL );
  add_var( "HDSTATS", "PC,FTR", "RAW", "Raw metric value before model standardization" , VT_REAL );

  add_table( "HDSTATS-PC" , "" , "HDSTATS PCA model" );
  add_var( "HDSTATS-PC" , "" , "N" , "People used" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "" , "N_INPUT" , "Input people" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "" , "N_FEATURES" , "Features" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "" , "N_COMPONENTS" , "Components" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "" , "N_PANELS" , "Fitted panels" , VT_INTEGER );
  add_table( "HDSTATS-PC" , "PANEL" , "Per-panel fit summary" );
  add_var( "HDSTATS-PC" , "PANEL" , "N" , "People used for this panel" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "PANEL" , "N_INPUT" , "Input people" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "PANEL" , "N_DECLARED" , "Declared input slots" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "PANEL" , "N_FEATURES" , "Varying fitted inputs" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "PANEL" , "N_COMPONENTS" , "Retained components" , VT_INTEGER );
  add_table( "HDSTATS-PC" , "PANEL,FTR" , "Per-panel feature scaling" );
  add_var( "HDSTATS-PC" , "PANEL,FTR" , "MEAN" , "Reference mean" , VT_REAL );
  add_var( "HDSTATS-PC" , "PANEL,FTR" , "SD" , "Reference SD" , VT_REAL );
  add_table( "HDSTATS-PC" , "PANEL,PC" , "Per-panel component summary" );
  add_var( "HDSTATS-PC" , "PANEL" , "ROTATED" , "Whether final components are group rotated" , VT_BOOLEAN );
  add_var( "HDSTATS-PC" , "PANEL,PC" , "SOURCE_PC" , "Original axis (unrotated models only)" , VT_INTEGER );
  add_var( "HDSTATS-PC" , "PANEL,PC" , "SCORE_SD" , "Training SD of the raw final score" , VT_REAL );
  add_var( "HDSTATS-PC" , "PANEL,PC" , "GROUP" , "Group with greatest squared-loading mass" , VT_TEXT );
  add_var( "HDSTATS-PC" , "PANEL,PC" , "GROUP_MASS" , "Largest group squared-loading mass" , VT_REAL );
  add_table( "HDSTATS-PC" , "PANEL,PC,GROUP" , "Rotated loading mass by spec group" );
  add_var( "HDSTATS-PC" , "PANEL,PC,GROUP" , "MASS" , "Sum of squared loadings in the group" , VT_REAL );
  add_table( "HDSTATS-PC" , "PANEL,PC,BASISPC" , "Rotation from original PCA axes" );
  add_var( "HDSTATS-PC" , "PANEL,PC,BASISPC" , "ROTATION" , "Coefficient mapping the original raw PCA score into this component" , VT_REAL );
  add_var( "HDSTATS-PC" , "PANEL,PC" , "W" , "Square root of component score sum of squares (singular value for ordinary PCA)" , VT_REAL );
  add_var( "HDSTATS-PC" , "PANEL,PC" , "VE" , "Variance explained" , VT_REAL );
  add_var( "HDSTATS-PC" , "PANEL,PC" , "CVE" , "Cumulative variance explained" , VT_REAL );
  add_table( "HDSTATS-PC" , "PANEL,PC,FTR" , "Per-panel loadings" );
  add_var( "HDSTATS-PC" , "PANEL,PC,FTR" , "LOADING" , "Feature loading" , VT_REAL );
  add_table( "HDSTATS-PC" , "FTR" , "Feature scaling" );
  add_var( "HDSTATS-PC" , "FTR" , "MEAN" , "Reference mean" , VT_REAL );
  add_var( "HDSTATS-PC" , "FTR" , "SD" , "Reference SD" , VT_REAL );
  add_table( "HDSTATS-PC" , "PC" , "Component summary" );
  add_var( "HDSTATS-PC" , "PC" , "W" , "Singular value" , VT_REAL );
  add_var( "HDSTATS-PC" , "PC" , "VE" , "Variance explained" , VT_REAL );
  add_var( "HDSTATS-PC" , "PC" , "CVE" , "Cumulative variance explained" , VT_REAL );
  add_table( "HDSTATS-PC" , "PC,FTR" , "Component loadings" );
  add_var( "HDSTATS-PC" , "PC,FTR" , "LOADING" , "Loading" , VT_REAL );

  add_table( "HDSTATS" , "NSS,LRLAG"       , "Long-range lags" );
  add_table( "HDSTATS" , "NSS,LRLAG,SS"    , "Long-range stage ACF" );
  add_table( "HDSTATS" , "NSS,VAR"         , "Long-range trends" );
  add_table( "HDSTATS" , "NSS,LRWIN,VAR"   , "Long-range windows" );
  add_table( "HDSTATS" , "NSS,LRLAG,QC" , "Long-range lag QC" );
  add_table( "HDSTATS" , "NSS,LRLAG,SS,QC" , "Long-range stage QC" );
  add_table( "HDSTATS" , "NSS,VAR,QC" , "Long-range trend QC" );
  add_table( "HDSTATS" , "NSS,LRWIN,VAR,QC" , "Long-range window QC" );
  add_table( "HDSTATS" , "NSS,LRLAG,METRIC,QC" , "Long-range lag metric QC" );
  add_table( "HDSTATS" , "NSS,LRLAG,SS,METRIC,QC" , "Long-range stage metric QC" );
  add_table( "HDSTATS" , "NSS,VAR,METRIC,QC" , "Long-range trend metric QC" );
  add_table( "HDSTATS" , "NSS,LRWIN,VAR,METRIC,QC" , "Long-range window metric QC" );
  add_table( "HDSTATS", "UVAR", "Joint time and ultradian phase fits" );
  for ( const std::string & metric : { "U_SLOPE", "U_MOD", "U_MOD_COS", "U_MOD_SIN",
                                      "U_PEAK", "U_R2", "U_PARTIAL_R2" } )
    add_var( "HDSTATS", "UVAR", metric, "Ultradian fit coefficient or summary" , VT_REAL );
  add_table( "HDSTATS", "UQ,UMETRIC", "Means within ultradian phase quarters" );
  add_var( "HDSTATS", "UQ,UMETRIC", "U_MEAN", "Mean metric within phase quarter" , VT_REAL );
  for ( const std::string & metric : { "U_MAG", "U_COVERAGE", "U_NCYC" } )
    add_var( "HDSTATS", "", metric, "Ultradian organization summary" , VT_REAL );
  add_var( "HDSTATS", "", "NREM_ILR_N1_VS_N2N3", "NREM composition: sqrt(2/3) log(N1 / sqrt(N2 N3)), posterior-minute floor 1e-6" , VT_REAL );
  add_var( "HDSTATS", "", "NREM_ILR_N2_VS_N3", "NREM composition: sqrt(1/2) log(N2 / N3), posterior-minute floor 1e-6" , VT_REAL );
  add_var( "HDSTATS", "", "NREM_COM_N1_MINUS_N2", "Difference between normalized N1 and N2 posterior-mass centers" , VT_REAL );
  add_var( "HDSTATS", "", "NREM_COM_N2_MINUS_N3", "Difference between normalized N2 and N3 posterior-mass centers" , VT_REAL );
  add_table( "HDSTATS" , "UVAR,QC" , "Ultradian fit QC" );
  add_var(   "HDSTATS" , "UVAR,QC" , "U_DESIGN_COND", "Ultradian fit design condition number" , VT_REAL );
  add_var(   "HDSTATS" , "UVAR,QC" , "U_STATUS", "Ultradian fit status" , VT_TEXT );
  add_table( "HDSTATS" , "QC" , "Operational, long-range, and ultradian QC (qc=T only)" );
  for ( const auto & variable : std::vector<std::string>{
          "N_VALID", "N_INVALID_LEAD", "N_INVALID_TRAIL", "N_INVALID_MID",
          "LR_N_VALID_RUNS", "LR_N_INTERNAL_GAPS" } )
    add_var( "HDSTATS", "QC", variable, "Operational diagnostic" , VT_INTEGER );
  for ( const auto & variable : std::vector<std::string>{
          "PCT_VALID", "HD_ANALYSIS_START_SEC", "HD_ANALYSIS_STOP_SEC", "HD_ANALYSIS_SEC",
          "HD_EXCLUDED_PRE_SEC", "HD_EXCLUDED_POST_SEC", "HD_ANALYSIS_INVALID_SEC",
          "LR_CORE_SEC", "LR_VALID_SEC", "LR_INVALID_SEC", "LR_LONGEST_INTERNAL_GAP_SEC" } )
    add_var( "HDSTATS", "QC", variable, "Operational diagnostic" , VT_REAL );
  for ( const auto & variable : std::vector<std::string>{
          "HD_ANALYSIS", "LR_POLICY" } )
    add_var( "HDSTATS", "QC", variable, "Operational diagnostic" , VT_TEXT );
  for ( const auto & variable : std::vector<std::string>{
          "HD_ANALYSIS_FALLBACK", "HD_FIXED_SKIPPED", "U_CONDITION_WEIGHTED" } )
    add_var( "HDSTATS", "QC", variable, "Operational diagnostic" , VT_BOOLEAN );
  for ( const auto & variable : std::vector<std::string>{
          "U_N_HALF_CYCLES", "U_STRICT_NCYC", "U_N_SUPPORTED", "U_N_PHASE", "U_N_PHASE_RUNS" } )
    add_var( "HDSTATS", "QC", variable, "Ultradian diagnostic" , VT_INTEGER );
  for ( const auto & variable : std::vector<std::string>{
          "U_PCT_SUPPORTED", "U_PCT_PHASE", "U_VALID_SEC", "U_SLEEP_SEC",
          "U_PHASE_SEC", "U_MEAN_RAW" } )
    add_var( "HDSTATS", "QC", variable, "Ultradian diagnostic" , VT_REAL );
  add_table( "HDSTATS" , "CORE_QC" , "Primary-island core-window and split-night diagnostics (core-mode=primary-island or core-qc=T only)" );
  for ( const auto & variable : std::vector<std::string>{
          "PRIMARY_VALID", "FALLBACK_SPT", "SPLIT_NIGHT" } )
    add_var( "HDSTATS", "CORE_QC", variable, "Primary-island core-window diagnostic" , VT_BOOLEAN );
  for ( const auto & variable : std::vector<std::string>{
          "N_ISLANDS", "PRIMARY_INDEX" } )
    add_var( "HDSTATS", "CORE_QC", variable, "Primary-island core-window diagnostic" , VT_INTEGER );
  for ( const auto & variable : std::vector<std::string>{
          "TOTAL_SLEEP_MIN", "PRIMARY_SLEEP_MIN", "PRIMARY_MASS_PCT",
          "PRIMARY_CORE_MIN", "SPT_CORE_MIN", "CORE_DELTA_MIN",
          "ONSET_DELTA_MIN", "FINAL_WAKE_DELTA_MIN", "OUTSIDE_SLEEP_MIN",
          "INTERNAL_WAKE_MIN", "INTERNAL_WAKE_PCT", "MAX_WAKE_GAP_MIN",
          "PRIMARY_START_SEC", "PRIMARY_STOP_SEC" } )
    add_var( "HDSTATS", "CORE_QC", variable, "Primary-island core-window diagnostic" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,LRLAG"       , "PS",    "Probability shift" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,LRLAG"       , "SIM",   "Posterior similarity" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,LRLAG,SS"    , "ACF",   "Stage autocorrelation" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,VAR"         , "SLOPE", "Overnight slope" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,VAR"         , "COM", "Posterior-mass centre of mass relative to analysis start (0-1; >=2 minutes mass)" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,VAR"         , "COM_M", "Posterior-mass centre of mass from analysis start (minutes; >=2 minutes mass)" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,VAR"         , "T50", "Relative time by which 50% of posterior mass accrued (0-1; >=2 minutes mass)" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,VAR"         , "T50_M", "Time from analysis start by which 50% of posterior mass accrued (minutes; >=2 minutes mass)" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,LRWIN,VAR"   , "WITHIN_SD", "Within-window SD" , VT_REAL );
  add_var(   "HDSTATS" , "NSS,LRWIN,VAR"   , "BETWEEN_SD", "Between-window SD" , VT_REAL );
  for ( const auto & table : std::vector<std::string>{ "NSS,LRLAG,QC", "NSS,LRLAG,SS,QC" } )
    {
      add_var( "HDSTATS", table, "NPAIR", "Retained pairs" , VT_INTEGER );
      add_var( "HDSTATS", table, "ESTIMABLE", "Estimable" , VT_BOOLEAN );
      add_var( "HDSTATS", table, "NA_REASON", "NA reason" , VT_TEXT );
    }
  add_var( "HDSTATS", "NSS,VAR,QC", "TIMING_MASS_M", "Timing diagnostic" , VT_REAL );
  add_var( "HDSTATS", "NSS,VAR,QC", "TIMING_NVALID", "Timing diagnostic" , VT_INTEGER );
  add_var( "HDSTATS", "NSS,VAR,QC", "TIMING_ESTIMABLE", "Timing diagnostic" , VT_BOOLEAN );
  add_var( "HDSTATS", "NSS,VAR,QC", "TIMING_NA_REASON", "Timing diagnostic" , VT_TEXT );
  add_var( "HDSTATS", "NSS,VAR,QC", "ESTIMABLE", "Estimable" , VT_BOOLEAN );
  add_var( "HDSTATS", "NSS,VAR,QC", "NA_REASON", "NA reason" , VT_TEXT );
  add_var( "HDSTATS", "NSS,LRWIN,VAR,QC", "NWIN", "Retained windows" , VT_REAL );
  add_var( "HDSTATS", "NSS,LRWIN,VAR,QC", "N_OFFSETS", "Contributing tiling offsets" , VT_INTEGER );
  add_var( "HDSTATS", "NSS,LRWIN,VAR,QC", "ESTIMABLE", "Estimable" , VT_BOOLEAN );
  add_var( "HDSTATS", "NSS,LRWIN,VAR,QC", "NA_REASON", "NA reason" , VT_TEXT );
  const std::vector<std::string> hdstats_lr_quality_tables = {
    "NSS,LRLAG,METRIC,QC",
    "NSS,LRLAG,SS,METRIC,QC",
    "NSS,VAR,METRIC,QC",
    "NSS,LRWIN,VAR,METRIC,QC"
  };
  for ( const auto & table : hdstats_lr_quality_tables )
    {
      add_var( "HDSTATS", table, "NPAIR", "Retained pairs" , VT_INTEGER );
      add_var( "HDSTATS", table, "NWIN", "Retained windows" , VT_REAL );  // TYPE? mean retained windows, but hd_write_lr_metric_quality() passes it as int (truncated)
      add_var( "HDSTATS", table, "NVALID", "Valid observations" , VT_INTEGER );
      add_var( "HDSTATS", table, "ESTIMABLE", "Estimable" , VT_BOOLEAN );
      add_var( "HDSTATS", table, "NA_REASON", "NA reason" , VT_TEXT );
    }

  add_table( "HDSTATS" , "SS"               , "Sleep timing (HD_MINS/HD_PCT/HD_DENS) by stage, unstratified" );
  add_table( "HDSTATS" , "NSS,SS"           , "Mixedness/instability by stage, by state representation (5/3)" );
  add_table( "HDSTATS" , "ANNOT,NSS,SS"     , "Mixedness/instability by stage, by annotation level and state representation" );
  add_hdstats_var( hdstats_ss_tables, "HD_MINS", "Expected stage duration from posterior mass (minutes)" , VT_REAL );
  add_hdstats_var( hdstats_ss_tables, "HD_PCT",  "Expected stage duration as % of sleep mass (W, S, WASO and, with pre-post-wake, WPRE/WPOST use analysis duration)" , VT_REAL );
  add_hdstats_var( hdstats_ss_tables, "HD_DENS", "Expected stage duration as a proportion of HD_WIN (physical analysis duration)" , VT_REAL );

  add_table( "HDSTATS" , "STABLE,NSS",       "Mixedness and instability, by STABLE (1) / UNSTABLE (0) and state representation" );
  add_table( "HDSTATS" , "STABLE,ANNOT,NSS", "Mixedness and instability, by STABLE (1) / UNSTABLE (0), annotation level, and state representation" );
  add_table( "HDSTATS" , "STABLE,NSS,SS",       "Mixedness and instability, by STABLE (1) / UNSTABLE (0), state representation, and most-likely stage" );
  add_table( "HDSTATS" , "STABLE,ANNOT,NSS,SS", "Mixedness and instability, by STABLE (1) / UNSTABLE (0), annotation level, state representation, and most-likely stage" );

  // Core mixedness/instability vars: valid both bare (unstratified by STABLE,
  // e.g. the overall context or a per-stage SS row) and within a STABLE=1/0
  // bucket.
  add_hdstats_var( hdstats_bare_tables,   "N",         "Number of samples" , VT_INTEGER );
  add_hdstats_var( hdstats_region_tables, "N",         "Number of samples in region" , VT_INTEGER );
  add_hdstats_var( hdstats_bare_tables,   "H",         "Mean entropy of the posterior across states" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "H",         "Mean entropy of the posterior across states" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "H_P90",     "90th percentile entropy" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "H_P90",     "90th percentile entropy" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "CONF",         "Mean confidence (max posterior probability)" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "CONF",         "Mean confidence (max posterior probability)" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "FRAC_LOW_CONF", "Fraction of samples with confidence below conf-th" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "FRAC_LOW_CONF", "Fraction of samples with confidence below conf-th" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "MG",        "Mean margin (top minus second posterior)" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "MG",        "Mean margin (top minus second posterior)" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "PS",        "Mean one-sample posterior shift" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "PS",        "Mean one-sample posterior shift" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "PS_P90",    "90th percentile PS" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "PS_P90",    "90th percentile PS" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "PS_LAG",    "Mean longer-lag posterior shift (default 30s lag)" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "PS_LAG",    "Mean longer-lag posterior shift (default 30s lag)" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "P_W",       "Mean wake posterior probability" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "P_W",       "Mean wake posterior probability" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "P_NR",      "Mean NREM posterior probability (3-state only)" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "P_NR",      "Mean NREM posterior probability (3-state only)" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "P_N1",      "Mean N1 posterior probability (5-state only)" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "P_N1",      "Mean N1 posterior probability (5-state only)" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "P_N2",      "Mean N2 posterior probability (5-state only)" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "P_N2",      "Mean N2 posterior probability (5-state only)" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "P_N3",      "Mean N3 posterior probability (5-state only)" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "P_N3",      "Mean N3 posterior probability (5-state only)" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,   "P_R",       "Mean REM posterior probability" , VT_REAL );
  add_hdstats_var( hdstats_region_tables, "P_R",       "Mean REM posterior probability" , VT_REAL );

  // Bare-only: unstable/broken under range restriction (CORR_H_PS) or only
  // meaningful as a share of the whole context (PCT_STABLE).
  add_hdstats_var( hdstats_bare_tables, "CORR_H_PS", "Pearson correlation between entropy and PS" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables, "PCT_STABLE", "Percentage of context classified as stable" , VT_REAL );

  add_hdstats_var( hdstats_bare_tables,  "H_RATIO_UN_ST",  "Entropy ratio: unstable / stable" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,  "CONF_DIFF_UN_ST","Confidence difference: unstable - stable" , VT_REAL );
  add_hdstats_var( hdstats_bare_tables,  "PS_RATIO_UN_ST", "PS ratio: unstable / stable" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "TRANS_N",        "Number of transitions detected (event-based, see min-shift/shift-win)" , VT_INTEGER );
  add_hdstats_var( hdstats_top_tables,   "BOUT_TRANS_N",   "Number of bout-to-bout transitions (block-based, see bout-min/bout-intrusion-max/bout-intrusion-frac)" , VT_INTEGER );
  add_hdstats_var( hdstats_top_tables,   "TRANS_DENS",     "TRANS_N density (per hour)" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "BOUT_TRANS_DENS","BOUT_TRANS_N density (per hour)" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "TRANS_DUR",      "Mean transition duration (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "TRANS_PEAK_H",   "Mean peak entropy across each transition window" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "TRANS_MIN_CONF", "Mean minimum confidence across each transition window" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "TRANS_TOT_PS",   "Mean PS area under each transition curve (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "BOUT_TRANS_DUR",      "Mean entropy-defined width around each bout-transition anchor (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "BOUT_TRANS_PEAK_H",   "Mean peak entropy across each bout-transition window" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "BOUT_TRANS_MIN_CONF", "Mean minimum confidence across each bout-transition window" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "BOUT_TRANS_TOT_PS",   "Mean PS area under each bout-transition curve (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_top_tables,   "TRANS_N_MATCHED",   "Number of TRANS events that also fall within a BOUT_TRANS gap" , VT_INTEGER );
  add_hdstats_var( hdstats_top_tables,   "TRANS_PCT_MATCHED", "TRANS_N_MATCHED as a percentage of TRANS_N; low values indicate fragmentation" , VT_REAL );

  add_table( "HDSTATS" , "NSS,TRANS"            , "Directional transition summary statistics, by state representation" );
  add_table( "HDSTATS" , "ANNOT,NSS,TRANS"      , "Directional transition summary statistics, by annotation level and state representation" );
  add_hdstats_var( hdstats_trans_tables, "TRANS_N",        "Number of transitions detected" , VT_INTEGER );
  add_hdstats_var( hdstats_trans_tables, "TRANS_DENS",     "Transition density (per hour)" , VT_REAL );
  add_hdstats_var( hdstats_trans_tables, "TRANS_DUR",      "Mean transition duration (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_trans_tables, "TRANS_PEAK_H",   "Mean peak entropy across each transition window" , VT_REAL );
  add_hdstats_var( hdstats_trans_tables, "TRANS_MIN_CONF", "Mean minimum confidence across each transition window" , VT_REAL );
  add_hdstats_var( hdstats_trans_tables, "TRANS_TOT_PS",   "Mean PS area under each transition curve (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_trans_tables, "TRANS_N_MATCHED",   "Number of TRANS events (this pair) that also fall within a BOUT_TRANS gap" , VT_INTEGER );
  add_hdstats_var( hdstats_trans_tables, "TRANS_PCT_MATCHED", "TRANS_N_MATCHED as a percentage of TRANS_N (this pair)" , VT_REAL );

  add_table( "HDSTATS" , "NSS,BOUT_TRANS"       , "Settled bout-to-bout transition summary statistics, by state representation" );
  add_table( "HDSTATS" , "ANNOT,NSS,BOUT_TRANS" , "Settled bout-to-bout transition summary statistics, by annotation level and state representation" );
  add_hdstats_var( hdstats_bout_trans_tables, "BOUT_TRANS_N",        "Number of settled bout-to-bout transitions" , VT_INTEGER );
  add_hdstats_var( hdstats_bout_trans_tables, "BOUT_TRANS_DENS",     "Settled bout-to-bout transition density (per hour)" , VT_REAL );
  add_hdstats_var( hdstats_bout_trans_tables, "BOUT_TRANS_DUR",      "Mean entropy-defined width around each bout-transition anchor (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_bout_trans_tables, "BOUT_TRANS_PEAK_H",   "Mean peak entropy across each bout-transition window" , VT_REAL );
  add_hdstats_var( hdstats_bout_trans_tables, "BOUT_TRANS_MIN_CONF", "Mean minimum confidence across each bout-transition window" , VT_REAL );
  add_hdstats_var( hdstats_bout_trans_tables, "BOUT_TRANS_TOT_PS",   "Mean PS area under each bout-transition curve (seconds)" , VT_REAL );

  add_table( "HDSTATS" , "NSS,BOUT"       , "Soft-called bout-duration statistics (HYPNO's BOUT_N/BOUT_MN/BOUT_MD/BOUT_MX/BOUT_05/BOUT_10 analogue), by dominant stage (plus WASO, and WPRE/WPOST with pre-post-wake) and state representation" );
  add_table( "HDSTATS" , "ANNOT,NSS,BOUT" , "Soft-called bout-duration statistics, by dominant stage, annotation level, and state representation" );
  add_hdstats_var( hdstats_bout_tables, "BOUT_N",        "Number of qualifying bouts for this dominant stage" , VT_INTEGER );
  add_hdstats_var( hdstats_bout_tables, "BOUT_DENS",     "BOUT_N density (per hour)" , VT_REAL );
  add_hdstats_var( hdstats_bout_tables, "BOUT_PCT",      "Percentage covered by qualifying bouts: full bout duration / union of dominant-stage time and full qualifying bout spans (including absorbed deviations and invalid gaps; wake-zone bouts assigned whole)" , VT_REAL );
  add_hdstats_var( hdstats_bout_tables, "BOUT_DUR_MEAN", "Mean bout duration (seconds; run extent, not just the settled core)" , VT_REAL );
  add_hdstats_var( hdstats_bout_tables, "BOUT_DUR_MED",  "Median bout duration (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_bout_tables, "BOUT_DUR_MAX",  "Maximum bout duration (seconds), e.g. the soft-called longest wake bout for BOUT=W (or within the SPT for BOUT=WASO)" , VT_REAL );
  add_hdstats_var( hdstats_bout_tables, "BOUT_DUR_P90",  "90th percentile bout duration (seconds)" , VT_REAL );
  add_hdstats_var( hdstats_bout_tables, "BOUT_05",       "Total minutes accounted for by bouts >= 5 minutes" , VT_REAL );
  add_hdstats_var( hdstats_bout_tables, "BOUT_10",       "Total minutes accounted for by bouts >= 10 minutes" , VT_REAL );

  add_table( "HDSTATS" , "NSS,MIX"              , "State-set mixing, by combination of states and state representation" );
  add_table( "HDSTATS" , "ANNOT,NSS,MIX"        , "State-set mixing, by combination of states, annotation level, and state representation" );
  add_hdstats_var( hdstats_mix_tables,      "HD_MINS", "Expected minutes jointly ambiguous across this state set" , VT_REAL );
  add_hdstats_var( hdstats_mix_bare_tables, "HD_DENS", "HD_MINS as a proportion of HD_WIN (physical analysis duration)" , VT_REAL );

  add_table( "HDSTATS" , "NSS,TRANS,SEC"       , "Transition-aligned profiles, by TRANS label (ALL or directional pair) and state representation" );
  add_table( "HDSTATS" , "ANNOT,NSS,TRANS,SEC" , "Transition-aligned profiles, by annotation level, TRANS label (ALL or directional pair), and state representation" );
  add_table( "HDSTATS" , "NSS,BOUT_TRANS,SEC"       , "Bout-transition-aligned profiles, by BOUT_TRANS label (ALL or directional pair) and state representation" );
  add_table( "HDSTATS" , "ANNOT,NSS,BOUT_TRANS,SEC" , "Bout-transition-aligned profiles, by annotation level, BOUT_TRANS label (ALL or directional pair), and state representation" );
  const std::vector<std::string> hdstats_profile_vars = {
    "N", "H", "CONF", "MG", "PS", "P_W", "P_NR", "P_N1", "P_N2", "P_N3", "P_R"
  };
  const std::vector<std::string> hdstats_profile_desc = {
    "Number of events contributing to the complete aligned profile",
    "Mean entropy at offset",
    "Mean confidence at offset",
    "Mean margin at offset",
    "Mean PS at offset",
    "Mean wake posterior at offset",
    "Mean NREM posterior at offset (3-state only)",
    "Mean N1 posterior at offset (5-state only)",
    "Mean N2 posterior at offset (5-state only)",
    "Mean N3 posterior at offset (5-state only)",
    "Mean REM posterior at offset"
  };
  const std::vector<vtype_t> hdstats_profile_types = {
    VT_INTEGER, VT_REAL, VT_REAL, VT_REAL, VT_REAL, VT_REAL, VT_REAL, VT_REAL, VT_REAL, VT_REAL, VT_REAL
  };
  for ( int i = 0; i < (int)hdstats_profile_vars.size(); i++ )
    {
      add_hdstats_var( hdstats_trans_sec_tables, hdstats_profile_vars[i], hdstats_profile_desc[i], hdstats_profile_types[i] );
      add_hdstats_var( hdstats_bout_sec_tables,  hdstats_profile_vars[i], hdstats_profile_desc[i], hdstats_profile_types[i] );
    }

  // Aligned-profile tables are conditional on enough events being present.
  auto disable_hdstats_vars = [&]( const std::vector<std::string> & tables ,
				   const std::vector<std::string> & vars )
    {
      for ( int i = 0 ; i < (int)tables.size() ; i++ )
	for ( int j = 0 ; j < (int)vars.size() ; j++ )
	  register_var( "HDSTATS" , tables[i] , vars[j] , false );
    };
  disable_hdstats_vars( hdstats_trans_sec_tables, hdstats_profile_vars );
  disable_hdstats_vars( hdstats_bout_sec_tables,  hdstats_profile_vars );

  add_table( "HDSTATS" , "TIME"             , "Per-sample time-series (verbose only)" );
  add_var(   "HDSTATS" , "TIME"             , "H"           , "Entropy" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "CONF"        , "Confidence" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "MG"          , "Margin" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "PS"          , "One-sample posterior shift" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "PS_LAG"      , "Longer-lag posterior shift (default 30s lag)" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "ARGMAX"      , "Argmax state index (0=W 1=N1 2=N2 3=N3 4=R)" , VT_INTEGER );
  add_var(   "HDSTATS" , "TIME"             , "IS_TRANS"      , "1 if sample is within a detected TRANS event's window" , VT_BOOLEAN );
  add_var(   "HDSTATS" , "TIME"             , "IS_BOUT_TRANS" , "1 if sample is within a BOUT_TRANS transition's window" , VT_BOOLEAN );
  add_var(   "HDSTATS" , "TIME"             , "IS_STABLE"     , "1 if sample is in stable-core" , VT_BOOLEAN );
  add_var(   "HDSTATS" , "TIME"             , "U_DEPTH"       , "Sleep-conditional smoothed depth (when supported)" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "U_PHASE"       , "Ultradian phase in radians (when defined)" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "U_PHASE_VALID" , "1 if ultradian phase is defined" , VT_BOOLEAN );
  add_var(   "HDSTATS" , "TIME"             , "U_AMP"         , "Sleep-weighted ultradian depth excursion" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "U_AMP_RAW"     , "Unattenuated ultradian depth excursion" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "H3"          , "Entropy, 3-state representation" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "CONF3"       , "Confidence, 3-state representation" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "PS3"         , "Posterior shift, 3-state representation" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "PS3_LAG"     , "Longer-lag posterior shift, 3-state representation" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "ARGMAX3"     , "Argmax state index (0=W 1=NR 2=R)" , VT_REAL );
  add_var(   "HDSTATS" , "TIME"             , "IS_TRANS3"      , "1 if sample is within a detected TRANS event's window, 3-state" , VT_BOOLEAN );
  add_var(   "HDSTATS" , "TIME"             , "IS_BOUT_TRANS3" , "1 if sample is within a BOUT_TRANS transition's window, 3-state" , VT_BOOLEAN );
  add_var(   "HDSTATS" , "TIME"             , "IS_STABLE3"     , "1 if sample is in stable-core, 3-state" , VT_BOOLEAN );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // TIME/FREQUENCY ANALYSIS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // --cwt
  //

  add_cmd( "helpers" , "--cwt" , "Or --cwt-design" );

  //
  // EMD
  //

  add_cmd( "power" , "EMD" , "Empirical mode decomposition" );
  add_url( "EMD" , "power-spectra/#emd" );
  add_verb( "EMD" ,
            "Decompose a signal into intrinsic mode functions using empirical mode "
            "decomposition.\n\n"
            "EMD is a data-adaptive method that iteratively sifts the signal into "
            "oscillatory components without imposing fixed frequency bands. The "
            "resulting IMFs can be interpreted as progressively slower modes plus a "
            "residual trend." );
  add_param( "EMD" , "sig" , "C3,C4" , "Select signals for EMD" );
  add_param( "EMD" , "tag" , "_C_" , "IMF channel tag, if not _IMF_" );
  add_param( "EMD" , "sift" , "20" , "Maximum number of sifting operations" );
  add_param( "EMD" , "imf" , "10" , "Maximum number of IMF to extract" );

  //
  // SSA
  //

  add_cmd( "power" , "SSA" , "Singular spectrum analysis" );
  add_verb( "SSA" ,
            "Decompose each selected signal with univariate singular spectrum\n"
            "analysis (SSA). Luna embeds the signal into a Hankel trajectory\n"
            "matrix, performs an SVD, reconstructs the elementary time-series\n"
            "components by diagonal averaging, and can optionally report the\n"
            "weighted-correlation matrix used to assess component separability.\n"
            "\n"
            "SSA is useful for separating trend-like structure, oscillatory pairs,\n"
            "and residual noise in EEG/PSG channels. The command can also add the\n"
            "leading reconstructed components or user-defined grouped\n"
            "reconstructions back into the EDF as new channels." );
  add_param( "SSA" , "sig" , "C3,C4" , "Signals to analyze independently with SSA" );
  add_param( "SSA" , "L" , "128" , "Embedding window length in samples; must be between 2 and N/2" );
  add_param( "SSA" , "sec" , "1.0" , "Alternative to L: embedding window length in seconds" );
  add_param( "SSA" , "nc" , "10" , "Number of leading elementary reconstructed components to retain or export" );
  add_param( "SSA" , "tag" , "SSA_" , "Prefix for any newly added SSA channels" );
  add_param( "SSA" , "grp" , "1,2;3,4" , "Optional semicolon-separated component groups to reconstruct as grouped channels" );
  add_param( "SSA" , "center" , "T" , "Robustly median-center the signal before SSA; default is T" );
  add_param( "SSA" , "norm" , "F" , "Robustly variance-normalize the signal before SSA" );
  add_param( "SSA" , "winsor" , "0.01" , "Optional winsorization tail proportion before decomposition" );
  add_param( "SSA" , "detrend" , "F" , "Remove a linear trend before SSA" );
  add_param( "SSA" , "wcorr" , "F" , "Report the weighted-correlation matrix for the leading reconstructed components" );
  add_param( "SSA" , "wcorr-n" , "10" , "Maximum number of components per dimension to include in the wcorr table" );
  add_param( "SSA" , "no-new-channels" , "" , "Do not add reconstructed component channels back into the EDF" );

  add_table( "SSA" , "CH" , "Per-signal SSA summaries" );
  add_var( "SSA" , "CH" , "N" , "Signal length in samples" , VT_INTEGER );
  add_var( "SSA" , "CH" , "L" , "SSA embedding window length" , VT_INTEGER );
  add_var( "SSA" , "CH" , "K" , "Number of columns in the trajectory matrix" , VT_INTEGER );
  add_var( "SSA" , "CH" , "D" , "Number of elementary components retained by the decomposition" , VT_INTEGER );

  add_table( "SSA" , "CH,C" , "Per-component SSA summaries" );
  add_var( "SSA" , "CH,C" , "SIGMA" , "Singular value of that elementary SSA component" , VT_REAL );
  add_var( "SSA" , "CH,C" , "LAMBDA" , "Component eigenvalue (SIGMA squared)" , VT_REAL );
  add_var( "SSA" , "CH,C" , "VE" , "Variance-explained fraction based on LAMBDA" , VT_REAL );
  add_var( "SSA" , "CH,C" , "CVE" , "Cumulative variance explained" , VT_REAL );
  add_var( "SSA" , "CH,C" , "RC_SD" , "Standard deviation of the reconstructed elementary component" , VT_REAL );
  add_var( "SSA" , "CH,C" , "INC" , "Whether the component falls in the requested nc set" , VT_BOOLEAN );

  add_table( "SSA" , "CH,G" , "Grouped reconstruction summaries" );
  add_var( "SSA" , "CH,G" , "NCOMP" , "Number of elementary components in that grouped reconstruction" , VT_INTEGER );
  add_var( "SSA" , "CH,G" , "LABEL" , "Added EDF channel label for that grouped reconstruction, if written" , VT_TEXT );
  add_var( "SSA" , "CH,G" , "SD" , "Standard deviation of the grouped reconstruction when not written as a channel" , VT_REAL );

  add_table( "SSA" , "CH,C1,C2" , "Weighted-correlation matrix between reconstructed SSA components" );
  add_var( "SSA" , "CH,C1,C2" , "WCORR" , "Absolute weighted correlation between reconstructed components" , VT_REAL );

  //
  // ACF
  //

  add_cmd( "power" , "ACF" , "Autocorrelation function" );
  add_url( "ACF" , "power-spectra/#acf" );
  add_verb( "ACF" ,
            "Estimate the autocorrelation structure of a signal.\n\n"
            "This method summarizes how strongly the signal resembles lagged "
            "versions of itself across time offsets, which can be useful for "
            "detecting rhythmic structure, regularity, and dominant timescales." );
  add_param( "ACF" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "ACF" , "lag" , "100" , "Maximum lag in samples" );
  add_table( "ACF" , "CH,LAG" , "Autocorrelation by channel and lag" );
  add_var( "ACF" , "CH,LAG" , "ACF" , "Autocorrelation at this lag" , VT_REAL );
  add_var( "ACF" , "CH,LAG" , "SEC" , "Lag in seconds" , VT_REAL );

  //
  // DFA
  //

  add_cmd( "power" , "DFA" , "Detrended fluctuation analysis" );
  add_verb( "DFA" ,
            "DFA runs a Fourier-domain detrended fluctuation analysis following "
            "the implementation of Nolte et al. (2019). Rather than returning a "
            "single exponent, it evaluates the fluctuation function over a grid of "
            "time scales and reports the local slope at each scale.\n\n"
            "The command can be applied to the whole trace or epoch by epoch. It "
            "can also first apply a narrowband filter-Hilbert transform and then "
            "run DFA either on the filtered waveform or on its amplitude envelope, "
            "making it useful for both broadband and band-limited scaling "
            "analyses." );

  add_param( "DFA" , "sig" , "C3,C4" , "Signals to analyze" );
  add_param( "DFA" , "n" , "100" , "Number of analysis windows/scales" );
  add_param( "DFA" , "min" , "0.1" , "Minimum window size in seconds" );
  add_param( "DFA" , "m" , "2" , "Log-scale span exponent for the window grid" );
  add_param( "DFA" , "epoch" , "" , "Run DFA separately for each epoch" );
  add_param( "DFA" , "alpha-lwr" , "0.5" , "Lower time scale, in seconds, for the summary alpha fit" );
  add_param( "DFA" , "alpha-upr" , "10" , "Upper time scale, in seconds, for the summary alpha fit" );
  add_param( "DFA" , "f-lwr" , "0.5" , "Lower frequency for optional narrowband filtering" );
  add_param( "DFA" , "f-upr" , "4" , "Upper frequency for optional narrowband filtering" );
  add_param( "DFA" , "ripple" , "0.01" , "FIR ripple for narrowband filtering" );
  add_param( "DFA" , "tw" , "1" , "FIR transition width for narrowband filtering" );
  add_param( "DFA" , "envelope" , "F" , "Use the filtered signal rather than the Hilbert envelope if set to F" );

  add_table( "DFA" , "CH,SEC" , "Whole-trace DFA results by time scale" );
  add_var( "DFA" , "CH,SEC" , "FLUCT" , "Fluctuation magnitude at this time scale" , VT_REAL );
  add_var( "DFA" , "CH,SEC" , "SLOPE" , "Local DFA slope at this time scale" , VT_REAL );

  add_table( "DFA" , "CH" , "Whole-trace summary DFA fit" );
  add_var( "DFA" , "CH" , "ALPHA" , "Summary log-log slope of fluctuation versus scale" , VT_REAL );
  add_var( "DFA" , "CH" , "R2" , "R-squared of the summary log-log fit" , VT_REAL );

  add_table( "DFA" , "CH,E,SEC" , "Epoch-level DFA results by time scale" );
  add_var( "DFA" , "CH,E,SEC" , "FLUCT" , "Fluctuation magnitude at this time scale" , VT_REAL );
  add_var( "DFA" , "CH,E,SEC" , "SLOPE" , "Local DFA slope at this time scale" , VT_REAL );

  add_table( "DFA" , "CH,E" , "Epoch-level summary DFA fit" );
  add_var( "DFA" , "CH,E" , "ALPHA" , "Summary log-log slope of fluctuation versus scale" , VT_REAL );
  add_var( "DFA" , "CH,E" , "R2" , "R-squared of the summary log-log fit" , VT_REAL );

  //
  // PSD
  //

  add_cmd( "power"   , "PSD" , "Power spectral density estimation (Welch)" );
  add_url( "PSD" , "power-spectra/#psd" );
  add_verb( "PSD" ,
            "Estimate power spectra and band power using Welch's method.\n\n"
            "The signal is divided into overlapping segments, each segment is "
            "windowed and Fourier transformed, and the resulting periodograms are "
            "averaged to obtain a more stable spectral estimate than a single FFT. "
            "Luna can then summarize spectra as absolute power, relative power, "
            "spectral slope, per-epoch spectra, and band-level dynamics." );

  add_param( "PSD" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "PSD" , "epoch" , "" , "Calculate per-epoch band power" );
  add_param( "PSD" , "max" , "100" , "Specify max frequency for power spectra" );
  add_param( "PSD" , "bin" , "1" , "Specify bin-size for power spectra" );
  add_param( "PSD" , "spectrum" , "" , "Calculate power spectra" );
  add_param( "PSD" , "epoch-spectrum" , "" , "Calculate per-epoch power spectra" );
  add_param( "PSD" , "dB" , "" , "Report power in decibel units" );
  add_param( "PSD" , "peaks" , "" , "Estimate of spectral peaks/artifacts" );
  add_param( "PSD" , "aperiodic" , "0.5,44.75" , "Robust power-law fit over inclusive, ordered lwr,upr pairs; bare flag uses min/max" );
  add_param( "PSD" , "aperiodic-eval" , "0.5,30" , "Background evaluation lwr,upr (Hz); defaults to fitting envelope; permits extrapolation" );
  add_param( "PSD" , "aperiodic-th" , "3" , "Positive-peak rejection threshold in robust SDs (default 3)" );
  add_param( "PSD" , "aperiodic-min-db" , "1" , "Positive-peak rejection floor in dB (positive, default 1)" );
  add_param( "PSD" , "aperiodic-iter" , "5" , "Maximum peak-rejection passes (1-100)" );
  add_param( "PSD" , "add" , "l_" , "Add band-power channels with this prefix, one sample per epoch step (1/inc Hz; EDF record duration must be a multiple of inc, see RECORD-SIZE; samples are centred on epochs, so if dur/inc is odd use EPOCH offset=inc/2) (_Bn; with aperiodic, also _Pn, _An, _SLP, _OFF and _RSQ)" );
  add_param( "PSD" , "aperiodic-pivot" , "10" , "Frequency (Hz) at which APER_OFFSET is reported (default 1); fitted line unchanged" );

  add_param( "PSD" , "no-window" , "" , "No windowing on FFT segments" );
  add_param( "PSD" , "hann"    , "" , "Use Hann window" );
  add_param( "PSD" , "hamming" , "" , "Use Hamming window" );
  add_param( "PSD" , "tukey50" , "" , "Use Tukey(50%) window (default)" );

  add_param( "PSD" , "average-adj" , "" , "Average adjacent frequency bins" );
  
  add_param( "PSD" , "dynamics" , "" , "Power dynamics (experimental/undocumented)" );

  add_param( "PSD" , "kurtosis" , "" , "Output kurtosis for band-power (dB-scaled)" );
    
  
  add_table( "PSD" , "CH" , "Channel-level output" );
  add_var( "PSD" , "CH" , "NE" , "Number of epochs" , VT_INTEGER );
  add_var( "PSD" , "CH" , "KURT" , "Peak (PSD kurtosis)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPK" , "Sum PSD peakedness" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_SLOPE" , "Spectral slope" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_SLOPE_N" , "Spectral slope number of points" , VT_INTEGER );
  add_var( "PSD" , "CH" , "SPEC_SLOPE_MD" , "Spectral slope (median)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_SLOPE_MN" , "Spectral slope (mean over epochs)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_SLOPE_SD" , "Spectral slope (SD over epochs)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_INTERCEPT" , "Spectral slope intercept" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_RSQ" , "Spectral slope R-sq" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_INTERCEPT_MD" , "Spectral slope intercept (median)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_INTERCEPT_MN" , "Spectral slope intercept (mean over epochs)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_INTERCEPT_SD" , "Spectral slope intercept (SD over epochs)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_RSQ_MD" , "Spectral slope R-sq (median)" , VT_REAL );
  add_var( "PSD" , "CH" , "SPEC_RSQ_MN" , "Spectral slope R-sq (mean over epochs)" , VT_REAL );

  add_table( "PSD" , "CH,B" , "Whole-night, per-channel band power" );
  add_var( "PSD" , "CH,B" , "PSD" , "Power" , VT_REAL );
  add_var( "PSD" , "CH,B" , "RELPSD" , "Relative power" , VT_REAL );
  add_var( "PSD" , "CH,B" , "KURT" , "Kurtosis" , VT_REAL );

  add_table( "PSD" , "CH,B1,B2" , "Whole-night, per-channel band power ratios" );
  add_var( "PSD" , "CH,B1,B2" , "RATIO" , "Band power ratio (mean of per-epoch ratios)" , VT_REAL );
  add_var( "PSD" , "CH,B1,B2" , "RATIO_MN" , "Band power ratio (ratio of mean band powers)" , VT_REAL );
  add_var( "PSD" , "CH,B1,B2" , "RATIO_MD" , "Band power ratio (median of per-epoch ratios)" , VT_REAL );
  
  add_table( "PSD" , "CH,F" , "Whole-night, per-channel power" );
  add_var( "PSD" , "CH,F" , "PSD" , "Power (mean over epochs)" , VT_REAL );
  add_var( "PSD" , "CH,F" , "PSD_MD" , "Power (median over epochs)" , VT_REAL );
  add_var( "PSD" , "CH,F" , "PSD_SD" , "Power (SD over epochs)" , VT_REAL );
  add_var( "PSD" , "CH,F" , "PSD_CV" , "Power (CV over epochs)" , VT_REAL );
  add_var( "PSD" , "CH,F" , "SEGCV_MN" , "Segment CV (mean)" , VT_REAL );
  add_var( "PSD" , "CH,F" , "SEGCV_MD" , "Segment CV (median)" , VT_REAL );
  add_var( "PSD" , "CH,F" , "SEGCV_SD" , "Segment CV (SD)" , VT_REAL );

  add_table( "PSD" , "CH,B,E" , "Whole-night, per-channel per-epoch band power" );
  add_var( "PSD" , "CH,B,E" , "PSD" , "Power" , VT_REAL );
  add_var( "PSD" , "CH,B,E" , "RELPSD" , "Relative power" , VT_REAL );

  add_table( "PSD" , "CH,F,E" , "Whole-night, per-channel per-epoch power" );
  add_var( "PSD" , "CH,F,E" , "PSD" , "Power" , VT_REAL );
  add_var( "PSD" , "CH,F,E" , "CV" , "CV" , VT_REAL );
  set_compressed( "PSD" , tfac_t( "CH,F,E" ) );

  add_table( "PSD" , "CH,E", "Epoch/channel level stats" );
  add_var( "PSD" , "CH,E" , "KURT" , "Peak (PSD kurtosis)" , VT_REAL );
  add_var( "PSD" , "CH,E" , "SPK" , "Sum PSD peakedness" , VT_REAL );
  add_var( "PSD" , "CH,E" , "SPEC_SLOPE" , "Spectral slope" , VT_REAL );
  add_var( "PSD" , "CH,E" , "SPEC_SLOPE_N" , "Spectral slope number of points" , VT_INTEGER );
  add_var( "PSD" , "CH,E" , "SPEC_INTERCEPT" , "Spectral slope intercept" , VT_REAL );
  add_var( "PSD" , "CH,E" , "SPEC_RSQ" , "Spectral slope R-sq" , VT_REAL );

  for (const std::string & table : { std::string("CH"), std::string("CH,E") })
    {
      add_var("PSD",table,"APER_VALID","Aperiodic fit valid (0/1)" , VT_BOOLEAN);
      add_var("PSD",table,"APER_FALLBACK","Used initial robust fit after peak-rejection fit failed (0/1)" , VT_BOOLEAN);
      add_var("PSD",table,"APER_OFFSET","Aperiodic log10 power density at the pivot frequency (aperiodic-pivot, default 1 Hz)" , VT_REAL);
      add_var("PSD",table,"APER_EXP","Aperiodic exponent: PSD = 10^offset * (frequency/pivot)^(-exponent)" , VT_REAL);
      add_var("PSD",table,"APER_RSQ","Aperiodic log-log R-squared on retained bins" , VT_REAL);
      add_var("PSD",table,"APER_NTOTAL","Positive finite bins within the outer fitting envelope" , VT_INTEGER);
      add_var("PSD",table,"APER_NINPUT","Eligible fitting bins before rejection" , VT_INTEGER);
      add_var("PSD",table,"APER_NEXCLUDED","Positive finite envelope bins excluded by gaps" , VT_INTEGER);
      add_var("PSD",table,"APER_NREJECT","Eligible bins rejected in the returned fit" , VT_INTEGER);
      add_var("PSD",table,"APER_N","Number of retained positive frequency bins" , VT_INTEGER);
    }
  add_var("PSD","CH","APER_NWIN","Number of analyzed aperiodic windows" , VT_INTEGER);
  add_var("PSD","CH","APER_NFAIL","Windows without usable aperiodic estimates after robust-fit fallback" , VT_INTEGER);
  add_var("PSD","CH","APER_NFALLBACK","Windows rescued by the initial robust fit" , VT_INTEGER);
  add_var("PSD","CH","APER_NFLAT","Failed windows with constant input samples" , VT_INTEGER);
  add_var("PSD","CH","APER_MAXGAP","Longest consecutive run of failed windows" , VT_INTEGER);
  add_var("PSD","CH","APER_NFILL","Failed windows filled in added component channels (excludes edge padding)" , VT_INTEGER);
  for (const std::string & table : { std::string("CH,B"), std::string("CH,B,E"),
                                   std::string("CH,F"), std::string("CH,F,E") })
    {
      add_var("PSD",table,"APER","Fitted aperiodic power (dB with dB)" , VT_REAL);
      add_var("PSD",table,"APER_PSD","Original power used for decomposition (dB with dB); summary uses mean linear PSD" , VT_REAL);
      add_var("PSD",table,"PER","Signed residual PSD minus APER, always linear" , VT_REAL);
      add_var("PSD",table,"PER_DB","Residual power in dB, only for positive residuals with dB" , VT_REAL);
      add_var("PSD",table,"PER_EXCESS_DB","10log10(original power / APER), always dB" , VT_REAL);
    }
  
  // dynamics
  add_table( "PSD", "CH,F,VAR,QD" , "PSD spectra dynamics" );
  add_var( "PSD" , "CH,F,VAR,QD" , "A_P2P" , "Peak-to-peak amplitude of the dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD" , "T_P2P" , "Epoch distance from trough to peak in the dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD" , "U" , "Linear trend correlation with epoch order" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD" , "U2" , "Quadratic trend coefficient with epoch order" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD" , "MEAN" , "Mean of the normalized smoothed dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD" , "OMEAN" , "Mean of the original smoothed dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD" , "SD" , "Standard deviation of the dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD" , "N" , "Number of epochs or sections contributing to the profile" , VT_INTEGER );

  add_table( "PSD", "CH,B,VAR,QD" , "PSD band dynamics" );
  add_var( "PSD" , "CH,B,VAR,QD" , "A_P2P" , "Peak-to-peak amplitude of the band dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD" , "T_P2P" , "Epoch distance from trough to peak in band dynamics" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD" , "U" , "Linear trend correlation with epoch order" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD" , "U2" , "Quadratic trend coefficient with epoch order" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD" , "MEAN" , "Mean of the normalized smoothed band-dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD" , "OMEAN" , "Mean of the original smoothed band-dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD" , "SD" , "Standard deviation of the band-dynamics profile" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD" , "N" , "Number of epochs or sections contributing to the profile" , VT_INTEGER );

  add_table( "PSD", "CH,F,VAR,QD,Q" , "PSD spectra dynamics quantiles" );
  add_var( "PSD" , "CH,F,VAR,QD,Q" , "OS" , "Original smoothed dynamics value at this quantile" , VT_REAL );
  add_var( "PSD" , "CH,F,VAR,QD,Q" , "SS" , "Normalized smoothed dynamics value at this quantile" , VT_REAL );

  add_table( "PSD", "CH,B,VAR,QD,Q" , "PSD band dynamics quantiles" );
  add_var( "PSD" , "CH,B,VAR,QD,Q" , "OS" , "Original smoothed band-dynamics value at this quantile" , VT_REAL );
  add_var( "PSD" , "CH,B,VAR,QD,Q" , "SS" , "Normalized smoothed band-dynamics value at this quantile" , VT_REAL );

  // dynam output (qdynam) for other commands: same layout as PSD dynamics
  for ( const auto & cs : std::vector<std::pair<std::string,std::string> >{
	  { "SIGDYN" , "CH" } , { "SO" , "CH" } , { "SPINDLES" , "CH,F" } ,
	  { "STATS" , "CH" } , { "SIGSTATS" , "CH" } , { "IRASA" , "CH,F" } ,
	  { "PSI" , "CH,F" } , { "PSI" , "CH1,CH2,F" } , { "CORREL" , "CH1,CH2" } } )
    {
      const std::string & cmd = cs.first;
      const std::string t1 = cs.second + ",VAR,QD";
      const std::string t2 = cs.second + ",VAR,QD,Q";
      add_table( cmd , t1 , "Metric dynamics across the night [dynam]" );
      add_var( cmd , t1 , "A_P2P" , "Peak-to-peak amplitude of the dynamics profile" , VT_REAL );
      add_var( cmd , t1 , "T_P2P" , "Epoch distance from trough to peak in the dynamics profile" , VT_REAL );
      add_var( cmd , t1 , "U" , "Linear trend correlation with epoch order" , VT_REAL );
      add_var( cmd , t1 , "U2" , "Quadratic trend coefficient with epoch order" , VT_REAL );
      add_var( cmd , t1 , "MEAN" , "Mean of the normalized smoothed dynamics profile" , VT_REAL );
      add_var( cmd , t1 , "OMEAN" , "Mean of the original smoothed dynamics profile" , VT_REAL );
      add_var( cmd , t1 , "SD" , "Standard deviation of the dynamics profile" , VT_REAL );
      add_var( cmd , t1 , "N" , "Number of epochs or sections contributing to the profile" , VT_INTEGER );
      add_table( cmd , t2 , "Metric dynamics quantiles [dynam]" );
      add_var( cmd , t2 , "OS" , "Original smoothed dynamics value at this quantile" , VT_REAL );
      add_var( cmd , t2 , "SS" , "Normalized smoothed dynamics value at this quantile" , VT_REAL );
    }

  //
  // CFC
  //

  add_cmd( "power" , "CFC" , "Cross-frequency coupling (GLM method)" );
  add_url( "CFC" , "cross-frequency-coupling/#cfc" );
  add_param( "CFC" , "sig" , "C3" , "Signal(s) to analyse" );
  add_param( "CFC" , "a" , "0.5,4" , "Lower (phase/amplitude-providing) frequency band (Hz)" );
  add_param( "CFC" , "b" , "12,16" , "Upper (amplitude) frequency band (Hz)" );
  add_param( "CFC" , "epoch" , "" , "Compute per-epoch output" );
  add_param( "CFC" , "ripple" , "0.02" , "Kaiser window ripple" );
  add_param( "CFC" , "tw" , "0.5" , "Filter transition width (Hz)" );

  add_table( "CFC" , "CH,FRQS" , "Whole-trace CFC metrics" );
  add_table( "CFC" , "CH,E,FRQS" , "Epoch-level CFC metrics [epoch]" );
  for ( const std::string t : { "CH,FRQS" , "CH,E,FRQS" } )
    {
      add_var( "CFC" , t , "OKAY" , "Valid GLM fit" , VT_BOOLEAN );
      add_var( "CFC" , t , "R2_PAC" , "Phase-amplitude coupling R-squared [0,1]" , VT_REAL );
      add_var( "CFC" , t , "C_AMP" , "Amplitude-amplitude coupling correlation [-1,+1]" , VT_REAL );
      add_var( "CFC" , t , "Z_AMP" , "Fisher-transformed C_AMP" , VT_REAL );
      add_var( "CFC" , t , "R2_TOT" , "Total model R-squared" , VT_REAL );
    }

  //
  // PAC
  //

  add_cmd( "power" , "PAC" , "Phase-amplitude coupling (wavelet, mean-vector-length)" );
  add_url( "PAC" , "cross-frequency-coupling/#pac" );
  add_param( "PAC" , "sig" , "C3" , "Signal(s) to analyse" );
  add_param( "PAC" , "ph" , "0.5,1,2,4" , "Phase frequencies (Hz)" );
  add_param( "PAC" , "amp" , "12,15,18" , "Amplitude frequencies (Hz)" );
  add_param( "PAC" , "nreps" , "1000" , "Number of permutation replicates" );
  add_param( "PAC" , "epoch" , "" , "Compute per-epoch output" );

  add_table( "PAC" , "CH,FRQS" , "Whole-trace PAC, per phase x amplitude frequency pair" );
  add_table( "PAC" , "CH,E,FRQS" , "Epoch-level PAC [epoch]" );
  for ( const std::string t : { "CH,FRQS" , "CH,E,FRQS" } )
    {
      add_var( "PAC" , t , "ZPAC" , "PAC (mean vector length) Z-score versus permutation null" , VT_REAL );
      add_var( "PAC" , t , "PPAC" , "Empirical permutation p-value" , VT_REAL );
    }

  //
  // PCOUPL
  //

  add_cmd( "power" , "PCOUPL" , "Generic phase/event coupling analysis" );
  add_url( "PCOUPL" , "power-spectra/#pcoupl" );
  add_verb( "PCOUPL" ,
            "Quantify how discrete events align to the phase of an oscillatory "
            "signal.\n\n"
            "PCOUPL band-pass filters the signal, extracts instantaneous phase via "
            "a Hilbert transform, and then evaluates whether event anchors occur at "
            "preferred phases more often than expected under permutation. It is a "
            "general framework for phase locking between annotations and ongoing "
            "rhythm." );

  add_param( "PCOUPL" , "sig" , "C3,C4" , "Signals" );
  add_param( "PCOUPL" , "events" , "arousal" , "One or more annotation classes" );
  add_param( "PCOUPL" , "meta" , "amp,dur" , "Numeric annotation metadata fields to summarize by phase; works with nreps=0" );
  add_param( "PCOUPL" , "lwr" , "3" , "Lower frequency for filter-Hilbert" );
  add_param( "PCOUPL" , "upr" , "8" , "Upper frequency for filter-Hilbert" );
  add_param( "PCOUPL" , "anchor" , "start" , "Optional anchor (start/middle/stop)" );
  add_param( "PCOUPL" , "nreps" , "1000" , "Number of permutations" );
  add_param( "PCOUPL" , "tw" , "0.5" , "Transition width for Kaiser window FIR" );
  add_param( "PCOUPL" , "ripple" , "0.01" , "Ripple for Kaiser window FIR" );
  add_param( "PCOUPL" , "perm-whole-trace" , "" , "Permute signals across whole recording (not within epoch)" );  
  add_param( "PCOUPL" , "fixed-epoch-dur" , "20" , "If using generic epochs, set a fixed epoch size for permutation" );
  
  add_table( "PCOUPL" , "ANNOT,CH" , "Phase coupling statistics" );
  add_var( "PCOUPL" , "ANNOT,CH" , "ANGLE" , "Mean phase angle (degrees)" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH" , "MAG", "Coupling magnitude (observed statistic)" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH" , "MAG_Z", "Permutation-based Z-score for coupling magnitude" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH" , "MAG_NULL", "Mean coupling statistic under the null" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH" , "MAG_EMP", "Empirical p-value" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH" , "PV", "Asymptotic p-value" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH" , "SIGPV_NULL", "Proportion of asymptotic p<0.05 under the null" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH" , "N" , "Number of events" , VT_INTEGER );

  add_table( "PCOUPL" , "ANNOT,CH,PHASE" , "Phase-bin overlap statistics" );
  add_var( "PCOUPL" , "ANNOT,CH,PHASE" , "OVERLAP", "Observed count of event anchors per signal phase bin" , VT_INTEGER );
  add_var( "PCOUPL" , "ANNOT,CH,PHASE" , "OVERLAP_EXP", "Expected count based on permutations" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH,PHASE" , "OVERLAP_EMP", "Empirical p-value based on permutations" , VT_REAL );
  add_var( "PCOUPL" , "ANNOT,CH,PHASE" , "OVERLAP_Z", "Z-score based on permutations" , VT_REAL );

  add_table( "PCOUPL" , "ANNOT,CH,META" , "Annotation metadata modulation by signal phase" );
  add_var( "PCOUPL" , "ANNOT,CH,META" , "META_N" , "Number of events with usable metadata" , VT_INTEGER );
  add_var( "PCOUPL" , "ANNOT,CH,META" , "META_R2" , "Descriptive R-squared of metadata regressed on sine and cosine of event phase" , VT_REAL );
  add_table( "PCOUPL" , "ANNOT,CH,META,PHASE" , "Annotation metadata by signal phase bin" );
  add_var( "PCOUPL" , "ANNOT,CH,META,PHASE" , "META_N" , "Number of events with usable metadata in the bin" , VT_INTEGER );
  add_var( "PCOUPL" , "ANNOT,CH,META,PHASE" , "META_MEAN" , "Mean metadata value in the bin" , VT_REAL );

  //
  // ASYMM
  //

  add_cmd( "exp" , "ASYMM" , "EEG asymmetry" , true );
  add_url( "ASYMM" , "power-spectra/#asymm" );
  add_verb( "ASYMM" ,
            "Compare left-versus-right spectral power across sleep states, cycles, "
            "and transitions.\n\n"
            "ASYMM relies on spectral estimates, typically from cached PSD output, "
            "and summarizes asymmetry as log-ratios between homologous channels. It "
            "can then contrast those asymmetries across wake, NREM, REM, NREM "
            "cycles, and transition-centered windows." );

  add_param( "ASYMM" , "left" , "C3" , "Left channel(s)" );
  add_param( "ASYMM" , "right" , "C4" , "Right channel(s)" );
  add_param( "ASYMM" , "nreps" , "500" , "Replicates for transition randomisation test" );
  add_param( "ASYMM" , "cache-var" , "PER" , "Cached variable (if not PSD)" );
  add_param( "ASYMM" , "epoch" , "" , "Epoch level output" );
  add_param( "ASYMM" , "trans" , "" , "Transition-centric output" );
  
  add_table( "ASYMM" , "B,CHS" , "Band-based primary asymmetry stats" );
  add_var( "ASYMM", "B,CHS" , "L_SLEEP" , "Left power during sleep" , VT_REAL );
  add_var( "ASYMM", "B,CHS" , "R_SLEEP" , "Right power during sleep" , VT_REAL );
  add_var( "ASYMM", "B,CHS" , "LR_SLEEP" , "log2(L/R) during sleep" , VT_REAL );
  add_var( "ASYMM", "B,CHS" , "LR_WAKE" , "log2(L/R) during wake" , VT_REAL );
  add_var( "ASYMM", "B,CHS" , "LR_NREM" , "log2(L/R) during NREM" , VT_REAL );
  add_var( "ASYMM", "B,CHS" , "LR_REM" , "log2(L/R) during REM" , VT_REAL );
  add_var( "ASYMM", "B,CHS" , "Z_REM" , "NREM-normalized REM log2(L/R)" , VT_REAL);
  add_var( "ASYMM", "B,CHS" , "LOGP" , "NREM-normalized REM log2(L/R) -log10(p)" , VT_REAL);
  add_var( "ASYMM", "B,CHS" , "ABS_Z_REM" , "Absolute NREM-normalized REM log2(L/R)" , VT_REAL);
  add_var( "ASYMM", "B,CHS" , "ABS_LOGP" , "Absolute NREM-normalized REM log2(L/R) -log10(p)" , VT_REAL);
  add_var( "ASYMM", "B,CHS" , "NC" , "Number of included NREM cycles" , VT_INTEGER );
  add_var( "ASYMM", "B,CHS" , "TR_NR2R_N" , "Number of NR-to-R transitions" , VT_INTEGER );
  add_var( "ASYMM", "B,CHS" , "TR_R2NR_N" , "Number of R-to-NR transitions" , VT_INTEGER );

  add_table( "ASYMM" , "F,CHS" , "Frequency-bin-based primary asymmetry stats" );
  add_var( "ASYMM", "F,CHS" , "L_SLEEP" , "Left power during sleep" , VT_REAL );
  add_var( "ASYMM", "F,CHS" , "R_SLEEP" , "Right power during sleep" , VT_REAL );
  add_var( "ASYMM", "F,CHS" , "LR_SLEEP" , "log2(L/R) during sleep" , VT_REAL );
  add_var( "ASYMM", "F,CHS" , "LR_WAKE" , "log2(L/R) during wake" , VT_REAL );
  add_var( "ASYMM", "F,CHS" , "LR_NREM" , "log2(L/R) during NREM" , VT_REAL );
  add_var( "ASYMM", "F,CHS" , "LR_REM" , "log2(L/R) during REM" , VT_REAL );
  add_var( "ASYMM", "F,CHS" , "Z_REM" , "NREM-normalized REM log2(L/R)" , VT_REAL);
  add_var( "ASYMM", "F,CHS" , "LOGP" , "NREM-normalized REM log2(L/R) -log10(p)" , VT_REAL);
  add_var( "ASYMM", "F,CHS" , "ABS_Z_REM" , "Absolute NREM-normalized REM log2(L/R)" , VT_REAL);
  add_var( "ASYMM", "F,CHS" , "ABS_LOGP" , "Absolute NREM-normalized REM log2(L/R) -log10(p)" , VT_REAL);
  add_var( "ASYMM", "F,CHS" , "NC" , "Number of included NREM cycles" , VT_INTEGER );
  add_var( "ASYMM", "F,CHS" , "TR_NR2R_N" , "Number of NR-to-R transitions" , VT_INTEGER );
  add_var( "ASYMM", "F,CHS" , "TR_R2NR_N" , "Number of R-to-NR transitions" , VT_INTEGER );

  add_table( "ASYMM" , "E,B,CHS" , "Epoch-level frequency-band output" );
  add_var( "ASYMM", "E,B,CHS" , "C" , "NREM cycle number" , VT_INTEGER );
  add_var( "ASYMM", "E,B,CHS" , "INC" , "Included in analysis, 1=Y" , VT_TEXT);  // TYPE? emits text REM_Cn/NREM_Cn/. although description says 1=Y
  add_var( "ASYMM", "E,B,CHS" , "CONSIDER" , "Considered this epoch" , VT_TEXT );
  add_var( "ASYMM", "E,B,CHS" , "L" , "Left power" , VT_REAL );
  add_var( "ASYMM", "E,B,CHS" , "R" , "Right power" , VT_REAL );
  add_var( "ASYMM", "E,B,CHS" , "LR" , "log2(L/R)" , VT_REAL );
  add_var( "ASYMM", "E,B,CHS" , "OUT" , "Flagged as outlier, 1=Y" , VT_BOOLEAN );
  add_var( "ASYMM", "E,B,CHS" , "SS" , "Sleep stage (W/R/NR)" , VT_TEXT );

  add_table( "ASYMM" , "E,F,CHS" , "Epoch-level frequency-bin output" );
  add_var( "ASYMM", "E,F,CHS" , "C" , "NREM cycle number" , VT_INTEGER );
  add_var( "ASYMM", "E,F,CHS" , "INC" , "Included in analysis, 1=Y" , VT_TEXT);  // TYPE? emits text REM_Cn/NREM_Cn/. although description says 1=Y
  add_var( "ASYMM", "E,F,CHS" , "CONSIDER" , "Considered this epoch" , VT_TEXT );
  add_var( "ASYMM", "E,F,CHS" , "L" , "Left power" , VT_REAL );
  add_var( "ASYMM", "E,F,CHS" , "R" , "Right power" , VT_REAL );
  add_var( "ASYMM", "E,F,CHS" , "LR" , "log2(L/R)" , VT_REAL );
  add_var( "ASYMM", "E,F,CHS" , "OUT" , "Flagged as outlier, 1=Y" , VT_BOOLEAN );
  add_var( "ASYMM", "E,F,CHS" , "SS" , "Sleep stage (W/R/NR)" , VT_TEXT );

  add_table( "ASYMM" , "C,B,CHS" , "Cycle-level frequency-band output" );
  add_var( "ASYMM", "C,B,CHS" , "LR_REM" , "log2(L/R) in REM" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "LR_NREM" , "log2(L/R) in NREM" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "LR_LEADING_NREM" , "log2(L/R) in leading NREM" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "LR_TRAILING_NREM" , "log2(L/R) in trailing NREM" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "Z_REM" , "Normalized REM log2(L/R)" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "P" , "REM-vs-NREM p-value" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "P_NREM" , "Leading-vs-trailing NREM p-value" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "LOGP" , "REM-vs-NREM p-value, log-scaled" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "LOGP_NREM" , "Leading-vs-trailing NREM p-value, log-scaled" , VT_REAL );
  add_var( "ASYMM", "C,B,CHS" , "N_NREM" , "Number of NREM epochs" , VT_INTEGER );
  add_var( "ASYMM", "C,B,CHS" , "N_REM" , "Number of REM epochs" , VT_INTEGER );
  add_var( "ASYMM", "C,B,CHS" , "INC" , "Includede this cycle" , VT_BOOLEAN );
  
  add_table( "ASYMM" , "C,F,CHS" , "Cycle-level frequency-bin output" );
  add_var( "ASYMM", "C,F,CHS" , "LR_REM" , "log2(L/R) in REM" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "LR_NREM" , "log2(L/R) in NREM" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "LR_LEADING_NREM" , "log2(L/R) in leading NREM" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "LR_TRAILING_NREM" , "log2(L/R) in trailing NREM" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "Z_REM" , "Normalized REM log2(L/R)" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "P" , "REM-vs-NREM p-value" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "P_NREM" , "Leading-vs-trailing NREM p-value" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "LOGP" , "REM-vs-NREM p-value, log-scaled" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "LOGP_NREM" , "Leading-vs-trailing NREM p-value, log-scaled" , VT_REAL );
  add_var( "ASYMM", "C,F,CHS" , "N_NREM" , "Number of NREM epochs" , VT_INTEGER );
  add_var( "ASYMM", "C,F,CHS" , "N_REM" , "Number of REM epochs" , VT_INTEGER );
  add_var( "ASYMM", "C,F,CHS" , "INC" , "Includede this cycle" , VT_BOOLEAN );

  add_table( "ASYMM" , "B,CHS,TR" , "Transition-based frequency-bin output" );
  add_var( "ASYMM", "B,CHS,TR" , "NR2R" , "NREM-to-REM transition means" , VT_REAL );
  add_var( "ASYMM", "B,CHS,TR" , "R2NR" , "REM-to-NREM transition means" , VT_REAL );
  add_var( "ASYMM", "B,CHS,TR" , "NR2R_Z" , "NREM-to-REM transition means, Z-score" , VT_REAL );
  add_var( "ASYMM", "B,CHS,TR" , "R2NR_Z" , "REM-to-NREM transition means, Z-score" , VT_REAL );
  
  add_table( "ASYMM" , "F,CHS,TR" , "Transition-based frequency-bin output" );
  add_var( "ASYMM", "F,CHS,TR" , "NR2R" , "NREM-to-REM transition means" , VT_REAL );
  add_var( "ASYMM", "F,CHS,TR" , "R2NR" , "REM-to-NREM transition means" , VT_REAL );
  add_var( "ASYMM", "F,CHS,TR" , "NR2R_EMP" , "NREM-to-REM transition means, null empirical expectation" , VT_REAL );
  add_var( "ASYMM", "F,CHS,TR" , "R2NR_EMP" , "REM-to-NREM transition means, null empirical expectation" , VT_REAL );

  add_table( "ASYMM" , "E" , "Epoch-level hypnogram statistic" );
  add_var( "ASYMM", "E" , "STAGE" , "Sleep stage (text value)" , VT_TEXT );
  add_var( "ASYMM", "E" , "STAGE_N" , "Numeric encoding of sleep stage" , VT_INTEGER );
  add_var( "ASYMM", "E" , "OSTAGE" , "Original stage label (before modifications)" , VT_TEXT );
  add_var( "ASYMM", "E" , "MINS" , "Elapsed time from start of EDF (minutes)" , VT_REAL );
  add_var( "ASYMM", "E" , "START_SEC" , "Start time (seconds since start of EDF)" , VT_REAL );
  add_var( "ASYMM", "E" , "CLOCK_TIME" , "Clock time hh:mm:ss" , VT_TEXT );

  //
  // FIP
  //

  add_cmd( "power" , "FIP" , "Frequency/interval transformation" );
  add_url( "FIP" , "psc/#fip" );
  add_verb( "FIP" ,
            "Map signal power into a joint frequency-by-interval representation.\n\n"
            "FIP uses a continuous-wavelet style representation to summarize how "
            "oscillatory structure varies jointly over frequency and characteristic "
            "time interval or cycle count. It is useful when a simple band-power "
            "summary is too coarse and the target phenomenon spans both time and "
            "frequency scales. Connected power excursions contribute their incremental power by duration. "
            "Excursions touching either segment edge are censored. Contiguous segments are transformed independently. "
            "FIP reports mean incremental power over eligible samples, and ZIP reports "
            "the fraction of retained mass at a frequency." );

  add_param( "FIP" , "sig" , "C3,C4" , "Channels to analyse" );
  add_param( "FIP" , "t-lwr" , "0.1" , "Lower duration bound in seconds" );
  add_param( "FIP" , "t-upr" , "4" , "Exclusive upper duration bound in seconds" );
  add_param( "FIP" , "t-inc" , "0.1" , "Duration bin width in seconds" );
  add_param( "FIP" , "f-lwr" , "1" , "Lower frequency bound in Hz" );
  add_param( "FIP" , "f-upr" , "20" , "Upper frequency bound in Hz" );
  add_param( "FIP" , "f-inc" , "1" , "Linear frequency increment in Hz" );
  add_param( "FIP" , "f-log" , "20" , "Number of log-spaced frequencies, including both bounds" );
  add_param( "FIP" , "by-cycles" , "" , "Express durations in nominal cycles (duration times center frequency)" );
  add_param( "FIP" , "c-lwr" , "1" , "Lower duration bound in cycles" );
  add_param( "FIP" , "c-upr" , "7" , "Exclusive upper duration bound in cycles" );
  add_param( "FIP" , "c-inc" , "1" , "Duration bin width in cycles" );
  add_param( "FIP" , "cycles" , "7" , "Use this many cycles to set Morlet width. Omit for frequency-dependent FWHM. Zero selects envelope mode" );
  add_param( "FIP" , "envelope" , "" , "Analyse spline envelopes and rescaled raw signal in place of the CWT" );
  add_param( "FIP" , "th" , "0" , "Power floor as a multiple of the segment mean after transformations" );
  add_param( "FIP" , "log" , "" , "Apply signed log(1 + abs(value)) before normalization and thresholding" );
  add_param( "FIP" , "norm" , "" , "Min-max scale each contiguous segment and frequency to [0,1]" );
  add_param( "FIP" , "verbose" , "" , "Log analysed segments and frequencies" );
  add_param( "FIP" , "annot" , "N2,N3" , "Stratify by annotation class. Assign mass in proportion to overlapping samples, keeping each excursion's full duration. Point annotations have zero exposure" );
  add_param( "FIP" , "annot-contained" , "" , "Count only excursions fully contained in a single instance of the requested annotation class" );

  add_param( "FIP" , "surrogates" , "20" , "Generate this many spectrum-matched phase-randomized signals; defaults to off" );
  add_param( "FIP" , "surrogate-seed" , "1" , "Nonnegative random seed for surrogate phases" );
  add_param( "FIP" , "surrogate-quiet" , "" , "Suppress surrogate progress messages" );
  add_param( "FIP" , "surrogate-blocks" , "N2" , "Annotation classes whose nonoverlapping intervals define randomization blocks. Other samples remain unchanged" );

  add_table( "FIP" , "CH,TBIN,F" , "F/I plot" );
  add_var( "FIP", "CH,TBIN,F" , "FIP" , "Mean incremental power in the duration bin over eligible samples" , VT_REAL );
  add_var( "FIP", "CH,TBIN,F" , "ZIP" , "Share of retained mass in the duration bin, missing when the row has zero mass" , VT_REAL );

  add_table( "FIP" , "CH,ANNOT,F,TBIN" , "Frequency/interval plot stratified by annotation class" );
  add_var( "FIP", "CH,ANNOT,F,TBIN", "FIP", "Mean incremental power per eligible annotated sample", VT_REAL );
  add_var( "FIP", "CH,ANNOT,F,TBIN", "ZIP", "Share of retained mass in the duration bin", VT_REAL );
  add_table( "FIP" , "CH,ANNOT,F" , "Eligible exposure by annotation class" );
  add_var( "FIP", "CH,ANNOT,F", "SEC", "Seconds of eligible annotated samples, counting same-class overlap once", VT_REAL );
  add_var( "FIP", "CH,ANNOT,F", "N", "Number of annotation instances with eligible samples", VT_INTEGER );

  for (const auto & strata : {"CH,TBIN,F", "CH,ANNOT,F,TBIN"})
    {
      add_var( "FIP", strata, "FIP_NULL", "Mean FIP across phase-randomized replicates", VT_REAL );
      add_var( "FIP", strata, "FIP_DIFF", "Observed FIP minus the surrogate mean", VT_REAL );
    }

  //
  // FFT
  //

  add_cmd( "power"   , "FFT" , "Discrete Fourier Transform" );
  add_url( "FFT" , "power-spectra/#fft" );
  add_verb( "FFT" ,
            "Compute the direct discrete Fourier transform of the selected signals.\n\n"
            "Unlike Welch-style PSD estimation, FFT here exposes the raw spectral "
            "decomposition of the current trace, including real and imaginary "
            "coefficients as well as amplitude and PSD-derived summaries. It is most "
            "useful when you want the transform itself rather than a smoothed "
            "spectral estimate." );
  add_param( "FFT" , "sig" , "C3,C4" , "Channels to analyse" );
  add_param( "FFT" , "verbose" , "" , "Additional output variables" );

  add_table( "FFT" , "CH,F", "Channel-wise power spectra" );
  add_var( "FFT" , "CH,F" , "PSD" , "Power spectral density" , VT_REAL );
  add_var( "FFT" , "CH,F" , "DB" , "10log10(PSD)" , VT_REAL );
  add_var( "FFT" , "CH,F" , "RE" , "Real value of transform" , VT_REAL );
  add_var( "FFT" , "CH,F" , "IM" , "Imaginary value of transform" , VT_REAL );
  add_var( "FFT" , "CH,F" , "UNNORM_AMP" , "Unnormalized amplitude" , VT_REAL );
  add_var( "FFT" , "CH,F" , "NORM_AMP" , "Normalized amplitude" , VT_REAL );

  //
  // MTM
  //

  add_cmd( "power"   , "MTM" , "Power spectral density estimation (Welch)" );
  add_url( "MTM" , "power-spectra/#mtm" );
  add_verb( "MTM" ,
            "Estimate spectra with the multitaper method.\n\n"
            "MTM replaces a single taper with a set of orthogonal Slepian tapers, "
            "computes a spectrum under each taper, and combines them for a lower-"
            "variance estimate with good leakage control. Luna can summarize the "
            "result as whole-record spectra, band power, segment-level output, and "
            "spectral-shape statistics." );

  add_param( "MTM" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "MTM" , "min" , "0.5" ,   "Lower frequency range" );
  add_param( "MTM" , "max" , "100" ,   "Upper frequency range" );
  add_param( "MTM" , "segment-sec" , "30" , "Segment size, seconds" );
  add_param( "MTM" , "segment-inc" , "30" ,   "Segment step, seconds" );
  add_param( "MTM" , "dB" , "" , "Decibel scale output" );
  add_param( "MTM" , "epoch" , "" , "Report per-epoch statistics" );
  
  add_table( "MTM" , "CH" , "Whole-night, per-channel stats" );
  add_var( "MTM" , "CH" , "SPEC_SLOPE" , "Spectral slope" , VT_REAL );
  add_var( "MTM" , "CH" , "SPEC_SLOPE_N" , "Spectral slope number of points" , VT_INTEGER );
  add_var( "MTM" , "CH" , "SPEC_SLOPE_MD" , "Spectral slope (median)" , VT_REAL );
  add_var( "MTM" , "CH" , "SPEC_SLOPE_MN" , "Spectral slope (mean over epochs)" , VT_REAL );
  add_var( "MTM" , "CH" , "SPEC_SLOPE_SD" , "Spectral slope (SD over epochs)" , VT_REAL );
  add_var( "MTM" , "CH" , "SPEC_INTERCEPT" , "Spectral slope intercept" , VT_REAL );
  add_var( "MTM" , "CH" , "SPEC_RSQ" , "Spectral slope R-sq" , VT_REAL );
  add_var( "MTM" , "CH" , "WREL_PK_FREQ" , "WREL peak (frequency)" , VT_REAL );
  add_var( "MTM" , "CH" , "WREL_PK_AMPL" , "WREL peak (amplitude)" , VT_REAL );
  add_var( "MTM" , "CH" , "WMTM_PK_FREQ" , "WMTM peak (frequency)" , VT_REAL );
  add_var( "MTM" , "CH" , "WMTM_PK_AMPL" , "WMTM peak (amplitude)" , VT_REAL );
  add_var( "MTM" , "CH" , "MTM_PK_FREQ" , "MTM peak (frequency)" , VT_REAL );
  add_var( "MTM" , "CH" , "MTM_PK_AMPL" , "MTM peak (amplitude)" , VT_REAL );


  add_table( "MTM", "CH,SEG", "Segment timing details" );
  add_var( "MTM" , "CH,SEG" , "START" , "Start time (seconds)" , VT_REAL );
  add_var( "MTM" , "CH,SEG" , "STOP" , "Stop time (seconds)" , VT_REAL);
  add_var( "MTM" , "CH,SEG" , "DISC" , "Spans a discontinuity (0/1=N/Y)" , VT_BOOLEAN);
  add_var( "MTM" , "CH,SEG" , "SPEC_SLOPE" , "Spectral slope (segment-level, with slope and segment-output)" , VT_REAL );
  add_var( "MTM" , "CH,SEG" , "SPEC_INTERCEPT" , "Spectral slope intercept (segment-level)" , VT_REAL );
  add_var( "MTM" , "CH,SEG" , "SPEC_RSQ" , "Spectral slope R-sq (segment-level)" , VT_REAL );
  add_var( "MTM" , "CH,SEG" , "SPEC_SLOPE_N" , "Spectral slope number of points (segment-level)" , VT_INTEGER );

  add_table( "MTM" , "CH,B,SEG" , "Segment-level, per-channel band power (segment-output)" );
  add_var( "MTM" , "CH,B,SEG" , "MTM" , "Band power" , VT_REAL );
  add_var( "MTM" , "CH,B,SEG" , "REL" , "Relative band power" , VT_REAL );
  
  add_table( "MTM" , "CH,F" , "Whole-night, per-channel power" );
  add_var( "MTM" , "CH,F" , "MTM" , "Power" , VT_REAL );
  add_var( "MTM" , "CH,F" , "MTM_MD" , "Median power" , VT_REAL );
  add_var( "MTM" , "CH,F" , "MTM_SD" , "Power SD" , VT_REAL );
  add_var( "MTM" , "CH,F" , "WMTM" , "Weighted power (variable epoch size)" , VT_REAL );
  add_var( "MTM" , "CH,F" , "WREL" , "Weighted relative power (variable epoch size)" , VT_REAL );


  add_table( "MTM" , "CH,B1,B2" , "Whole-night, per-channel bandpower ratios" );
  add_var( "MTM" , "CH,B1,B2" , "RATIO" , "Band power ratio" , VT_REAL );
  add_var( "MTM" , "CH,B1,B2" , "RATIO_MD" , "Median band power ratio" , VT_REAL );
  add_var( "MTM" , "CH,B1,B2" , "RATIO_SD" , "Band power ratio SD" , VT_REAL );

  add_table( "MTM" , "CH,B" , "Whole-night, per-channel bandpower" );
  add_var( "MTM" , "CH,B" , "MTM" , "Band power" , VT_REAL ); 
  add_var( "MTM" , "CH,B" , "MTM_MD" , "Median band power" , VT_REAL ); 
  add_var( "MTM" , "CH,B" , "MTM_SD" , "Band power SD" , VT_REAL ); 
  add_var( "MTM" , "CH,B" , "REL" , "Relative band power" , VT_REAL ); 
  add_var( "MTM" , "CH,B" , "REL_MD" , "Median relative band power" , VT_REAL ); 
  add_var( "MTM" , "CH,B" , "REL_SD" , "Relative band power SD" , VT_REAL ); 
  add_var( "MTM" , "CH,B" , "SPECCV" , "Spectral CV" , VT_REAL );
  add_var( "MTM" , "CH,B" , "SPECCV_MD" , "Median spectral CV" , VT_REAL );
  add_var( "MTM" , "CH,B" , "SPECKURT" , "Spectral kurtosis" , VT_REAL );
  add_var( "MTM" , "CH,B" , "SPECKURT_MD" , "Median spectral kurtosis" , VT_REAL );
  add_var( "MTM" , "CH,B" , "SPECSKEW" , "Spectral skewness" , VT_REAL );
  add_var( "MTM" , "CH,B" , "SPECSKEW_MD" , "Median spectral skewness" , VT_REAL );

  add_table( "MTM" , "B" , "Whole-night, misc channel-averaged band metrics" );
  add_var( "MTM" , "B" , "SPECCV" , "Spectral CV" , VT_REAL );
  add_var( "MTM" , "B" , "SPECCV_MD" , "Median spectral CV" , VT_REAL );
  add_var( "MTM" , "B" , "SPECKURT" , "Spectral kurtosis" , VT_REAL );
  add_var( "MTM" , "B" , "SPECKURT_MD" , "Median spectral kurtosis" , VT_REAL );
  add_var( "MTM" , "B" , "SPECSKEW" , "Spectral skewness" , VT_REAL );
  add_var( "MTM" , "B" , "SPECSKEW_MD" , "Median spectral skewness" , VT_REAL );

  add_table( "MTM" , "CH,SP,TAPER" , "Taper coefficients" );
  add_var( "MTM" , "CH,SP,TAPER" , "W" , "Weight" , VT_REAL );

  add_table( "MTM" , "CH,TAPER" , "Taper lambdas" );
  add_var( "MTM" , "CH,TAPER" , "LAMBDA" , "Lambda" , VT_REAL );

  add_table( "MTM" , "CH,F,SEG" , "Whole-night, per-channel per-epoch power" );
  add_var( "MTM" , "CH,F,SEG" , "MTM" , "Power" , VT_REAL );
  set_compressed( "MTM" , tfac_t( "CH,F,SEG" ) );

  //
  // IRASA
  //

  add_cmd( "power"   , "IRASA" , "Irregular-Resampling Auto-Spectral Analysis (IRASA)" );
  add_url( "IRASA" , "power-spectra/#irasa" );
  add_verb( "IRASA" ,
            "Separate periodic oscillatory peaks from the aperiodic 1/f-like "
            "background using IRASA.\n\n"
            "IRASA repeatedly resamples the signal by non-integer factors, which "
            "shifts narrowband oscillations while leaving the fractal background more "
            "stable. By combining these spectra, Luna estimates distinct periodic and "
            "aperiodic components and their associated spectral slopes." );

  add_param( "IRASA" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "IRASA" , "lwr" , "1" ,   "Lower frequency range" );
  add_param( "IRASA" , "upr" , "30" ,   "Upper frequency range" );
  add_param( "IRASA" , "h-min" , "1.05" , "Minimum h" );
  add_param( "IRASA" , "h-max" , "1.95" , "Maximum h" );
  add_param( "IRASA" , "h-cnt" , "19" , "Number of h steps (min-max)" );
  add_param( "IRASA" , "segment-sec" , "4" , "Welch segment length in seconds" );
  add_param( "IRASA" , "segment-overlap" , "2" , "Welch segment overlap in seconds" );
  add_param( "IRASA" , "segment-mean" , "" , "Use mean rather than median across Welch segments" );
  add_param( "IRASA" , "epoch-mean" , "" , "Use mean rather than median across epochs" );
  add_param( "IRASA" , "no-window" , "" , "Do not window Welch segments" );
  add_param( "IRASA" , "hann" , "" , "Use a Hann window" );
  add_param( "IRASA" , "hamming" , "" , "Use a Hamming window (default)" );
  add_param( "IRASA" , "tukey50" , "" , "Use a Tukey(50%) window" );
  add_param( "IRASA" , "fast" , "" , "Use fast linear resampling" );
  add_param( "IRASA" , "threads" , "4" , "Compute the up/down-sampled spectra on this many threads (default 1)" );
  add_param( "IRASA" , "band" , "yes" , "Report complete standard band-power summaries within lwr/upr (use band=no to disable)" );
  add_param( "IRASA" , "slow" , "0.5-1" , "Override the slow-wave band" );
  add_param( "IRASA" , "delta" , "1-4" , "Override the delta band" );
  add_param( "IRASA" , "theta" , "4-8" , "Override the theta band" );
  add_param( "IRASA" , "alpha" , "8-12" , "Override the alpha band" );
  add_param( "IRASA" , "sigma" , "12-15" , "Override the sigma band" );
  add_param( "IRASA" , "slow-sigma" , "10-13" , "Override the slow-sigma band" );
  add_param( "IRASA" , "fast-sigma" , "13-15" , "Override the fast-sigma band" );
  add_param( "IRASA" , "beta" , "15-30" , "Override the beta band" );
  add_param( "IRASA" , "gamma" , "30-50" , "Override the gamma band" );
  add_param( "IRASA" , "total" , "0.5-50" , "Override the TOTAL band" );
  add_param( "IRASA" , "dB" , "" , "Report APER in dB, plus PER_DB (when positive) and PER_EXCESS_DB" );
  add_param( "IRASA" , "epoch" , "" , "Report per-epoch spectral statistics" );
  
  add_table( "IRASA" , "CH" , "Whole-night, per-channel stats" );
  add_var( "IRASA" , "CH" , "SPEC_SLOPE" , "Spectral slope" , VT_REAL );
  add_var( "IRASA" , "CH" , "SPEC_SLOPE_N" , "Spectral slope number of points" , VT_INTEGER );
  add_var( "IRASA" , "CH" , "SPEC_INTERCEPT" , "Spectral slope intercept" , VT_REAL );
  add_var( "IRASA" , "CH" , "SPEC_RSQ" , "Spectral slope R-sq" , VT_REAL );

  add_table( "IRASA" , "CH,E" , "Per-epoch, per-channel stats" );
  add_var( "IRASA" , "CH,E" , "SPEC_SLOPE" , "Spectral slope" , VT_REAL );
  add_var( "IRASA" , "CH,E" , "SPEC_SLOPE_N" , "Spectral slope number of points" , VT_INTEGER );
  add_var( "IRASA" , "CH,E" , "SPEC_INTERCEPT" , "Spectral slope intercept" , VT_REAL );
  add_var( "IRASA" , "CH,E" , "SPEC_RSQ" , "Spectral slope R-sq" , VT_REAL );

  add_table( "IRASA" , "CH,B" , "Whole-night, per-channel IRASA band power" );
  add_var( "IRASA" , "CH,B" , "PSD" , "Original PSD band power" , VT_REAL );
  add_var( "IRASA" , "CH,B" , "APER" , "Aperiodic component band power" , VT_REAL );
  add_var( "IRASA" , "CH,B" , "PER" , "Signed periodic residual band power, PSD minus APER (linear output)" , VT_REAL );
  add_var( "IRASA" , "CH,B" , "PER_DB" , "Periodic residual band power in dB (dB output; only when positive)" , VT_REAL );
  add_var( "IRASA" , "CH,B" , "PER_EXCESS_DB" , "Band-level periodic excess: 10log10(PSD / APER) (dB output)" , VT_REAL );

  add_table( "IRASA" , "CH,B,E" , "Epoch-level, per-channel IRASA band power" );
  add_var( "IRASA" , "CH,B,E" , "PSD" , "Original PSD band power" , VT_REAL );
  add_var( "IRASA" , "CH,B,E" , "APER" , "Aperiodic component band power" , VT_REAL );
  add_var( "IRASA" , "CH,B,E" , "PER" , "Signed periodic residual band power, PSD minus APER (linear output)" , VT_REAL );
  add_var( "IRASA" , "CH,B,E" , "PER_DB" , "Periodic residual band power in dB (dB output; only when positive)" , VT_REAL );
  add_var( "IRASA" , "CH,B,E" , "PER_EXCESS_DB" , "Band-level periodic excess: 10log10(PSD / APER) (dB output)" , VT_REAL );

  add_table( "IRASA" , "CH,F" , "Whole-night, per-channel spectral components" );
  add_var( "IRASA" , "CH,F" , "APER" , "Aperiodic PSD component (dB with dB)" , VT_REAL );
  add_var( "IRASA" , "CH,F" , "PER" , "Periodic residual PSD component, PSD minus APER (linear output)" , VT_REAL );
  add_var( "IRASA" , "CH,F" , "PER_DB" , "Periodic residual PSD component in dB (dB output; only when positive)" , VT_REAL );
  add_var( "IRASA" , "CH,F" , "PER_EXCESS_DB" , "Periodic excess relative to APER: 10log10(PSD / APER) (dB output)" , VT_REAL );
  add_var( "IRASA" , "CH,F" , "LOGF" , "Natural-log frequency (dB output)" , VT_REAL );

  add_table( "IRASA" , "CH,E,F" , "Epoch-level, per-channel spectral components" );
  add_var( "IRASA" , "CH,E,F" , "APER" , "Aperiodic PSD component (dB with dB)" , VT_REAL );
  add_var( "IRASA" , "CH,E,F" , "PER" , "Periodic residual PSD component, PSD minus APER (linear output)" , VT_REAL );
  add_var( "IRASA" , "CH,E,F" , "PER_DB" , "Periodic residual PSD component in dB (dB output; only when positive)" , VT_REAL );
  add_var( "IRASA" , "CH,E,F" , "PER_EXCESS_DB" , "Periodic excess relative to APER: 10log10(PSD / APER) (dB output)" , VT_REAL );
  add_var( "IRASA" , "CH,E,F" , "LOGF" , "Natural-log frequency (dB output)" , VT_REAL );
  set_compressed( "IRASA" , tfac_t( "CH,E,F" ) );

  //
  // MSE
  //

  add_cmd( "power" , "MSE" , "Multi-scale entropy statistics" );
  add_url( "MSE" , "power-spectra/#mse" );
  add_verb( "MSE" ,
            "Estimate sample-entropy style complexity across multiple temporal "
            "scales.\n\n"
            "MSE progressively coarse-grains the signal and then computes entropy at "
            "each scale. This gives a scale-dependent view of irregularity, helping "
            "distinguish short-timescale noise-like variability from more structured "
            "longer-timescale dynamics." );

  add_param( "MSE" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "MSE" , "m" , "3" , "Embedding dimension (default 2)" );
  add_param( "MSE" , "r" , "0.2" , "Matching tolerance in standard deviation units (default 0.15)" );
  add_param( "MSE" , "s" , "1,15,2" , "Consider scales 1 to 15, in steps of 2 (default 1 to 10 in steps of 1)" );
  add_param( "MSE" , "verbose" , "" , "Emit epoch-level MSE statistics" );
  
  add_table( "MSE" , "CH,SCALE" , "MSE per channel and scale" );
  add_var( "MSE" , "CH,SCALE" , "MSE" , "Multi-scale entropy" , VT_REAL );

  add_table( "MSE" , "CH,E,SCALE" , "MSE per epoch, channel and scale" );
  add_var( "MSE" , "CH,E,SCALE" , "MSE" , "Multi-scale entropy" , VT_REAL );

  //
  // LZW
  //

  add_cmd( "power" , "LZW" , "LZW compression index" );
  add_url( "LZW" , "power-spectra/#lzw" );
  add_verb( "LZW" ,
            "Estimate signal complexity using an Lempel-Ziv-Welch compression "
            "measure.\n\n"
            "The signal is coarse-grained and discretized into bins, then encoded "
            "with an LZW-style parsing scheme. More compressible sequences yield "
            "lower complexity, whereas less predictable sequences yield higher "
            "complexity." );

  add_param( "LZW" , "nsmooth" , "2" , "Coarse-graining parameter (similar to scale s in MSE)" );
  add_param( "LZW" , "nbins" , "5" , "Matching tolerance in standard deviation units (default 10)" );
  add_param( "LZW" , "epoch" , "" , "Emit epoch-level LZW statistics" );

  add_table( "LZW" , "CH" , "LZW per channel" );
  add_var( "LZW" , "CH" , "LZW" , "Compression index" , VT_REAL );

  add_table( "LZW" , "CH,E" , "LZW per channel, per epoch" );
  add_var( "LZW" , "CH,E" , "LZW" , "Compression index" , VT_REAL );

  //
  // HILBERT
  //

  add_cmd( "power" , "HILBERT" , "Applies filter-Hilbert transform" );
  add_url( "HILBERT" , "power-spectra/#hilbert" );
  add_verb( "HILBERT" ,
            "Construct the analytic signal in a chosen band using a band-pass filter "
            "followed by a Hilbert transform.\n\n"
            "The method first isolates the target band with an FIR filter and then "
            "computes the analytic representation, from which Luna derives the "
            "instantaneous magnitude envelope and, optionally, instantaneous phase." );

  add_param( "HILBERT" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "HILBERT" , "f" , "0.5,4" , "Lower and upper transition frequencies" );
  add_param( "HILBERT" , "ripple" , "0.01" , "FIR filter ripple (as proportion)" );
  add_param( "HILBERT" , "tw" , "0.5" , "Transition width (in Hz)" );
  add_param( "HILBERT" , "tag" , "v1" , "Optional tag to be added to new signals" );
  add_param( "HILBERT" , "phase" , "" , "As well as magnitude, generate signal with instantaneous phase" );

  //
  // CWT
  //

  add_cmd( "power" , "CWT" , "Applies a continuous wavelet transform (convolution with a complex Morlet wavelet)" );
  add_url( "CWT" , "power-spectra/#cwt" );
  add_verb( "CWT" ,
            "Apply a complex Morlet continuous wavelet transform to the signal.\n\n"
            "CWT measures oscillatory activity by convolving the signal with a "
            "localized wavelet centered at the requested frequency. Compared with a "
            "fixed-window Fourier approach, this gives a more explicitly "
            "time-localized analytic representation and can emit both magnitude and "
            "phase channels." );

  add_param( "CWT" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "CWT" , "fc" , "15" , "Wavelet center frequency" );
  add_param( "CWT" , "cycles" , "12" , "Bandwidth of the wavelet (number of cycles, default 7)" );
  add_param( "CWT" , "tag" , "v1" , "Additional tag to be added to the new signal" );
  add_param ( "CWT" , "phase" , "" , "Generate a second new signal with wavelet's phase" );

  //
  // CWT-DESIGN
  //

  add_cmd( "power" , "CWT-DESIGN" , "Display the properties of a complex Morlet wavelet transform" );
  add_url( "CWT-DESIGN" , "power-spectra/#cwt-design" );
  add_verb( "CWT-DESIGN" ,
            "Inspect the effective time- and frequency-domain properties of a "
            "Morlet wavelet before applying it.\n\n"
            "This command reports the wavelet coefficients and frequency response for "
            "a chosen center frequency and cycle count, helping you understand the "
            "trade-off between temporal precision and spectral precision." );

  add_param( "CWT-DESIGN" , "fs" , "200" , "Sampling rate" );
  add_param( "CWT-DESIGN" , "fc" , "15" , "Wavelet center frequency" );
  add_param( "CWT-DESIGN" , "cycles" , "7" , "Bandwidth of the wavelet (number of cycles)" );
  add_param( "CWT-DESIGN" , "fwhm" , "2" , "Alternative frequency-domain full-width at half maximum" );
  add_param( "CWT-DESIGN" , "len" , "20" , "Wavelet length in seconds for fwhm mode" );

  add_table( "CWT-DESIGN" , "PARAM" , "Wavelet summary statistics" );
  add_var( "CWT-DESIGN" , "PARAM" , "FWHM" , "Empirical time-domain full-width at half maximum [fwhm]" , VT_REAL );
  add_var( "CWT-DESIGN" , "PARAM" , "FWHM_F" , "Frequency-domain full-width at half maximum" , VT_REAL );
  add_var( "CWT-DESIGN" , "PARAM" , "FWHM_LWR" , "Lower half-maximum frequency" , VT_REAL );
  add_var( "CWT-DESIGN" , "PARAM" , "FWHM_UPR" , "Upper half-maximum frequency" , VT_REAL );

  add_table( "CWT-DESIGN" , "PARAM,F" , "Frequency response for wavelet" );
  add_var( "CWT-DESIGN" , "PARAM,F" , "MAG" , "Magnitude of response (arbitrary units)" , VT_REAL );

  add_table( "CWT-DESIGN" , "PARAM,SEC" , "Wavelet coefficients" );
  add_var( "CWT-DESIGN" , "PARAM,SEC" , "REAL" , "Real part of wavelet" , VT_REAL );
  add_var( "CWT-DESIGN" , "PARAM,SEC" , "IMAG" , "Imaginary part of wavelet" , VT_REAL );

  //
  // 1FNORM
  //

  add_cmd( "power" , "1FNORM" , "Applies a differentiator filter to remove 1/f trends in signals" );
  add_url( "1FNORM" , "power-spectra/#1fnorm" );
  add_verb( "1FNORM" ,
            "Apply a differentiator-style normalization intended to attenuate broad "
            "1/f structure in the signal.\n\n"
            "This operation emphasizes faster fluctuations relative to the slower "
            "background trend, making subsequent oscillatory analyses less dominated "
            "by low-frequency power-law structure." );

  add_param( "1FNORM" , "sig" , "C3,C4" , "Restrict analysis to these channels" );

  //
  // TV
  //

  add_cmd( "power" , "TV" , "Applies of fast algorithm for 1D total variation denoising" );

  add_url( "TV" , "power-spectra/#tv" );
  add_verb( "TV" ,
            "Denoise a signal with one-dimensional total-variation regularization.\n\n"
            "TV denoising finds a piecewise-smooth approximation that balances data "
            "fidelity against the total amount of variation. It is especially useful "
            "for suppressing high-frequency noise while preserving sharper edges than "
            "a conventional linear smoother." );

  add_param( "TV" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "TV" , "lambda" , "10" , "Smoothing parameter (0 to infinity)" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // NREM TRANSIENTS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // SPINDLES
  //

  add_cmd( "trans" , "SPINDLES" , "Sleep spindle detection" );
  add_url( "SPINDLES" , "spindles-so/#spindles" );
  add_verb( "SPINDLES" ,
            "Detect sleep spindles from one or more EEG channels using a "
            "wavelet-based detector centered on one or more target spindle "
            "frequencies.\n\n"
            "In the default mode, SPINDLES computes a band-limited CWT signal, "
            "smooths it in time, and applies primary and boundary thresholds to "
            "define candidate spindle cores and flanking intervals. Final events "
            "must then satisfy duration and quality-control rules, and Luna "
            "reports summary, epoch-level, and optionally per-spindle metrics "
            "such as amplitude, duration, frequency, symmetry, chirp, and "
            "integrated spindle activity.\n\n"
            "Variants include scanning a frequency grid, using an alternate "
            "wavelet width specification, estimating empirical thresholds, "
            "starting from precomputed spindle annotations, merging detections "
            "into m-spindles, caching peaks or midpoints, and adding spindle "
            "annotations or PDF/FTR exports.\n\n"
            "If the so option is given, SPINDLES first calls the SO detector on "
            "the same record, then adds spindle/SO overlap and phase-coupling "
            "analyses. Those outputs summarize whether spindles occur within "
            "detected slow oscillations, at what SO phase they occur, and how "
            "that coupling compares to permutation-based null distributions." );

  add_param( "SPINDLES" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "SPINDLES" , "fc" , "11,15" , "Restrict analysis to these channels (otherwise, all channels are included)" );
  add_param( "SPINDLES" , "fwhm" , "1.5" , "Specify the wavelet width as FWHM instead of number of cycles" );
  add_param( "SPINDLES" , "cycles" , "12" , "Number of cycles (default 7)" );
  add_param( "SPINDLES" , "precomputed" , "SP" , "Use precomputed spindle annotations instead of detecting new spindles" );
  add_param( "SPINDLES" , "th" , "6" , "Multiplicative threshold for core spindle detection (default 4.5)" );
  add_param( "SPINDLES" , "th2" , "3" , "Multiplicative threshold for non-core spindle detection (default=2)" );
  add_param( "SPINDLES" , "median" , "" , "Flag to indicate that the median, not mean, is used for thresholding" );
  add_param( "SPINDLES" , "winsor" , "4" , "Winsorize extreme coefficients before thresholding" );
  add_param( "SPINDLES" , "zpks" , "30" , "Use smoothed z-score peaks rather than averaged CWT as the detection statistic" );
  add_param( "SPINDLES" , "influence" , "0.01" , "Influence parameter for z-score peak detection" );
  add_param( "SPINDLES" , "q" , "0.3" , "Quality metric criterion for individual spindles (default 0)" );

  add_param( "SPINDLES" , "fc-lower" , "9" , "Lower limit if iterating over multiple F_C values" );
  add_param( "SPINDLES" , "fc-upper" , "16" , "Upper limit if iterating over multiple F_C values" );
  add_param( "SPINDLES" , "fc-step" , "2" , "Increment step if iterating over multiple F_C values" );
  add_param( "SPINDLES" , "th-max" , "10" , "Maximum threshold for spindle core (default: none)" );
  add_param( "SPINDLES" , "min" , "1" , "Minimum duration for an entire spindle (default 0.5 seconds)" );
  add_param( "SPINDLES" , "min0" , "0.3" , "Minimum duration for a spindle core (default 0.3 seconds)" );
  add_param( "SPINDLES" , "max" , "2" , "Maximum duration for an entire spindle (default 3 seconds)" );
  add_param( "SPINDLES" , "win" , "0.2" , "Smoothing window for wavelet coefficients (default 0.1 seconds)" );
  add_param( "SPINDLES" , "local" , "120" , "Use local window (in seconds) to define baseline for spindle detection" );

  add_param( "SPINDLES" , "epoch" , "" , "Show epoch-level counts" );
  add_param( "SPINDLES" , "per-spindle" , "" , "Show per-spindle output" );
  add_param( "SPINDLES" , "per-so" , "" , "When using so, show per-SO output from the embedded SO detector" );
  add_param( "SPINDLES" , "so-verbose" , "" , "When using so, show verbose per-SO/epoch output from the embedded SO detector" );
  add_param( "SPINDLES" , "dynam" , "" , "Add per-epoch summaries suitable for ultradian dynamics analyses" );
  add_param( "SPINDLES" , "evtdyn" , "" , "Add event-level dynamics summaries under DYN=EVTDYN" );
  add_param( "SPINDLES" , "evtdyn-vars" , "AMP,FFT,DUR" , "Spindle properties to summarize with evtdyn" );
  add_param( "SPINDLES" , "evtdyn-bg" , "N2,N3" , "Annotation classes defining eligible evtdyn background time" );
  add_param( "SPINDLES" , "evtdyn-bg-none" , "T" , "Ignore evtdyn background masks and use the whole timeline" );
  add_param( "SPINDLES" , "evtdyn-hypno" , "F" , "Do not use existing sleep-stage/cycle annotations for evtdyn" );
  
  add_param( "SPINDLES" , "empirical" , "" , "Empirically determine thresholds" );
  hidden_param( "SPINDLES" , "set-empirical" , "" , "Use empirically determined thresholds for spindle detection" );
  hidden_param( "SPINDLES" , "verbose-empirical" , "" , "Output extensive information on threshold estimation" );

  add_param( "SPINDLES" , "merge" , "0.2", "Merge two putative spindles if within this interval (default 0.5 seconds)" );
  add_param( "SPINDLES" , "collate" , "" , "Within each channel, collate overlapping spindles of similar frequencies" );
  add_param( "SPINDLES" , "collate-channels" , "" , "As above, except merge across channels also" );
  add_param( "SPINDLES" , "th-frq" , "1" , "Frequency criterion for merging spindles (default 2 Hz)" );
  add_param( "SPINDLES" , "list-all-spindles" , "" , "List all spindles that comprise each m-spindle" );

  add_param( "SPINDLES" , "th-interval" , "0.5" , "Merge if the ratio of intersection to union is at least this (default 0, i.e. any overlap)" );
  hidden_param( "SPINDLES" , "th-interval-cross-channel" , "" , "not currently used" );
  hidden_param( "SPINDLES" , "th-interval-within-channel" , "" , "not currently used" );
  add_param( "SPINDLES" , "window" , "0.5" , "Set window around each spindle when defining temporal overlap" );
  add_param( "SPINDLES" , "hms" , "" , "Show clock-time of each m-spindle" );

  add_param( "SPINDLES" , "ftr" , "tag" , "Produce FTR files for all spindles, with the tag in the filename" );
  add_param( "SPINDLES" , "ftr-dir" , "/path/to/folder" , "Folder for FTR files" );
  add_param( "SPINDLES" , "annot" , "SP" , "Write detected spindles as annotations, optionally with this label" );
  add_param( "SPINDLES" , "annot-ch" , "" , "Append the channel label to the spindle annotation class name" );
  add_param( "SPINDLES" , "out" , "spindles.annot" , "Write spindle annotations to an output file" );
  add_param( "SPINDLES" , "cache" , "spindles" , "Cache spindle-level summaries" );
  add_param( "SPINDLES" , "cache-peaks" , "spindles-peaks" , "Cache spindle peak sample-points" );
  add_param( "SPINDLES" , "cache-mids" , "spindles-mids" , "Cache spindle midpoints" );
  add_param( "SPINDLES" , "cache-peaks-sec" , "spindles-sec" , "Cache spindle peaks in elapsed seconds" );
  add_param( "SPINDLES" , "prop" , "" , "Estimate spindle propagation across channels" );
  add_param( "SPINDLES" , "collate-within-channel" , "" , "Merge overlapping spindle detections within channel only" );
  add_param( "SPINDLES" , "collate-annot" , "MSP" , "Write merged spindle events as annotations" );
  hidden_param( "SPINDLES" , "show-coef" , "" , "Request (very verbose) coefficient output (to stdout)" );

  // output

  add_table( "SPINDLES" , "CH,F" , "Individual-level output" );
  add_var( "SPINDLES" , "CH,F" , "DENS" , "Spindle density (count per minute)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "CDENS" , "Coupled spindle density (count per minute)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "UDENS" , "Uncoupled spindle density (count per minute)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "AMP" , "Mean spindle amplitude (uV or mV units)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "ACT_MX" , "Mean max spindle activity (normed CWT)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "ACT_MN" , "Mean average spindle activity (normed CWT)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "DUR" , "Mean spindle duration (core+flanking region)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "NOSC" , "Mean number of oscillations per spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "FWHM" , "Mean spindle FWHM (full width at half maximum)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "ISA_S" , "Mean integrated spindle activity (ISA) per spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "ISA_M" , "Mean integrated spindle activity (ISA) per minute" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "ISA_T" , "Total integrated spindle activity (ISA)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "FRQ" , "Mean spindle frequency (from counting zero-crossings)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "FFT" , "Mean spindle frequency (from FFT)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "CHIRP" , "Mean chirp metric per spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "SYMM" , "Mean spindle symmetry metric" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "SYMM2" , "Mean spindle folded-symmetry metric" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "Q" , "Mean spindle quality metric" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "DISPERSION" , "Mean dispersion index of epoch spindle count" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "DISPERSION_P" , "P-value for test of over-dispersion" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "MINS" , "Total duration of signal entered into the analysis (minutes)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "NE" , "Number of epochs" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F" , "N01" , "Number of spindles prior to merging" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F" , "N02" , "Number of spindles post merging, prior to QC" , VT_INTEGER );

  add_var( "SPINDLES" , "CH,F" , "EMPTH" , "Empirically-determined threshold" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "EMPF" , "Relative frequency of above-thresholds points based on EMPTH" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "MEAN_OVER_MEDIAN" , "Ratio of mean to median, to index skewness of the wavelet coefficients" , VT_REAL );

  add_var( "SPINDLES" , "CH,F" , "CWT_TH" , "CWT threshold" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "FRNG2" , "Range of spindle frequencies" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "FRQ1" , "Frequency in spindle first half" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "FRQ2" , "Frequency in spindle second half" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "FVAR2" , "Variation in spindle frequency" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "N" , "Number of spindles" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F" , "P01" , "Pre-QC" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "P02" , "Mid-QC" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "SEC_AMP" , "Midpoint based on CWT" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "SEC_P2P" , "Midpoint based on peak-to-peak" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "SEC_TROUGH" , "Midpoint based on trough" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "SYMM_AMP" , "Mean spindle symmetry metric (based on CWT)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "SYMM_TROUGH" , "Mean spindle symmetry metric (based on trough)" , VT_REAL );
  
  
  add_table( "SPINDLES" , "CH,F,TH" , "Between-class variance over range of thresholds" );
  add_var( "SPINDLES" , "CH,F,TH" , "SIGMAB" , "Between-class variance for given threshold" , VT_REAL );

  add_table( "SPINDLES" , "CH,E,F" , "Epoch-level output [epoch]" ); 
  add_var( "SPINDLES" , "CH,E,F" , "N" , "Number of spindles observed in that epoch (for that target frequency/channel)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,E,F" , "AMP" , "Mean spindle amplitude in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "ACT_MX" , "Mean max spindle activity (normed CWT) in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "ACT_MN" , "Mean average spindle activity (normed CWT) in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "DUR" , "Mean spindle duration in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "FRQ" , "Mean spindle frequency in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "NOSC" , "Mean number of oscillations per spindle in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "ISA" , "Mean integrated spindle activity in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "SYMM" , "Mean spindle symmetry in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "SYMM2" , "Mean spindle folded-symmetry in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "CHIRP" , "Mean spindle chirp in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "FRQ1" , "Mean first-half spindle frequency in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "FRQ2" , "Mean second-half spindle frequency in epoch" , VT_REAL );
  add_var( "SPINDLES" , "CH,E,F" , "COUPL_OVERLAP" , "Mean SO/SP overlap in epoch [so]" , VT_REAL );

  add_table( "SPINDLES" , "CH,F,SPINDLE" , "Spindle-level output [per-spindle]" ); 
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "AMP" , "Spindle amplitude (uV or mV units)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "ACT_MX" , "Max spindle activity (normed CWT)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "ACT_MN" , "Average spindle activity (normed CWT)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "CHIRP" , "Spindle chirp (-1 to +1)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "DUR" , "Spindle duration (seconds)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "FWHM" , "Spindle FWHM (seconds)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "NOSC" , "Number of oscillations" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "FRQ" , "Spindle frequency based on counting zero-crossings in bandpass filtered signal" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "FRQ1" , "Frequency in spindle first half" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "FRQ2" , "Frequency in spindle second half" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "FFT" , "Spindle frequency based on FFT" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "ISA" , "Integrated spindle activity" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "MAXSTAT" , "Maximum wavelet statistic" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "MEANSTAT" , "Mean wavelet statistic" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "Q" , "Quality metric" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "PASS" , "Flag (0/1) for whether this spindle passes the quality metric criterion" , VT_BOOLEAN );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "START" , "Start position of the spindle (seconds elapsed since start of EDF)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "PEAK" , "Peak/mid position of the spindle (seconds elapsed since start of EDF)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "TROUGH" , "Position of the largest trough of the spindle (seconds elapsed since start of EDF)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "STOP" , "Stop position of the spindle (seconds elapsed since start of EDF)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "START_SP" , "Start position of the spindle (in sample-units relative to current in-memory EDF)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "PEAK_SP" , "Peak/mid position of the spindle (in sample-units relative to the current in-memory EDF)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "TROUGH_SP" , "Position of the largest trough of the spindle (in sample-units relative to the current in-memory EDF)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "STOP_SP" , "Stop position of the spindle (in sample-units relative to the current in-memory EDF)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "SYMM" , "Symmetry index (relative position of peak)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "SYMM2" , "Folded symmetry index (0=symmetrical, 1=asymmetrical)" , VT_REAL );
  hidden_var( "SPINDLES" , "CH,F,SPINDLE" , "IF" , "Mean frequency per spindle over duration [if]" , VT_REAL );

  add_table( "SPINDLES" , "CH,F,B,SPINDLE" , "Band enrichment (per-spindle)" );
  add_var( "SPINDLES" , "CH,F,B,SPINDLE" , "ENRICH" , "Spindle enrichment" , VT_REAL );
  
  hidden_table( "SPINDLES" , "CH,F,RELLOC" , "Mean IF stratified by relative location in spindle [if]" );
  hidden_var( "SPINDLES" , "CH,F,RELLOC" , "IF" , "Mean frequency of all spindles, per relative position within the spindle (five bins)" , VT_REAL );
  
  hidden_table( "SPINDLES", "F,CH,PHASE,RELLOC" , "Mean IF stratified by phase and relative location in spindle [if]" );
  hidden_var( "SPINDLES" , "F,CH,PHASE,RELLOC" , "SOPL_CHIRP" , "Spindle chirp" , VT_REAL );
  
  add_table( "SPINDLES" , "" , "Individual-level summaries of m-spindles [collate]" );
  add_var( "SPINDLES" , "" , "MSP_DENS" , "m-spindle density" , VT_REAL );
  add_var( "SPINDLES" , "" , "MSP_N" , "m-spindle count" , VT_INTEGER );
  add_var( "SPINDLES" , "" , "MSP_MINS" , "Denominator for density, i.e. minutes of signal analyzed" , VT_REAL );

  add_table( "SPINDLES" , "F" , "m-spindle density stratified by m-spindle frequency [collate]" );
  add_var( "SPINDLES" , "F" , "MSP_FDENS" , "m-spindle density conditional on m-spindle frequency" , VT_REAL );
  

  add_table( "SPINDLES" , "F,SEED" , "Spindle propagation seed summaries" );
  add_var( "SPINDLES" , "F,SEED" , "R" , "Relative SEED position among overlapping CHs" , VT_REAL );
  add_var( "SPINDLES" , "F,SEED" , "T" , "Relative SEED time among overlapping CHs" , VT_REAL );

  add_table( "SPINDLES" , "F,CH,SEED" , "Spindle propagation seed-channel stats" );
  add_var( "SPINDLES" , "F,CH,SEED" , "A" , "Channel amplitude relative to SEED" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "A_PRESEED" , "Channel amplitude relative to SEED (CH<SEED)" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "A_POSTSEED" , "Channel amplitude relative to SEED (SEED<CH)" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "N" , "Count above threshold CH-peaks" , VT_INTEGER );
  add_var( "SPINDLES" , "F,CH,SEED" , "N_PRESEED" , "Count above threshold pre-SEED CH-peaks" , VT_INTEGER );
  add_var( "SPINDLES" , "F,CH,SEED" , "N_POSTSEED" , "Count above threshold post-SEED CH-peaks" , VT_INTEGER );
  add_var( "SPINDLES" , "F,CH,SEED" , "T" , "CH-peak time relative to SEED" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "T_PRESEED" , "CH-peak time relative to SEED (CH<SEED)" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "T_POSTSEED" , "CH-peak time relative to SEED (SEED<CH)" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "P" , "Proportion above threshold CH-peaks" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "P_PRESEED" , "Proportion above threshold pre-SEED CH-peaks" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "P_POSTSEED" , "Proportion above threshold post-SEED CH-peaks" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,SEED" , "PP" , "CH-SEED pre/post metric" , VT_REAL );

  
  add_table( "SPINDLES" , "SPINDLE,F,CH,SEED" , "Spindle propagation seed-channel stats" );
  add_var( "SPINDLES" , "SPINDLE,F,CH,SEED" , "REL" , "Relative position" , VT_REAL );
  add_var( "SPINDLES" , "SPINDLE,F,CH,SEED" , "T" , "Time" , VT_REAL );


  add_table( "SPINDLES" , "MSPINDLE" , "Merged-spindle output [collate]" );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_DUR","Duration of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_F","Estimated frequency of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_FL","Lower frequency of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_FU","Upper frequency of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_SIZE","Number of spindles in this m-spindle" , VT_INTEGER );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_STAT","Statistic for m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_START","Start time (seconds elapsed from EDF start) of m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_STOP","Stop time (seconds elapsed from EDF start) of m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_START_HMS" , "Merged spindle start clock-time (if 'hms')" , VT_TEXT );
  add_var( "SPINDLES" , "MSPINDLE" , "MSP_STOP_HMS" , "Merged spindle stop clock-time (if 'hms')" , VT_TEXT );
  
  add_table( "SPINDLES" , "CH,MSPINDLE" , "Within-channel merged-spindle output [collate]" );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_DUR","Duration of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_F","Estimated frequency of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_FL","Lower frequency of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_FU","Upper frequency of this m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_SIZE","Number of spindles in this m-spindle" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_STAT","Statistic for m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_START","Start time (seconds elapsed from EDF start) of m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_STOP","Stop time (seconds elapsed from EDF start) of m-spindle" , VT_REAL );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_START_HMS" , "Merged spindle start clock-time (if 'hms')" , VT_TEXT );
  add_var( "SPINDLES" , "CH,MSPINDLE" , "MSP_STOP_HMS" , "Merged spindle stop clock-time (if 'hms')" , VT_TEXT );
 
  
  add_table( "SPINDLES" , "SPINDLE,MSPINDLE" , "Spindle to m-spindle mappings (from 'list-all-spindles') [collate]" );
  add_var( "SPINDLES" , "SPINDLE,MSPINDLE" , "SCH", "Spindle label (channel:target frequency)" , VT_TEXT );
  add_var( "SPINDLES" , "SPINDLE,MSPINDLE" , "FFT", "Spindle estimated frequency (via FFT)" , VT_REAL );
  add_var( "SPINDLES" , "SPINDLE,MSPINDLE" , "START" , "Spindle start time (elapsed seconds from EDF start)" , VT_REAL );
  add_var( "SPINDLES" , "SPINDLE,MSPINDLE" , "STOP" , "Spindle stop time (elapsed seconds from EDF start)" , VT_REAL );
  
  // experimental
  hidden_param( "SPINDLES" , "if" , "" , "Estimate instantaneous frequency of spindles" );
  hidden_param( "SPINDLES" , "if-frq" , "1" , "Window around target frequency (default 2 hz)" );
  hidden_param( "SPINDLES" , "tlock" , "" , "Flag to request (verbose) average, peak-locked waveforms" );
  hidden_param( "SPINDLES" , "verbose-coupling" , "" , "Add extra tables of EEG/CWT phase/time-locked to SO" );


  // show-coef verbose output

  add_table( "SPINDLES" , "F,CH,T" , "Verbose threshold/coefficient output [show-coeff]" );
  add_var( "SPINDLES" , "F,CH,T" , "SEC" , "Time (sec)" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" , "RAWCWT" , "Raw CWT coefficient" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" ,"CWT" , "CWT coefficient" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" ,"AVG" , "Averaged CWT coefficient" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" ,"AVG_CORR" , "Averaged baseline-corrected CWT coefficient" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" ,"CWT_TH" , "CWT primary threshold" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" ,"CWT_TH2" , "CWT secondary threshold" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" ,"CWT_THMAX" , "CWT maximum threshold" , VT_REAL );
  add_var( "SPINDLES" , "F,CH,T" ,"PUTATIVE" , "Pre-QC spindle" , VT_BOOLEAN );
  add_var( "SPINDLES" , "F,CH,T" ,"SPINDLE" , "Post-QC spindle" , VT_BOOLEAN );
  

  //
  // SO (duplicated from SO command below)
  //


  add_param( "SPINDLES" , "so" , "C3" , "Detect SOs, optionally on this channel, and evaluate spindle/SO coupling" );
  add_param( "SPINDLES" , "phase" , "C3" , "Use the phase of another channel/band for coupling analyses without discrete SO detection" );
  
  add_param( "SPINDLES" , "mag" , "2" , "SO, relative mangitude threshold (times mean/median)" );
  add_param( "SPINDLES" , "uV-neg" , "-40" , "SO, absolute negative peak uV amplitude threshold" );
  add_param( "SPINDLES" , "uV-p2p" , "80" , "SO, absolute peak-to-peak uV amplitude threshold" );
  add_param( "SPINDLES" , "ignore-p2p" , "F" , "SO, ignore peak-to-peak amplitude and use negative peak only for amplitude thresholding" );
    
  add_param( "SPINDLES" , "f-lwr" , "0.2" , "SO filter, lower transition frequency" );
  add_param( "SPINDLES" , "f-upr" , "4.5" , "SO filter, upper transition frequency" );
  
  add_param( "SPINDLES" , "t-lwr" , "0" , "SO, lower duration (secs)" );
  add_param( "SPINDLES" , "t-upr" , "3" , "SO, upper duration (secs)" );
  
  add_param( "SPINDLES" , "t-neg-lwr" , "0" , "SO, lower duration for negative peak (secs)" );
  add_param( "SPINDLES" , "t-neg-upr" , "1" , "SO, upper duration for negative peak (secs)" );
  
  hidden_param( "SPINDLES" , "neg2pos" , "" , "SO, Use negative-to-positive zero crossings" );
  add_param( "SPINDLES" , "th-mean" , "" , "SO, use mean not median" );
  add_param( "SPINDLES" , "stats-median" , "" , "SO, use median (not mean) when reporting stats over SOs" );  
 
  add_table( "SPINDLES" , "CH" , "SO channel-level statistics" );
  add_var( "SPINDLES" , "CH" , "SO" , "Number of SO detected" , VT_INTEGER );
  add_var( "SPINDLES" , "CH" , "SO_RATE" , "SO per minute" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_AMP_NEG" , "SO amplitude (negative peak)" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_AMP_POS" , "SO amplitude (positive peak)" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_AMP_P2P" , "SO peak-to-peak amplitude" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_DUR" , "SO duration (secs)" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_DUR_NEG" , "Negative peak SO duration (secs)" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_DUR_POS", "Positive peak SO duration (secs)" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_TRANS" , "SO transition (secs)" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_TRANS_FREQ" , "SO transition freq (Hz)" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_SLOPE_POS1" , "Positive peak rising slope" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_SLOPE_POS2" , "Positive peak falling slope" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_SLOPE_NEG1" , "Negative peak falling slope" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_SLOPE_NEG2" , "Negative peak rising slope" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_SLOPE" , "Negative peak rising slope" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_TH_NEG" , "Negative peak threshold [mag]" , VT_REAL );
  add_var( "SPINDLES" , "CH" , "SO_TH_P2P" , "Peak-to-peak threshold [mag]" , VT_REAL );

  
  //
  // SP/SO coupling (w/out ANCHOR)
  //

  add_table( "SPINDLES" , "CH,F" , "SP/SO coupling stats" );
  add_var( "SPINDLES" , "CH,F" , "COUPL_MAG" , "SO/SP coupling: magnitude (original statistic)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_MAG_NULL" , "SO/SP coupling: meanmagnitude under null" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_MAG_Z" , "SO/SP coupling: magnitude (empirical Z)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_MAG_EMP" , "SO/SP coupling: magnitude (empirical P)" , VT_REAL );  
  add_var( "SPINDLES" , "CH,F" , "COUPL_OVERLAP" , "SO/SP coupling: overlap (original statistic)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F" , "COUPL_OVERLAP_NULL" , "SO/SP coupling: mean overlap under null" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_OVERLAP_Z" , "SO/SP coupling: overlap (empirical Z)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_OVERLAP_EMP" , "SO/SP coupling: overlap (empirical P)" , VT_REAL );  
  add_var( "SPINDLES" , "CH,F" , "COUPL_ANGLE" , "SO/SP coupling: mean SO phase angle at spindle peak" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_PV" , "SO/SP coupling: asymptotic ITPC p-value" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_SIGPV_NULL" , "SO/SP coupling: null rate of asymptotic ITPC p-value < 0.05" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ANCHOR" , "SO/SP coupling: number of spindles with a valid anchor (included in coupling analysis)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ALL_MAG" , "SO/SP coupling, all spindles (not only SO-overlapping): magnitude (original statistic)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ALL_MAG_NULL" , "SO/SP coupling, all spindles: mean magnitude under null" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ALL_MAG_Z" , "SO/SP coupling, all spindles: magnitude (empirical Z)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ALL_MAG_EMP" , "SO/SP coupling, all spindles: magnitude (empirical P)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ALL_ANGLE" , "SO/SP coupling, all spindles: mean SO phase angle at spindle peak" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ALL_PV" , "SO/SP coupling, all spindles: asymptotic ITPC p-value" , VT_REAL );
  add_var( "SPINDLES" , "CH,F" , "COUPL_ALL_SIGPV_NULL" , "SO/SP coupling, all spindles: null rate of asymptotic ITPC p-value < 0.05" , VT_REAL );


  //
  // SP/SO coupling options
  //
  
  add_param( "SPINDLES" , "nreps" , "1000" , "SO/SP coupling: number of replications for SP/SO coupling" );
  add_param( "SPINDLES" , "perm-whole-trace" , "" , "SO/SP coupling: Do not use within-epoch shuffling" );
  add_param( "SPINDLES" , "fixed-epoch-dur" , "30" , "SO/SP coupling: If using generic epochs, set a fixed epoch size (secs) for within-epoch permutation" );
  add_param( "SPINDLES" , "all-spindles" , "" , "SO/SP coupling: Sonsider all spindles, whether ot not they overlap a SO" );
  add_param( "SPINDLES" , "stratify-by-phase" , "" , "SO/SP coupling: Overlap statistics per SO phase bin" );

  add_table( "SPINDLES" , "ANCHOR,CH,F" , "SP/SO coupling stats" );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_MAG" , "SO/SP coupling: magnitude (original statistic)" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_MAG_NULL" , "SO/SP coupling: meanmagnitude under null" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_MAG_Z" , "SO/SP coupling: magnitude (empirical Z)" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_MAG_EMP" , "SO/SP coupling: magnitude (empirical P)" , VT_REAL );  
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_OVERLAP" , "SO/SP coupling: overlap (original statistic)" , VT_INTEGER );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_OVERLAP_NULL" , "SO/SP coupling: mean overlap under null" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_OVERLAP_Z" , "SO/SP coupling: overlap (empirical Z)" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_OVERLAP_EMP" , "SO/SP coupling: overlap (empirical P)" , VT_REAL );  
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ANGLE" , "SO/SP coupling: mean SO phase angle at spindle peak" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_PV" , "SO/SP coupling: asymptotic ITPC p-value" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_SIGPV_NULL" , "SO/SP coupling: null rate of asymptotic ITPC p-value < 0.05" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ANCHOR" , "SO/SP coupling: number of spindles with a valid anchor (included in coupling analysis)" , VT_INTEGER );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ALL_MAG" , "SO/SP coupling, all spindles (not only SO-overlapping): magnitude (original statistic)" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ALL_MAG_NULL" , "SO/SP coupling, all spindles: mean magnitude under null" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ALL_MAG_Z" , "SO/SP coupling, all spindles: magnitude (empirical Z)" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ALL_MAG_EMP" , "SO/SP coupling, all spindles: magnitude (empirical P)" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ALL_ANGLE" , "SO/SP coupling, all spindles: mean SO phase angle at spindle peak" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ALL_PV" , "SO/SP coupling, all spindles: asymptotic ITPC p-value" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "COUPL_ALL_SIGPV_NULL" , "SO/SP coupling, all spindles: null rate of asymptotic ITPC p-value < 0.05" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "CDENS" , "Coupled spindle density (count per minute)" , VT_REAL );
  add_var( "SPINDLES" , "ANCHOR,CH,F" , "UDENS" , "Uncoupled spindle density (count per minute)" , VT_REAL );

  add_table( "SPINDLES" , "CH,F,PHASE" , "SO-phase stratified spindle overlap" );
  add_var( "SPINDLES" , "CH,F,PHASE" , "COUPL_OVERLAP" , "SO/SP coupling: overlap (original statistic)" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F,PHASE" , "COUPL_OVERLAP_EMP" , "SO/SP coupling: overlap (empirical P)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,PHASE" , "COUPL_OVERLAP_Z" , "SO/SP coupling: overlap (Z statistic)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,PHASE" , "SOPL_CHIRP" , "Spindle frequency | SO phase" , VT_REAL );
   
  // spindle-level SO-coupling output
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "PEAK" , "Spindle peak (seconds)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "SO_NEAREST" , "SO/SP coupling: time to nearest SO (0 if in one)" , VT_REAL );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "SO_NEAREST_NUM" , "SO/SP coupling: number of nearest SO" , VT_INTEGER );
  add_var( "SPINDLES" , "CH,F,SPINDLE" , "SO_PHASE_PEAK" , "SO/SP coupling: SO phase at spindle peak, if in SO" , VT_REAL );


  add_table( "SPINDLES", "CH,PHASE" , "Raw EEG by SO phase" );
  add_var( "SPINDLES" , "CH,PHASE", "SOPL_EEG" , "Average EEG" , VT_REAL );
  
  add_table( "SPINDLES", "CH,SP" , "Raw EEG by time from SO negative peak" );
  add_var( "SPINDLES" , "CH,SP", "SOTL_EEG" , "Average EEG" , VT_REAL );

  add_table( "SPINDLES", "CH,F,PHASE" , "Spindle CWT by SO phase" );
  add_var( "SPINDLES" , "CH,F,PHASE", "SOPL_CWT" , "Spindle CWT" , VT_REAL );

  add_table( "SPINDLES", "CH,F,SP" , "Spindle CWT by time from SO negative peak" );
  add_var( "SPINDLES" , "CH,F,SP", "SOTL_CWT" , "Spindle CWT" , VT_REAL );

  //
  // SO
  //
  // RIPPLES
  //

  add_cmd( "trans" , "RIPPLES" , "High-frequency ripple detection" );
  add_param( "RIPPLES" , "sig" , "C3" , "Signal(s) to analyse" );
  add_param( "RIPPLES" , "f-lwr" , "70" , "Lower ripple frequency (Hz)" );
  add_param( "RIPPLES" , "f-upr" , "150" , "Upper ripple frequency (Hz)" );
  add_param( "RIPPLES" , "ripple" , "0.02" , "Kaiser window ripple" );
  add_param( "RIPPLES" , "tw" , "5" , "Filter transition width (Hz)" );
  add_param( "RIPPLES" , "th" , "90" , "Detection threshold (percentile, 0-100)" );
  add_param( "RIPPLES" , "otsu" , "" , "Report an empirical (Otsu) threshold estimate" );
  add_param( "RIPPLES" , "msec" , "6" , "Minimum ripple duration (msec)" );
  add_param( "RIPPLES" , "peaks" , "6" , "Minimum number of peaks in the filtered signal" );
  add_param( "RIPPLES" , "peaks-raw" , "6" , "Minimum number of peaks in the raw signal (default: same as peaks)" );
  add_param( "RIPPLES" , "peaks-raw-prop" , "0.01" , "Minimum raw peak-to-peak size, as proportion, for raw peak counting" );
  add_param( "RIPPLES" , "max-abs" , "500" , "Reject events above this absolute amplitude" );
  add_param( "RIPPLES" , "max-pct" , "99" , "Reject events above this amplitude percentile" );
  add_param( "RIPPLES" , "bands" , "1" , "Number of sub-bands to split the frequency range into" );
  add_param( "RIPPLES" , "edges" , "1" , "Seconds to exclude at segment edges" );
  add_param( "RIPPLES" , "exclude" , "IED" , "Annotations whose regions are excluded" );
  add_param( "RIPPLES" , "combine" , "10" , "Merge events closer than this (msec)" );
  add_param( "RIPPLES" , "tolog" , "" , "Log-transform the magnitude before thresholding" );
  add_param( "RIPPLES" , "annot" , "ripples" , "Add ripples as annotations with this label" );
  add_param( "RIPPLES" , "verbose" , "" , "Verbose output" );

  add_table( "RIPPLES" , "CH" , "Channel-level ripple summaries" );
  add_var( "RIPPLES" , "CH" , "N" , "Number of ripples" , VT_INTEGER );
  add_var( "RIPPLES" , "CH" , "DENS" , "Ripple density (per minute of included signal)" , VT_REAL );
  add_var( "RIPPLES" , "CH" , "MINS_TOT" , "Total signal duration (minutes)" , VT_REAL );
  add_var( "RIPPLES" , "CH" , "MINS" , "Included signal duration, excluding edges (minutes)" , VT_REAL );
  add_var( "RIPPLES" , "CH" , "SECS_TOT" , "Total signal duration (seconds)" , VT_REAL );
  add_var( "RIPPLES" , "CH" , "SECS" , "Included signal duration, excluding edges (seconds)" , VT_REAL );
  add_var( "RIPPLES" , "CH" , "NSEG" , "Number of contiguous segments" , VT_INTEGER );
  add_var( "RIPPLES" , "CH" , "EMPTH" , "Empirical (Otsu) threshold, raw units [otsu]" , VT_REAL );
  add_var( "RIPPLES" , "CH" , "EMPF" , "Empirical (Otsu) threshold, as percentile [otsu]" , VT_REAL );

  add_table( "RIPPLES" , "CH,TH" , "Otsu between-class variance by threshold [otsu]" );
  add_var( "RIPPLES" , "CH,TH" , "SIGMAB" , "Between-class variance" , VT_REAL );
  add_var( "RIPPLES" , "CH,TH" , "F" , "Percentile corresponding to this threshold" , VT_REAL );

  add_table( "RIPPLES" , "CH,N" , "Per-ripple output" );
  add_var( "RIPPLES" , "CH,N" , "START" , "Start (seconds from EDF start)" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "STOP" , "Stop (seconds from EDF start)" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "MID" , "Midpoint: negative peak of the middle wave (seconds from EDF start)" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "START_SP" , "Start (sample index)" , VT_INTEGER );
  add_var( "RIPPLES" , "CH,N" , "STOP_SP" , "Stop (sample index)" , VT_INTEGER );
  add_var( "RIPPLES" , "CH,N" , "PCT" , "Magnitude percentile" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "FRQ" , "Frequency, from half-wave zero-crossings (Hz)" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "MAG" , "Raw magnitude" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "SP" , "Duration (sample points)" , VT_INTEGER );
  add_var( "RIPPLES" , "CH,N" , "NHW" , "Number of half-waves" , VT_INTEGER );
  add_var( "RIPPLES" , "CH,N" , "AMP" , "Maximum peak-to-peak amplitude" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "DUR" , "Duration (seconds)" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "SKEW" , "Skewness" , VT_REAL );
  add_var( "RIPPLES" , "CH,N" , "KURT" , "Kurtosis" , VT_REAL );

  //

  add_cmd( "trans" , "SO" , "Slow oscillation detection" );
  add_url( "SO" , "spindles-so/#so" );
  add_verb( "SO" ,
            "Detect slow oscillations and related half-wave events from one or "
            "more EEG channels after low-frequency filtering.\n\n"
            "SO identifies zero-crossing-defined half-waves, measures their "
            "durations, amplitudes, slopes, and transition frequencies, and "
            "retains events that satisfy the requested amplitude and timing "
            "criteria. The default use is to detect full slow oscillations, but "
            "the command can also operate in half-wave mode, positive-only or "
            "negative-only mode, and optional SO-versus-delta classification "
            "based on percentile and duration rules.\n\n"
            "Outputs include channel-level macro summaries, epoch-level counts "
            "and means, and optionally per-event details such as start/stop, "
            "peak indices, amplitudes, durations, and slopes. Additional modes "
            "can write annotations, cache positive or negative peaks, emit "
            "per-event dynamics-friendly output, and perform time-locked "
            "averaging of another signal around SO onset or peak." );
  
  add_param( "SO" , "sig" , "C3,C4" , "Restrict analysis to these channels" );
  
  add_param( "SO" , "mag" , "2" , "Relative mangitude threshold (times mean/median)" );
  add_param( "SO" , "uV-neg" , "-40" , "Absolute negative peak uV amplitude threshold" );
  add_param( "SO" , "uV-p2p" , "80" , "Absolute peak-to-peak uV amplitude threshold" );
  add_param( "SO" , "f-lwr" , "0.2" , "Lower transition frequency" );
  add_param( "SO" , "f-upr" , "4.5" , "Upper transition frequency" );
  add_param( "SO" , "t-lwr" , "0" , "Lower duration (secs)" );
  add_param( "SO" , "t-upr" , "3" , "Upper duration (secs)" );
  add_param( "SO" , "t-neg-lwr" , "0" , "Lower duration for negative peak (secs)" );
  add_param( "SO" , "t-neg-upr" , "1" , "Upper duration for negative peak (secs)" );
  add_param( "SO" , "t-pos-lwr" , "0" , "Lower duration for positive peak (secs)" );
  add_param( "SO" , "t-pos-upr" , "1" , "Upper duration for positive peak (secs)" );
  add_param( "SO" , "t-p2p-min" , "0.8" , "Minimum peak-to-peak duration when classifying SO versus delta" );
  add_param( "SO" , "t-p2p-max" , "2" , "Maximum peak-to-peak duration when classifying SO versus delta" );
  add_param( "SO" , "pct" , "75" , "Percentile-based threshold for SO/delta classification" );
  add_param( "SO" , "pct-neg" , "75" , "Percentile threshold for negative peak amplitude" );
  add_param( "SO" , "pct-pos" , "75" , "Percentile threshold for positive peak amplitude" );
  add_param( "SO" , "ignore-p2p" , "F" , "Ignore peak-to-peak amplitude and use negative peak only for amplitude thresholding" );
  add_param( "SO" , "neg2pos" , "" , "Use negative-to-positive zero crossings" );
  add_param( "SO" , "pol" , "F" , "Run paired t-test comparing negative and positive SO half-wave durations" );
  add_param( "SO" , "th-mean" , "" , "Use mean not median" );
  add_param( "SO" , "stats-median" , "" , "Use median (not mean) when reporting stats over SOs" );  
  add_param( "SO" , "SO-only" , "" , "Restrict retained events to those classified as SOs" );
  add_param( "SO" , "delta-only" , "" , "Restrict retained events to those classified as delta waves" );
  add_param( "SO" , "half-wave" , "" , "Detect generic half-wave events rather than full SO cycles" );
  add_param( "SO" , "negative-half-wave" , "" , "Restrict to negative half-wave events" );
  add_param( "SO" , "positive-half-wave" , "" , "Restrict to positive half-wave events" );
  add_param( "SO" , "so-annot" , "SO" , "Write detected events as annotations with this label" );
  add_param( "SO" , "cache-pos" , "so-pos" , "Cache positive-peak sample-points" );
  add_param( "SO" , "cache-neg" , "so-neg" , "Cache negative-peak sample-points" );
  add_param( "SO" , "dynam" , "" , "Emit per-event features suitable for downstream dynamics analyses" );
  add_param( "SO" , "evtdyn" , "" , "Add event-level dynamics summaries under DYN=EVTDYN" );
  add_param( "SO" , "evtdyn-vars" , "AMP_P2P,SLOPE,DUR" , "SO properties to summarize with evtdyn" );
  add_param( "SO" , "evtdyn-bg" , "N2,N3" , "Annotation classes defining eligible evtdyn background time" );
  add_param( "SO" , "evtdyn-bg-none" , "T" , "Ignore evtdyn background masks and use the whole timeline" );
  add_param( "SO" , "evtdyn-hypno" , "F" , "Do not use existing sleep-stage/cycle annotations for evtdyn" );
  
  add_param( "SO" , "tl" , "C3" , "Output signal time-locked to detected SOs" );
  add_param( "SO" , "onset" , "" , "Sync to SO onset for tl option" );
  add_param( "SO" , "pos" , "" , "Sync to positive peak for tl option" );
  add_param( "SO" , "window" , "2" , "Specify window size (seconds) for tl option" );
  
  add_table( "SO" , "CH" , "Channel-level statistics" );
  add_var( "SO" , "CH" , "SO" , "Number of SO detected" , VT_INTEGER );
  add_var( "SO" , "CH" , "SO_RATE" , "SO per minute" , VT_REAL );
  add_var( "SO" , "CH" , "SO_AMP_NEG" , "SO amplitude (negative peak)" , VT_REAL );
  add_var( "SO" , "CH" , "SO_AMP_POS" , "SO amplitude (positive peak)" , VT_REAL );
  add_var( "SO" , "CH" , "SO_AMP_P2P" , "SO peak-to-peak amplitude" , VT_REAL );
  add_var( "SO" , "CH" , "SO_DUR" , "SO duration (secs)" , VT_REAL );      
  add_var( "SO" , "CH" , "SO_DUR_NEG" , "Negative peak duration (secs)" , VT_REAL );
  add_var( "SO" , "CH" , "SO_DUR_POS", "Positive peak duration (secs)" , VT_REAL );
  add_var( "SO" , "CH" , "SO_DUR_POL_DIFF" , "Mean difference in negative minus positive SO half-wave duration (secs) [pol]" , VT_REAL );
  add_var( "SO" , "CH" , "SO_DUR_POL_P" , "Paired t-test p-value for negative versus positive SO half-wave duration [pol]" , VT_REAL );
  add_var( "SO" , "CH" , "SO_TRANS" , "SO transition (secs)" , VT_REAL );      
  add_var( "SO" , "CH" , "SO_TRANS_FREQ" , "SO transition freq (Hz)" , VT_REAL );      
  add_var( "SO" , "CH" , "SO_SLOPE_POS1" , "Positive peak rising slope" , VT_REAL );
  add_var( "SO" , "CH" , "SO_SLOPE_POS2" , "Positive peak falling slope" , VT_REAL );
  add_var( "SO" , "CH" , "SO_SLOPE_NEG1" , "Negative peak falling slope" , VT_REAL );
  add_var( "SO" , "CH" , "SO_SLOPE_NEG2" , "Negative peak rising slope" , VT_REAL );
  add_var( "SO" , "CH" , "SO_SLOPE"      , "Negative peak rising slope" , VT_REAL );
  add_var( "SO" , "CH" , "SO_TH_NEG" , "Negative peak threshold [mag]" , VT_REAL );
  add_var( "SO" , "CH" , "SO_TH_P2P" , "Peak-to-peak threshold [mag]" , VT_REAL );

  // per-epoch and per-SO tables: shared by SO and by SPINDLES with the so option
  for ( const std::string cmd : { "SO" , "SPINDLES" } )
    {
      add_table( cmd , "CH,E" , "Epoch-level statistics" );
      add_var( cmd , "CH,E" , "N" , "Number of SO detected" , VT_INTEGER );
      add_var( cmd , "CH,E" , "AMP_NEG" , "Mean negative peak amplitude" , VT_REAL );
      add_var( cmd , "CH,E" , "AMP_POS" , "Mean positive peak amplitude" , VT_REAL );
      add_var( cmd , "CH,E" , "AMP_P2P" , "Mean peak-to-peak SO amplitude" , VT_REAL );
      add_var( cmd , "CH,E" , "DUR" , "Mean SO duration" , VT_REAL );
      add_var( cmd , "CH,E" , "DUR_POS" , "Mean positive HW duration" , VT_REAL );
      add_var( cmd , "CH,E" , "DUR_NEG" , "Mean negative HW duration" , VT_REAL );
      add_var( cmd , "CH,E" , "TRANS" , "Mean SO transition time (sec)" , VT_REAL );
      add_var( cmd , "CH,E" , "TRANS_FREQ" , "Mean SO transition freq (Hz)" , VT_REAL );
      add_var( cmd , "CH,E" , "SLOPE_NEG1" , "Negative peak falling slope" , VT_REAL );
      add_var( cmd , "CH,E" , "SLOPE_NEG2" , "Negative peak rising slope" , VT_REAL );
      add_var( cmd , "CH,E" , "SLOPE_POS1" , "Positive peak rising slope" , VT_REAL );
      add_var( cmd , "CH,E" , "SLOPE_POS2" , "Positive peak falling slope" , VT_REAL );
      add_var( cmd , "CH,E" , "SLOPE" , "Negative peak rising slope" , VT_REAL );

      add_table( cmd , "CH,N" , "Per-SO statistics" );
      add_var( cmd , "CH,N" , "AMP_NEG" , "Negative peak amplitude" , VT_REAL );
      add_var( cmd , "CH,N" , "AMP_POS" , "Positive peak ampltiude" , VT_REAL );
      add_var( cmd , "CH,N" , "AMP_P2P" , "Peak-to-peak ampltiude" , VT_REAL );
      add_var( cmd , "CH,N" , "DUR" , "SO duration" , VT_REAL );
      add_var( cmd , "CH,N" , "DUR_NEG" , "SO HW1 duration" , VT_REAL );
      add_var( cmd , "CH,N" , "DUR_POS" , "SO HW2 duration" , VT_REAL );
      add_var( cmd , "CH,N" , "TRANS" , "SO transition (sec)" , VT_REAL );
      add_var( cmd , "CH,N" , "TRANS_FREQ" , "SO transition frequency (Hz)" , VT_REAL );
      add_var( cmd , "CH,N" , "SO" , "Wave classified as an SO (vs delta wave)" , VT_BOOLEAN );
      add_var( cmd , "CH,N" , "DELTA" , "Wave classified as a delta wave (vs SO)" , VT_BOOLEAN );
      add_var( cmd , "CH,N" , "SLOPE_POS1" , "Positive peak rising slope" , VT_REAL );
      add_var( cmd , "CH,N" , "SLOPE_POS2" , "Positive peak falling slope" , VT_REAL );
      add_var( cmd , "CH,N" , "SLOPE_NEG1" , "Negative peak falling slope" , VT_REAL );
      add_var( cmd , "CH,N" , "SLOPE_NEG2" , "Negative peak rising slope" , VT_REAL );
      add_var( cmd , "CH,N" , "SLOPE" , "Negative peak rising slope" , VT_REAL );
      add_var( cmd , "CH,N" , "IDX_NEG" , "Negative peak sample index" , VT_INTEGER );
      add_var( cmd , "CH,N" , "IDX_POS" , "Positive peak sample index" , VT_INTEGER );
      add_var( cmd , "CH,N" , "START" , "Start of SO (in seconds elapsed from start of EDF)" , VT_REAL );
      add_var( cmd , "CH,N" , "START_IDX" , "Start of SO (in sample-point units)" , VT_INTEGER );
      add_var( cmd , "CH,N" , "STOP" , "Stop of SO (in seconds elapsed from start of EDF)" , VT_REAL );
      add_var( cmd , "CH,N" , "STOP_IDX" , "Stop of SO (in sample-point units)" , VT_INTEGER );
    }

  add_table( "SO" , "CH,CH2,SP" , "SO time-locked signal averaging [tl]" );
  add_var( "SO" , "CH,CH2,SP" , "SOTL" , "SO time-locked signal average" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // CROSS-SIGNAL ANALYSES
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // COH
  //

  add_cmd( "cc" , "COH" , "Pairwise channel coherence" );
  add_url( "COH" , "cross-signal-analysis/#coh" );
  add_verb( "COH" ,
            "Estimate pairwise linear coupling in the frequency domain via "
            "cross-spectral coherence.\n\n"
            "COH computes auto- and cross-spectra for pairs of channels and then "
            "summarizes their normalized frequency-specific dependence as "
            "magnitude-squared coherence. Luna also reports imaginary and lagged "
            "coherence variants, which are less sensitive to instantaneous shared "
            "components and volume-conduction-like effects." );
  
  add_param( "COH" , "sig" , "C3,C4" , "Restrict analysis to these channels (all-by-all pairs)" );
  add_param( "COH" , "sig1" , "C3,C4" , "Restrict analysis to sig1 x sig2 channel pairs only" );
  add_param( "COH" , "sig2" , "F3,F4" , "Restrict analysis to sig1 x sig2 channel pairs only" );

  add_param( "COH" , "sr" , "125" , "Set sample rate (i.e. if different for some channels)" );
  add_param( "COH" , "spectrum" , "" , "Show full coherence spectra as well as bands" );
  add_param( "COH" , "max" , "50" , "Upper frequency for spectra (default 20)" );
  add_param( "COH" , "min" , "0.5" , "Lower frequency for spectra (default: no lower limit)" );
  add_param( "COH" , "segment-sec" , "4" , "Welch segment length in seconds (default 4)" );
  add_param( "COH" , "segment-inc" , "2" , "Welch segment overlap in seconds (default 2; must be < segment-sec)" );
  add_param( "COH" , "hann" , "" , "Use a Hann taper (default: 50% Tukey)" );
  add_param( "COH" , "epoch" , "" , "Show per-epoch coherence" );
  add_param( "COH" , "epoch-spectrum" , "" , "Show per-epoch full coherence spectra" );

  add_table( "COH" , "B,CH1,CH2" , "Coherence for power bands" );
  add_var( "COH" , "B,CH1,CH2" , "COH" , "Magnitude-squared coherence" , VT_REAL );
  add_var( "COH" , "B,CH1,CH2" , "ICOH" , "Imaginary coherence" , VT_REAL );
  add_var( "COH" , "B,CH1,CH2" , "LCOH" , "Lagged coherence" , VT_REAL );
  
  add_table( "COH" , "F,CH1,CH2" , "Full cross-spectra coherence [spectrum]" );
  add_var( "COH" , "F,CH1,CH2" , "COH" , "Magnitude-squared coherence" , VT_REAL );
  add_var( "COH" , "F,CH1,CH2" , "ICOH" , "Imaginary coherence" , VT_REAL );
  add_var( "COH" , "F,CH1,CH2" , "LCOH" , "Lagged coherence" , VT_REAL );
  add_var( "COH" , "F,CH1,CH2" , "CSPEC" , "Cross-spectrum in dB" , VT_REAL );
  add_var( "COH" , "F,CH1,CH2" , "RCOH" , "Real part of coherency (with ICOH, the complex coherency)" , VT_REAL );
  add_var( "COH" , "F,CH1,CH2" , "PHASE" , "Cross-spectral phase, radians (+ = CH1 ahead)" , VT_REAL );

  add_table( "COH" , "B,CH1,CH2,E" , "Epoch-level band coherence" );
  add_var( "COH" , "B,CH1,CH2,E" , "COH" , "Magnitude-squared coherence" , VT_REAL );
  add_var( "COH" , "B,CH1,CH2,E" , "ICOH" , "Imaginary coherence" , VT_REAL );
  add_var( "COH" , "B,CH1,CH2,E" , "LCOH" , "Lagged coherence" , VT_REAL );
  
  add_table( "COH" , "CH1,CH2,E,F" , "Epoch-level coherence" );
  add_var( "COH" , "CH1,CH2,E,F" , "COH" , "Magnitude-squared coherence" , VT_REAL );
  add_var( "COH" , "CH1,CH2,E,F" , "ICOH" , "Imaginary coherence" , VT_REAL );
  add_var( "COH" , "CH1,CH2,E,F" , "LCOH" , "Lagged coherence" , VT_REAL );
  add_var( "COH" , "CH1,CH2,E,F" , "CSPEC" , "Cross-spectrum in dB" , VT_REAL );
  add_var( "COH" , "CH1,CH2,E,F" , "RCOH" , "Real part of coherency" , VT_REAL );
  add_var( "COH" , "CH1,CH2,E,F" , "PHASE" , "Cross-spectral phase, radians (+ = CH1 ahead)" , VT_REAL );

  // as these files can get large...
  set_compressed( "COH" , tfac_t( "CH1,CH2,B,E" ) );
  set_compressed( "COH" , tfac_t( "CH1,CH2,F,E" ) );

  //
  // PSI
  //

  add_cmd( "cc" , "PSI" , "Phase slope index" );
  add_url( "PSI" , "cross-signal-analysis/#psi" );
  add_verb( "PSI" ,
            "Estimate directed connectivity with the phase slope index.\n\n"
            "PSI summarizes whether the phase difference between two channels tends "
            "to increase or decrease with frequency across a local band. A "
            "consistent slope implies a preferred lead-lag relationship, making PSI "
            "useful for directionality analyses that are more robust than raw phase "
            "differences at a single frequency." );

  add_param( "PSI" , "sig" , "C3,C4" , "Channels to analyse (required; all-by-all pairs)" );
  add_param( "PSI" , "epoch" , "" , "Epoch level analysis" );

  add_param( "PSI" , "f" , "3" , "Frequency center(s); band is f-w to f+w" );
  add_param( "PSI" , "f-lwr" , "3" , "Lower band edge(s), or first center frequency if r is given" );
  add_param( "PSI" , "f-upr" , "25" , "Upper band edge(s), or last center frequency if r is given" );
  add_param( "PSI" , "w" , "5" , "With f: band half-width (Hz, default 3); with f-lwr/f-upr/r: full band width (Hz)" );
  add_param( "PSI" , "r" , "1" , "Step between center frequencies (Hz), with f-lwr/f-upr/w" );
  add_param( "PSI" , "eplen" , "4" , "Block length (seconds) for cross-spectra and jackknife" );
  add_param( "PSI" , "seglen" , "2" , "Welch segment length (seconds; default eplen/2)" );
  add_param( "PSI" , "double-entry" , "T" , "Report pairwise PSI for both CH1,CH2 and CH2,CH1" );
  add_param( "PSI" , "verbose" , "" , "Also report raw PSI, SD and absolute (APSI) metrics" );

  add_table( "PSI" , "F" , "Phase-slope index parameters" );
  add_var( "PSI" , "F" , "F1" , "Lower frequency bound" , VT_REAL );
  add_var( "PSI" , "F" , "F2" , "Upper frequency bound" , VT_REAL );
  add_var( "PSI" , "F" , "NF" , "Number of frequency bins" , VT_INTEGER );

  add_table( "PSI" , "F,CH" , "Net (single-channel) Phase-slope index parameters" );
  add_var( "PSI" , "F,CH" , "PSI" , "Net Phase-slope index, normalized (+ve = net sender)" , VT_REAL );
  add_var( "PSI" , "F,CH" , "PSI_RAW" , "Net Phase-slope index, raw" , VT_REAL );
  add_var( "PSI" , "F,CH" , "STD" , "Net Phase-slope index, SD" , VT_REAL );
  add_var( "PSI" , "F,CH" , "APSI" , "Absolute net phase-slope index, normalized" , VT_REAL );
  add_var( "PSI" , "F,CH" , "APSI_RAW" , "Absolute net phase-slope index, raw" , VT_REAL );
  add_var( "PSI" , "F,CH" , "ASTD" , "Absolute net phase-slope index, SD" , VT_REAL );

  add_table( "PSI" , "F,CH1,CH2" , "Pairwise Phase-slope index parameters" );
  add_var( "PSI" , "F,CH1,CH2" , "PSI" , "Phase-slope index, normalized (+ve = CH1 leads CH2)" , VT_REAL );
  add_var( "PSI" , "F,CH1,CH2" , "PSI_RAW" , "Phase-slope index, raw" , VT_REAL );
  add_var( "PSI" , "F,CH1,CH2" , "STD" , "Phase-slope index, SD" , VT_REAL );

  add_table( "PSI" , "E,F,CH" , "Epoch-level net (single-channel) Phase-slope index parameters" );
  add_var( "PSI" , "E,F,CH" , "PSI" , "Net Phase-slope index, normalized" , VT_REAL );
  add_var( "PSI" , "E,F,CH" , "PSI_RAW" , "Net Phase-slope index, raw" , VT_REAL );
  add_var( "PSI" , "E,F,CH" , "STD" , "Net Phase-slope index, SD" , VT_REAL );

  add_table( "PSI" , "E,F,CH1,CH2" , "Epoch-level pairwise Phase-slope index parameters" );
  add_var( "PSI" , "E,F,CH1,CH2" , "PSI" , "Phase-slope index, normalized" , VT_REAL );
  add_var( "PSI" , "E,F,CH1,CH2" , "PSI_RAW" , "Phase-slope index, raw" , VT_REAL );
  add_var( "PSI" , "E,F,CH1,CH2" , "STD" , "Phase-slope index, SD" , VT_REAL );

  set_compressed( "PSI" , tfac_t( "E,F,CH" ) );
  set_compressed( "PSI" , tfac_t( "E,F,CH1,CH2" ) );

  //
  // XCORR
  //

  add_cmd( "cc" , "XCORR" , "Cross-correlation" );
  add_url( "XCORR" , "cross-signal-analysis/#xcorr" );
  add_verb( "XCORR" ,
            "Estimate pairwise temporal delay by maximizing cross-correlation "
            "between channels.\n\n"
            "XCORR operates directly in the time domain, scanning over positive and "
            "negative lags to find the offset at which two signals align most "
            "strongly. It can report delay estimates from whole-record averages, "
            "epoch-level analyses, and the full lag profile." );

  add_param( "XCORR" , "sig" , "C3,C4" , "Channels to analyse (required; at least two)" );
  add_param( "XCORR" , "w" , "0.1" , "Maximum lag (seconds) either side of c for delay search (default 0 = no limit)" );
  add_param( "XCORR" , "c" , "0" , "Center of the lag search window (seconds; +ve = CH1 leads)" );
  add_param( "XCORR" , "verbose" , "" , "Write the epoch-averaged cross-correlation at each lag" );
  add_param( "XCORR" , "epoch" , "" , "Also write per-epoch delays" );

  add_table( "XCORR" , "CH1,CH2" , "Pairwise outputs" );
  add_var( "XCORR" , "CH1,CH2" , "D" , "Delay in seconds (+ve means CH1 leads CH2, as for PSI)" , VT_REAL );
  add_var( "XCORR" , "CH1,CH2" , "S" , "Delay in samples (+ve means CH1 leads CH2, as for PSI)" , VT_INTEGER );
  add_var( "XCORR" , "CH1,CH2" , "D_MN" , "Delay in seconds, mean over epochs" , VT_REAL );
  add_var( "XCORR" , "CH1,CH2" , "S_MN" , "Delay in samples, mean over epochs" , VT_REAL );
  add_var( "XCORR" , "CH1,CH2" , "D_MD" , "Delay in seconds, median over epochs" , VT_REAL );
  add_var( "XCORR" , "CH1,CH2" , "S_MD" , "Delay in samples, median over epochs" , VT_REAL );
  
  add_table( "XCORR" , "CH1,CH2,D" , "Lag-wise x-corrs" );
  add_var( "XCORR" , "CH1,CH2,D" , "T" , "Lag time (seconds)" , VT_REAL );
  add_var( "XCORR" , "CH1,CH2,D" , "XCORR" , "Raw cross-correlation (sum of cross-products), mean over epochs" , VT_REAL );

  add_table( "XCORR" , "CH1,CH2,E" , "Epoch-wise outputs" );
  add_var( "XCORR" , "CH1,CH2,E" , "D" , "Delay in seconds (+ve means CH1 leads CH2)" , VT_REAL );

  //
  // GP
  //

  add_cmd( "cc" , "GP" , "Granger prediction analysis" );
  add_url( "GP" , "cross-signal-analysis/#gp" );
  add_verb( "GP" ,
            "Estimate directed predictability between channels using Granger-style "
            "autoregressive modeling.\n\n"
            "GP pools lagged rows from retained contiguous runs by default. "
            "OLS with an intercept compares prediction errors in the "
            "time domain, and can optionally decompose that influence over "
            "frequency. NET is X2Y minus Y2X. With reverse, GP reports both fits "
            "under DIR (FWD and REV), and TRGC is forward NET minus reversed NET." );
  add_param( "GP" , "sig" , "C3,C4" , "Signals to analyze, all pairwise" );
  add_param( "GP" , "sig1" , "C3,C4" , "First signal list for between-list pairs (with sig2; takes precedence over sig)" );
  add_param( "GP" , "sig2" , "F3,F4" , "Second signal list: fit only pairs with one signal from sig/sig1 and one from sig2" );
  add_param( "GP", "epoch", "", "Fit separately per epoch and summarize scores across epochs; directional tests are epoch-level only" );
  add_param( "GP", "morf", "", "Use Morf GP estimates with per-run detrending and scaling; directional tests use separate nested OLS fits" );
  add_param( "GP", "spectral-only", "", "Require f or f-log, skip reduced regressions and directional tests, and omit time-domain GC and TRGC" );
  add_param( "GP", "w", "500", "Optional maximum run length in milliseconds; restart lag history at each window and gap" );
  add_param( "GP" , "order" , "10" , "Autoregressive model order, as a number of lags (samples); give this or order-ms" );
  add_param( "GP" , "order-ms" , "50" , "Autoregressive model order in milliseconds (must be a whole number of samples); give this or order" );
  add_param( "GP" , "bic" , "20" , "Maximum AR order to search by BIC, in samples" );
  add_param( "GP" , "bic-ms" , "100" , "Maximum AR order to search by BIC, in milliseconds (alternative to bic)" );
  add_param( "GP" , "f" , "1,25,20" , "Linear frequency grid: lower,upper,count" );
  add_param( "GP" , "f-log" , "1,25,20" , "Log-spaced frequency grid: lower,upper,count" );
  add_param( "GP" , "double-entry" , "T" , "Report both CH1,CH2 and CH2,CH1 using the same fitted pair" );
  add_param( "GP" , "reverse" , "" , "Fit forward and reversed time within each epoch, and report the time-reversal contrast" );
  for ( const std::string & strata : { "CH1,CH2", "CH1,CH2,F", "CH1,CH2,E", "CH1,CH2,E,F" } )
    {
      add_table( "GP", strata, "Granger prediction without a direction factor" );
      add_var( "GP", strata, "X2Y", "Directed predictability from CH1 to CH2, forward time [without reverse]", VT_REAL );
      add_var( "GP", strata, "Y2X", "Directed predictability from CH2 to CH1, forward time [without reverse]", VT_REAL );
      add_var( "GP", strata, "X2Y_PV", "Proportion of CH2 variance (spectral: power at F) explained by CH1's past, 1-exp(-X2Y) [without reverse]", VT_REAL );
      add_var( "GP", strata, "Y2X_PV", "Proportion of CH1 variance (spectral: power at F) explained by CH2's past, 1-exp(-Y2X) [without reverse]", VT_REAL );
      add_var( "GP", strata, "NET", "X2Y minus Y2X from forward time [without reverse]", VT_REAL );
      const std::string by_direction = strata + ",DIR";
      add_table( "GP", by_direction, "Granger prediction by time direction (FWD or REV) [reverse]" );
      add_var( "GP", by_direction, "X2Y", "Directed predictability from CH1 to CH2", VT_REAL );
      add_var( "GP", by_direction, "Y2X", "Directed predictability from CH2 to CH1", VT_REAL );
      add_var( "GP", by_direction, "X2Y_PV", "Proportion of CH2 variance (spectral: power at F) explained by CH1's past, 1-exp(-X2Y)", VT_REAL );
      add_var( "GP", by_direction, "Y2X_PV", "Proportion of CH1 variance (spectral: power at F) explained by CH2's past, 1-exp(-Y2X)", VT_REAL );
      add_var( "GP", by_direction, "NET", "X2Y minus Y2X", VT_REAL );
    }
  add_var( "GP", "CH1,CH2", "TRGC", "Forward NET minus reversed NET [reverse]", VT_REAL );
  add_var( "GP", "CH1,CH2,F", "TRGC", "Forward NET minus reversed NET at this frequency [reverse]", VT_REAL );
  for ( const std::string & strata : { "CH1,CH2", "CH1,CH2,DIR" } )
    {
      add_var( "GP", strata, "BIC_ORDER_MN", "Mean epoch-level BIC-selected order in samples", VT_REAL );
      add_var( "GP", strata, "BIC_ORDER_MD", "Median epoch-level BIC-selected order in samples", VT_REAL );
      add_var( "GP", strata, "BIC_ORDER_MS_MN", "Mean epoch-level BIC-selected order in milliseconds", VT_REAL );
      add_var( "GP", strata, "BIC_ORDER_MS_MD", "Median epoch-level BIC-selected order in milliseconds", VT_REAL );
    }
  for ( const std::string & strata : { "CH1,CH2", "CH1,CH2,DIR", "CH1,CH2,E", "CH1,CH2,E,DIR" } )
    {
      for (const std::string direction : {"X2Y","Y2X"})
        {
          add_var("GP",strata,"OLS_"+direction,"Directional nested OLS log residual variance ratio",VT_REAL);
          add_var("GP",strata,"F_"+direction,"Directional OLS lag-block F statistic",VT_REAL);
          add_var("GP",strata,"P_"+direction,"Upper-tail F-test p-value",VT_REAL);
        }
      add_var("GP",strata,"DF1","Numerator degrees of freedom",VT_INTEGER);
      add_var("GP",strata,"DF2","Residual degrees of freedom",VT_INTEGER);
      add_var( "GP", strata, "BIC", "Minimum BIC score [bic or bic-ms]", VT_REAL );
      add_var( "GP", strata, "BIC_ORDER", "BIC-selected order in samples", VT_INTEGER );
      add_var( "GP", strata, "BIC_ORDER_MS", "BIC-selected order in milliseconds", VT_REAL );
    }

  //
  // CORREL
  //

  add_cmd( "cc" , "CORREL" , "Pairwise channel correlation" );
  add_url( "CORREL" , "cross-signal-analysis/#correl" );
  add_verb( "CORREL" ,
            "Estimate pairwise linear association between channels using Pearson "
            "correlation.\n\n"
            "CORREL compares channels directly in the time domain, either over the "
            "whole available trace or epoch by epoch. In addition to pairwise "
            "coefficients, Luna can summarize each channel's correlation profile "
            "across the rest of the montage." );
  
  add_param( "CORREL" , "sig" , "C3,C4" , "Restrict analysis to these channels (all-by-all pairs)" );
  add_param( "CORREL" , "sig1" , "C3,C4" , "Restrict analysis to sig1 x sig2 channel pairs only" );
  add_param( "CORREL" , "sig2" , "F3,F4" , "Restrict analysis to sig1 x sig2 channel pairs only" );
  
  add_param( "CORREL" , "sr" , "128" , "Resample channels to this sample rate if needed" );
  add_param( "CORREL" , "epoch" , "" , "Display per-epoch, and estimate mean and median correlation across epochs" );

  add_param( "CORREL" , "ch-low" , "0.1" , "Number of correlations below threshold for this channel" );
  add_param( "CORREL" , "ch-high" , "0.98" , "Number of correlations above threshold for this channel" );
  
  add_table( "CORREL" , "CH1,CH2" , "Whole-signal correlations for pairs of channels" );
  add_var( "CORREL" , "CH1,CH2" , "R", "Pearson product moment correlation" , VT_REAL );
  add_var( "CORREL" , "CH1,CH2" , "R_MEAN", "(If epoch is specified) the mean of epoch-level correlations" , VT_REAL );
  add_var( "CORREL" , "CH1,CH2" , "R_MEDIAN" ,  "(If epoch is specified) the median of epoch-level correlations" , VT_REAL );

  add_table( "CORREL" , "CH" , "Channel-level summaries of correlations" );
  add_var( "CORREL" , "CH" , "SUMM_LOW", "Number of correlations below ch-low threshold" , VT_INTEGER );
  add_var( "CORREL" , "CH" , "SUMM_HIGH", "Number of correlations above ch-high threshold" , VT_INTEGER );
  
  add_var( "CORREL" , "CH" , "SUMM_MEAN", "Mean correlation for this channel" , VT_REAL );
  add_var( "CORREL" , "CH" , "SUMM_N", "Number of channel pairs contributing to summaries" , VT_INTEGER );
  add_var( "CORREL" , "CH" , "SUMM_MIN", "Min correlation for this channel" , VT_REAL );
  add_var( "CORREL" , "CH" , "SUMM_MAX", "Max correlation for this channel" , VT_REAL );

  add_table( "CORREL" , "CHS" , "Sets of highly correlated channels" );
  add_var( "CORREL" , "CHS" , "SET", "Comma-delimited channel set" , VT_TEXT );
  add_var( "CORREL" , "CHS" , "N", "Number of channels in this set" , VT_INTEGER );
  
  add_table( "CORREL" , "CH1,CH2,E" , "Whole-signal correlations for pairs of channels" );
  add_var( "CORREL" , "CH1,CH2,E" , "R", "Pearson product moment correlation" , VT_REAL );
  set_compressed( "CORREL" , tfac_t( "CH1,CH2,E" ) );

  add_table( "CORREL" , "" , "Whole-record correlation summaries" );
  add_var( "CORREL" , "" , "SUMM_HIGH_N", "Number of channels with correlations above ch-high" , VT_INTEGER );
  add_var( "CORREL" , "" , "SUMM_HIGH_CHS", "Comma-delimited channels exceeding ch-high" , VT_TEXT );

  //
  // MI
  //

  add_cmd( "cc" , "MI" , "Mutual information" );
  add_url( "MI" , "cross-signal-analysis/#mi" );
  add_verb( "MI" ,
            "Estimate pairwise dependence with information-theoretic measures "
            "instead of linear correlation alone.\n\n"
            "MI discretizes paired signals, estimates the joint and marginal "
            "distributions, and then derives mutual information, total correlation, "
            "dual total correlation, and entropy summaries. This can capture "
            "nonlinear dependence that Pearson correlation would miss." );

  add_param( "MI" , "sig" , "C3,C4,F3,F4" , "Optionally specify channels (defaults to all)" );
  add_param( "MI" , "epoch" , "" , "Report MI and other measures per epoch" );
  add_param( "MI" , "scott" , "" , "Use Scott's rule to determine bin number" );
  add_param( "MI" , "sturges" , "" , "Use Sturges' rule to determine bin number" );
  add_param( "MI" , "permute" , "1000" , "Estimate empirical significance via permutation, with N replicates" );

  add_table( "MI" , "CH1,CH2" , "Output for the whole signal pairs" );
  add_var( "MI" , "CH1,CH2" , "MI" , "Mutual information" , VT_REAL );
  add_var( "MI" , "CH1,CH2" , "TOTCORR" , "Total correlation" , VT_REAL );
  add_var( "MI" , "CH1,CH2" , "DTOTCORR" , "Dual total correlation" , VT_REAL );
  add_var( "MI" , "CH1,CH2" , "JINF" , "Joint entropy" , VT_REAL );
  add_var( "MI" , "CH1,CH2" , "INFA" , "Marginal entropy of first signal" , VT_REAL );
  add_var( "MI" , "CH1,CH2" , "INFB" , "Marginal entropy of second signal" , VT_REAL );
  add_var( "MI" , "CH1,CH2" , "NBINS" , "Number of bins" , VT_INTEGER );
  add_var( "MI" , "CH1,CH2" , "EMP" , "Empirical significance [permute]" , VT_REAL );
  add_var( "MI" , "CH1,CH2" , "Z" , "Z statistic [permute]" , VT_REAL );

  add_table( "MI" , "CH1,CH2,E" , "Output per epoch" );
  add_var( "MI" , "CH1,CH2,E" , "MI" , "Mutual information" , VT_REAL );
  add_var( "MI" , "CH1,CH2,E" , "TOTCORR" , "Total correlation" , VT_REAL );
  add_var( "MI" , "CH1,CH2,E" , "DTOTCORR" , "Dual total correlation" , VT_REAL );
  add_var( "MI" , "CH1,CH2,E" , "JINF" , "Joint entropy" , VT_REAL );
  add_var( "MI" , "CH1,CH2,E" , "INFA" , "Marginal entropy of first signal" , VT_REAL );
  add_var( "MI" , "CH1,CH2,E" , "INFB" , "Marginal entropy of second signal" , VT_REAL );
  set_compressed( "MI" , tfac_t( "CH1,CH2,E" ) );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // INTERVAL-BASED ANALYSIS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // TLOCK
  //

  add_cmd( "interval" , "TLOCK" , "Time-locked averaging" );
  add_url( "TLOCK" , "intervals/#tlock" );
  add_verb( "TLOCK" ,
            "Builds fixed-width windows around either cached sample-point events\n"
            "or existing epochs, then summarizes the aligned traces across time.\n"
            "This is a generic event-locked averaging command rather than a\n"
            "spindle-specific tool.\n"
            "\n"
            "In cache mode, TLOCK reads sample indices from a cache such as one\n"
            "created by PEAKS or Z-PEAKS and extracts a symmetric window around\n"
            "each point. In epoch mode, each epoch becomes one aligned window,\n"
            "with an optional redefinition of where time zero sits via mid.\n"
            "\n"
            "Current structured output is the number of accepted intervals plus,\n"
            "for each time offset, the mean, SD and median. If the cache carries\n"
            "extra strata, those are preserved as additional output factors." );
  add_param( "TLOCK" , "sig" , "C3,C4" , "One or more signals to summarize" );
  add_param( "TLOCK" , "cache" , "c1" , "Cache of sample-point events to align to" );
  add_param( "TLOCK" , "epoch" , "" , "Use epochs rather than cached sample-point events" );
  add_param( "TLOCK" , "w" , "2" , "Half-window size in seconds around each cached event" );
  add_param( "TLOCK" , "mid" , "0" , "In epoch mode, redefine time zero within the epoch" );
  add_param( "TLOCK" , "same-channel" , "" , "In cache mode, only use seed strata that match the readout channel" );
  add_param( "TLOCK" , "channel-postfix" , "_SIGMA" , "Allow same-channel matching after adding a postfix to readout channels" );
  add_param( "TLOCK" , "seed-postfix" , "_SIGMA" , "Allow same-channel matching after adding a postfix to seed channels" );
  add_param( "TLOCK" , "tolog" , "" , "Take logs of the input signal before averaging" );
  add_param( "TLOCK" , "np" , "0.1" , "Normalize each interval using edge regions spanning this fraction of the window" );
  add_param( "TLOCK" , "zero" , "" , "After edge normalization, center each interval at zero" );
  add_param( "TLOCK" , "th" , "4" , "Remove interval outliers beyond this SD threshold before averaging" );
  add_param( "TLOCK" , "win" , "4" , "Winsorize interval outliers beyond this SD threshold before averaging" );

  add_table( "TLOCK" , "CH" , "Time-locked summary counts" );
  add_var( "TLOCK" , "CH" , "N" , "Number of accepted aligned intervals" , VT_INTEGER );
  add_table( "TLOCK" , "CH,SEC" , "Time-locked signal summaries by offset" );
  add_var( "TLOCK" , "CH,SEC" , "M" , "Mean aligned signal value" , VT_REAL );
  add_var( "TLOCK" , "CH,SEC" , "SD" , "SD of aligned signal values" , VT_REAL );
  add_var( "TLOCK" , "CH,SEC" , "MD" , "Median aligned signal value" , VT_REAL );

  //
  // WAVEFORMS
  //

  add_cmd( "interval" , "WAVEFORMS" , "Dump annotation-defined waveforms" );
  add_url( "WAVEFORMS" , "intervals/#waveforms" );
  add_verb( "WAVEFORMS" ,
            "WAVEFORMS writes raw annotation-defined waveforms to a binary .lwf shard.\n"
            "Each selected annotation instance becomes one waveform event. The dumped\n"
            "interval is the original annotation span, optionally expanded left and/or\n"
            "right by a fixed number of seconds. Time alignment is stored as metadata\n"
            "using the annotation start, midpoint or stop; the raw samples remain in\n"
            "their original time units. By default, channel-specific annotations are\n"
            "only considered when the annotation channel matches one of the requested\n"
            "signal labels; channel-agnostic annotations ('.') are still included.\n"
            "\n"
            "This command is intended to sit naturally in the normal Luna pipeline,\n"
            "for example after MASK/RE, filtering or annotation remapping. One call\n"
            "writes one .lwf file for the current individual; repeated calls can emit\n"
            "multiple files for the same EDF into a shared folder." );
  add_param( "WAVEFORMS" , "sig" , "C3,C4" , "One or more signals to dump" );
  add_param( "WAVEFORMS" , "annot" , "SPINDLE,SO" , "One or more annotation classes defining the waveform events" );
  add_param( "WAVEFORMS" , "lwf-dir" , "waves/" , "Output folder for .lwf files" );
  add_param( "WAVEFORMS" , "dir" , "waves/" , "Deprecated alias for lwf-dir" );
  add_param( "WAVEFORMS" , "tag" , "spindle-v1" , "User-defined tag stored in the file and used in auto-generated filenames" );
  add_param( "WAVEFORMS" , "overwrite" , "F" , "If set, always write/replace the 0001 .lwf shard for this ID/tag instead of allocating the next sequence number" );
  add_param( "WAVEFORMS" , "align" , "mid" , "Anchor to store for each waveform: start, mid or stop" );
  add_param( "WAVEFORMS" , "annot-ch-match" , "T" , "Match channel-specific annotations to the requested sig= channels; '.' or empty annotation channels still match" );
  add_param( "WAVEFORMS" , "require" , "full" , "Retention rule after MASK/RE: full requires the entire waveform interval be retained; any allows partial overlap" );
  add_param( "WAVEFORMS" , "w" , "0.5" , "Symmetric flank in seconds to add on both sides of each annotation" );
  add_param( "WAVEFORMS" , "w-left" , "0.25" , "Additional seconds to extend left of the annotation" );
  add_param( "WAVEFORMS" , "w-right" , "0.25" , "Additional seconds to extend right of the annotation" );
  add_param( "WAVEFORMS" , "catch22" , "" , "Precompute catch22 waveform metrics for each stored channel waveform" );
  add_param( "WAVEFORMS" , "catch24" , "" , "Precompute catch24 waveform metrics (catch22 plus mean and SD) for each stored channel waveform" );
  add_param( "WAVEFORMS" , "basic-stats" , "" , "Also store basic waveform metrics (duration, range, mean, SD) for each stored channel waveform" );

  add_table( "WAVEFORMS" , "FILE" , "Per-file waveform dump summary" );
  add_var( "WAVEFORMS" , "FILE" , "EDF_ID" , "EDF/individual ID stored in the shard" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE" , "EDF" , "Source EDF filename" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE" , "TAG" , "User-defined tag stored in the .lwf file" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE" , "ALIGN" , "Stored anchor mode" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE" , "START_DATE" , "EDF start date" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE" , "START_TIME" , "EDF start time" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE" , "N_ANNOTS" , "Number of defining annotation classes stored in the file header" , VT_INTEGER );
  add_var( "WAVEFORMS" , "FILE" , "ANNOTS" , "Comma-delimited defining annotation classes" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE" , "N_WAVES" , "Number of waveform events dumped" , VT_INTEGER );
  add_var( "WAVEFORMS" , "FILE" , "N_CH" , "Number of dumped channels" , VT_INTEGER );
  add_var( "WAVEFORMS" , "FILE" , "N_FEATURES" , "Number of precomputed waveform features stored per channel block" , VT_INTEGER );
  add_var( "WAVEFORMS" , "FILE" , "FEATURES" , "Comma-delimited waveform feature names stored in the .lwf file" , VT_TEXT );

  add_table( "WAVEFORMS" , "FILE,CH" , "Per-file channel summary for dumped waveforms" );
  add_var( "WAVEFORMS" , "FILE,CH" , "SR" , "Channel sample rate" , VT_REAL );
  add_var( "WAVEFORMS" , "FILE,CH" , "UNIT" , "Physical units from the EDF header" , VT_TEXT );
  add_var( "WAVEFORMS" , "FILE,CH" , "MIN_SAMPLES" , "Minimum samples per waveform for this channel" , VT_INTEGER );
  add_var( "WAVEFORMS" , "FILE,CH" , "MAX_SAMPLES" , "Maximum samples per waveform for this channel" , VT_INTEGER );

  //
  // PEAKS
  //

  add_cmd( "interval" , "PEAKS" , "Local extrema finder" );
  add_url( "PEAKS" , "intervals/#peaks" );
  add_verb( "PEAKS" ,
            "Finds local maxima by default, or minima if requested, within one\n"
            "or more signals. The command can work on the whole trace or within\n"
            "epochs, and it can ignore saturated plateaus by masking clipped\n"
            "runs before searching for extrema.\n"
            "\n"
            "PEAKS does not emit tabular writer output. Instead it is mainly used\n"
            "to populate a cache of sample indices for downstream commands such\n"
            "as TLOCK, or to create annotations around detected peaks." );
  add_param( "PEAKS" , "sig" , "C3,C4" , "One or more signals in which to find extrema" );
  add_param( "PEAKS" , "cache" , "c1" , "Optionally write detected peak sample points to a cache" );
  add_param( "PEAKS" , "annot" , "PKS" , "Optionally write detected peaks to an annotation class" );
  add_param( "PEAKS" , "w" , "0.1" , "If writing annotations, expand each peak by +/- this many seconds" );
  add_param( "PEAKS" , "epoch" , "" , "Find extrema separately within each epoch" );
  add_param( "PEAKS" , "clipped" , "3" , "Ignore clipped runs of at least this many identical extreme samples" );
  add_param( "PEAKS" , "min" , "" , "Also find minima" );
  add_param( "PEAKS" , "min-only" , "" , "Find minima only" );
  add_param( "PEAKS" , "percentile" , "20" , "Optionally retain only the top percentile of detected extrema" );

  //
  // Z-PEAKS
  //

  add_cmd( "interval" , "Z-PEAKS" , "Smoothed z-score peak detector" );
  add_url( "Z-PEAKS" , "intervals/#z-peaks" );
  add_verb( "Z-PEAKS" ,
            "Detects peaks using a moving-baseline z-score heuristic. A local\n"
            "running mean and SD are estimated over a lag window, candidate peak\n"
            "regions are called when the signal exceeds a z threshold, and those\n"
            "regions can optionally be expanded with a secondary flank threshold.\n"
            "\n"
            "Like PEAKS, this command is mainly used to create annotations or a\n"
            "cache of peak sample points for later interval-based analyses." );
  add_param( "Z-PEAKS" , "sig" , "C3,C4" , "One or more signals in which to detect peaks" );
  add_param( "Z-PEAKS" , "w" , "5" , "Lag window in seconds for the moving baseline" );
  add_param( "Z-PEAKS" , "th" , "3.5" , "Primary z-score threshold for the core peak region" );
  add_param( "Z-PEAKS" , "sec" , "0.2" , "Minimum duration in seconds for the core region" );
  add_param( "Z-PEAKS" , "influence" , "0.01" , "How much detected peaks influence the moving baseline" );
  add_param( "Z-PEAKS" , "max" , "10" , "Optional upper z-score limit for accepted peaks" );
  add_param( "Z-PEAKS" , "th2" , "2" , "Optional secondary threshold for flanking regions" );
  add_param( "Z-PEAKS" , "sec2" , "0.1" , "Minimum duration in seconds for flanking regions" );
  add_param( "Z-PEAKS" , "negatives" , "" , "Also allow negative-going excursions" );
  add_param( "Z-PEAKS" , "annot" , "ZPKS" , "Optionally write detected peaks to an annotation class" );
  add_param( "Z-PEAKS" , "add-flanking" , "0.1" , "If writing annotations, extend each detected interval on both sides" );
  add_param( "Z-PEAKS" , "cache" , "c1" , "Optionally write peak sample points to a cache" );

  //
  // OVERLAP
  //

  add_cmd( "interval" , "OVERLAP" , "Permutation overlap statistics" );
  add_url( "OVERLAP" , "intervals/#overlap" );
  add_verb( "OVERLAP" ,
            "Compares seed annotations against other annotations using overlap,\n"
            "nearest-neighbour distance, and optional offset-based enrichment\n"
            "profiles. Significance is assessed by permutation within background\n"
            "intervals or, optionally, by local event-based permutation.\n"
            "\n"
            "The command can pool or preserve channels, reduce annotations to\n"
            "starts, stops, midpoints or relative-position markers, constrain the\n"
            "permutation space with background intervals, and report pairwise,\n"
            "seed-wise and pileup summaries." );
  add_param( "OVERLAP" , "seed" , "SP,SO" , "Seed annotation class or classes" );
  add_param( "OVERLAP" , "other" , "AROUSAL" , "Optional non-seed annotation classes to compare against" );
  add_param( "OVERLAP" , "bg" , "NREM" , "Background intervals that define where events can be evaluated or permuted" );
  add_param( "OVERLAP" , "xbg" , "ART" , "Exclusionary background intervals to remove from bg" );
  add_param( "OVERLAP" , "edges" , "0.5" , "Trim this many seconds from both edges of each background interval" );
  add_param( "OVERLAP" , "nreps" , "1000" , "Number of permutations" );
  add_param( "OVERLAP" , "w" , "10" , "Window in seconds for nearest-neighbour distance summaries" );
  add_param( "OVERLAP" , "mw" , "60" , "Window in seconds for marker-based distances" );
  add_param( "OVERLAP" , "mw-left" , "" , "Forward/backward marker search limit on the left (seconds); defaults to mw" );
  add_param( "OVERLAP" , "mw-right" , "" , "Forward/backward marker search limit on the right (seconds); defaults to mw" );
  add_param( "OVERLAP" , "overlap" , "0" , "Minimum proportional overlap required to count as a match" );
  add_param( "OVERLAP" , "offset" , "0.5,0.5,5" , "Offset-window grid as size,increment,max in seconds" );
  add_param( "OVERLAP" , "offset-seed" , "SP" , "Restrict offset analyses to these seed annotations" );
  add_param( "OVERLAP" , "offset-other" , "SO" , "Restrict offset analyses to these other annotations" );
  add_param( "OVERLAP" , "pool-channels" , "" , "Pool annotation channels into shared annotation classes" );
  add_param( "OVERLAP" , "within-channel" , "" , "Only compare annotations within the same channel" );
  add_param( "OVERLAP" , "midpoint" , "SP" , "Reduce all or selected annotations to their midpoints" );
  add_param( "OVERLAP" , "start" , "SP" , "Reduce all or selected annotations to their start times" );
  add_param( "OVERLAP" , "stop" , "SP" , "Reduce all or selected annotations to their stop times" );
  add_param( "OVERLAP" , "rp" , "SO|peak" , "Reduce selected annotations to a relative-position meta-data marker" );
  add_param( "OVERLAP" , "f" , "0.5" , "Add flanking time to seeds before analysis" );
  add_param( "OVERLAP" , "d2-quant" , "" , "Use lead-vs-lag balance rather than signed seconds for D2" );
  add_param( "OVERLAP" , "dist-excludes-overlapping" , "" , "Exclude overlapping events from nearest-distance calculations" );
  add_param( "OVERLAP" , "seed-seed" , "" , "Include seed-vs-seed comparisons" );
  add_param( "OVERLAP" , "pileup" , "" , "Report seed-group pileup summaries" );
  add_param( "OVERLAP" , "shuffle-others" , "" , "Permute non-seed annotations as well as seeds" );
  add_param( "OVERLAP" , "fixed" , "SP" , "Do not permute these annotations" );
  add_param( "OVERLAP" , "max-shuffle" , "30" , "Constrain shuffles to within this many seconds" );
  add_param( "OVERLAP" , "event-perm" , "5" , "Use local event-based permutation within this neighbourhood" );
  add_param( "OVERLAP" , "marker" , "LIGHTS_OFF" , "Marker annotations for event-permutation summaries" );
  add_param( "OVERLAP" , "align" , "SP_C3|SP_C4" , "Permute aligned annotation groups together" );
  add_param( "OVERLAP" , "ordered" , "" , "Preserve order in seed-seed group summaries" );
  add_param( "OVERLAP" , "contrasts" , "A|B-C|D" , "Evaluate user-defined contrasts between overlap terms" );
  add_param( "OVERLAP" , "matched" , "MATCHED" , "Create a new annotation containing matched seeds" );
  add_param( "OVERLAP" , "unmatched" , "UNMATCHED" , "Create a new annotation containing unmatched seeds" );
  add_param( "OVERLAP" , "m-count" , "1" , "Require at least this many matches to count as matched" );
  add_param( "OVERLAP" , "chs-inc" , "C3,C4" , "Restrict to these annotation channels" );
  add_param( "OVERLAP" , "chs-exc" , "EMG" , "Exclude these annotation channels" );
  add_param( "OVERLAP" , "flt" , "wgt,10,." , "Filter annotations by numeric meta-data limits" );
  add_param( "OVERLAP" , "add-shuffled-annots" , "SP" , "After the first permutation, write shuffled annotations back into the EDF" );
  add_param( "OVERLAP" , "shuffled-annots-tag" , "s_" , "Prefix for shuffled annotation classes" );
  add_param( "OVERLAP" , "a-list" , "annots.lst" , "In multi-sample mode, list of IDs and annotation files" );
  add_param( "OVERLAP" , "merged" , "merged" , "In multi-sample mode, basename for the temporary merged annotation file" );
  add_param( "OVERLAP" , "set-id" , "" , "In multi-sample mode, add source individual IDs as annotation meta-data" );
  add_param( "OVERLAP" , "set-id-key" , "ID" , "Meta-data key to use for multi-sample IDs" );
  add_param( "OVERLAP" , "keep-metadata" , "" , "Retain original annotation meta-data when merging multi-sample input" );

  add_table( "OVERLAP" , "SEEDS" , "Seed-group pileup summaries" );
  add_var( "OVERLAP" , "SEEDS" , "OBS" , "Observed pileup count for this seed combination" , VT_INTEGER );
  add_var( "OVERLAP" , "SEEDS" , "EXP" , "Expected pileup count under permutation" , VT_REAL );
  add_var( "OVERLAP" , "SEEDS" , "P" , "Empirical p-value for pileup enrichment" , VT_REAL );
  add_var( "OVERLAP" , "SEEDS" , "Z" , "Z-score for pileup enrichment" , VT_REAL );

  add_table( "OVERLAP" , "SEED" , "Seed-level overlap summaries" );
  add_var( "OVERLAP" , "SEED" , "PROP" , "Observed proportion of seed time overlapped by any other event" , VT_REAL );
  add_var( "OVERLAP" , "SEED" , "PROP_EXP" , "Expected proportion of seed time overlapped under permutation" , VT_REAL );
  add_var( "OVERLAP" , "SEED" , "PROP_P" , "Empirical p-value for proportional overlap" , VT_REAL );
  add_var( "OVERLAP" , "SEED" , "PROP_Z" , "Z-score for proportional overlap" , VT_REAL );

  add_table( "OVERLAP" , "SEED,OTHERS" , "Seed versus pooled-other overlap counts" );
  add_var( "OVERLAP" , "SEED,OTHERS" , "N_OBS" , "Observed count of pooled-other overlaps" , VT_INTEGER );
  add_var( "OVERLAP" , "SEED,OTHERS" , "N_EXP" , "Expected count of pooled-other overlaps under permutation" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHERS" , "N_Z" , "Z-score for pooled-other overlap count" , VT_REAL );

  add_table( "OVERLAP" , "SEED,OTHER" , "Seed-other pairwise overlap and distance summaries" );
  add_var( "OVERLAP" , "SEED,OTHER" , "SEED_ANNOT" , "Seed annotation class label" , VT_TEXT );
  add_var( "OVERLAP" , "SEED,OTHER" , "SEED_CH" , "Seed annotation channel label" , VT_TEXT );
  add_var( "OVERLAP" , "SEED,OTHER" , "OTHER_ANNOT" , "Other annotation class label" , VT_TEXT );
  add_var( "OVERLAP" , "SEED,OTHER" , "OTHER_CH" , "Other annotation channel label" , VT_TEXT );
  add_var( "OVERLAP" , "SEED,OTHER" , "N_OBS" , "Observed number of overlapping events" , VT_INTEGER );
  add_var( "OVERLAP" , "SEED,OTHER" , "N_EXP" , "Expected number of overlapping events under permutation" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "N_P" , "Empirical p-value for overlap count" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "N_Z" , "Z-score for overlap count" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D1_OBS" , "Observed mean absolute nearest distance" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D1_EXP" , "Expected mean absolute nearest distance" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D1_P" , "Empirical p-value for absolute nearest distance" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D1_Z" , "Z-score for absolute nearest distance" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D_N" , "Number of seed events contributing to nearest-distance summaries" , VT_INTEGER );
  add_var( "OVERLAP" , "SEED,OTHER" , "D_N_EXP" , "Expected number of seed events contributing to nearest-distance summaries" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D2_OBS" , "Observed signed distance summary (positive: other follows seed)" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D2_SEC" , "Observed mean signed nearest distance in seconds (positive: other follows seed)" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D2_LEAD" , "Proportion of eligible non-overlapping matches with other before seed (negative distance)" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D2_LAG" , "Proportion of eligible non-overlapping matches with other after seed (positive distance)" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D2_EXP" , "Expected signed distance summary under permutation (positive: other follows seed)" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D2_P" , "Empirical p-value for the signed distance summary" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER" , "D2_Z" , "Z-score for the signed distance summary" , VT_REAL );

  add_table( "OVERLAP" , "SEED,OTHER,OFFSET" , "Offset-window overlap enrichment profiles" );
  add_var( "OVERLAP" , "SEED,OTHER,OFFSET" , "INT" , "Human-readable description of the offset window" , VT_TEXT );
  add_var( "OVERLAP" , "SEED,OTHER,OFFSET" , "N_OBS" , "Observed overlap count in this offset window" , VT_INTEGER );
  add_var( "OVERLAP" , "SEED,OTHER,OFFSET" , "N_EXP" , "Expected overlap count in this offset window" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER,OFFSET" , "N_P" , "Empirical p-value for offset-window overlap" , VT_REAL );
  add_var( "OVERLAP" , "SEED,OTHER,OFFSET" , "N_Z" , "Z-score for offset-window overlap" , VT_REAL );

  //
  // MEANS
  //

  add_cmd( "interval" , "MEANS" , "Signal means by annotation" );
  add_url( "MEANS" , "intervals/#means" );
  add_verb( "MEANS" ,
            "Computes signal means over the spans defined by one or more\n"
            "annotations. Means are reported by annotation class and, if\n"
            "requested, by annotation instance as well.\n"
            "\n"
            "The command can also compute left and right flanking means around\n"
            "each annotation, and for instance-level output it can optionally\n"
            "rescale means within an annotation class to a 0-1 range." );
  add_param( "MEANS" , "sig" , "C3,C4" , "One or more signals to summarize" );
  add_param( "MEANS" , "annot" , "FS,SS" , "One or more annotations" );
  add_param( "MEANS" , "w" , "5" , "Optional flanking window before/after each annotation" );
  add_param( "MEANS" , "by-instance" , "" , "Output means by annotation instance as well as by class" );
 
  add_table( "MEANS" , "CH,ANNOT" , "Annotation class means, by channel" );
  add_var( "MEANS" , "CH,ANNOT" , "M" , "Mean signal value across all instances of that annotation" , VT_REAL );
  add_var( "MEANS" , "CH,ANNOT" , "S" , "Total annotation span in seconds" , VT_REAL );
  add_var( "MEANS" , "CH,ANNOT" , "L" , "Left-flanking mean (if 'w' set)" , VT_REAL );
  add_var( "MEANS" , "CH,ANNOT" , "R" , "Right-flanking mean (if 'w' set)" , VT_REAL );

  add_table( "MEANS" , "CH,ANNOT,INST" , "Annotation class/instance means, by channel" );
  add_var( "MEANS" , "CH,ANNOT,INST" , "M" , "Mean signal value for that annotation instance" , VT_REAL );  
  add_var( "MEANS" , "CH,ANNOT,INST" , "S" , "Annotation span in seconds" , VT_REAL );
  add_var( "MEANS" , "CH,ANNOT,INST" , "L" , "Left-flanking mean (if 'w' set)" , VT_REAL );
  add_var( "MEANS" , "CH,ANNOT,INST" , "R" , "Right-flanking mean (if 'w' set)" , VT_REAL );
  add_var( "MEANS" , "CH,ANNOT,INST" , "M1" , "Within-class 0-1 normalized mean" , VT_REAL );  

  //
  // SIGDYN
  //

  add_cmd( "interval" , "SIGDYN" , "Temporal dynamics of a signal" );
  add_url( "SIGDYN" , "dynamics/#sigdyn" );
  add_verb( "SIGDYN" ,
            "Summarizes signal dynamics overall, by stage/cycle, around\n"
            "annotations, and optionally on a normalized HYPNO-night template." );
  add_param( "SIGDYN" , "sig" , "SpO2" , "One or more signals to summarize" );
  add_param( "SIGDYN" , "epoch-stats" , "F" , "Disable simple stage/cycle/stability-stratified descriptive statistics (default T)" );
  add_param( "SIGDYN" , "stable-flank" , "1" , "Number of flanking epochs on each side that must share the same stage for an epoch to be considered STABLE" );
  add_param( "SIGDYN" , "annot" , "arousal,resp_event" , "Annotation classes to use as peri-event anchors" );
  add_param( "SIGDYN" , "hypno-annot" , "F" , "Disable auto-discovery of HYPNO-derived landmark/cycle/transition anchors (default T)" );
  add_param( "SIGDYN" , "w" , "60" , "Half-window size in seconds around each anchor; or two comma-separated values w=pre,post for an asymmetric window" );
  add_param( "SIGDYN" , "anchor" , "middle" , "Where within an annotation instance's interval the t=0 anchor sits: start, middle or end (default start)" );
  add_param( "SIGDYN" , "bin-align" , "start" , "Which part of each SEC bin sits at its labeled k*inc offset: start, middle or end (default middle)" );
  add_param( "SIGDYN" , "tolog" , "" , "Take logs of the input signal before peri-event averaging" );
  add_param( "SIGDYN" , "th" , "4" , "Remove peri-event outliers beyond this SD threshold before averaging (default: disabled)" );
  add_param( "SIGDYN" , "win" , "4" , "Winsorize peri-event outliers beyond this SD threshold before averaging (default: disabled)" );
  add_param( "SIGDYN" , "min-n" , "5" , "Minimum accepted peri-event windows to emit output for an anchor (default 1)" );
  add_param( "SIGDYN" , "norm" , "pre" , "Normalize each peri-event window before averaging, against its own pre-anchor bins (pre) or all its bins (window)" );
  add_param( "SIGDYN" , "mode" , "sub" , "With norm=, how the baseline is applied: sub (v-mean), ratio (v/mean) or z ((v-mean)/SD) (default sub)" );
  add_param( "SIGDYN" , "bin" , "10" , "Bin width in seconds for CH,ANNOT,SEC (default: native per-sample resolution)" );
  add_param( "SIGDYN" , "inc" , "5" , "Step between bins in seconds; requires bin=; < bin overlaps, > bin gaps (default: = bin)" );
  add_param( "SIGDYN" , "require-full" , "T" , "Require an instance's entire window to be available, rather than allowing partial contributions (default F)" );
  add_param( "SIGDYN" , "norm-night" , "T" , "Emit a normalized HYPNO-night template (C0_PRE_W, per-cycle NREM quintiles/REM, pooled C4+, CE_POST_W) when HYPNO annotations are present (default T; use F to disable)" );

  add_table( "SIGDYN" , "CH" , "Overall (all epochs) descriptive statistics of the per-epoch signal mean" );
  add_var( "SIGDYN" , "CH" , "N" , "Number of epochs" , VT_INTEGER );
  add_var( "SIGDYN" , "CH" , "MEAN" , "Mean of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH" , "SD" , "SD of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH" , "MIN" , "Min of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH" , "MAX" , "Max of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH" , "RANGE" , "Max minus min of per-epoch signal means" , VT_REAL );

  add_table( "SIGDYN" , "CH,SS" , "Descriptive statistics of the per-epoch signal mean, by sleep stage" );
  add_var( "SIGDYN" , "CH,SS" , "N" , "Number of epochs" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,SS" , "MEAN" , "Mean of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS" , "SD" , "SD of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS" , "MIN" , "Min of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS" , "MAX" , "Max of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS" , "RANGE" , "Max minus min of per-epoch signal means" , VT_REAL );

  add_table( "SIGDYN" , "CH,SS,STABLE" , "Descriptive statistics of the per-epoch signal mean, by sleep stage and local stability (STABLE)" );
  add_var( "SIGDYN" , "CH,SS,STABLE" , "N" , "Number of epochs" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,SS,STABLE" , "MEAN" , "Mean of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,STABLE" , "SD" , "SD of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,STABLE" , "MIN" , "Min of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,STABLE" , "MAX" , "Max of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,STABLE" , "RANGE" , "Max minus min of per-epoch signal means" , VT_REAL );

  add_table( "SIGDYN" , "CH,C" , "Descriptive statistics of the per-epoch signal mean, by NREM cycle (only if cycles present)" );
  add_var( "SIGDYN" , "CH,C" , "N" , "Number of epochs" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,C" , "MEAN" , "Mean of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,C" , "SD" , "SD of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,C" , "MIN" , "Min of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,C" , "MAX" , "Max of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,C" , "RANGE" , "Max minus min of per-epoch signal means" , VT_REAL );

  add_table( "SIGDYN" , "CH,SS,C" , "Descriptive statistics of the per-epoch signal mean, by sleep stage and NREM cycle (only if cycles present)" );
  add_var( "SIGDYN" , "CH,SS,C" , "N" , "Number of epochs" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,SS,C" , "MEAN" , "Mean of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,C" , "SD" , "SD of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,C" , "MIN" , "Min of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,C" , "MAX" , "Max of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,SS,C" , "RANGE" , "Max minus min of per-epoch signal means" , VT_REAL );

  add_table( "SIGDYN" , "CH,ANNOT" , "Peri-event summary (overall/flanking means), by anchor annotation" );
  add_var( "SIGDYN" , "CH,ANNOT" , "N" , "Number of distinct contributing instances" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,ANNOT" , "M" , "Mean of per-offset/bin means across the whole window" , VT_REAL );
  add_var( "SIGDYN" , "CH,ANNOT" , "S" , "Total span of the anchor annotation's instances, in seconds" , VT_REAL );
  add_var( "SIGDYN" , "CH,ANNOT" , "L" , "Mean of per-offset/bin means over negative (pre-anchor) offsets" , VT_REAL );
  add_var( "SIGDYN" , "CH,ANNOT" , "R" , "Mean of per-offset/bin means over positive (post-anchor) offsets" , VT_REAL );

  add_table( "SIGDYN" , "CH,ANNOT,SEC" , "Peri-event signal summaries by offset/bin" );
  add_var( "SIGDYN" , "CH,ANNOT,SEC" , "N" , "Number of distinct contributing instances at this offset/bin" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,ANNOT,SEC" , "M" , "Mean aligned signal value" , VT_REAL );
  add_var( "SIGDYN" , "CH,ANNOT,SEC" , "SD" , "SD of aligned signal values" , VT_REAL );
  add_var( "SIGDYN" , "CH,ANNOT,SEC" , "MD" , "Median aligned signal value" , VT_REAL );

  add_table( "SIGDYN" , "CH,NH" , "Signal summaries on the normalized HYPNO-night template (optional norm-night=T)" );
  add_var( "SIGDYN" , "CH,NH" , "C" , "Canonical cycle group (0, 1, 2, 3, or 4 for C4+)" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,NH" , "PHASE" , "Canonical phase (PRE_W, NREM, or REM)" , VT_TEXT );
  add_var( "SIGDYN" , "CH,NH" , "Q" , "NREM quintile (1-5; zero for PRE_W/REM)" , VT_INTEGER );
  add_var( "SIGDYN" , "CH,NH" , "DUR" , "Duration of contributing epochs in seconds" , VT_REAL );
  add_var( "SIGDYN" , "CH,NH" , "MEAN" , "Mean of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,NH" , "SD" , "SD of per-epoch signal means" , VT_REAL );
  add_var( "SIGDYN" , "CH,NH" , "MIN" , "Minimum per-epoch signal mean" , VT_REAL );
  add_var( "SIGDYN" , "CH,NH" , "MAX" , "Maximum per-epoch signal mean" , VT_REAL );

  //
  // MOTIF
  //

  add_cmd( "interval" , "MOTIF" , "Discover recurrent multivariate motifs; report recurrence and enrichment relative to a surrogate null" );
  add_url( "MOTIF" , "dynamics/#motif" );
  add_verb( "MOTIF" ,
            "Samples candidate templates from already-derived feature channels (one common\n"
            "sampling rate) and reports consolidated motif families with two distinct\n"
            "quantities: recurrence (how often a pattern recurs closely in the observed\n"
            "data; null-free) and enrichment (observed vs. surrogate prevalence). By default\n"
            "(select=recur) motifs are selected by recurrence and enrichment is reported\n"
            "alongside; select=enrich selects by enrichment instead. Scores are descriptive\n"
            "ranking statistics, not calibrated significance estimates. Discontinuous (EDF+D)\n"
            "data, masked epochs and excl=/incl= annotations are honored: no window spans a gap." );
  add_param( "MOTIF" , "sig" , "TF_*,HR,SPO2" , "Feature channels (must share one sampling rate)" );
  add_param( "MOTIF" , "dur" , "10,30,60" , "Motif duration(s) in seconds" );
  add_param( "MOTIF" , "cands" , "500" , "Number of randomly sampled candidate templates per duration (default 500)" );
  add_param( "MOTIF" , "nreps" , "20" , "Number of surrogate realizations (default 20)" );
  add_param( "MOTIF" , "select" , "recur" , "Selection criterion: recur (count of recurrences within a radius relative to the template's median distance; null-free) or enrich (null-adjusted enrichment, radius optimized against the null) (default recur)" );
  add_param( "MOTIF" , "rec-r" , "auto" , "select=recur: matching radius as a fraction of the template's median distance to all windows, or auto: the median over candidates of the relative distance of their min-occ-th occurrence (default auto)" );
  add_param( "MOTIF" , "null" , "iaaft,shift" , "Null model(s): iaaft (multivariate amplitude-adjusted Fourier), mphase (common-phase Fourier), phase (independent Fourier), shift (independent circular shifts) or none; the first drives select=enrich, all are evaluated at the selected radius (default iaaft)" );
  add_param( "MOTIF" , "iaaft-iter" , "19" , "IAAFT: maximum number of Fourier steps per block (default 19)" );
  add_param( "MOTIF" , "iaaft-tol" , "0.001" , "IAAFT: stop once the relative decrease of the discrepancy falls to this value (default 0, off: always iaaft-iter steps)" );
  add_param( "MOTIF" , "iaaft-out" , "marg" , "IAAFT: return the rank-remap stage (marg: exact marginals, approximate spectra) or the Fourier stage (spec: exact spectra and cross-spectra, approximate marginals) (default marg)" );
  add_param( "MOTIF" , "iaaft-rot" , "ls" , "IAAFT: common phase rotation, ls (amplitude-weighted least squares) or eq20 (unweighted, Schreiber & Schmitz eq. 20 / TISEAN) (default ls)" );
  add_param( "MOTIF" , "iaaft-init" , "phase" , "IAAFT: starting point, phase (common-phase Fourier surrogate) or shuffle (independent permutations, TISEAN) (default phase)" );
  add_param( "MOTIF" , "iaaft-tisean" , "T" , "IAAFT: TISEAN reference configuration (eq20, shuffle, stop when the discrepancy no longer decreases, cap 1000); other iaaft-* options override" );
  add_param( "MOTIF" , "norm" , "robust" , "Global feature scaling: robust (median/MAD), z or none (default robust)" );
  add_param( "MOTIF" , "log" , "SIG1,SIG2" , "Log-transform these features (or all, if no value) before scaling" );
  add_param( "MOTIF" , "w" , "1,1,2" , "Per-feature weights, in sig= order" );
  add_param( "MOTIF" , "score" , "kl" , "select=enrich ranking statistic: kl (one-sided Bernoulli KL), cdf, excess (observed minus expected occurrences), logfold (log2 regularized fold) or soft (log2 fold of kernel-weighted prevalence) (default kl)" );
  add_param( "MOTIF" , "min-occ" , "20" , "Minimum distinct observed occurrences, excluding the seed (default 20)" );
  add_param( "MOTIF" , "min-blocks" , "2" , "Minimum distinct blocks containing occurrences (default 1)" );
  add_param( "MOTIF" , "min-fold" , "2" , "select=enrich: minimum window-prevalence fold enrichment (default 1)" );
  add_param( "MOTIF" , "top" , "20" , "Maximum number of non-redundant motif families per duration (default 20)" );
  add_param( "MOTIF" , "redund" , "0.5" , "Occurrence-overlap fraction above which a candidate is redundant (default 0.5)" );
  add_param( "MOTIF" , "seed" , "123" , "Random seed (default 12345)" );
  add_param( "MOTIF" , "stride" , "1" , "Target window stride, in samples (default 1)" );
  add_param( "MOTIF" , "ngrid" , "40" , "Number of candidate matching radii (default 40)" );
  add_param( "MOTIF" , "pmin" , "0.0005" , "Smallest observed prevalence spanned by the radius grid (default 0.0005)" );
  add_param( "MOTIF" , "pmax" , "0.25" , "Largest observed prevalence spanned by the radius grid (default 0.1)" );
  add_param( "MOTIF" , "pc" , "1" , "Pseudocount added to null match counts (default 1)" );
  add_param( "MOTIF" , "block-sec" , "300" , "Split valid runs into blocks of about this length for nonstationary surrogates" );
  add_param( "MOTIF" , "strata" , "N1,N2,N3,R,W" , "Context annotations: blocks split by stratum, null generated within stratum, per-stratum output; unlabeled time excluded" );
  add_param( "MOTIF" , "excl" , "artifact" , "Exclude time covered by these annotations" );
  add_param( "MOTIF" , "incl" , "N2,N3" , "Restrict to time covered by these annotations" );
  add_param( "MOTIF" , "dist" , "auto" , "Distance implementation: auto, direct or fft (default auto)" );
  add_param( "MOTIF" , "occ" , "T" , "Output each occurrence (default F)" );
  add_param( "MOTIF" , "tpl" , "F" , "Suppress template output (default T)" );
  add_param( "MOTIF" , "annot" , "MOTIF" , "Add occurrence annotations, one class per motif: <annot>_<id>" );
  add_param( "MOTIF" , "save" , "motifs.txt" , "Save fixed motif definitions (templates, radius, normalization)" );
  add_param( "MOTIF" , "motifs" , "motifs.txt" , "Apply previously saved fixed motifs (no optimization) instead of discovery" );
  add_param( "MOTIF" , "renorm" , "T" , "With motifs=, refit scaling on this recording (same method/log) rather than using the saved scaling" );
  add_param( "MOTIF" , "curves" , "T" , "Output observed/null prevalence and scores across a radius grid, per motif and null" );
  add_param( "MOTIF" , "curve-pmin" , "0.0001" , "Smallest observed prevalence of the curves= grid (default 0.0001)" );
  add_param( "MOTIF" , "curve-pmax" , "0.5" , "Largest observed prevalence of the curves= grid (default 0.5)" );
  add_param( "MOTIF" , "curve-n" , "30" , "Number of radii in the curves= grid (default 30)" );
  add_param( "MOTIF" , "diag" , "T" , "Compare observed and surrogate feature matrices (marginals, ACF, spectra, cross-correlation, coherence) for each null" );
  add_param( "MOTIF" , "diag-only" , "T" , "Only output diag= diagnostics; skip discovery" );
  add_param( "MOTIF" , "diag-nreps" , "3" , "Surrogate realizations averaged per null for diag= (default 3)" );
  add_param( "MOTIF" , "diag-lag" , "60" , "Maximum cross-correlation lag (seconds) for diag= (default 60)" );
  add_param( "MOTIF" , "diag-seg" , "256" , "Welch segment length (samples) for diag= spectra/coherence (default 256)" );
  add_param( "MOTIF" , "diag-env" , "30" , "Window (seconds) for local-SD envelope correlations in diag= (default 30)" );
  add_param( "MOTIF" , "timing" , "T" , "Output a timing breakdown of discovery" );

  add_table( "MOTIF" , "" , "Run summary" );
  add_var( "MOTIF" , "" , "NFEAT" , "Number of input features" , VT_INTEGER );
  add_var( "MOTIF" , "" , "NBLOCKS" , "Number of contiguous valid blocks" , VT_INTEGER );
  add_var( "MOTIF" , "" , "VALID_HRS" , "Valid time (hours)" , VT_REAL );
  add_var( "MOTIF" , "" , "NM" , "Number of reported motifs" , VT_INTEGER );
  add_var( "MOTIF" , "" , "T_TOTAL" , "Total discovery time, seconds (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "T_SURR" , "Surrogate generation time (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "T_PREP" , "FFT preparation time (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "T_PROF" , "Distance-profile time (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "T_COUNT" , "Radius-grid counting and occurrence extraction time (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "T_SELECT" , "Radius selection and consolidation time (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "T_FINAL" , "Final occurrence extraction time (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "NPROF" , "Number of distance profiles computed (timing=T)" , VT_REAL );
  add_var( "MOTIF" , "" , "NDIST" , "Number of window distances computed (timing=T)" , VT_REAL );

  add_table( "MOTIF" , "MDUR" , "Per-duration discovery summary" );
  add_var( "MOTIF" , "MDUR" , "NWIN" , "Eligible windows" , VT_INTEGER );
  add_var( "MOTIF" , "MDUR" , "NCAND" , "Candidates evaluated" , VT_INTEGER );
  add_var( "MOTIF" , "MDUR" , "NPASS" , "Candidates meeting support/enrichment constraints" , VT_INTEGER );
  add_var( "MOTIF" , "MDUR" , "NM" , "Non-redundant motif families retained" , VT_INTEGER );
  add_var( "MOTIF" , "MDUR" , "REC_R" , "select=recur: recurrence radius relative to D_REF" , VT_REAL );

  add_table( "MOTIF" , "MOTIF" , "Motif-level statistics" );
  add_var( "MOTIF" , "MOTIF" , "DUR" , "Duration (seconds)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "NS" , "Duration (samples)" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF" , "FEATURES" , "Features used" , VT_TEXT );
  add_var( "MOTIF" , "MOTIF" , "NFEAT" , "Number of features used" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF" , "RADIUS" , "Matching radius (mean squared distance, scaled units)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "N" , "Distinct observed occurrences (including the seed)" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF" , "N_EST" , "Distinct observed occurrences used for estimation (seed zone excluded)" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF" , "EXP" , "Mean distinct null occurrences per realization" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "EXP_SD" , "SD of distinct null occurrences across realizations" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "P_OBS" , "Observed matching-window prevalence" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "P_NULL" , "Null matching-window prevalence (pseudocount-regularized)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "FOLD" , "Window-prevalence enrichment P_OBS/P_NULL" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "LOGFOLD" , "log2 of the regularized window-prevalence fold" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "EVENT_FOLD" , "Event-count enrichment N_EST / regularized EXP" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "D_REF" , "Median distance from the template to all observed windows" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "REL_RADIUS" , "RADIUS / D_REF" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "REL_DIST" , "Mean occurrence distance / D_REF (smaller: tighter recurrence)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "EXCESS" , "Excess recurrence: N_EST minus EXP" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "KL" , "One-sided Bernoulli KL score" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "CDF" , "One-sided CDF difference score" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "SOFT" , "log2 fold of similarity-weighted prevalence, kernel (1-d/r)+" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "SCORE" , "Selection score: N_EST for select=recur, else the score= statistic at the selected radius" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "COVERAGE" , "Fraction of valid time covered by occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "BLOCKS" , "Blocks containing occurrences" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF" , "MEAN_DIST" , "Mean distance of occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "RATE" , "Occurrences per valid hour" , VT_REAL );
  add_var( "MOTIF" , "MOTIF" , "NRED" , "Redundant candidates merged into this family" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF" , "SEED_SEC" , "Start of the seed window (elapsed seconds)" , VT_REAL );

  add_table( "MOTIF" , "MOTIF,NULL" , "Motif statistics under each null= model, at the selected radius" );
  add_var( "MOTIF" , "MOTIF,NULL" , "P_NULL" , "Null matching-window prevalence" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "EXP" , "Mean distinct null occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "EXP_SD" , "SD of distinct null occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "FOLD" , "Window-prevalence fold" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "LOGFOLD" , "log2 regularized fold" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "EVENT_FOLD" , "Event-count fold" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "EXCESS" , "Observed minus expected occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "KL" , "KL score" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "CDF" , "CDF score" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL" , "SOFT" , "Similarity-weighted log2 fold" , VT_REAL );

  add_table( "MOTIF" , "MOTIF,NULL,RIDX" , "Observed/null prevalence and scores across matching radii (curves=T)" );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "R" , "Matching radius" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "P_OBS" , "Observed matching-window prevalence" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "P_NULL" , "Null matching-window prevalence" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "N_OBS" , "Distinct observed occurrences (seed zone excluded)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "EXP" , "Mean distinct null occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "FOLD" , "Window-prevalence fold" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "LOGFOLD" , "log2 regularized fold" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "KL" , "KL score" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "CDF" , "CDF score" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "EXCESS" , "Observed minus expected occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,NULL,RIDX" , "SOFT" , "Similarity-weighted log2 fold" , VT_REAL );

  add_table( "MOTIF" , "SRC,CH" , "Feature marginals, observed (OBS) vs each null (diag=T)" );
  add_var( "MOTIF" , "SRC,CH" , "MEAN" , "Mean (scaled units)" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH" , "SD" , "SD" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH" , "SKEW" , "Skewness" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH" , "KURT" , "Excess kurtosis" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH" , "Q05" , "5th percentile" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH" , "Q50" , "Median" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH" , "Q95" , "95th percentile" , VT_REAL );

  add_table( "MOTIF" , "SRC,CH,LAG" , "Autocorrelation (diag=T)" );
  add_var( "MOTIF" , "SRC,CH,LAG" , "ACF" , "Autocorrelation at lag (seconds)" , VT_REAL );

  add_table( "MOTIF" , "SRC,CH,B" , "Octave-band log power (diag=T)" );
  add_var( "MOTIF" , "SRC,CH,B" , "LOGP" , "log10 mean Welch power in band (Hz)" , VT_REAL );

  add_table( "MOTIF" , "SRC,CH1,CH2" , "Cross-feature dependence (diag=T)" );
  add_var( "MOTIF" , "SRC,CH1,CH2" , "R0" , "Lag-0 correlation" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH1,CH2" , "XC" , "Peak absolute cross-correlation within diag-lag" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH1,CH2" , "XLAG" , "Lag of peak cross-correlation (seconds)" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH1,CH2" , "ENV_R" , "Correlation of local-SD envelopes" , VT_REAL );
  add_var( "MOTIF" , "SRC,CH1,CH2" , "SQ_R" , "Correlation of squared deviations" , VT_REAL );

  add_table( "MOTIF" , "SRC,CH1,CH2,B" , "Band-averaged magnitude-squared coherence (diag=T)" );
  add_var( "MOTIF" , "SRC,CH1,CH2,B" , "COH" , "Coherence" , VT_REAL );

  add_table( "MOTIF" , "MOTIF,STRAT" , "Per-stratum motif statistics (strata=)" );
  add_var( "MOTIF" , "MOTIF,STRAT" , "HRS" , "Valid time in stratum (hours)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,STRAT" , "NWIN" , "Eligible observed windows" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF,STRAT" , "N" , "Distinct observed occurrences (seed zone excluded)" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF,STRAT" , "EXP" , "Mean distinct null occurrences" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,STRAT" , "RATE" , "Occurrences per valid hour" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,STRAT" , "P_OBS" , "Observed matching-window prevalence" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,STRAT" , "P_NULL" , "Null matching-window prevalence" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,STRAT" , "FOLD" , "Window-prevalence enrichment" , VT_REAL );

  add_table( "MOTIF" , "MOTIF,OCC" , "Occurrences (occ=T)" );
  add_var( "MOTIF" , "MOTIF,OCC" , "START" , "Start (elapsed seconds)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,OCC" , "STOP" , "Stop (elapsed seconds)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,OCC" , "DIST" , "Distance to template" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,OCC" , "BLOCK" , "Block index" , VT_INTEGER );
  add_var( "MOTIF" , "MOTIF,OCC" , "STRAT" , "Stratum" , VT_TEXT );

  add_table( "MOTIF" , "MOTIF,CH,SEC" , "Templates" );
  add_var( "MOTIF" , "MOTIF,CH,SEC" , "T" , "Template value (scaled units)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,CH,SEC" , "T_RAW" , "Template value (original units)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,CH,SEC" , "MEAN" , "Mean across occurrences (scaled units)" , VT_REAL );
  add_var( "MOTIF" , "MOTIF,CH,SEC" , "SD" , "SD across occurrences (scaled units)" , VT_REAL );

  //
  // DPP
  //

  add_cmd( "interval" , "DPP" , "Multiscale feature extraction over trailing windows, for any signal(s)" );
  add_url( "DPP" , "dynamics/#dpp" );
  add_verb( "DPP" ,
            "Computes a generic set of features (spectral power, spectral\n"
            "slope, Hjorth, entropy, catch22/catch24 canonical time-series\n"
            "characteristics, filter-Hilbert envelope, phase-locking value,\n"
            "coherence, phase slope index) over trailing, causal,\n"
            "fixed-length windows ending at a series of output times, for\n"
            "any signal(s) already present in the EDF -- not limited to EEG,\n"
            "and the feature computation itself is never tied to sleep\n"
            "staging, NREM cycles, or hypnodensity in any way (only the\n"
            "optional model=/hypno= LightGBM paths below can use\n"
            "hypnodensity, and only if already attached as ordinary PP_*\n"
            "signals by a prior POPS run). Zero-config default (sig=):\n"
            "PSD/SLOPE/HJORTH, independently per channel, at a single\n"
            "default window/step.\n"
            "Full customization (multiple window lengths, named filter\n"
            "bands, envelope/PLV/COH/PSI connectivity between channels\n"
            "and/or filtered variants of the same channel) requires a\n"
            "spec= file (grammar: CH/FILTER declaration lines, then\n"
            "'block: FEATURE channel(s) [band=][windows=][args]' lines).\n"
            "Windows that cross a genuine recording discontinuity (e.g.\n"
            "after MASK+RE), overlap a masked/CHEP'd-bad region, or fail\n"
            "the optional raw-buffer QC gate (qc=, default on) are emitted\n"
            "as missing, never computed from truncated/bad data. PSD band\n"
            "power and HJORTH activity are natural-log-transformed\n"
            "unconditionally (matching POPS's own feature conventions).\n"
            "PLV is amplitude-weighted and low-amplitude-gated by default\n"
            "(plv-*= to adjust). show-features=T emits the feature values\n"
            "via the normal output table (SEC x VAR), off by default so a\n"
            "cohort-level data=/hypno= run doesn't dump the whole table to\n"
            "stdout for every individual. data= also writes a binary per-individual\n"
            "feature-matrix corpus file for efficient multi-individual\n"
            "concatenation, for training a model via --dpp-fit. hypno=\n"
            "additionally writes a row-aligned hypnodensity corpus (from\n"
            "already-attached PP_* signals, hypno-prefix=) for --dpp-fit's\n"
            "stage-conditioned (per-sleep-stage booster) training mode.\n"
            "model= applies an already-trained --dpp-fit bundle to this\n"
            "recording, attaching the prediction as a new signal (requires\n"
            "the identical sig=/spec=/windows=/... used at training time;\n"
            "halts on any feature-schema mismatch); a stage-conditioned\n"
            "bundle additionally requires hypno-prefix= at apply time.\n"
            "By default, sig= selects already-windowed, time-aligned\n"
            "channels, including fractional-Hz channels such as one value\n"
            "per 300-second EDF record; DPP emits transparent raw,\n"
            "sleep/cycle-context, geometric, and dynamic features.\n"
            "For --dpp-fit, two-level=T adds subject-level nested\n"
            "cross-fitting: a local LightGBM score trajectory is combined\n"
            "with compact BASE/VAR/STAGE/SCORE/TIME/GEOM summaries in a\n"
            "second subject-level model.\n"
            "--dpp-fit's folds= runs individual-level K-fold cross-\n"
            "validation as an evaluation layer (out-of-fold predictions\n"
            "written to <out>.oof); the saved bundle is always trained on\n"
            "the entire corpus regardless." );
  add_param( "DPP" , "sig" , "C3" , "Signal(s) to featurize (zero-config default mode)" );
  add_param( "DPP" , "classic" , "F" , "Use the traditional signal-window feature extraction path instead of vector observations" );
  add_param( "DPP" , "vector-features" , "EMBEDDING,HYPNOGRAM,EMBEDDING_GEOMETRY,EMBEDDING_DYNAMICS" , "Vector-mode feature groups: EMBEDDING, DSP, HYPNOGRAM, EMBEDDING_GEOMETRY, EMBEDDING_DYNAMICS" );
  add_param( "DPP" , "vector-time" , "RELATIVE" , "Vector-mode time context: RELATIVE=position within retained rows; ONSET=elapsed hours from first retained row; EDF=elapsed position from EDF start" );
  add_param( "DPP" , "hypno-context" , "T" , "Add vector-mode stage/cycle context from the existing epoched hypnogram" );
  add_param( "DPP" , "two-level" , "T" , "--dpp-fit vector mode: fit a cross-fitted local (row-level) model followed by a subject-level summary model; use two-level=F explicitly for direct row-level fitting" );
  add_param( "DPP" , "embedding-dim" , "128" , "--dpp-fit two-level: number of raw embedding columns at the start of each vector row" );
  add_param( "DPP" , "level2-features" , "BASE,VAR,STAGE,SCORE,TIME,GEOM" , "--dpp-fit two-level subject summary groups" );
  add_param( "DPP" , "outer-folds" , "5" , "--dpp-fit two-level: outer subject-level folds for honest nested evaluation" );
  add_param( "DPP" , "inner-folds" , "5" , "--dpp-fit two-level: inner subject-level folds for Level-1 cross-fitting" );
  add_param( "DPP" , "l1-iterations" , "100" , "--dpp-fit two-level: LightGBM iterations for the local model" );
  add_param( "DPP" , "l2-iterations" , "100" , "--dpp-fit two-level: LightGBM iterations for the subject model" );
  add_param( "DPP" , "l1-config" , "" , "--dpp-fit two-level: Level-1 LightGBM config; overrides config=, otherwise uses scale-aware built-in defaults" );
  add_param( "DPP" , "l2-config" , "" , "--dpp-fit two-level: Level-2 LightGBM config; overrides config=, otherwise uses scale-aware built-in defaults" );
  add_param( "DPP" , "spec" , "feats.dpp" , "Feature-specification file (required for connectivity/filtering/multiple windows)" );
  add_param( "DPP" , "dsp-sig" , "" , "Vector-mode DSP: raw signal(s) used by spec= when DSP is included in vector-features=" );
  add_param( "DPP" , "windows" , "30,60,300" , "Window length(s) in seconds (default 30)" );
  add_param( "DPP" , "step" , "30" , "Output step in seconds, independent of window length (default 30)" );
  add_param( "DPP" , "show-features" , "T" , "Emit the interactive SEC x VAR feature table via the normal output/db mechanism (default F -- off, since a cohort-level data=/hypno= corpus-writing run has no use for it, and without an explicit -o it would otherwise print the full table to stdout for every individual)" );
  add_param( "DPP" , "verbose" , "T" , "Log each (output time, feature spec) as it starts computing (default F); a per-spec cumulative timing breakdown and a ~10s progress heartbeat are always logged regardless" );
  add_param( "DPP" , "filters" , "sigma:11-15,slow:0.3-1.5" , "Named filter bands, without a spec= file" );
  add_param( "DPP" , "features" , "PSD,HJORTH,ENVELOPE" , "Feature classes to add to the zero-config default set" );
  add_param( "DPP" , "prefilter" , "0.3-35" , "One-time whole-trace bandpass, applied before any feature computation" );
  add_param( "DPP" , "qc" , "F" , "Disable the optional raw-buffer QC gate (default T)" );
  add_param( "DPP" , "qc-flat" , "0.05" , "Flat/clipped-proportion threshold for the QC gate (default 0.05)" );
  add_param( "DPP" , "qc-clip" , "0.05" , "Clipped-proportion threshold for the QC gate (default 0.05)" );
  add_param( "DPP" , "qc-th" , "6" , "SD-outlier threshold for the QC gate (default 6)" );
  add_param( "DPP" , "plv-weighted" , "F" , "Disable amplitude weighting for PLV (default T)" );
  add_param( "DPP" , "plv-gate" , "F" , "Disable low-amplitude gating for PLV (default T; no effect if plv-weighted=F)" );
  add_param( "DPP" , "plv-gate-q" , "0.30" , "PLV low-amplitude gate: bottom quantile of the joint envelope to exclude (default 0.30)" );
  add_param( "DPP" , "plv-gate-abs" , "0.5" , "PLV low-amplitude gate: absolute threshold instead of a quantile (overrides plv-gate-q)" );
  add_param( "DPP" , "data" , "dpp1.dat" , "Also write a binary per-individual feature-matrix corpus file" );
  add_param( "DPP" , "outcome" , "" , "Required for --dpp-fit: quantitative or binary; binary phenotypes must be exactly 0/1 and override objective/metric" );
  add_param( "DPP" , "covar" , "AGE,SEX" , "Optional comma-delimited subject-level covariate labels for --dpp-fit; loaded from ID-keyed vars= files and passed to LightGBM with native missing-value handling" );
  add_param( "DPP" , "fit-spec" , "models.dpp" , "Advanced --dpp-fit model/contrast specification file (MODEL and COMPARE lines; % comments allowed)" );
  add_param( "DPP" , "model" , "age_model" , "Apply a trained model (root of <root>.mod/<root>.dpp, from --dpp-fit) and attach the prediction as a new signal; requires the same sig=/spec=/windows=/... used to train it" );
  add_param( "DPP" , "dynamic" , "" , "In model= apply mode, emit row/window-level predictions as a new signal with this label; for two-level bundles this is the Level-1 signal, while the Level-2 subject prediction is reported through standard output" );
  add_param( "DPP" , "hypno" , "hypno1.dat" , "Also write a binary per-individual hypnodensity corpus, row-aligned with data=, for --dpp-fit hypno= (stage-conditioned training)" );
  add_param( "DPP" , "hypno-prefix" , "PP" , "Channel prefix for already-attached POPS hypnodensity signals (default PP; see POPS posterior-channels=). Required (with model=) to apply a stage-conditioned bundle" );
  add_param( "DPP" , "hypno-three-state" , "T" , "Read 3-state (W/R/NR) hypnodensity channels instead of 5-state (W/R/N1/N2/N3) (default F)" );
  add_param( "DPP" , "folds" , "5" , "--dpp-fit: run K-fold individual-level cross-validation, writing out-of-fold predictions to <out>.oof (evaluation only; the saved bundle is still trained on the entire corpus). Mutually exclusive with validation=" );
  add_param( "DPP" , "fold-file" , "folds.txt" , "--dpp-fit: explicit ID/fold-index assignment (two columns), overriding folds='s default sorted-round-robin assignment" );
  add_param( "DPP" , "folds-save" , "T" , "--dpp-fit: also save each fold's booster(s) to <out>.foldN.mod (default F -- fold models are normally ephemeral)" );
  add_param( "DPP" , "early-stopping-rounds" , "20" , "--dpp-fit: early-stopping patience; classic pooled/stage fits use it during folds= CV (default 20 with folds=), while two-level uses deterministic subject-disjoint internal validation (default disabled unless explicitly set); 0 disables stopping" );

  add_table( "DPP" , "SEC,VAR" , "Feature value(s) at each output time" );
  add_var( "DPP" , "SEC,VAR" , "V" , "Feature value (or V1..Vk for multi-column features, e.g. PSD's 5 log-power bands)" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // CROSS-FREQUENCY
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // IPC
  //

  add_cmd( "cc" , "IPC" , "Instantaneous phase coherence" );
  add_url( "IPC" , "cc/#ipc" );
  add_verb( "IPC" ,
	    "Computes pairwise zero-lag phase coupling from Hilbert-based\n"
	    "analytic signals. For each sample, IPC forms the phase\n"
	    "difference between two channels and summarizes it as signed\n"
	    "instantaneous phase coherence, a weighted variant, phase-locking\n"
	    "value, mean phase offset, and the fraction of samples that are\n"
	    "in phase.\n"
	    "\n"
	    "The default IPC/WIPC/PLV summaries describe coupling at the\n"
	    "observed sample-to-sample alignment only. In particular, WIPC\n"
	    "and PHASE reflect zero-lag coupling and phase offset, not an\n"
	    "estimated time delay between signals.\n"
	    "\n"
	    "Optionally, IPC can also scan over lags and report the same\n"
	    "phase-coupling summaries as a delay profile. Unlike SYNC, it is\n"
	    "a pairwise measure rather than a global synchrony index across\n"
	    "many channels.\n"
            "\n"
            "By default IPC summarizes over contig-based segments. Adding\n"
            "`epoch` requests per-epoch output; in that mode IPC respects any\n"
            "current epoching, or falls back to the default epoching if none\n"
            "has been set. Caller epoch definitions, masks and iteration state are preserved.\n"
            "Contig mode uses retained records; epoch masks apply in epoch mode only.\n"
            "Summaries equally weight finite per-interval statistics; counts are summed.\n"
            "P_INPHASE is the fraction with absolute phase difference < 30 degrees.\n"
            "Lag profiles use N-|lag| samples per interval, with gates recomputed at each lag.\n"
            "no-weights also disables amplitude gating; WIPC summaries remain missing.\n"
            "Derived channels use recording sample positions: uncovered/invalid samples are zero;\n"
            "overlapping epoch contributions are averaged. Edge trimming affects summaries only.\n"
            "EDF+D gaps have no samples; derived channels reject epochs spanning gaps." );

  add_param( "IPC" , "sig" , "C3,C4,F3,F4" , "Optionally specify channels (defaults to all)" );
  add_param( "IPC" , "sig1" , "C3" , "Alternatively specify seed channels" );
  add_param( "IPC" , "sig2" , "C4,F3,F4" , "Alternatively specify non-seed channels" );
  add_param( "IPC" , "unique" , "" , "Only output each channel pair once (A,B), not also (B,A) which differs only in PHASE sign" );
  add_param( "IPC" , "epoch" , "" , "Emit per-epoch IPC output and respect current epoching" );
  add_param( "IPC" , "w" , "0.25" , "Optional half-window in seconds for lag-resolved IPC outputs" );
  add_param( "IPC" , "no-weights" , "" , "Disable amplitude weighting and gating (WIPC summaries are missing)" );
  add_param( "IPC" , "no-gate" , "" , "Disable low-amplitude gating while retaining amplitude weighting" );
  add_param( "IPC" , "q" , "0.30" , "Quantile for low-amplitude gating (default: discard bottom 30%)" );
  add_param( "IPC" , "th" , "0" , "Absolute low-amplitude gating threshold (overrides q)" );
  add_param( "IPC" , "edge" , "0" , "Drop this many seconds from each epoch edge before summarizing" );

  add_param( "IPC" , "add-channels" , "" , "Add pairwise w*cos(phase difference) channels, or =seed for normalized mean across non-self targets" );
  add_param( "IPC" , "prefix" , "" , "Label for new channels, defaults to IPC_" );
  
  add_table( "IPC" , "CH1,CH2" , "Primary IPC output" );
  add_var( "IPC" , "CH1,CH2" , "N_TOT" , "Total number of sample points considered" , VT_INTEGER );
  add_var( "IPC" , "CH1,CH2" , "N_USED" , "Number of valid sample points used" , VT_INTEGER );
  add_var( "IPC" , "CH1,CH2" , "IPC" , "Mean signed instantaneous phase coherence" , VT_REAL );
  add_var( "IPC" , "CH1,CH2" , "WIPC" , "Weighted mean instantaneous phase coherence" , VT_REAL );
  add_var( "IPC" , "CH1,CH2" , "PLV" , "Phase-locking value" , VT_REAL );
  add_var( "IPC" , "CH1,CH2" , "PHASE" , "Circular mean phase difference" , VT_REAL );
  add_var( "IPC" , "CH1,CH2" , "P_INPHASE" , "Fraction of used samples with absolute phase difference < 30 degrees" , VT_REAL );

  add_table( "IPC" , "CH1,CH2,E" , "Per-epoch IPC output" );
  add_var( "IPC" , "CH1,CH2,E" , "N_TOT" , "Total number of sample points considered in this epoch" , VT_INTEGER );
  add_var( "IPC" , "CH1,CH2,E" , "N_USED" , "Number of valid sample points used in this epoch" , VT_INTEGER );
  add_var( "IPC" , "CH1,CH2,E" , "IPC" , "Mean signed instantaneous phase coherence in this epoch" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,E" , "WIPC" , "Weighted mean instantaneous phase coherence in this epoch" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,E" , "PLV" , "Phase-locking value in this epoch" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,E" , "PHASE" , "Circular mean phase difference in this epoch" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,E" , "P_INPHASE" , "Fraction of used samples within +/-30 degrees in this epoch (strict bounds)" , VT_REAL );

  add_table( "IPC" , "CH1,CH2,D" , "Lag-resolved IPC output" );
  add_var( "IPC" , "CH1,CH2,D" , "T" , "Lag time (seconds)" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,D" , "N_TOT" , "Total number of sample points considered at this lag" , VT_INTEGER );
  add_var( "IPC" , "CH1,CH2,D" , "N_USED" , "Number of valid sample points used at this lag" , VT_INTEGER );
  add_var( "IPC" , "CH1,CH2,D" , "IPC" , "Mean signed instantaneous phase coherence at this lag" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,D" , "WIPC" , "Weighted mean instantaneous phase coherence at this lag" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,D" , "PLV" , "Phase-locking value at this lag" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,D" , "PHASE" , "Circular mean phase difference at this lag" , VT_REAL );
  add_var( "IPC" , "CH1,CH2,D" , "P_INPHASE" , "Fraction of used samples within +/-30 degrees at this lag (strict bounds)" , VT_REAL );

  //
  // CC
  //

  add_cmd( "cc" , "CC" , "Coupling and connectivity" );
  add_url( "CC" , "cc/#cc" );
  add_verb( "CC" ,
            "Estimate wavelet-based coupling and connectivity metrics, "
            "including dPAC and wPLI.\n\n"
            "CC constructs complex Morlet wavelet representations at one or two sets of frequencies "
            "and then evaluates either within-channel phase-amplitude coupling "
            "(dPAC) or cross-channel phase-lag connectivity (wPLI). It can scan "
            "across frequency grids, run permutation-based normalization, and emit "
            "both summary and epoch-level results." );

  add_param( "CC" , "sig" , "C3,C4,F3,F4" , "Optionally specify channels (defaults to all)" );
  add_param( "CC" , "pac" , "" , "Estimate within-channel phase-amplitude coupling metrics" );
  add_param( "CC" , "xch" , "" , "Estimate between-channel connectivity metrics" );
  add_param( "CC" , "nreps" , "1000" , "Number of replications" );
  add_param( "CC" , "fc" , "11,15" , "Wavelet center frequency/frequencies (phase)" );
  add_param( "CC" , "fwhm" , "1,1" , "Wavelet FWHM value(s) (phase)" );
  add_param( "CC" , "fc2" , "11,15" , "For PAC: as fc for amplitude" );
  add_param( "CC" , "fwhm2" , "1,1" , "For PAC: as fwhm for amplitude" );
  add_param( "CC" , "fc-range" , "1,20" , "Range of fc values" );
  add_param( "CC" , "num" , "10" , "Number of steps for fc-range" );
  add_param( "CC" , "linear" , "" , "Uniform ranged fc in linear space (versus log)" );
  add_param( "CC" , "fc-range2" , "20,40" , "Range of fc2 values (requires num2)" );
  add_param( "CC" , "fwhm-range" , "5,0.25" , "Range of fwhm values" );
  add_param( "CC" , "fwhm-range2" , "5,0.25" , "Range of fwhm2 values (requires num2)" );
  add_param( "CC" , "num2" , "10" , "Number of steps for fc-range2 / fwhm-range2" );
  add_param( "CC" , "no-epoch-output" , "" , "Do not output epoch-level results" );

  add_table( "CC" , "CH1,CH2,F1,F2" , "Primary CC output" );
  add_var( "CC" , "CH1,CH2,F1,F2" , "CFC" , "Cross-frequency coupling 0/1" , VT_BOOLEAN );
  add_var( "CC" , "CH1,CH2,F1,F2" , "XCH" , "Cross-channel coupling 0/1" , VT_BOOLEAN );
  add_var( "CC" , "CH1,CH2,F1,F2" , "wPLI" , "Weighted phase lag index, pooled over all epochs" , VT_REAL );
  add_var( "CC" , "CH1,CH2,F1,F2" , "wPLI_Z" , "Empirical Z of pooled wPLI vs pooled time-shift null" , VT_REAL );
  add_var( "CC" , "CH1,CH2,F1,F2" , "dPAC" , "dPAC metric, pooled over all epochs" , VT_REAL );
  add_var( "CC" , "CH1,CH2,F1,F2" , "dPAC_Z" , "Empirical Z of pooled dPAC vs pooled time-shift null" , VT_REAL );

  add_table( "CC" , "E,CH1,CH2,F1,F2" , "Epoch-level CC output" );
  add_var( "CC" , "E,CH1,CH2,F1,F2" , "CFC" , "Cross-frequency coupling 0/1" , VT_BOOLEAN );
  add_var( "CC" , "E,CH1,CH2,F1,F2" , "XCH" , "Cross-channel coupling 0/1" , VT_BOOLEAN );
  add_var( "CC" , "E,CH1,CH2,F1,F2" , "wPLI" , "Weighted phase lag index" , VT_REAL );
  add_var( "CC" , "E,CH1,CH2,F1,F2" , "wPLI_Z" , "Z-normalized weighted phase lag index" , VT_REAL );
  add_var( "CC" , "E,CH1,CH2,F1,F2" , "dPAC" , "dPAC metric" , VT_REAL );
  add_var( "CC" , "E,CH1,CH2,F1,F2" , "dPAC_Z" , "Z-normalized dPAC metric" , VT_REAL );
  set_compressed( "CC" , tfac_t( "E,CH1,CH2,F1,F2" ) );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // PSC
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // --psc
  //

  add_cmd( "psc" , "--psc" , "Build a PSC projection model" );
  add_url( "--psc" , "psc/#build-psc" );
  add_verb( "--psc" ,
            "Constructs a principal spectral component model from one or more\n"
            "tabular spectral output files spanning many observations. The input\n"
            "matrix is built from selected variables, channels and frequencies,\n"
            "optionally filtered by ID lists, transformed by absolute-value or dB\n"
            "operations, restricted by frequency range, and standardized.\n"
            "\n"
            "Method-wise, --psc performs a PCA/SVD-style decomposition of the\n"
            "assembled feature matrix, optionally after iterative outlier removal.\n"
            "It emits component loadings and variance-explained summaries, and it\n"
            "can save a projection file that the runtime PSC command later applies\n"
            "to individual EDFs." );
  add_param( "--psc" , "spectra" , "psd1.txt,psd2.txt" , "Input spectral summary files" );
  add_param( "--psc" , "ch" , "C3,C4" , "Optionally restrict to these channels" );
  add_param( "--psc" , "v" , "PSD,COH" , "Variables to extract into the feature matrix" );
  add_param( "--psc" , "abs" , "PSI" , "Take absolute values of these variables before decomposition" );
  add_param( "--psc" , "dB" , "PSD" , "Log-transform these variables before decomposition" );
  add_param( "--psc" , "f-lwr" , "0.5" , "Lower frequency bound for included features" );
  add_param( "--psc" , "f-upr" , "30" , "Upper frequency bound for included features" );
  add_param( "--psc" , "epoch" , "" , "Treat rows as epoch-level observations using ID:E" );
  add_param( "--psc" , "signed-pairwise" , "" , "Treat paired CH1-CH2 features as signed" );
  add_param( "--psc" , "inc-ids" , "good.ids" , "Include only these IDs" );
  add_param( "--psc" , "ex-ids" , "bad.ids" , "Exclude these IDs" );
  add_param( "--psc" , "drop-incomplete-rows" , "" , "Drop observations with missing requested features" );
  add_param( "--psc" , "cmd-var" , "SPINDLES,DENS" , "Map variables back to command prefixes when naming features" );
  add_param( "--psc" , "proj" , "proj1.txt" , "Write the projection file to disk" );
  add_param( "--psc" , "dump" , "mat1.txt" , "Write component scores and original input features to disk" );
  add_param( "--psc" , "q" , "5" , "Optionally stratify dumped features by PSC quantiles" );
  add_param( "--psc" , "norm" , "" , "Standardize input features before decomposition" );
  add_param( "--psc" , "nc", "10" , "Number of PSCs to extract" );
  add_param( "--psc" , "th", "5,3" , "Iterative SD thresholds for outlier removal" );

  add_table( "--psc" , "I" , "Component-level PSC model summaries" );
  add_var( "--psc" , "I" , "W" , "Singular value for that component" , VT_REAL );
  add_var( "--psc" , "I" , "VE" , "Variance explained by that component" , VT_REAL );
  add_var( "--psc" , "I" , "CVE" , "Cumulative variance explained" , VT_REAL );
  add_var( "--psc" , "I" , "INC" , "Whether that component was retained in the requested model" , VT_BOOLEAN );

  add_table( "--psc" , "J" , "Feature metadata for PSC model variables" );
  add_var( "--psc" , "J" , "CH" , "Channel label for that feature" , VT_TEXT );
  add_var( "--psc" , "J" , "F" , "Frequency for that feature" , VT_REAL );
  add_var( "--psc" , "J" , "VAR" , "Base variable name for that feature" , VT_TEXT );
  
  add_table( "--psc" , "I,J" , "PSC loading matrix" );
  add_var( "--psc" , "I,J" , "V" , "Loading of feature J on component I" , VT_REAL );

  //
  // PSC
  //

  add_cmd( "psc" , "PSC" , "Project cached spectra into PSC space" );
  add_url( "PSC" , "psc/#project-psc" );
  add_verb( "PSC" ,
            "Applies a previously trained principal spectral component model to\n"
            "the current EDF. The model itself is created by the helper command\n"
            "--psc from a reference set of spectra; PSC then reads that saved\n"
            "projection, pulls the corresponding features from a cache, and\n"
            "projects the observation into the learned low-dimensional space.\n"
            "\n"
            "Method-wise, PSC is a PCA/SVD-style projection on a spectral feature\n"
            "matrix whose columns are typically channel-by-frequency summaries\n"
            "such as PSD, MTM, PSI or coherence-derived measures. At application\n"
            "time, the cached features are matched to the saved variable list,\n"
            "mean-centered using the reference-population means, optionally\n"
            "scaled by the reference SDs, multiplied by any saved per-feature\n"
            "scales, and then projected through the stored loading matrix.\n"
            "\n"
            "The runtime PSC command does not refit components and does not emit\n"
            "loadings or variance-explained tables. It only reports projected PSC\n"
            "scores for the current observation. The model-definition outputs such\n"
            "as component weights and variable loadings belong to --psc." );
  add_param( "PSC" , "cache" , "c1" , "Numeric cache holding the spectral features to project" );
  add_param( "PSC" , "proj" , "proj1.txt" , "Projection file created previously by --psc" );
  add_param( "PSC" , "nc" , "5" , "Optionally retain only the first k components from the projection file" );
  add_param( "PSC" , "drop" , "3,4" , "Zero out the listed 1-based components before projection" );
  add_param( "PSC" , "keep" , "1,2" , "Retain only the listed 1-based components before projection" );
  add_param( "PSC" , "norm" , "" , "Standardize cached features by the reference-population SDs before projection" );
  add_param( "PSC" , "signed" , "" , "For paired CH1-CH2 features, flip the sign if only the reversed pair is found" );
  add_param( "PSC" , "cmd-var" , "SPINDLES,DENS" , "Map feature names to CACHE command prefixes when resolving variables" );
  add_param( "PSC" , "clear" , "" , "Clear any attached projection before loading a new one" );

  add_table( "PSC" , "PSC" , "Projected principal spectral component scores" );
  add_var( "PSC" , "PSC" , "U" , "Projected PSC score for this observation" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // TOPOGRAPHICAL ANALYSIS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // CLOCS
  //

  add_cmd( "spatial" , "CLOCS" , "Attach channel location metadata" );
  add_url( "CLOCS" , "topo/#clocs" );
  add_verb( "CLOCS" ,
            "Attaches Cartesian channel-location metadata to the current EDF.\n"
            "If no file is provided, Luna loads its built-in default electrode\n"
            "location set. These coordinates are then used by downstream spatial\n"
            "commands such as SL and INTERPOLATE.\n"
            "\n"
            "CLOCS does not alter signal values itself and does not emit tabular\n"
            "writer output. It simply loads or initializes the montage geometry\n"
            "that other commands depend on." );
  add_param( "CLOCS" , "file" , "clocs.txt" , "Cartesian channel-location file" );
  add_param( "CLOCS" , "verbose" , "" , "Show additional diagnostics when loading a location file" );

  //
  // SL
  //

  add_cmd( "spatial" , "SL" , "Surface Laplacian transform" );
  add_url( "SL" , "topo/#sl" );
  add_verb( "SL" ,
            "Applies a spherical-spline surface Laplacian to a set of channels.\n"
            "This is a spatial high-pass transform that emphasizes local scalp\n"
            "gradients and attenuates broadly shared activity by combining all\n"
            "selected channels through their geometric arrangement on the head.\n"
            "\n"
            "Method-wise, Luna converts channel locations to a unit sphere,\n"
            "builds inter-electrode distance relationships, evaluates Legendre\n"
            "polynomials, and forms the standard G and H spline matrices. The\n"
            "resulting transform is then applied to the selected signals and\n"
            "written back in place." );
  add_param( "SL" , "sig" , "C3,C4,F3,F4" , "Signals to include in the spatial transform" );
  add_param( "SL" , "m" , "4" , "Spline flexibility parameter" );
  add_param( "SL" , "order" , "10" , "Maximum Legendre polynomial order" );
  add_param( "SL" , "lambda" , "1e-5" , "Regularization term added to the spline system" );

  //
  // INTERPOLATE
  //

  add_cmd( "spatial" , "INTERPOLATE" , "Interpolate bad channels using channel locations" );
  add_url( "INTERPOLATE" , "topo/#interpolate" );
  add_verb( "INTERPOLATE" ,
            "Interpolates bad channel-epoch pairs using attached channel locations\n"
            "and the current CHEP mask. For each epoch, channels marked bad by\n"
            "CHEP are reconstructed from the remaining good channels using the\n"
            "same spherical-spline interpolation framework that underlies the\n"
            "surface-Laplacian machinery.\n"
            "\n"
            "This command requires epoched data and an active CHEP mask. If too\n"
            "few good channels remain in an epoch, Luna marks the entire epoch\n"
            "instead of attempting interpolation. Non-finite reconstructions and centered\n"
            "RMS outliers relative to the median good-channel RMS are skipped with their\n"
            "CHEP flags intact. The scale check requires a nonzero donor median. Accepted\n"
            "reconstructions expand the EDF physical range as needed and clear their CHEP flags." );
  add_param( "INTERPOLATE" , "sig" , "C3,C4,F3,F4" , "Signals eligible for interpolation" );
  add_param( "INTERPOLATE" , "m" , "4" , "Spline flexibility parameter" );
  add_param( "INTERPOLATE" , "order" , "10" , "Maximum Legendre polynomial order" );
  add_param( "INTERPOLATE" , "lambda" , "1e-5" , "Regularization term added to the interpolation system" );
  add_param( "INTERPOLATE" , "req-chs" , "8" , "Require at least this many good channels to attempt interpolation" );
  add_param( "INTERPOLATE" , "req-chs-prop" , "0.5" , "Require at least this proportion of channels to be good" );
  add_param( "INTERPOLATE" , "check-rms-ratio" , "10" , "Warn and skip if either centered RMS is at least this factor larger than the other (reconstruction versus median good-channel RMS); 0 disables the scale check" );

  add_table( "INTERPOLATE" , "" , "Whole-run interpolation summary" );
  add_var( "INTERPOLATE" , "" , "NE_MASKED" , "Number of epochs masked because too few good channels were available" , VT_INTEGER );
  add_var( "INTERPOLATE" , "" , "NE_NONE" , "Number of epochs with no bad channels requiring interpolation" , VT_INTEGER );
  add_var( "INTERPOLATE" , "" , "NE_INTERPOLATED" , "Number of epochs in which at least one channel was interpolated" , VT_INTEGER );
  add_var( "INTERPOLATE" , "" , "NCHEP_INTERPOLATED" , "Total number of bad channel-epoch pairs interpolated" , VT_INTEGER );

  add_table( "INTERPOLATE" , "CH" , "Channel-level interpolation counts" );
  add_var( "INTERPOLATE" , "CH" , "NE_INTERPOLATED" , "Number of epochs in which that channel was interpolated" , VT_INTEGER );
  add_var( "INTERPOLATE" , "CH" , "PCT_INTERPOLATED" , "Proportion of analyzed epochs in which that channel was interpolated" , VT_REAL );

  add_table( "INTERPOLATE" , "CH,E" , "Reconstruction problems only" );
  add_var( "INTERPOLATE" , "CH,E" , "NONFINITE" , "Reconstruction skipped because it contains non-finite samples" , VT_INTEGER );
  add_var( "INTERPOLATE" , "CH,E" , "SCALE_OUTLIER" , "Reconstruction skipped because the centered RMS ratio reached the configured limit in either direction" , VT_INTEGER );
  add_var( "INTERPOLATE" , "CH,E" , "RECON_RMS" , "Centered RMS of the reconstruction" , VT_REAL );
  add_var( "INTERPOLATE" , "CH,E" , "DONOR_RMS" , "Median centered RMS of the good channels in the epoch" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // MULTI-CHANNEL ANALYSIS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // ICA
  //

  add_cmd( "multi" , "ICA" , "Independent component analysis" );
  add_url( "ICA" , "multi/#ica" );
  add_verb( "ICA" ,
            "Runs a whole-record independent component decomposition across a set\n"
            "of channels using a FastICA-style model. The selected signals are\n"
            "treated as a multivariate sample-by-channel matrix, whitened and\n"
            "decomposed into statistically independent source time courses plus\n"
            "their associated mixing and unmixing matrices.\n"
            "\n"
            "In practice, Luna can add the recovered IC time courses back into the\n"
            "EDF as new channels, write the decomposition matrices to disk, and\n"
            "export the A matrix in a simple text format for later use by ADJUST." );
  add_param( "ICA" , "sig" , "C3,C4,F3,F4" , "Signals to include in the ICA decomposition" );
  add_param( "ICA" , "A" , "A.txt" , "Required output file for the mixing matrix in text form" );
  add_param( "ICA" , "nc" , "10" , "Number of independent components to estimate" );
  add_param( "ICA" , "tag" , "IC_" , "Prefix for any newly added IC channels" );
  add_param( "ICA" , "file" , "ica_" , "Optional fileroot for matrix dumps" );
  add_param( "ICA" , "S" , "" , "With file=, also write the IC source matrix S" );
  add_param( "ICA" , "original-signals" , "" , "With file=, also write the original signal matrix X" );
  add_param( "ICA" , "no-new-channels" , "" , "Do not add recovered IC time courses as new EDF channels" );

  add_table( "ICA" , "IC1,IC2" , "ICA unmixing matrix" );
  add_var( "ICA" , "IC1,IC2" , "W" , "Unmixing matrix element" , VT_REAL );

  add_table( "ICA" , "IC,CH" , "ICA mixing matrix" );
  add_var( "ICA" , "IC,CH" , "A" , "Mixing weight of a channel on that independent component" , VT_REAL );

  add_table( "ICA" , "KCH,KIC" , "ICA whitening matrix" );
  add_var( "ICA" , "KCH,KIC" , "K" , "Whitening-matrix element" , VT_REAL );

  //
  // ADJUST
  //

  add_cmd( "multi" , "ADJUST" , "Adjust signals using a multi-channel decomposition" );
  add_url( "ADJUST" , "multi/#adjust" );
  add_verb( "ADJUST" ,
            "Uses previously derived independent-component time courses and a saved\n"
            "A matrix to subtract selected components from one or more signals.\n"
            "This is a targeted back-projection workflow: component contributions\n"
            "are reconstructed for each channel and then removed from the original\n"
            "signals.\n"
            "\n"
            "Selection of components can be explicit, or driven by simple criteria\n"
            "such as extreme spatial weights in the A matrix or strong correlation\n"
            "with reference channels. The adjusted signals are written back in\n"
            "place, and Luna reports how similar each adjusted signal remains to\n"
            "its original version." );
  add_param( "ADJUST" , "A" , "A.txt" , "Required ICA mixing-matrix file produced by ICA" );
  add_param( "ADJUST" , "sig" , "C3,C4,F3,F4" , "Signals to adjust" );
  add_param( "ADJUST" , "adj" , "IC_1,IC_2" , "Independent-component channels to subtract from the signals" );
  add_param( "ADJUST" , "tag" , "IC_" , "Expected prefix for IC labels in the A matrix" );
  add_param( "ADJUST" , "force" , "IC_1,IC_2" , "Always include these components in the adjustment set" );
  add_param( "ADJUST" , "spatial" , "2.5" , "Select components whose maximum absolute spatial Z-score exceeds this threshold" );
  add_param( "ADJUST" , "corr-sig" , "ECG,EMG" , "Reference signals used to select components by correlation" );
  add_param( "ADJUST" , "corr-th" , "0.3,0.4" , "Absolute correlation thresholds paired with corr-sig" );

  add_table( "ADJUST" , "CH" , "Per-signal adjustment summaries" );
  add_var( "ADJUST" , "CH" , "R" , "Correlation between the original and adjusted signal" , VT_REAL );

  //
  // Fixed numerical projection
  //

  add_cmd( "multi" , "PROJECT" , "Apply a fixed numerical projection as ordinary signals" );
  add_url( "PROJECT" , "multi/#project" );
  add_verb( "PROJECT" , "Match named inputs, convert voltage units, apply the declared reference and fixed matrix. Outputs retain physical record timing. See docs/PROJECT.md for the resource contract." );
  add_param( "PROJECT" , "bundle" , "/path/to/operator" , "Extracted operator directory; mutually exclusive with explicit files" );
  add_param( "PROJECT" , "matrix" , "weights.tsv" , "Headerless matrix TSV" );
  add_param( "PROJECT" , "channels" , "channels.tsv" , "Indexed input channel TSV" );
  add_param( "PROJECT" , "parcels" , "parcels.tsv" , "Indexed output label/parcel TSV" );
  add_param( "PROJECT" , "metadata" , "metadata.json" , "Operator metadata JSON" );
  add_param( "PROJECT" , "check" , "" , "Validate and report without adding signals" );
  add_param( "PROJECT" , "verbose" , "" , "Log full model metadata, resource hashes, channel mappings and output storage details" );
  add_param( "PROJECT" , "prefix" , "SRC_" , "Prefix supplied output labels; collisions fail" );
  add_param( "PROJECT" , "input-unit" , "uV" , "Explicit recording input voltage unit override" );
  add_param( "PROJECT" , "output-unit" , "nAm" , "Supported output unit conversion; A m defaults to nAm" );
  add_table( "PROJECT" , "" , "Projection summary" );
  add_var( "PROJECT" , "" , "BUNDLE" , "Bundle" , VT_TEXT );
  add_var( "PROJECT" , "" , "MODEL" , "Model" , VT_TEXT );
  add_var( "PROJECT" , "" , "N_INPUT" , "N input" , VT_INTEGER );
  add_var( "PROJECT" , "" , "N_OUTPUT" , "N output" , VT_INTEGER );
  add_var( "PROJECT" , "" , "SR" , "Sr" , VT_REAL );
  add_var( "PROJECT" , "" , "N_RECORD" , "N record" , VT_INTEGER );
  add_var( "PROJECT" , "" , "N_SAMPLE" , "N sample" , VT_INTEGER );
  add_var( "PROJECT" , "" , "REFERENCE" , "Reference" , VT_TEXT );
  add_var( "PROJECT" , "" , "EMBEDDED" , "Embedded" , VT_BOOLEAN );
  add_var( "PROJECT" , "" , "CHECK" , "Check" , VT_BOOLEAN );
  add_table( "PROJECT" , "FILE" , "Consumed resource hashes" );
  add_var( "PROJECT" , "FILE" , "SHA256" , "SHA-256 of the actual consumed file" , VT_TEXT );
  add_var( "PROJECT" , "FILE" , "PATH" , "Path of the actual consumed file" , VT_TEXT );
  add_table( "PROJECT" , "INPUT" , "Input column mapping" );
  add_var( "PROJECT" , "INPUT" , "REQUIRED" , "Required" , VT_TEXT );
  add_var( "PROJECT" , "INPUT" , "INDEX" , "Index" , VT_INTEGER );
  add_var( "PROJECT" , "INPUT" , "LABEL" , "Label" , VT_TEXT );
  add_var( "PROJECT" , "INPUT" , "HEADER_UNIT" , "Header unit" , VT_TEXT );
  add_var( "PROJECT" , "INPUT" , "TO_V" , "To v" , VT_REAL );
  add_var( "PROJECT" , "INPUT" , "UNIT_OVERRIDE" , "Unit override" , VT_TEXT );
  add_table( "PROJECT" , "OUTPUT" , "Output rows and storage" );
  add_var( "PROJECT" , "OUTPUT" , "PARCEL_ID" , "Parcel id" , VT_TEXT );
  add_var( "PROJECT" , "OUTPUT" , "LABEL" , "Label" , VT_TEXT );
  add_var( "PROJECT" , "OUTPUT" , "NATIVE_UNIT" , "Native unit" , VT_TEXT );
  add_var( "PROJECT" , "OUTPUT" , "STORED_UNIT" , "Stored unit" , VT_TEXT );
  add_var( "PROJECT" , "OUTPUT" , "SCALE" , "Scale" , VT_REAL );
  add_var( "PROJECT" , "OUTPUT" , "PMIN" , "Pmin" , VT_REAL );
  add_var( "PROJECT" , "OUTPUT" , "PMAX" , "Pmax" , VT_REAL );
  add_var( "PROJECT" , "OUTPUT" , "STEP" , "Step" , VT_REAL );

  add_cmd( "multi" , "SVD" , "Singular value decomposition" );
  add_url( "SVD" , "multi/#svd" );
  add_verb( "SVD" ,
            "Runs a whole-record singular value decomposition on a multichannel\n"
            "signal matrix. Signals are assembled into a sample-by-channel matrix,\n"
            "robustly centered, optionally variance-normalized and winsorized, and\n"
            "then decomposed into orthogonal components ordered by singular value.\n"
            "\n"
            "This is effectively a PCA-style channel decomposition of the current\n"
            "recording. Luna reports the singular spectrum and channel loadings,\n"
            "and it can add the leading component time courses back into the EDF\n"
            "as new channels." );
  add_param( "SVD" , "sig" , "C3,C4,F3,F4" , "Signals to include in the decomposition" );
  add_param( "SVD" , "nc" , "10" , "Number of leading components to retain as new channels" );
  add_param( "SVD" , "tag" , "U_" , "Prefix for any newly added component channels" );
  add_param( "SVD" , "norm" , "" , "Standardize each channel before decomposition" );
  add_param( "SVD" , "winsor" , "0.05" , "Winsorize each channel at this tail proportion before decomposition" );
  add_param( "SVD" , "no-new-channels" , "" , "Do not add component time courses as new EDF channels" );

  add_table( "SVD" , "C" , "Component-level SVD summaries" );
  add_var( "SVD" , "C" , "W" , "Singular value" , VT_REAL );
  add_var( "SVD" , "C" , "VE" , "Variance explained by that component" , VT_REAL );
  add_var( "SVD" , "C" , "CVE" , "Cumulative variance explained" , VT_REAL );
  add_var( "SVD" , "C" , "INC" , "Whether that component was retained in the requested set" , VT_BOOLEAN );

  add_table( "SVD" , "FTR,C" , "Channel loadings on SVD components" );
  add_var( "SVD" , "FTR,C" , "V" , "Loading of that channel on that component" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // EEG MICROSTATE ANALYSIS
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // MS
  //

  add_cmd( "ms" , "MS" , "EEG microstate analysis" );
  add_verb( "MS" ,
            "Performs EEG microstate analysis from multichannel scalp topographies.\n"
            "In the basic single-record workflow, Luna computes global field power\n"
            "(GFP), selects GFP peaks, segments the peak maps with modified\n"
            "k-means across one or more candidate values of K, chooses an optimal\n"
            "microstate solution, backfits those prototype maps to all time\n"
            "points, optionally rejects ambiguous or very short segments, and then\n"
            "summarizes state coverage, duration, transitions and sequence\n"
            "complexity.\n"
            "\n"
            "The same command also supports a multi-sample workflow split into\n"
            "three stages: aggregate peaks from many EDFs, segment those pooled\n"
            "peaks into prototype maps, and then backfit saved prototypes to new\n"
            "records. It can also add annotations or state signals, cache state\n"
            "transition points, and compute k-mer enrichment statistics on the\n"
            "resulting microstate sequences." );
  add_param( "MS" , "sig" , "C3,C4,F3,F4" , "Channels used for microstate analysis" );
  add_param( "MS" , "k" , "4,5,6" , "Candidate numbers of microstate classes for segmentation" );
  add_param( "MS" , "peaks" , "peaks.edf" , "Multi-sample mode: aggregate GFP peaks into a pooled EDF" );
  add_param( "MS" , "segment" , "prototypes.txt" , "Segment a pooled peak EDF and write prototype maps" );
  add_param( "MS" , "backfit" , "prototypes.txt" , "Backfit previously saved prototype maps to the current record" );
  add_param( "MS" , "canonical" , "canon.txt" , "Map discovered states onto a canonical prototype set" );
  add_param( "MS" , "all-points" , "" , "Skip GFP peak selection and use all time points for segmentation" );
  add_param( "MS" , "standardize" , "" , "Standardize maps before modified k-means clustering" );
  add_param( "MS" , "gfp-max" , "3" , "Discard GFP peaks above mean + T*SD" );
  add_param( "MS" , "gfp-min" , "1" , "Discard GFP peaks below mean - T*SD" );
  add_param( "MS" , "gfp-kurt" , "3" , "Discard GFP peaks with unusually high map kurtosis" );
  add_param( "MS" , "npeaks" , "1000" , "Randomly retain at most this many GFP peaks" );
  add_param( "MS" , "lambda" , "0.1" , "Backfitting regularization parameter" );
  add_param( "MS" , "ambig" , "1.1,0.5" , "Mark samples ambiguous using relative and absolute SPC thresholds" );
  add_param( "MS" , "min-msec" , "20" , "Reject state segments shorter than this duration during smoothing" );
  add_param( "MS" , "epoch" , "" , "In backfit mode, analyze each epoch separately" );
  add_param( "MS" , "grouped" , "" , "Use grouped upper/lower-case state labels" );
  add_param( "MS" , "add-annot" , "MS_" , "Add annotation intervals for inferred microstates" );
  add_param( "MS" , "add-sig" , "MS_" , "Add binary state-indicator signals" );
  add_param( "MS" , "add-spc-sig" , "SPC_" , "Add state-wise spatial-correlation signals" );
  add_param( "MS" , "add-conf" , "CONF" , "With add-spc-sig, also add a confidence signal" );
  add_param( "MS" , "cache" , "c1" , "Cache sample points at which microstate transitions occur" );
  add_param( "MS" , "kmers" , "2,6,1000" , "Compute k-mer enrichment for lengths min..max with n permutations" );
  add_param( "MS" , "dump-gfp" , "gfp.txt" , "Dump the matrix used for GFP-peak segmentation" );
  add_param( "MS" , "gfp" , "states.txt" , "Dump final per-sample states and GFP values" );
  add_param( "MS" , "write-states" , "states.txt" , "Write the final state sequence to a file" );
  add_param( "MS" , "verbose" , "" , "Emit detailed peak-level output" );

  add_table( "MS" , "" , "Whole-run microstate summaries" );
  add_var( "MS" , "" , "GFP_MEAN" , "Mean GFP over candidate GFP peaks before thresholding" , VT_REAL );
  add_var( "MS" , "" , "GFP_SD" , "SD of GFP over candidate GFP peaks before thresholding" , VT_REAL );
  add_var( "MS" , "" , "NP0" , "Initial number of GFP peaks before threshold-based exclusions" , VT_INTEGER );
  add_var( "MS" , "" , "NP" , "Final number of GFP peaks retained" , VT_INTEGER );
  add_var( "MS" , "" , "OPT_K" , "Selected optimal number of microstate classes" , VT_INTEGER );
  add_var( "MS" , "" , "AMBIG" , "Proportion of samples marked ambiguous" , VT_REAL );
  add_var( "MS" , "" , "LZW" , "Lempel-Ziv complexity of the final state sequence" , VT_REAL );
  add_var( "MS" , "" , "GEV" , "Total global explained variance of the final solution" , VT_REAL );

  add_table( "MS" , "SP" , "Verbose GFP peak output" );
  add_var( "MS" , "SP" , "GFP" , "GFP at that retained peak sample" , VT_REAL );

  add_table( "MS" , "CH,K" , "Optimal prototype maps" );
  add_var( "MS" , "CH,K" , "A" , "Prototype map weight for that channel and state" , VT_REAL );

  add_table( "MS" , "K1,K2" , "Spatial correlations between optimal prototype maps" );
  add_var( "MS" , "K1,K2" , "SPC" , "Spatial correlation between two prototype maps" , VT_REAL );

  add_table( "MS" , "KN,CH,K" , "Prototype maps for all tested K values" );
  add_var( "MS" , "KN,CH,K" , "A" , "Prototype map weight for that tested K solution" , VT_REAL );

  add_table( "MS" , "NK" , "Fit summaries for all tested K values" );
  add_var( "MS" , "NK" , "R2" , "Explained variance for that K solution" , VT_REAL );
  add_var( "MS" , "NK" , "MSE" , "Reconstruction MSE for that K solution" , VT_REAL );
  add_var( "MS" , "NK" , "SIG2" , "Residual variance estimate for that K solution" , VT_REAL );
  add_var( "MS" , "NK" , "SIG2_MCV" , "Modified cross-validation residual variance for that K solution" , VT_REAL );

  add_table( "MS" , "K" , "Per-state microstate summaries" );
  add_var( "MS" , "K" , "GFP" , "Mean GFP for samples assigned to that state" , VT_REAL );
  add_var( "MS" , "K" , "COV" , "Coverage of that state over all samples" , VT_REAL );
  add_var( "MS" , "K" , "COV2" , "Coverage of that state over unambiguous samples" , VT_REAL );
  add_var( "MS" , "K" , "OCC" , "Occurrence rate of that state over all samples" , VT_REAL );
  add_var( "MS" , "K" , "OCC2" , "Occurrence rate of that state over unambiguous samples" , VT_REAL );
  add_var( "MS" , "K" , "DUR" , "Mean duration of that state's contiguous runs" , VT_REAL );
  add_var( "MS" , "K" , "WGT" , "Mean probabilistic coverage of that state across all samples" , VT_REAL );
  add_var( "MS" , "K" , "SPC" , "Mean spatial correlation for samples assigned to that state" , VT_REAL );
  add_var( "MS" , "K" , "GEV" , "Global explained variance attributable to that state" , VT_REAL );
  add_var( "MS" , "K" , "N" , "Number of runs of that state" , VT_INTEGER );

  add_table( "MS" , "PRE,POST" , "State transition probabilities" );
  add_var( "MS" , "PRE,POST" , "P" , "Probability of transitioning from PRE to POST" , VT_REAL );

  add_table( "MS" , "L,S" , "Observed-sequence k-mer enrichment" );
  add_var( "MS" , "L,S" , "NG" , "Number of equivalent sequence-group members" , VT_INTEGER );
  add_var( "MS" , "L,S" , "SG" , "Equivalent sequence-group label" , VT_TEXT );
  add_var( "MS" , "L,S" , "OBS" , "Observed count of that sequence" , VT_INTEGER );
  add_var( "MS" , "L,S" , "EXP" , "Expected count of that sequence under permutation" , VT_REAL );
  add_var( "MS" , "L,S" , "P" , "Empirical p-value for that sequence" , VT_REAL );
  add_var( "MS" , "L,S" , "Z" , "Z-score for that sequence" , VT_REAL );
  add_var( "MS" , "L,S" , "W_OBS" , "Observed count pooled over equivalent sequences" , VT_INTEGER );
  add_var( "MS" , "L,S" , "W_EXP" , "Expected count pooled over equivalent sequences" , VT_REAL );
  add_var( "MS" , "L,S" , "W_P" , "Empirical p-value pooled over equivalent sequences" , VT_REAL );
  add_var( "MS" , "L,S" , "W_Z" , "Z-score pooled over equivalent sequences" , VT_REAL );

  add_table( "MS" , "L,SG" , "Equivalent-group k-mer enrichment" );
  add_var( "MS" , "L,SG" , "NG" , "Number of sequences in that equivalent group" , VT_INTEGER );
  add_var( "MS" , "L,SG" , "OBS" , "Observed count of that equivalent group" , VT_INTEGER );
  add_var( "MS" , "L,SG" , "EXP" , "Expected count of that equivalent group" , VT_REAL );
  add_var( "MS" , "L,SG" , "P" , "Empirical p-value for that equivalent group" , VT_REAL );
  add_var( "MS" , "L,SG" , "Z" , "Z-score for that equivalent group" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // CLUSTERING
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // EXE
  //

  add_cmd( "cluster" , "EXE" , "PDC-based epoch and channel clustering" );
  add_url( "EXE" , "exp/#exe" );
  add_verb( "EXE" ,
            "EXE builds an all-by-all distance matrix between observations using "
            "a permutation distribution complexity (PDC) encoding of the input "
            "signals. The default mode pools multiple channels to cluster epochs "
            "using a joint multichannel representation.\n\n"
            "With uni, EXE instead builds separate per-channel epoch-by-epoch "
            "matrices and reports channel-stratified solutions. With cat, it "
            "concatenates channel and epoch identity to form a larger observation "
            "set, allowing joint clustering of channel-epoch pairs; if the record "
            "is not epoched, cat falls back to clustering channels over the whole "
            "trace.\n\n"
            "The command can also write the raw distance matrix to disk, derive a "
            "set of representative exemplar epochs by recursive distance-based "
            "splitting, and optionally run hierarchical clustering with either a "
            "fixed number of clusters or a maximum cluster-size constraint." );

  add_param( "EXE" , "sig" , "C3,C4,F3,F4" , "Signals to include in the PDC distance matrix" );
  add_param( "EXE" , "uni" , "" , "Run separate univariate channel-wise analyses instead of one pooled multichannel analysis" );
  add_param( "EXE" , "cat" , "" , "Concatenate channels and epochs into one joint observation set" );
  add_param( "EXE" , "mat" , "dist.txt" , "Write the pairwise distance matrix to this file" );
  add_param( "EXE" , "sr" , "128" , "Resample signals to this sample rate before PDC encoding" );
  add_param( "EXE" , "entropy" , "" , "Use the entropy heuristic to choose the PDC embedding parameters" );
  add_param( "EXE" , "representative" , "4" , "Extract this many representative exemplar splits" );
    
  add_param( "EXE" , "m" , "5" , "PDC embedding dimension" );
  add_param( "EXE" , "t" , "1" , "PDC span" );

  add_param( "EXE" , "k" , "10" , "Target number of clusters for the final clustering solution" );
  add_param( "EXE" , "mx" , "20" , "Maximum allowed cluster size for the final clustering solution" );
    
  add_table( "EXE" , "E" , "Epoch-level outputs for pooled multichannel mode" );
  add_var( "EXE" , "E" , "CL" , "Assigned cluster label for that epoch [cluster]" , VT_TEXT );  // TYPE? numeric-looking cluster/split label emitted as int
  add_var( "EXE" , "E" , "K" , "Representative split label for that epoch [representative]" , VT_TEXT );  // TYPE? numeric-looking cluster/split label emitted as int
  add_var( "EXE" , "E" , "KE" , "Representative exemplar epoch for that epoch's split [representative]" , VT_INTEGER );

  add_table( "EXE" , "CH,E" , "Channel-stratified outputs for uni or cat modes" );
  add_var( "EXE" , "CH,E" , "CL" , "Assigned cluster label for that channel/epoch observation [cluster]" , VT_TEXT );  // TYPE? numeric-looking cluster/split label emitted as int
  add_var( "EXE" , "CH,E" , "K" , "Representative split label for that channel/epoch observation [representative]" , VT_TEXT );  // TYPE? numeric-looking cluster/split label emitted as int
  add_var( "EXE" , "CH,E" , "KE" , "Representative exemplar epoch for that observation's split [representative]" , VT_INTEGER );

  add_table( "EXE" , "K" , "Representative split summaries in pooled multichannel mode" );
  add_var( "EXE" , "K" , "E" , "Representative exemplar epoch for split K" , VT_INTEGER );
  add_var( "EXE" , "K" , "N" , "Number of epochs assigned to split K" , VT_INTEGER );

  add_table( "EXE" , "CH,K" , "Channel-stratified representative split summaries" );
  add_var( "EXE" , "CH,K" , "E" , "Representative exemplar epoch for split K" , VT_INTEGER );
  add_var( "EXE" , "CH,K" , "N" , "Number of epochs assigned to split K" , VT_INTEGER );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // ASSOCIATION
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // --gpa-prep
  //

  add_cmd( "assoc" , "--gpa-prep" , "Generic permutation-based association prep (--gpa-prep)" );
  add_url( "--gpa-prep" , "assoc/#gpa" );

  add_param( "--gpa-prep" , "dat" , "b.1" , "Write to this binary data file" );
  add_param( "--gpa-prep" , "specs" , "specs.json" , "Read from this JSON specification file" );
  add_param( "--gpa-prep" , "inputs" , "b.1" , "Read these input text files" );

  //
  // GPA
  //

  add_cmd( "assoc" , "GPA" , "Generic permutation-based association" );
  add_url( "GPA" , "assoc/#gpa" );
  add_verb( "GPA" ,
            "GPA fits linear-model associations between predictors and outcomes "
            "drawn from a manifest-driven binary data matrix, typically created by "
            "--gpa-prep. The main mode tests one or more Y variables against one "
            "or more X variables, with optional covariates Z, and can report "
            "either asymptotic p-values alone or permutation-based empirical "
            "significance.\n\n"
            "The command also supports several related workflows: filtering the "
            "loaded variable set by manifest properties, reporting descriptive "
            "statistics instead of regression, stratifying summaries by selected "
            "variables, and running comparison-style enrichment tests for selected "
            "predictors. Output therefore depends on mode: X,Y holds the main "
            "association results, X holds comparison summaries, X,N the null "
            "comparison distribution, and VAR or VAR,STRATUM the descriptive "
            "statistics." );

  add_param( "GPA" , "dat" , "b.1" , "Read from this binary data file (created by --gpa-prep)" );
  add_param( "GPA" , "vars" , "A,B,C" , "Include these variables" );
  add_param( "GPA" , "xvars" , "A,B,C" , "Exclude these variables" );
  add_param( "GPA" , "X" , "TST" , "Predictor variable(s)" );
  add_param( "GPA" , "Z" , "AGE,SEX" , "Covariates (nuisance variables)" );
  add_param( "GPA" , "Y" , "V1,V2" , "Explicitly set dependent variables" );
  add_param( "GPA" , "Xg" , "spindles,slow" , "Set predictor variables by group" );
  add_param( "GPA" , "Zg" , "demo,clinical" , "Set covariates by group" );
  add_param( "GPA" , "Yg" , "spindles,slow" , "Set dependent variables by group" );
  add_param( "GPA" , "nreps" , "1000" , "Number of permutations" );
  add_param( "GPA" , "adj" , "" , "Run all adjusted p-value corrections" );
  add_param( "GPA" , "bonf" , "" , "Add Bonferroni-adjusted p-values" );
  add_param( "GPA" , "holm" , "" , "Add Holm-adjusted p-values" );
  add_param( "GPA" , "fdr-by" , "" , "Add FDR(B&Y)-adjusted p-values" );
  add_param( "GPA" , "fdr" , "F" , "Turn off default FDR(B&H) adjusted p-values" );
  add_param( "GPA" , "dump" , "" , "Dump the data matrix to stdout" );
  add_param( "GPA" , "manifest" , "" , "Dump the variable manifest to stdout" );
  add_param( "GPA" , "summary" , "" , "Show a summary of the loaded data" );
  add_param( "GPA" , "summarize" , "" , "Alias for summary" );
  add_param( "GPA" , "desc" , "" , "Show a summary of the loaded data" );
  add_param( "GPA" , "stats" , "" , "Report descriptive statistics instead of association tests" );
  add_param( "GPA" , "strata" , "SEX" , "When used with stats, stratify summaries by these variables" );
  add_param( "GPA" , "verbose" , "" , "Verbose output" );
  add_param( "GPA" , "X-factors" , "" , "Add X-variable manifest details to the X,Y output" );
  add_param( "GPA" , "facs" , "F,CH" , "Include only variables stratified by this set of factors" );
  add_param( "GPA" , "xfacs" , "F,CH" , "Exclude variables stratified by this set of factors" );
  add_param( "GPA" , "grps" , "spindles,slow" , "Include variables assigned to these groups" );
  add_param( "GPA" , "xgrps" , "spindles,slow" , "Exclude variables assigned to these groups" );
  add_param( "GPA" , "n-req" , "10", "Drop columns with fewer than this many non-missing values" );
  add_param( "GPA" , "n-prop" , "0.1" , "Drop columns with more than this proportion of missing values" );
  add_param( "GPA" , "retain-cols" , "" , "Retain columns with missing values or invariant values" );
  add_param( "GPA" , "faclvls" , "B/SIGMA|BETA,CH/CZ" , "Include only variables with these factor levels" );
  add_param( "GPA" , "xfaclvls" , "B/SIGMA|BETA,CH/CZ" , "Exclude variables with these factor levels" );
  add_param( "GPA" , "lvars" , "10,100-200,200" , "Include only these variables by manifest list order" );
  add_param( "GPA" , "xlvars" , "10,100-200,200" , "Exclude these variables by manifest list order" );
  add_param( "GPA" , "nvars" , "10,100-200,200" , "Include these variables by manifest number" );
  add_param( "GPA" , "xnvars" , "10,100-200,200" , "Exclude these variables by manifest number" );
  add_param( "GPA" , "retain-rows" , "" , "Retain rows with missing values" );
  add_param( "GPA" , "subset" , "+MALE" , "Include only individuals positive (>0) for these variables" );
  add_param( "GPA" , "inc-ids" , "id1,id2" , "Include only these individuals" );
  add_param( "GPA" , "ex-ids" , "id1,id2", "Exclude these individuals" );
  add_param( "GPA" , "all-by-all" , "" , "Set all X to be all Y" );
  add_param( "GPA" , "winsor" , "0.05" , "Winsorize all variables at this threshold" );
  add_param( "GPA" , "knn" , "10" , "Impute missing values with k-nearest neighbors" );
  add_param( "GPA" , "force-zeros" , "" , "Replace remaining missing values with zero" );
  add_param( "GPA" , "qc" , "F" , "Turn off QC checks (if set to F)" );
  add_param( "GPA" , "p" , "0.01" , "Only output results below this nominal significance threshold" );
  add_param( "GPA" , "padj" , "0.05" , "Only output results below this adjusted significance threshold" );
  add_param( "GPA" , "adj-all-X" , "" , "Adjust PADJ across all X variables rather than within each X" );
  add_param( "GPA" , "progress" , "F" , "Turn off permutation progress reporting (if set to F)" );
  add_param( "GPA" , "comp" , "" , "Run comparison-style enrichment tests for the selected X variables" );
  add_param( "GPA" , "comp-verbose" , "" , "Dump the null comparison statistics for each X variable" );
    
  add_table( "GPA" , "X,Y" , "Association results per predictor (X) and outcome (Y)" );
  add_var( "GPA" , "X,Y" , "B" , "Regression coefficient" , VT_REAL );
  add_var( "GPA" , "X,Y" , "T" , "t-statistic" , VT_REAL );
  add_var( "GPA" , "X,Y" , "N" , "Number of observations" , VT_INTEGER );
  add_var( "GPA" , "X,Y" , "P" , "Asymptotic p-value" , VT_REAL );
  add_var( "GPA" , "X,Y" , "P_FDR" , "FDR(B&H)-adjusted p-value" , VT_REAL );
  add_var( "GPA" , "X,Y" , "P_FDR_BY" , "FDR(B&Y)-adjusted p-value" , VT_REAL );
  add_var( "GPA" , "X,Y" , "P_HOLM" , "Holm-adjusted p-value" , VT_REAL );
  add_var( "GPA" , "X,Y" , "P_BONF" , "Bonferroni-adjusted p-value" , VT_REAL );
  add_var( "GPA" , "X,Y" , "EMP" , "Empirical p-value" , VT_REAL );
  add_var( "GPA" , "X,Y" , "EMPADJ" , "Adjusted empirical p-value" , VT_REAL );
  add_var( "GPA" , "X,Y" , "GROUP" , "Dependent-variable group from the manifest" , VT_TEXT );
  add_var( "GPA" , "X,Y" , "BASE" , "Dependent-variable base name from the manifest" , VT_TEXT );
  add_var( "GPA" , "X,Y" , "STRAT" , "Dependent-variable factor-level string" , VT_TEXT );
  add_var( "GPA" , "X,Y" , "XGROUP" , "Predictor-variable group from the manifest [X-factors]" , VT_TEXT );
  add_var( "GPA" , "X,Y" , "XBASE" , "Predictor-variable base name from the manifest [X-factors]" , VT_TEXT );
  add_var( "GPA" , "X,Y" , "XSTRAT" , "Predictor-variable factor-level string [X-factors]" , VT_TEXT );

  add_table( "GPA" , "X" , "Comparison-test outputs per predictor [comp]" );
  add_var( "GPA" , "X" , "MATCH_OBS" , "Observed comparison statistic" , VT_REAL );
  add_var( "GPA" , "X" , "MATCH_EXP" , "Expected comparison statistic under the null" , VT_REAL );
  add_var( "GPA" , "X" , "Z" , "Standardized comparison statistic" , VT_REAL );
  add_var( "GPA" , "X" , "P" , "One-sided empirical p-value for the comparison test" , VT_REAL );
  add_var( "GPA" , "X" , "P2" , "Two-sided empirical p-value for the comparison test" , VT_REAL );

  add_table( "GPA" , "X,N" , "Null comparison statistics per predictor [comp-verbose]" );
  add_var( "GPA" , "X,N" , "S" , "Null comparison statistic for permutation N" , VT_REAL );

  add_table( "GPA" , "VAR" , "Descriptive statistics per variable [stats]" );
  add_var( "GPA" , "VAR" , "NOBS" , "Number of non-missing observations" , VT_INTEGER );
  add_var( "GPA" , "VAR" , "MEAN" , "Sample mean" , VT_REAL );
  add_var( "GPA" , "VAR" , "SD" , "Sample standard deviation" , VT_REAL );

  add_table( "GPA" , "VAR,STRATUM" , "Stratified descriptive statistics per variable [stats,strata]" );
  add_var( "GPA" , "VAR,STRATUM" , "NOBS" , "Number of non-missing observations in that stratum" , VT_INTEGER );
  add_var( "GPA" , "VAR,STRATUM" , "MEAN" , "Sample mean in that stratum" , VT_REAL );
  add_var( "GPA" , "VAR,STRATUM" , "SD" , "Sample standard deviation in that stratum" , VT_REAL );

  //
  // CPT
  //

  add_cmd( "assoc" , "CPT" , "Cluster permutation testing" );
  add_url( "CPT" , "assoc/#cpt" );
  add_verb( "CPT" ,
            "CPT performs mass-univariate linear-model testing on a set of "
            "dependent variables and then applies cluster-based permutation "
            "correction over an adjacency graph defined in space, frequency, "
            "and/or time.\n\n"
            "The command loads an IV/covariate table and one or more DV tables, "
            "optionally filters IDs, channels, and numeric ranges, applies "
            "outlier removal or winsorization, and computes variable-level "
            "statistics. It can then form supra-threshold clusters using adjacent "
            "features and estimate corrected significance from permutations. "
            "Outputs include per-variable results, cluster-level summaries, and "
            "explicit cluster memberships." );

  add_param( "CPT" , "iv-file" , "demo.txt" , "Tab-delimited file containing the primary independent variable and covariates" );
  add_param( "CPT" , "iv" , "DIS" , "Primary independent variable (a column in iv-file)" );
  add_param( "CPT" , "covar" , "AGE,SEX" , "Covariates, coded numerically, as columns in iv-file" );
  add_param( "CPT" , "dv-file" , "spec.txt,psd.txt" , "One or more dependent-variable files in long format" );  
  add_param( "CPT" , "dv" , "DENS,AMP" , "Dependent variables to analyze" );
  add_param( "CPT" , "all-dvs" , "" , "Use all dependent variables from the DV files" );  
  add_param( "CPT" , "ch" , "C3,C4" , "Restrict analysis to these channels" );
  add_param( "CPT" , "th" , "5" , "SD units for individual-level DV outlier removal" );
  add_param( "CPT" , "winsor" , "0.02" , "Threshold for winsorization of DVs" );
  add_param( "CPT" , "clocs" , "clocs.txt" , "File containing channel location information" );
  add_param( "CPT" , "nreps" , "1000" , "Number of permutations to perform" );
  add_param( "CPT" , "th-spatial" , "0.5" , "Threshold for defining adjacent channels (Euclidean distance, 0 to 2)" );
  add_param( "CPT" , "th-freq" , "1" , "Threshold for defining adjacent frequencies (Hz)" );
  add_param( "CPT" , "th-time" , "0.5" , "Threshold for defining adjacent time points (seconds)" );
  add_param( "CPT" , "th-cluster" , "2" , "Absolute t-statistic threshold for cluster inclusion" );
  add_param( "CPT" , "no-clustering" , "" , "Skip cluster formation and report only variable-level results" );
  add_param( "CPT" , "no-clocs" , "" , "Ignore channel locations and do not use spatial adjacency" );
  add_param( "CPT" , "dB", "", "Take the log of selected DVs" );
  add_param( "CPT" , "abs", "", "Take the absolute value of selected DVs" );
  add_param( "CPT" , "f-lwr", "0.5", "Ignore values for frequencies below this threshold" );
  add_param( "CPT" , "f-upr", "25", "Ignore values for frequencies above this threshold" );
  add_param( "CPT" , "t-lwr", "0.0", "Ignore values for times below this threshold" );
  add_param( "CPT" , "t-upr", "1.0", "Ignore values for times above this threshold" );
  add_param( "CPT" , "complete-obs", "", "Flag an error instead of dropping incomplete rows" );
  add_param( "CPT" , "dv-mat", "dv.txt", "Write the dependent-variable analysis matrix to this file" );
  add_param( "CPT" , "all-mat", "all.txt", "Write the full design matrix to this file" );
  add_param( "CPT" , "ex-ids", "id001,id002", "Individual IDs to exclude" );
  add_param( "CPT" , "inc-ids", "@{include.txt}", "Individual IDs to include" );
  add_param( "CPT" , "1-sided", "", "Assume a one-sided test (B > 0)" );
  add_param( "CPT" , "one-sided", "", "Alias for 1-sided" );
  add_param( "CPT" , "dump-adj", "", "Verbose dump of the adjacency structure" );
  add_param( "CPT" , "verbose", "", "Verbose output" );
  
  add_table( "CPT" , "VAR" , "Variable-level association output" );
  add_var( "CPT" , "VAR", "CH" , "Channel name" , VT_TEXT );
  add_var( "CPT" , "VAR", "CH1" , "First channel for variables stratified by channel pairs" , VT_TEXT );
  add_var( "CPT" , "VAR", "CH2" , "Second channel for variables stratified by channel pairs" , VT_TEXT );  
  add_var( "CPT" , "VAR", "F" , "Frequency (Hz) for variables stratified by frequency" , VT_REAL );
  add_var( "CPT" , "VAR", "T" , "Time for variables stratified by time" , VT_REAL );    
  add_var( "CPT" , "VAR", "B" , "Regression coefficient" , VT_REAL );
  add_var( "CPT" , "VAR", "STAT" , "t-statistic" , VT_REAL );
  add_var( "CPT" , "VAR", "PU" , "Uncorrected empirical p-value" , VT_REAL );
  add_var( "CPT" , "VAR", "PC" , "Family-wise corrected empirical p-value" , VT_REAL );
  add_var( "CPT" , "VAR", "CLST" , "Cluster number K for clustered variables, else 0" , VT_INTEGER );

  add_table( "CPT" , "K" , "Cluster-level permutation results" );
  add_var( "CPT" , "K" , "N" , "Number of variables in this cluster" , VT_INTEGER );
  add_var( "CPT" , "K" , "P" , "Empirical significance value for this cluster" , VT_REAL );
  add_var( "CPT" , "K" , "SEED" , "Seed variable for this cluster" , VT_TEXT );
  
  add_table( "CPT" , "K,M" , "Cluster membership output" );
  add_var( "CPT", "K,M" , "VAR" , "Variable name, i.e. member M of cluster K" , VT_TEXT );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // PREDICTION
  //
  /////////////////////////////////////////////////////////////////////////////////

  add_cmd( "pred" , "ORT" , "Run an ONNX Runtime model on signal windows" );
  add_verb( "ORT" ,
            "ORT evaluates a SleepFM ONNX model on EDF signal windows. SleepFM preprocessing, "
            "tensor shapes, modality/channel rules, and output semantics are implemented by Luna. "
            "Build Luna with ORT=1 to enable this command." );
  add_param( "ORT" , "path" , "." , "Base path for SleepFM model resources" );
  add_param( "ORT" , "lib" , "sleepfm_base_model" , "SleepFM model root (without .onnx extension)" );
  add_param( "ORT" , "sig" , "EEG" , "Input signal selection" );
  add_param( "ORT" , "modality" , "auto" , "Required SleepFM modality: BAS, RESP, EKG, or EMG; channel aliases are handled by Luna" );
  add_param( "ORT" , "step" , "300" , "Optional window step in seconds" );
  add_param( "ORT" , "output" , "pooled_embedding" , "SleepFM embedding output" );
  add_param( "ORT" , "add-channels" , "" , "Add output embedding dimensions as EDF channels using this root (default: modality); pooled_embedding requires EDF records compatible with 300-second outputs" );
  add_param( "ORT" , "no-output" , "" , "Do not emit embedding values to the ORT output database" );
  add_param( "ORT" , "threads" , "1" , "ONNX Runtime intra-op threads" );
  add_table( "ORT" , "WIN,OUT" , "ONNX Runtime output values" );
  add_var( "ORT" , "WIN" , "START" , "Window start time in seconds" , VT_REAL );
  add_var( "ORT" , "WIN" , "END" , "Window end time in seconds" , VT_REAL );
  add_var( "ORT" , "WIN" , "MODEL" , "ONNX model file" , VT_TEXT );
  add_var( "ORT" , "WIN" , "MODALITY" , "Validated SleepFM modality" , VT_TEXT );
  add_var( "ORT" , "WIN" , "CHANNELS" , "Number of supplied channels" , VT_INTEGER );
  add_var( "ORT" , "WIN" , "CHANNEL_LIST" , "Validated input channel labels" , VT_TEXT );
  add_var( "ORT" , "WIN" , "SR" , "Validated input sample rate" , VT_REAL );
  add_var( "ORT" , "WIN" , "OUTPUT" , "Selected embedding output" , VT_TEXT );
  add_var( "ORT" , "WIN" , "N" , "Number of values in the selected output" , VT_INTEGER );
  add_var( "ORT" , "OUT" , "TIME" , "Embedding timestamp in seconds" , VT_REAL );
  add_var( "ORT" , "OUT" , "VALUE" , "Output tensor value" , VT_REAL );

  //
  // PREDICT
  //

  add_cmd( "pred" , "PREDICT" , "Apply a prediction model" );
  add_verb( "PREDICT" ,
            "PREDICT applies a pre-specified linear prediction model to a single "
            "EDF. The model file defines the required features, how they are "
            "normalized, the regression coefficients, and optional extras such as "
            "k-nearest-neighbor imputation, bias correction, and softplus "
            "post-processing.\n\n"
            "Features are usually read from a named numeric cache, although the "
            "command can also run cache-free if matching Luna variables already "
            "exist. Missing values can be imputed from an attached reference "
            "dataset, and atypical features can optionally be re-imputed if they "
            "fall beyond a z-distance threshold. Output includes the final "
            "prediction, optional bias-corrected or observed values, and per-"
            "feature diagnostics showing raw values, normalized values, model "
            "coefficients, and any imputation decisions." );

  add_param( "PREDICT" , "model" , "model.txt" , "Prediction model definition file" );
  add_param( "PREDICT" , "cache" , "ftrs" , "Numeric cache holding the input features" );
  add_param( "PREDICT" , "dump-model" , "" , "Dump the parsed model definition to the console" );
  add_param( "PREDICT" , "data" , "train.txt" , "Override the model's attached reference dataset for kNN imputation" );
  add_param( "PREDICT" , "knn" , "10" , "Override the model's k-nearest-neighbor imputation setting" );
  add_param( "PREDICT" , "retain-data" , "" , "Retain previously loaded kNN reference data" );
  add_param( "PREDICT" , "th" , "3" , "Re-impute features whose kNN distance exceeds this threshold" );
  add_param( "PREDICT" , "drop" , "FTR1,FTR2" , "Force these model terms to be treated as missing" );

  add_table( "PREDICT" , "" , "Overall prediction summary" );
  add_var( "PREDICT" , "" , "NF" , "Total number of model features" , VT_INTEGER );
  add_var( "PREDICT" , "" , "NF_OBS" , "Number of non-missing features observed before imputation" , VT_INTEGER );
  add_var( "PREDICT" , "" , "OKAY" , "1 if the prediction could be made, else 0" , VT_BOOLEAN );
  add_var( "PREDICT" , "" , "Y" , "Predicted value" , VT_REAL );
  add_var( "PREDICT" , "" , "Y1" , "Bias-corrected predicted value, if defined by the model" , VT_REAL );
  add_var( "PREDICT" , "" , "YOBS" , "Observed value, if supplied by the model" , VT_REAL );
  add_var( "PREDICT" , "" , "DIFF" , "Predicted minus observed difference" , VT_REAL );

  add_table( "PREDICT" , "FTR" , "Per-feature prediction diagnostics" );
  add_var( "PREDICT" , "FTR" , "X" , "Observed raw feature value, if present" , VT_REAL );
  add_var( "PREDICT" , "FTR" , "Z" , "Normalized feature value after any imputation" , VT_REAL );
  add_var( "PREDICT" , "FTR" , "D" , "kNN distance for this feature [kNN]" , VT_REAL );
  add_var( "PREDICT" , "FTR" , "IMP" , "1 if this feature was initially imputed [kNN]" , VT_BOOLEAN );
  add_var( "PREDICT" , "FTR" , "REIMP" , "1 if this feature was re-imputed for atypicality [kNN]" , VT_BOOLEAN );
  add_var( "PREDICT" , "FTR" , "M" , "Model mean used for normalization" , VT_REAL );
  add_var( "PREDICT" , "FTR" , "SD" , "Model standard deviation used for normalization" , VT_REAL );
  add_var( "PREDICT" , "FTR" , "B" , "Model coefficient for this feature" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // SIMULATION
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // SIMUL
  //

  add_cmd( "simul" , "SIMUL" , "Simulate a signal from spectral constraints" );
  add_verb( "SIMUL" ,
            "SIMUL generates synthetic signals by constructing a target power "
            "spectrum, assigning random phases, and inverting back to the time "
            "domain. The basic mode creates a new or replacement channel from a "
            "PSD defined either explicitly, by a 1/f functional form, or from an "
            "input file.\n\n"
            "Two alternate modes reuse existing data more directly. With cache, "
            "SIMUL rebuilds a new signal epoch by epoch from cached PSD values, "
            "typically from prior PSD output. With fft, it uses an existing signal "
            "as the template for FFT-based reseeding. Additional options can zero "
            "selected frequency ranges, inject pulse windows, add the simulated "
            "signal back into an existing channel, or emit the PSD used for "
            "simulation." );

  add_param( "SIMUL" , "sig" , "C3,C4" , "Signal(s) to create or update; each receives an independent realization" );
  add_param( "SIMUL" , "sr" , "128" , "Sample rate for a newly created signal" );
  add_param( "SIMUL" , "add" , "" , "Add the simulated signal to an existing channel instead of replacing it" );
  add_param( "SIMUL" , "white" , "" , "Generate white noise" );
  add_param( "SIMUL" , "file" , "psd.txt" , "Read the target PSD from a file with F and PSD columns" );
  add_param( "SIMUL" , "alpha" , "1" , "Use a 1/f^alpha spectral slope" );
  add_param( "SIMUL" , "intercept" , "1" , "Intercept term for the 1/f spectral model" );
  add_param( "SIMUL" , "frq" , "10,20" , "Center frequencies for explicitly specified peaks" );
  add_param( "SIMUL" , "psd" , "1,0.5" , "Power values for explicitly specified peaks" );
  add_param( "SIMUL" , "w" , "1" , "Gaussian peak width for frq/psd mode" );
  add_param( "SIMUL" , "pulses" , "5,1.0" , "Keep only N non-overlapping pulse windows of duration T seconds" );
  add_param( "SIMUL" , "impulse" , "10,1,20" , "Add one or more impulses as T,A,D triplets" );
  add_param( "SIMUL" , "zero" , "0.5,30" , "Zero out spectral power outside the specified frequency range" );
  add_param( "SIMUL" , "verbose" , "" , "Output the PSD used for simulation" );
  add_param( "SIMUL" , "cache" , "psd" , "Reconstruct a new signal epoch by epoch from cached PSD values" );
  add_param( "SIMUL" , "new" , "SIM" , "Output channel name for cache or fft reseeding modes" );
  add_param( "SIMUL" , "fft" , "" , "Use FFT reseeding mode based on an existing signal" );

  add_table( "SIMUL" , "F" , "Spectrum used for direct simulation [verbose]" );
  add_var( "SIMUL" , "F" , "LF" , "Natural log of frequency" , VT_REAL );
  add_var( "SIMUL" , "F" , "P" , "Power spectral density at this frequency" , VT_REAL );
  add_var( "SIMUL" , "F" , "LP" , "Natural log of power spectral density" , VT_REAL );
  add_var( "SIMUL" , "F" , "DB" , "Power spectral density in dB" , VT_REAL );

  add_table( "SIMUL" , "CH,E,F" , "Epoch-specific spectra used in cache mode [verbose]" );
  add_var( "SIMUL" , "CH,E,F" , "LF" , "Natural log of frequency" , VT_REAL );
  add_var( "SIMUL" , "CH,E,F" , "P" , "Power spectral density at this frequency" , VT_REAL );
  add_var( "SIMUL" , "CH,E,F" , "LP" , "Natural log of power spectral density" , VT_REAL );
  add_var( "SIMUL" , "CH,E,F" , "DB" , "Power spectral density in dB" , VT_REAL );

  //
  // SIGGEN
  //

  add_cmd( "simul" , "SIGGEN" , "Generate simple synthetic waveforms" );
  add_verb( "SIGGEN" ,
            "SIGGEN creates or updates a single signal channel using a small set "
            "of simple waveform generators. At present it supports sine waves and "
            "step-like impulses, either writing a new channel or adding the "
            "generated waveform to an existing one.\n\n"
            "This is a lighter-weight utility than SIMUL. It does not construct a "
            "signal from a target PSD or cached spectra; instead it directly draws "
            "the requested waveform in the time domain over the full record." );

  add_param( "SIGGEN" , "sig" , "SIM" , "Single signal to create or update" );
  add_param( "SIGGEN" , "sr" , "128" , "Sample rate for a newly created signal" );
  add_param( "SIGGEN" , "add" , "" , "Add the generated waveform to an existing channel instead of replacing it" );
  add_param( "SIGGEN" , "sine" , "10,1,0" , "Generate a sine wave as frequency, amplitude, and optional phase" );
  add_param( "SIGGEN" , "impulse" , "0.5,1,20" , "Add one or more impulses as T,A,D triplets" );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // HELPER UTILITIES
  //
  /////////////////////////////////////////////////////////////////////////////////

  //
  // -h
  //

  add_cmd( "helpers" , "-h" , "Help functions" );

  //
  // --version
  //

  add_cmd( "helpers" , "--version" , "Show version (or -v)" );

  //
  // --build
  //

  add_cmd( "helpers" , "--build" , "Generate a sample list automatically" );
  add_verb( "--build" ,
            "--build scans one or more folders recursively and constructs a Luna "
            "sample list by pairing EDFs with associated annotation files. With "
            "`-annot-only`, annotation files themselves seed rows, with `.` in the "
            "EDF column. It is "
            "intended as a project bootstrap utility for assembling a dataset "
            "without manually writing the sample list.\n\n"
            "Options control how IDs are derived, which annotation extensions are "
            "recognized, whether similarly named files are matched across folders, "
            "and whether NSRR annotation naming conventions are assumed." );
  add_param( "--build" , "-nsrr" , "" , "Use NSRR annotation extension, i.e. `-ext=-nsrr.xml`" );
  add_param( "--build" , "-edfid" , "" , "Use filename as ID, instead of looking in each EDF header" );
  add_param( "--build" , "-annot-only" , "" , "Seed rows from annotation files and write `.` in the EDF column" );
  add_param( "--build" , "-nospan" , "" , "Do not match similarly-named files across folders" );
  add_param( "--build" , "-ext" , "-ext=txt,eannot,annot" , "Consider these extensions as annotation files" );

  //
  // --validate
  //

  add_cmd( "helpers" , "--validate" , "Validate all EDFs and annotation files in a project" );
  add_verb( "--validate" ,
            "--validate checks every EDF and attached annotation file referenced by "
            "a sample list. It is primarily a project hygiene tool for finding bad "
            "headers, missing files, unreadable annotations, and other dataset "
            "integrity problems before running larger analyses.\n\n"
            "Depending on options, it can also validate slice definitions and "
            "write lists of files or records that should be excluded." );
  add_param( "--validate" , "slist" , "slist=s.lst" , "Specficy the sample list" );
  add_param( "--validate" , "slice" , "" , "Also validate any slice definitions in the sample list" );
  add_param( "--validate" , "exclude-list" , "bad.lst" , "Write excluded records to this file" );
  add_param( "--validate" , "edf-exclude-list" , "bad-edf.lst" , "Write EDF-level exclusions to this file" );
  add_param( "--validate" , "annot-exclude-list" , "bad-annot.lst" , "Write annotation-level exclusions to this file" );

  add_table( "--validate" , "" , "Primary VALIDATE output" );
  add_var( "--validate" , "" , "EDF" , "Valid/invalid EDF (1=valid)" , VT_BOOLEAN );
  add_var( "--validate" , "" , "ANNOTS" , "Valid/invalid annotations (1=valid)" , VT_BOOLEAN );
  add_table( "--validate" , "FILE" , "Excluded EDF or annotation files" );
  add_var( "--validate" , "FILE" , "EXC" , "File was excluded (1=excluded)" , VT_BOOLEAN );

  // --validate writes its results under the command name VALIDATE (see
  // main.cpp); typed outputs such as DuckDB look the schema up by that name.
  add_table( "VALIDATE" , "" , "Primary VALIDATE output" );
  add_var( "VALIDATE" , "" , "EDF" , "Valid/invalid EDF (1=valid)" , VT_BOOLEAN );
  add_var( "VALIDATE" , "" , "ANNOTS" , "Valid/invalid annotations (1=valid)" , VT_BOOLEAN );
  add_table( "VALIDATE" , "FILE" , "Excluded EDF or annotation files" );
  add_var( "VALIDATE" , "FILE" , "EXC" , "File was excluded (1=excluded)" , VT_BOOLEAN );

  //
  // --waveforms
  //

  add_cmd( "helpers" , "--waveforms" , "Summarize a folder of dumped waveform shards" );
  add_verb( "--waveforms" ,
            "--waveforms scans one or more folders of .lwf files and reports file-level "
            "and channel-level metadata without requiring a sample list or EDF input. "
            "It is intended as the standalone inspection utility for waveform datasets, "
            "similar in spirit to project-level helper modes such as --build.\n\n"
            "Use lwf-dir= to point at one folder, or a comma-delimited list of folders, "
            "containing waveform shards previously written by WAVEFORMS. Add recur "
            "to scan those folder(s) recursively." );
  add_param( "--waveforms" , "lwf-dir" , "lwf-dir=waves/,waves2/" , "Folder or comma-delimited list of folders containing .lwf files" );
  add_param( "--waveforms" , "dir" , "dir=waves/,waves2/" , "Deprecated alias for lwf-dir" );
  add_param( "--waveforms" , "recur" , "" , "Recursively scan the specified folder(s) for .lwf files" );

  add_table( "--waveforms" , "FILE" , "Per-file waveform shard summary" );
  add_var( "--waveforms" , "FILE" , "EDF_ID" , "EDF/individual ID stored in the shard" , VT_TEXT );
  add_var( "--waveforms" , "FILE" , "EDF" , "Source EDF filename stored in the shard" , VT_TEXT );
  add_var( "--waveforms" , "FILE" , "TAG" , "User-defined tag stored in the shard" , VT_TEXT );
  add_var( "--waveforms" , "FILE" , "ALIGN" , "Stored anchor mode" , VT_TEXT );
  add_var( "--waveforms" , "FILE" , "START_DATE" , "EDF start date" , VT_TEXT );
  add_var( "--waveforms" , "FILE" , "START_TIME" , "EDF start time" , VT_TEXT );
  add_var( "--waveforms" , "FILE" , "N_ANNOTS" , "Number of defining annotation classes stored in the file header" , VT_INTEGER );
  add_var( "--waveforms" , "FILE" , "ANNOTS" , "Comma-delimited defining annotation classes" , VT_TEXT );
  add_var( "--waveforms" , "FILE" , "N_WAVES" , "Number of waveform events in the shard" , VT_INTEGER );
  add_var( "--waveforms" , "FILE" , "N_CH" , "Number of stored channels" , VT_INTEGER );

  add_table( "--waveforms" , "FILE,CH" , "Per-file channel summary for waveform shards" );
  add_var( "--waveforms" , "FILE,CH" , "SR" , "Channel sample rate" , VT_REAL );
  add_var( "--waveforms" , "FILE,CH" , "UNIT" , "Physical units from the EDF header" , VT_TEXT );
  add_var( "--waveforms" , "FILE,CH" , "MIN_SAMPLES" , "Minimum samples per waveform for this channel" , VT_INTEGER );
  add_var( "--waveforms" , "FILE,CH" , "MAX_SAMPLES" , "Maximum samples per waveform for this channel" , VT_INTEGER );

  add_table( "--waveforms" , "ANNOT,CH,LWFID,TAG" , "Aggregated waveform event counts across scanned shards" );
  add_var( "--waveforms" , "ANNOT,CH,LWFID,TAG" , "N" , "Number of waveform events for this annotation/channel/ID/tag combination" , VT_INTEGER );

  //
  // --repath
  //

  add_cmd( "helpers" , "--repath" , "Change root filepaths in a sample list" );
  add_verb( "--repath" ,
            "--repath rewrites paths inside an existing sample list by replacing "
            "one path prefix with another. This is useful when moving a project "
            "between machines or storage locations while keeping IDs and file "
            "names the same." );
  add_param( "--repath" , "{1st arg}" , "/home/john/" , "First argument: match string" );
  add_param( "--repath" , "{2nd arg}" , "/home/mary/" , "Second argument: replacement string" );

  //
  // --merge
  //

  add_cmd( "helpers" , "--merge" , "Merge (concatenate) multiple EDFs" );  
  add_verb( "--merge" ,
            "--merge concatenates two or more EDFs end to end to produce a single "
            "new EDF. It is intended for record-wise binding of compatible files, "
            "such as adjoining sessions from the same individual.\n\n"
            "The helper can take explicit EDF filenames or sample-list driven "
            "inputs, and lets you set the output EDF filename and the ID written "
            "into the new EDF header." );
  add_param( "--merge" , "slist" , "slist=s.lst" , "Specficy the sample list" );
  add_param( "--merge" , "id" , "id=id001" , "Specficy the ID in the new EDF header" );
  add_param( "--merge" , "edf" , "edf=m.edf" , "Filename for the resulting EDF (instead of merged.edf)" );
  add_param( "--merge" , "{edfs}" , "f1.edf f2.edf" , "Two or more EDFs" );

  //
  // --bind
  //

  add_cmd( "helpers" , "--bind" , "Merge (column/channel bind) multiple EDFs" );
  add_verb( "--bind" ,
            "--bind performs a column-wise merge of multiple EDFs, combining their "
            "channels into one output EDF rather than concatenating them in time. "
            "It is useful when different channel sets were recorded separately but "
            "need to be assembled into one file.\n\n"
            "As with --merge, the helper accepts either explicit EDF filenames or "
            "sample-list based inputs and lets you set the output filename and EDF "
            "ID." );
  add_param( "--bind" , "slist" , "slist=s.lst" , "Specficy the sample list" );
  add_param( "--bind" , "id" , "id=id001" , "Specficy the ID in the new EDF header" );
  add_param( "--bind" , "edf" , "edf=m.edf" , "Filename for the resulting EDF (instead of merged.edf)" );

  //
  // EXIT
  //

  add_cmd( "helpers" , "EXIT" , "Exit command processing" );

  //
  // REQUIRES
  //

  add_cmd( "helpers" , "REQUIRES" , "Require a minimum Luna version" );
  add_verb( "REQUIRES" ,
            "REQUIRES is a simple guard command that stops processing if the "
            "running Luna version is older than the version requested.\n\n"
            "It is mainly intended for scripts and pipelines that depend on "
            "newer command behavior and want to fail early with a clear message "
            "rather than run under an older binary." );
  add_param( "REQUIRES" , "version" , "1.3.4" , "Minimum required Luna version" );

  //
  // READ
  //

  add_cmd( "helpers" , "READ" , "Read signal data without further processing" );

  //
  // HRV
  //

  add_cmd( "physio" , "HRV" , "Heart-rate variability metrics" );
  add_verb( "HRV" ,
            "HRV derives beat-to-beat intervals from an ECG channel, computes "
            "time-domain and optionally frequency-domain heart-rate variability "
            "metrics, and can summarize them over the whole trace, by epoch, or "
            "within annotation-defined regions.\n\n"
            "The command first detects R-peaks, converts them to RR intervals, "
            "and then reports RR, heart-rate, SDNN, RMSSD, pNN50, and optional "
            "LF/HF spectral metrics. It can also emit R-peak and RR annotations, "
            "stratify by annotation class or instance, and tune the underlying "
            "R-peak detector and Welch spectrum settings.\n\n"
            "With add, HRV emits a continuous heart-rate channel at 4 Hz by default." );
  add_param( "HRV" , "sig" , "ECG" , "ECG channel or channels to analyze" );
  add_param( "HRV" , "epoch" , "" , "Emit epoch-level HRV output when epochs are defined" );
  add_param( "HRV" , "annot" , "REM" , "Also summarize HRV within these annotation classes" );
  add_param( "HRV" , "by-instance" , "" , "When using annot, stratify by annotation instance as well" );
  add_param( "HRV" , "freq-domain" , "T" , "Enable frequency-domain HRV metrics" );
  add_param( "HRV" , "time-domain" , "T" , "Enable time-domain HRV metrics" );
  add_param( "HRV" , "lwr" , "0.3" , "Lower valid RR interval bound in seconds" );
  add_param( "HRV" , "upr" , "2" , "Upper valid RR interval bound in seconds" );
  add_param( "HRV" , "ns" , "512" , "Welch segment length for frequency-domain HRV" );
  add_param( "HRV" , "add-annot" , "Rpk" , "Add generic R-peak annotations" );
  add_param( "HRV" , "add-annot-rr" , "RRint" , "Add generic RR-interval annotations" );
  add_param( "HRV" , "add-annot-ch" , "Rpk" , "Add channel-specific R-peak annotations" );
  add_param( "HRV" , "add-annot-rr-ch" , "RRint" , "Add channel-specific RR-interval annotations" );
  add_param( "HRV" , "emit-diag" , "DX_" , "Development diagnostics for visual review. Adds RR and waveform annotations such as DX_SPLIT_RR and DX_EARLY_LOW_SLOPE. An optional value sets the class prefix." );
  add_param( "HRV" , "rp-lag" , "0.2" , "R-peak detector lag window in seconds" );
  add_param( "HRV" , "rp-infl" , "0.01" , "R-peak detector influence parameter" );
  add_param( "HRV" , "rp-th" , "3.5" , "Primary threshold for R-peak detection" );
  add_param( "HRV" , "rp-th2" , "1.5" , "Secondary threshold for R-peak detection" );
  add_param( "HRV" , "rp-max" , "2" , "Maximum allowed R-peak width" );
  add_param( "HRV" , "rp-dur" , "0.02" , "Minimum R-peak duration in seconds" );
  add_param( "HRV" , "rp-dur2" , "0.04" , "Secondary minimum R-peak duration in seconds" );
  add_param( "HRV" , "rp-ripple" , "0.02" , "Kaiser ripple parameter for ECG band-pass filtering" );
  add_param( "HRV" , "rp-tw" , "1" , "Transition width for ECG band-pass filtering" );
  add_param( "HRV" , "rp-flwr" , "5" , "Lower ECG band-pass edge for R-peak detection" );
  add_param( "HRV" , "rp-fupr" , "25" , "Upper ECG band-pass edge for R-peak detection" );
  add_param( "HRV" , "rp-w" , "0.02" , "Median-filter window for the R-peak detector" );
  add_param( "HRV" , "rp-twave" , "0.5" , "Drop T-wave detections: a peak splitting one local RR, soon after the previous beat, with slope < this x its neighbours' (off by default)" );
  add_param( "HRV" , "rp-twave-rr" , "0.6" , "With rp-twave: the peak must follow the previous beat by at most this x the local median RR" );
  add_param( "HRV" , "rp-narrow" , "0.01" , "Drop narrow spikes: a peak splitting one local RR whose half-amplitude width is below this (s) and below half its neighbours' (off by default)" );
  add_param( "HRV" , "sqi" , "" , "ECG signal-quality index: SQI_* per channel (whole trace) and per epoch (with epoch); works on masked data" );
  add_param( "HRV" , "sqi-snr" , "10" , "SQI: beats with SNR below this are counted noisy" );
  add_param( "HRV" , "sqi-annot" , "ECG_" , "SQI: add QC annotations (implies sqi), with this prefix (default ECG_): ECG_BAD (any bad signal), and why: ECG_BAD_NOISE, ECG_BAD_CLIP, ECG_BAD_FLAT and ECG_BAD_NOT_ECG (whole channel); also ECG_IRREG (adequate signal but irregular RR: rhythm or misdetected beats)" );
  add_param( "HRV" , "sqi-shape" , "0.7" , "SQI: SQI_DX is NOT_ECG if the channel's SQI_SHAPE is below this" );
  add_param( "HRV" , "sqi-ok" , "0.9" , "SQI: SQI_DX is OK if at least this proportion of time is clean" );
  add_param( "HRV" , "best-lead" , "" , "With several ECG channels, analyse only the one with the most clean RR time (SQI_CLEAN); implies sqi" );
  add_param( "HRV" , "add" , "h_" , "Add a continuous heart-rate channel <prefix><sig>_HR (requires a continuous EDF with record duration divisible by add-inc)" );
  add_param( "HRV" , "add-inc" , "0.25" , "HR track sample interval in seconds. Default 0.25 s (4 Hz)." );
  add_param( "HRV" , "add-lp" , "0.5" , "HR track: low-pass cutoff (Hz, -6 dB); default half the median heart rate, capped at the track's Nyquist" );
  add_param( "HRV" , "add-tw" , "0.25" , "HR track: low-pass transition width (Hz), with add-lp; default add-lp / 2" );
  add_param( "HRV" , "add-interp" , "spline" , "HR track: spline (cubic through 60/RR at interval midpoints; default) or step (60/RR held over each interval)" );
  add_param( "HRV" , "add-rel" , "0.55,1.75" , "HR track: RR / local-median limits for extra/missed beats; 0,0 disables" );
  add_param( "HRV" , "add-rel-n" , "5" , "HR track: neighbouring RR intervals on each side for the local median" );
  add_param( "HRV" , "add-max-gap" , "5" , "HR track: longer stretches without valid RR are flagged bad (s)" );
  add_param( "HRV" , "add-guard" , "2" , "HR track: RR intervals within this margin (s) of a long gap are treated as invalid" );
  add_param( "HRV" , "add-cov-win" , "10" , "HR track: window (s) for coverage, the fraction of it with valid RR (quality flag only)" );
  add_param( "HRV" , "add-min-cov" , "0.5" , "HR track: samples with less valid-RR coverage (over add-cov-win) are flagged bad" );
  add_param( "HRV" , "add-cov" , "" , "HR track: also add <prefix><sig>_COV, the fraction of each add-cov-win window covered by valid RR" );
  add_param( "HRV" , "add-bad" , "HR_BAD" , "HR track: annotation for flagged regions (F for none)" );

  add_table( "HRV" , "CH" , "Whole-trace or epoch-summarized HRV metrics" );
  add_var( "HRV" , "CH" , "IMPUTED" , "Proportion of imputed RR intervals" , VT_REAL );
  add_var( "HRV" , "CH" , "P_INV" , "Estimated probability that the ECG is inverted" , VT_REAL );
  add_var( "HRV" , "CH" , "ORDER_INV" , "Proportion of beats whose trough precedes the peak (inversion evidence)" , VT_REAL );
  add_var( "HRV" , "CH" , "POLARITY_CONF" , "Confidence in the ECG polarity call (0-1)" , VT_REAL );
  add_var( "HRV" , "CH" , "INV" , "0/1 flag indicating ECG inversion" , VT_BOOLEAN );
  add_var( "HRV" , "CH" , "NP" , "Number of retained R-peaks (mean per epoch when epoch-summarized)" , VT_REAL );
  add_var( "HRV" , "CH" , "NP_TOT" , "Total number of R-peaks before exclusions or summarization" , VT_INTEGER );
  add_var( "HRV" , "CH" , "RR" , "Mean RR interval" , VT_REAL );
  add_var( "HRV" , "CH" , "HR" , "Mean heart rate" , VT_REAL );
  add_var( "HRV" , "CH" , "SDNN" , "Standard deviation of NN intervals" , VT_REAL );
  add_var( "HRV" , "CH" , "SDNN_R" , "Robust SDNN" , VT_REAL );
  add_var( "HRV" , "CH" , "RMSSD" , "Root mean square successive RR difference" , VT_REAL );
  add_var( "HRV" , "CH" , "RMSSD_R" , "Robust RMSSD" , VT_REAL );
  add_var( "HRV" , "CH" , "pNN50" , "Proportion of successive RR differences exceeding 50 ms" , VT_REAL );
  add_var( "HRV" , "CH" , "LF" , "Low-frequency HRV power" , VT_REAL );
  add_var( "HRV" , "CH" , "HF" , "High-frequency HRV power" , VT_REAL );
  add_var( "HRV" , "CH" , "LF_N" , "Normalized low-frequency power" , VT_REAL );
  add_var( "HRV" , "CH" , "HF_N" , "Normalized high-frequency power" , VT_REAL );
  add_var( "HRV" , "CH" , "LF_PK" , "Peak low-frequency HRV frequency" , VT_REAL );
  add_var( "HRV" , "CH" , "HF_PK" , "Peak high-frequency HRV frequency" , VT_REAL );
  add_var( "HRV" , "CH" , "LF2HF" , "Low-to-high frequency power ratio" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_DUR" , "SQI: retained duration (s) [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_NB" , "SQI: number of detected beats [sqi]" , VT_INTEGER );
  add_var( "HRV" , "CH" , "SQI_SNR" , "SQI: median beat SNR (QRS size / 25-45 Hz noise between beats) [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_SNR10" , "SQI: 10th percentile of beat SNR [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_WANDER" , "SQI: median baseline wander relative to QRS size [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_CLEAN" , "SQI: proportion of time in clean RR intervals [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_SHAPE" , "SQI: median similarity of each beat's shape to its neighbours (correlation; near 1 for an ECG) [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_DX" , "SQI: OK, or main reason time is not clean: FLAT, CLIP, NOISE, IRREG (adequate signal but irregular RR: rhythm or misdetected beats), OTHER, or NOT_ECG (channel's beats lack a consistent shape) [sqi]" , VT_TEXT );
  add_var( "HRV" , "CH" , "SQI_BAD" , "SQI: proportion of time with bad signal (noisy, clipped or flat; 1 if SQI_DX is NOT_ECG); SQI_CLEAN + SQI_BAD + SQI_IRREG + SQI_OTHER = 1 [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_BAD_FLAT" , "SQI: proportion of time with bad signal due to flat signal [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_BAD_CLIP" , "SQI: proportion of time with bad signal due to clipping [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_BAD_NOISE" , "SQI: proportion of time with bad signal due to noisy beats [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_IRREG" , "SQI: proportion of time with adequate signal but irregular RR intervals [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_OTHER" , "SQI: remaining proportion of time (no beats, or a discontinuity) [sqi]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_BAD_N" , "SQI: number of bad intervals annotated for this channel [sqi-annot]" , VT_INTEGER );
  add_var( "HRV" , "CH" , "SQI_BAD_SEC" , "SQI: total duration (s) of annotated bad intervals [sqi-annot]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_LEAD_CLEAN" , "SQI_CLEAN of each lead considered [best-lead]" , VT_REAL );
  add_var( "HRV" , "CH" , "SQI_LEAD_SEL" , "1 for the lead selected [best-lead]" , VT_BOOLEAN );

  add_table( "HRV" , "CH,E" , "Epoch-level HRV metrics [epoch]" );
  add_var( "HRV" , "CH,E" , "IMPUTED" , "Proportion of imputed RR intervals" , VT_REAL );
  add_var( "HRV" , "CH,E" , "P_INV" , "Estimated probability that the ECG is inverted" , VT_REAL );
  add_var( "HRV" , "CH,E" , "ORDER_INV" , "Proportion of beats whose trough precedes the peak (inversion evidence)" , VT_REAL );
  add_var( "HRV" , "CH,E" , "POLARITY_CONF" , "Confidence in the ECG polarity call (0-1)" , VT_REAL );
  add_var( "HRV" , "CH,E" , "INV" , "0/1 flag indicating ECG inversion" , VT_BOOLEAN );
  add_var( "HRV" , "CH,E" , "NP" , "Number of retained R-peaks" , VT_INTEGER );
  add_var( "HRV" , "CH,E" , "RR" , "Mean RR interval" , VT_REAL );
  add_var( "HRV" , "CH,E" , "HR" , "Mean heart rate" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SDNN" , "Standard deviation of NN intervals" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SDNN_R" , "Robust SDNN" , VT_REAL );
  add_var( "HRV" , "CH,E" , "RMSSD" , "Root mean square successive RR difference" , VT_REAL );
  add_var( "HRV" , "CH,E" , "RMSSD_R" , "Robust RMSSD" , VT_REAL );
  add_var( "HRV" , "CH,E" , "pNN50" , "Proportion of successive RR differences exceeding 50 ms" , VT_REAL );
  add_var( "HRV" , "CH,E" , "LF" , "Low-frequency HRV power" , VT_REAL );
  add_var( "HRV" , "CH,E" , "HF" , "High-frequency HRV power" , VT_REAL );
  add_var( "HRV" , "CH,E" , "LF_N" , "Normalized low-frequency power" , VT_REAL );
  add_var( "HRV" , "CH,E" , "HF_N" , "Normalized high-frequency power" , VT_REAL );
  add_var( "HRV" , "CH,E" , "LF_PK" , "Peak low-frequency HRV frequency" , VT_REAL );
  add_var( "HRV" , "CH,E" , "HF_PK" , "Peak high-frequency HRV frequency" , VT_REAL );
  add_var( "HRV" , "CH,E" , "LF2HF" , "Low-to-high frequency power ratio" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_DUR" , "SQI: retained duration (s) [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_NB" , "SQI: number of detected beats [sqi]" , VT_INTEGER );
  add_var( "HRV" , "CH,E" , "SQI_SNR" , "SQI: median beat SNR (QRS size / 25-45 Hz noise between beats) [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_SNR10" , "SQI: 10th percentile of beat SNR [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_WANDER" , "SQI: median baseline wander relative to QRS size [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_CLEAN" , "SQI: proportion of time in clean RR intervals [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_SHAPE" , "SQI: median similarity of each beat's shape to its neighbours (correlation; near 1 for an ECG) [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_DX" , "SQI: OK, or main reason time is not clean: FLAT, CLIP, NOISE, IRREG (adequate signal but irregular RR: rhythm or misdetected beats), OTHER, or NOT_ECG (channel's beats lack a consistent shape) [sqi]" , VT_TEXT );
  add_var( "HRV" , "CH,E" , "SQI_BAD" , "SQI: proportion of time with bad signal (noisy, clipped or flat; 1 if SQI_DX is NOT_ECG); SQI_CLEAN + SQI_BAD + SQI_IRREG + SQI_OTHER = 1 [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_BAD_FLAT" , "SQI: proportion of time with bad signal due to flat signal [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_BAD_CLIP" , "SQI: proportion of time with bad signal due to clipping [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_BAD_NOISE" , "SQI: proportion of time with bad signal due to noisy beats [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_IRREG" , "SQI: proportion of time with adequate signal but irregular RR intervals [sqi]" , VT_REAL );
  add_var( "HRV" , "CH,E" , "SQI_OTHER" , "SQI: remaining proportion of time (no beats, or a discontinuity) [sqi]" , VT_REAL );

  add_table( "HRV" , "CH,ANNOT" , "Annotation-stratified HRV metrics [annot]" );
  add_var( "HRV" , "CH,ANNOT" , "NP" , "Number of retained R-peaks" , VT_INTEGER );
  add_var( "HRV" , "CH,ANNOT" , "RR" , "Mean RR interval" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT" , "HR" , "Mean heart rate" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT" , "SDNN" , "Standard deviation of NN intervals" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT" , "SDNN_R" , "Robust SDNN" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT" , "RMSSD" , "Root mean square successive RR difference" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT" , "RMSSD_R" , "Robust RMSSD" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT" , "pNN50" , "Proportion of successive RR differences exceeding 50 ms" , VT_REAL );

  add_table( "HRV" , "CH,ANNOT,INST" , "Annotation-instance-stratified HRV metrics [by-instance]" );
  add_var( "HRV" , "CH,ANNOT,INST" , "NP" , "Number of retained R-peaks" , VT_INTEGER );
  add_var( "HRV" , "CH,ANNOT,INST" , "RR" , "Mean RR interval" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT,INST" , "HR" , "Mean heart rate" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT,INST" , "SDNN" , "Standard deviation of NN intervals" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT,INST" , "SDNN_R" , "Robust SDNN" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT,INST" , "RMSSD" , "Root mean square successive RR difference" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT,INST" , "RMSSD_R" , "Robust RMSSD" , VT_REAL );
  add_var( "HRV" , "CH,ANNOT,INST" , "pNN50" , "Proportion of successive RR differences exceeding 50 ms" , VT_REAL );

  //
  // RAI
  //

  add_cmd( "physio" , "RAI" , "REM atonia index" );
  add_verb( "RAI" ,
            "RAI computes the REM atonia index from a chin-EMG-like channel "
            "using 1-second epochs.\n\n"
            "For each epoch, Luna averages the rectified signal, subtracts a "
            "moving-minimum baseline, and then compares the residual amplitude "
            "to lower and upper thresholds. The REM atonia index is the "
            "proportion of epochs below the lower threshold relative to epochs "
            "below the lower threshold plus epochs above the upper threshold, "
            "excluding the intermediate region." );
  add_param( "RAI" , "sig" , "EMG" , "EMG channel or channels to analyze" );
  add_param( "RAI" , "th" , "1" , "Lower atonia threshold" );
  add_param( "RAI" , "th2" , "2" , "Upper exclusion threshold" );
  add_param( "RAI" , "verbose" , "" , "Emit per-epoch baseline-corrected amplitudes" );

  add_table( "RAI" , "CH" , "Channel-level REM atonia summaries" );
  add_var( "RAI" , "CH" , "REM_AI" , "REM atonia index" , VT_REAL );
  add_var( "RAI" , "CH" , "NE" , "Number of epochs contributing to the index" , VT_INTEGER );

  add_table( "RAI" , "CH,N" , "Per-epoch corrected amplitudes [verbose]" );
  add_var( "RAI" , "CH,N" , "X" , "Baseline-corrected mean rectified amplitude for that epoch" , VT_REAL );

  //
  // AROUSALS
  add_cmd( "physio" , "AROUSALS" , "Sleep arousal detection using local EEG/EMG rise metrics" );
  add_verb( "AROUSALS" ,
            "AROUSALS detects candidate arousals from local increases in EEG "
            "fast-frequency activation. EEG candidates are "
            "seeded by a local tilt-rise metric: theta (4-8 Hz), alpha (8-10 Hz) "
            "or beta (16-30 Hz) power must "
            "increase more than delta power relative to the preceding local "
            "baseline, with a separate minimum fast-band rise requirement. Sigma "
	            "(10-16 Hz) is not used by this detector. Large local delta-power increases "
	            "are reported as artifact. EEG seeds must be sustained for at least "
	            "1 second in a 2 second window; event starts are anchored near the "
	            "first supported seed, while active-threshold growth defines duration. "
	            "EMG-only NREM scoring is available only "
            "with nrem-emg-only=T. REM arousals are EEG-seeded candidates "
	            "requiring independent EMG confirmation. "
	            "Large-delta-rise artifact mask runs are annotated as artifact_nrem/artifact_rem; "
	            "artifact-suppressed candidate spans are annotated separately as "
	            "suppressed_nrem/suppressed_rem. "
            "By default, only the aggregate arousal annotation is attached. With "
            "verbose, stage-specific and diagnostic classes are also attached. "
            "Standard events use arousal_std_nrem/arousal_std_rem and arousal_std, while "
            "long events use arousal_long_nrem/arousal_long_rem and arousal_long. "
            "Aggregate stage classes are arousal_nrem/arousal_rem, and arousal is the "
            "all-event class across stages. The optional annot=<root> parameter replaces "
            "arousal with the supplied root for all event annotation classes." );
  add_param( "AROUSALS" , "eeg" , "" , "EEG channel(s) used to derive local delta/theta/alpha/beta rise features; required for arousal detection; 10-16 Hz is ignored" );
  add_param( "AROUSALS" , "emg" , "EMG" , "Optional EMG channels used to derive local EMG-rise features; required for REM detection" );
  add_param( "AROUSALS" , "win" , "4.0" , "Epoch window length in seconds for feature extraction and post-onset rise scoring" );
  add_param( "AROUSALS" , "inc" , "0.5" , "Epoch increment in seconds for feature extraction" );
  add_param( "AROUSALS" , "verbose" , "" , "Emit verbose candidate-pipeline counts and proportions with VCAND_* and VDIAG_* variables, plus diagnostic annotation tracks" );
  add_param( "AROUSALS" , "verbose-annot" , "arv_" , "Optional prefix for diagnostic annotation tracks emitted by verbose; NREM and REM share tracks in pipeline order (e.g. arv_00_eeg_fast_rise_pass, arv_01_eeg_tilt_rise_pass, arv_02_eeg_seed_supported, arv_14_candidate_level_refined, arv_15_candidate_final_duration_ok); empty or a boolean value uses prefix arv_, otherwise value is used as prefix" );
  add_param( "AROUSALS" , "verbose-annots" , "arv_" , "Alias for verbose-annot" );
  add_param( "AROUSALS" , "add" , "a_" , "Add derived channels with this prefix, including activation (the pointwise maximum of theta/alpha/beta level) and the diagnostic eeg_artifact score; single channels span both NREM and REM" );
  add_param( "AROUSALS" , "annot" , "arousal" , "Root for event annotations; e.g. annot=detector produces detector, detector_std, detector_long, and stage-specific variants" );
  add_param( "AROUSALS" , "nrem" , "T" , "Detect NREM arousals" );
  add_param( "AROUSALS" , "rem" , "T" , "Detect REM arousals; requires EMG" );
  add_param( "AROUSALS" , "nrem-emg-only" , "F" , "Allow EMG-only NREM candidates to score as arousals; default requires EEG-seeded NREM candidates" );
  add_param( "AROUSALS" , "manual" , "" , "Existing manual annotation class; compares events by sleep stage, including eligible wake onsets attributed to the preceding sleep stage when wake-bridge=T" );
  add_param( "AROUSALS" , "manual-min-overlap" , "0" , "Minimum positive overlap in seconds for a manual/automated event match; matching is one-to-one" );
  add_param( "AROUSALS" , "eval-by-bin" , "F" , "With manual=, also report agreement in 30-second bins covering each scored stage and its eligible wake transitions" );
  add_param( "AROUSALS" , "wake-bridge" , "T" , "Allow the first 30-second W epoch after NREM/REM to continue a transitional candidate; an onset inside W is retained only during the pre-sleep interval after the W transition; only T/F (or Y/N, 1/0) is accepted" );
  add_param( "AROUSALS" , "pre-local" , "10" , "Seconds before candidate time used for the local pre-onset reference window" );
  add_param( "AROUSALS" , "pre-gap" , "2" , "Seconds immediately before candidate time excluded from the local pre-onset reference" );
  add_param( "AROUSALS" , "eeg-tilt-rise-th" , "4.0" , "Default threshold for max(theta/delta, alpha/delta, beta/delta) local rise contrast" );
  add_param( "AROUSALS" , "eeg-fast-rise-th" , "2.5" , "Minimum local rise in theta, alpha or beta required for EEG candidate seeding" );
  add_param( "AROUSALS" , "eeg-tilt-rise-th-nrem" , "" , "NREM-specific EEG tilt-rise seed threshold; overrides eeg-tilt-rise-th" );
  add_param( "AROUSALS" , "eeg-tilt-rise-th-rem" , "" , "REM-specific EEG tilt-rise seed threshold; overrides eeg-tilt-rise-th" );
  add_param( "AROUSALS" , "eeg-fast-rise-th-nrem" , "" , "NREM-specific EEG fast-rise seed threshold; overrides eeg-fast-rise-th" );
  add_param( "AROUSALS" , "eeg-fast-rise-th-rem" , "" , "REM-specific EEG fast-rise seed threshold; overrides eeg-fast-rise-th" );
  add_param( "AROUSALS" , "eeg-sustained-th" , "0" , "Also seed from a moderate EEG rise measured in one-second spectra against a fixed pre-event baseline. Require a transition and positive tilt across at least 75% of the arousal-dur interval. 0 disables this additional seed rule." );
  add_param( "AROUSALS" , "eeg-active-th" , "0.20" , "Lower EEG fast-rise threshold used to grow EEG-seeded candidates" );
  add_param( "AROUSALS" , "emg-rise-th" , "1.0" , "Local EMG-rise threshold used for diagnostic EMG candidates, optional NREM EMG-only scoring and REM EEG-candidate confirmation" );
  add_param( "AROUSALS" , "emg-active-th" , "0.5" , "Lower EMG-rise threshold for growing diagnostic and optional NREM EMG candidates and REM rises that contain a stronger EMG-rise seed" );
  add_param( "AROUSALS" , "emg-median" , "2.5" , "Median-filter width in seconds applied to normalized EMG before local-rise scoring; set 0 to disable" );
  add_param( "AROUSALS" , "active-gap" , "1.0" , "Allowed gap in seconds below active threshold when growing candidates" );
  add_param( "AROUSALS" , "delta-artifact-th" , "5.0" , "Minimum local delta rise for artifact annotation/blocking" );
  add_param( "AROUSALS" , "artifact-frac" , "0.8" , "Candidate artifact-block threshold: fraction of candidate windows with high delta rise" );
  add_param( "AROUSALS" , "min-dur" , "2" , "Minimum candidate event duration in seconds" );
  add_param( "AROUSALS" , "max-dur" , "15" , "Maximum standard arousal duration in seconds" );
  add_param( "AROUSALS" , "long-dur" , "30" , "Maximum duration in seconds for separately reported long arousal-like events" );
  add_param( "AROUSALS" , "arousal-dur" , "3" , "Minimum duration in seconds for a candidate to be reported as a standard arousal" );
  add_param( "AROUSALS" , "duration-level-frac" , "0.5" , "Fraction of each event's peak EEG activation used to refine event onset and offset; lower values extend events" );
  add_param( "AROUSALS" , "merge-gap" , "2.5" , "Merge candidate events separated by less than this many seconds" );
  add_param( "AROUSALS" , "pre-sleep" , "10" , "Minimum seconds of stable prior sleep required before a candidate can be scored" );
  add_param( "AROUSALS" , "emg-rise-min-dur" , "1.0" , "REM only: minimum duration in seconds of a qualifying chin-EMG rise within the final EEG event" );
  add_param( "AROUSALS" , "emg-rise-buffer" , "2.0" , "REM only: tolerance for the stronger EMG seed relative to the final EEG interval; the same rise must overlap the EEG event for emg-rise-min-dur seconds" );

  add_param( "AROUSALS" , "spindle" , "F" , "Detect NR sigma-band spindles and suppress (veto) any arousal candidate whose duration is mostly spanned by one; NR only" );
  add_param( "AROUSALS" , "spindle-f-lwr" , "10" , "Lower edge in Hz of the sigma band used for spindle detection" );
  add_param( "AROUSALS" , "spindle-f-upr" , "16" , "Upper edge in Hz of the sigma band used for spindle detection" );
  add_param( "AROUSALS" , "spindle-min-dur" , "0.5" , "Minimum duration in seconds for a candidate spindle" );
  add_param( "AROUSALS" , "spindle-max-dur" , "3.0" , "Maximum duration in seconds for a candidate spindle" );
  add_param( "AROUSALS" , "spindle-env-th" , "2.5" , "Sigma-band envelope threshold (robust NR z-score) for seeding a candidate spindle" );
  add_param( "AROUSALS" , "spindle-min-cycles" , "5" , "Minimum number of oscillatory cycles required within a candidate spindle" );
  add_param( "AROUSALS" , "spindle-cv-th" , "0.20" , "Maximum coefficient of variation of cycle-to-cycle period allowed within a candidate spindle" );
  add_param( "AROUSALS" , "spindle-inband-frac" , "0.8" , "Minimum fraction of a candidate spindle's instantaneous frequency samples that must fall within the sigma band" );
  add_param( "AROUSALS" , "spindle-selectivity-th" , "1.0" , "Minimum log-power contrast of the sigma band over flanking theta/low-beta bands required for a candidate spindle" );
  add_param( "AROUSALS" , "spindle-merge-gap" , "0.25" , "Merge confirmed spindles separated by less than this many seconds" );
  add_param( "AROUSALS" , "spindle-frac" , "0.3" , "Minimum fraction of an arousal candidate's duration that must be spanned by confirmed spindle(s) for the spindle veto to suppress it" );
  add_param( "AROUSALS" , "spindle-min-channels" , "0" , "Number of EEG channels that must independently confirm a spindle for it to count; 0 = automatic majority vote (ceil(nchan/2), e.g. 1 of 2, 2 of 3, 2 of 4)" );

  add_table( "AROUSALS" , "SS" , "Per-stage (NREM/REM) overall arousal summary. Indices use hours of scored stage time." );
  add_var( "AROUSALS" , "SS" , "MINS" , "Total scored duration in minutes for this stage" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N" , "Number of all detected arousals in this stage" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI" , "All-event arousal index per hour for this stage" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "DUR" , "Mean duration of all detected arousals in this stage" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_STD" , "Number of standard (<=15 second) detected arousals" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI_STD" , "Standard-event arousal index per hour" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "DUR_STD" , "Mean duration of standard detected arousals" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_LONG" , "Number of long (>15 second) detected arousals" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI_LONG" , "Long-event arousal index per hour" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "DUR_LONG" , "Mean duration of long detected arousals" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_ART" , "Number of detected high-delta-rise artifact mask runs in this stage" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI_ART" , "Artifact-event index per hour" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_SUPPRESSED" , "Number of candidate arousal events suppressed by artifact or REM EMG-confirmation failure in this stage" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "N_SUPPRESSED_SPINDLE" , "Number of candidate arousal events suppressed by the NR spindle veto (spindle=T only)" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI_SUPPRESSED_SPINDLE" , "Spindle-veto-suppressed candidate event index per hour (spindle=T only)" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "AI_SUPPRESSED" , "Artifact-suppressed candidate event index per hour" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_MAN" , "All manual annotation event count for this stage" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI_MAN" , "All manual annotation event index per hour" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "DUR_MAN" , "Mean duration of all manual annotation events" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_MAN_STD" , "Manual standard (<=15 second) event count" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI_MAN_STD" , "Manual standard-event index per hour" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "DUR_MAN_STD" , "Mean duration of manual standard events" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_MAN_LONG" , "Manual long (>15 second) event count" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "AI_MAN_LONG" , "Manual long-event index per hour" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "DUR_MAN_LONG" , "Mean duration of manual long events" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VDIAG_N_WIN" , "Verbose: analyzed feature windows" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VDIAG_N_EEG_TILT_SEED" , "Verbose: windows meeting EEG tilt-rise seed criteria" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VDIAG_PROP_EEG_TILT_SEED" , "Verbose: proportion of windows meeting EEG tilt-rise seed criteria" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VDIAG_N_EMG_RISE_SEED" , "Verbose: windows meeting EMG-rise seed criteria" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VDIAG_PROP_EMG_RISE_SEED" , "Verbose: proportion of windows meeting EMG-rise seed criteria" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VDIAG_N_DELTA_ARTIFACT" , "Verbose: windows marked as high-delta-rise artifact" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VDIAG_PROP_DELTA_ARTIFACT" , "Verbose: proportion of windows marked as high-delta-rise artifact" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_RAW" , "Verbose: raw candidate intervals before pruning" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_N_EEG_RAW" , "Verbose: raw EEG-seeded candidate intervals" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_N_EMG_RAW" , "Verbose: raw EMG-seeded candidate intervals" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_N_DUR_OK" , "Verbose: raw candidates retained by initial duration limits" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_DUR_OK" , "Verbose: proportion of raw candidates retained by initial duration limits" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_DUR_TOO_SHORT" , "Verbose: raw candidates rejected as too short at the initial duration gate" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_DUR_TOO_SHORT" , "Verbose: proportion of raw candidates rejected as too short at the initial duration gate" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_MERGED" , "Verbose: candidate intervals after gap merging" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_MERGED" , "Verbose: merged candidates divided by raw candidates" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_FINAL_DUR_OK" , "Verbose: merged candidates retained by final duration limits" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_FINAL_DUR_OK" , "Verbose: proportion of raw candidates retained after final duration limits" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_FINAL_DUR_TOO_SHORT" , "Verbose: merged candidates rejected as too short at the final duration gate" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_FINAL_DUR_TOO_SHORT" , "Verbose: proportion of raw candidates rejected as too short at the final duration gate" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_FINAL_DUR_TRIMMED" , "Verbose: merged candidates trimmed to the candidate maximum duration at the final duration gate" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_FINAL_DUR_TRIMMED" , "Verbose: proportion of raw candidates trimmed to the candidate maximum duration at the final duration gate" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_PRESLEEP_OK" , "Verbose: candidates retained by the pre-sleep requirement" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_PRESLEEP_OK" , "Verbose: proportion of raw candidates retained by pre-sleep requirement" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_ARTIFACT_BLOCKED" , "Verbose: candidates blocked as high-delta-rise artifact" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_ARTIFACT_BLOCKED" , "Verbose: proportion of raw candidates blocked as artifact" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_SPINDLE_BLOCKED" , "Verbose, spindle=T only: candidates blocked by the NR spindle veto" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_SPINDLE_BLOCKED" , "Verbose, spindle=T only: proportion of raw candidates blocked by the NR spindle veto" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_REM_EMG_CONFIRMED" , "Verbose, REM only: candidates confirmed by concurrent chin-EMG rise" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_REM_EMG_CONFIRMED" , "Verbose, REM only: proportion of raw candidates confirmed by EMG" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "VCAND_N_REM_EMG_REJECTED" , "Verbose, REM only: candidates rejected for lacking concurrent chin-EMG rise" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "VCAND_PROP_REM_EMG_REJECTED" , "Verbose, REM only: proportion of raw candidates rejected for lacking EMG" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_REM_CORTICAL_ONLY" , "Verbose, REM only: EEG candidates that failed EMG confirmation" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "PCT_REM_EMG_CONFIRMED" , "Verbose, REM only: percentage of REM candidates confirmed by EMG" , VT_REAL );
  add_var( "AROUSALS" , "SS" , "N_LONG_REM_CORTICAL_ONLY" , "Verbose, REM only: long EEG candidates that failed EMG confirmation" , VT_INTEGER );
  add_var( "AROUSALS" , "SS" , "PCT_LONG_REM_EMG_CONFIRMED" , "Verbose, REM only: percentage of long REM candidates confirmed by EMG" , VT_REAL );

  add_table( "AROUSALS" , "SS,CLS" , "Per-stage, class-specific feature summaries" );
  add_var( "AROUSALS" , "SS,CLS" , "NE" , "Number of windows assigned to this class" , VT_INTEGER );
  add_var( "AROUSALS" , "SS,CLS" , "AI" , "Event index per hour for a manual summary class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "DUR" , "Mean event duration for a manual summary class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "DELTA" , "Mean normalized delta feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "THETA" , "Mean normalized theta feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "ALPHA" , "Mean normalized alpha feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "BETA" , "Mean normalized beta feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "EMG" , "Mean normalized EMG feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "EEG_TILT_RISE" , "Mean local EEG tilt-rise feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "EEG_FAST_RISE" , "Mean local EEG fast-band rise feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "EMG_RISE" , "Mean local EMG-rise feature for this class" , VT_REAL );
  add_var( "AROUSALS" , "SS,CLS" , "DELTA_ART" , "Mean high-delta-rise artifact feature for this class" , VT_REAL );

  add_table( "AROUSALS" , "COMP,SS" , "Stage-stratified manual versus automated event comparison (COMP=1)" );
  add_var( "AROUSALS" , "COMP,SS" , "N_AUTO" , "Automated all-class event count" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "N_MANUAL" , "Manual event count" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "TP" , "One-to-one matched automated/manual event count" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "FP" , "Automated events without a manual match" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "FN" , "Manual events without an automated match" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "PRECISION" , "Matched events divided by automated events" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "RECALL" , "Matched events divided by manual events" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "F1" , "Event-level F1 score" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "OVERLAP_SEC" , "Total overlap duration for matched event pairs" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "UNION_ALL_SEC" , "Duration of the union of all automated and manual intervals" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "OVERLAP_UNION_ALL" , "Matched-pair OVERLAP_SEC divided by the union of all automated and manual intervals" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "UNION_SEC" , "Duration of the union of matched automated/manual pairs" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "OVERLAP_UNION" , "Matched-pair OVERLAP_SEC divided by the union of matched automated/manual pairs" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "P_AUTO" , "Mean fraction of each matched automated event spanned by its manual match" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "P_MANUAL" , "Mean fraction of each matched manual event spanned by its automated match" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "START_D" , "Mean signed automated-minus-manual start difference in seconds; positive means automated starts later" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "START_DABS" , "Mean absolute automated/manual start difference in seconds" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "DUR_D" , "Mean signed automated-minus-manual duration difference in seconds" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_SEC" , "Bin width in seconds for optional bin-level comparison" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_N" , "Number of stage-restricted bins in optional bin-level comparison" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_TP" , "Optional bin-level true-positive count" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_FP" , "Optional bin-level automated-positive/manual-negative count" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_TN" , "Optional bin-level true-negative count" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_FN" , "Optional bin-level manual-positive/automated-negative count" , VT_INTEGER );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_PRECISION" , "Optional 30-second bin-level precision" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_RECALL" , "Optional 30-second bin-level recall" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_F1" , "Optional 30-second bin-level F1 score" , VT_REAL );
  add_var( "AROUSALS" , "COMP,SS" , "BIN_KAPPA" , "Optional 30-second bin-level Cohen kappa" , VT_REAL );

  //
  // COMBINE-EMG
  //

  add_cmd( "physio" , "COMBINE-EMG" , "Build a single continuous EMG channel from 2+ candidate channels" );
  add_verb( "COMBINE-EMG" ,
            "COMBINE-EMG builds one continuous 'best available' EMG channel from 2 or more "
            "candidate channels (raw electrodes or already bipolar-referenced derivations; "
            "the command does not care which). Rather than fixing a single derivation for the "
            "whole recording, it scores short, non-overlapping windows of each candidate for "
            "artifact (flatline, clipping, excess RMS, line-noise, low-frequency drift) and "
            "burstiness. Flatline/clipping/excess-RMS/line-noise are soft penalties on a "
            "per-candidate z-scored composite score (each candidate's broadband power is scored "
            "relative to its own distribution, not raw cross-channel amplitude), not hard "
            "vetoes -- so a window is never left without an acceptable candidate; the least-bad "
            "candidate is always chosen and stitched in. Switching away from the active "
            "candidate requires an alternative to beat it by more than switch-margin, and at "
            "least min-dwell seconds must have passed since the last switch; a short "
            "majority-vote smoothing pass removes any residual single-window flicker. The final "
            "channel is built by locally normalizing each window (median/MAD over a longer "
            "rolling window) before stitching, blending across genuine switch points with a "
            "raised-cosine crossfade, and clamping outliers, then rescaling back to approximate "
            "physical (uV) units. If sleep-stage annotations already exist they are optionally "
            "used as a soft figure-of-merit (rewarding the expected low-tonic/high-burst pattern "
            "during REM), but staging is never required or auto-derived -- this can run before "
            "any staging exists. A provenance annotation track records which candidate "
            "contributed each stretch." );

  add_param( "COMBINE-EMG" , "sig" , "EMG1,EMG2,EMG3" , "2+ candidate channels (required); raw electrodes if pairs=T, otherwise used as-is" );
  add_param( "COMBINE-EMG" , "pairs" , "F" , "If T, treat sig= as raw electrodes and auto-derive all pairwise bipolar differences (via the same mechanism as REFERENCE) as the candidate pool" );
  add_param( "COMBINE-EMG" , "new" , "cEMG" , "Label for the new combined output channel (default cEMG)" );
  add_param( "COMBINE-EMG" , "annot" , "emg_src" , "Annotation class recording which candidate contributed each stretch" );
  add_param( "COMBINE-EMG" , "win" , "20" , "Decision window length in seconds (switching granularity); kept long relative to a typical arousal (~3-15s) so a transient burst cannot dominate a single window's score" );
  add_param( "COMBINE-EMG" , "flat-sd-th" , "0.5" , "Flatline: window SD below this (uV) flags flatline" );
  add_param( "COMBINE-EMG" , "flat-deriv-prop" , "0.8" , "Flatline: proportion of near-zero sample-to-sample derivatives that flags flatline" );
  add_param( "COMBINE-EMG" , "flat-deriv-eps" , "1e-4" , "Flatline: derivative magnitude below this counts as near-zero" );
  add_param( "COMBINE-EMG" , "clip-prop" , "0.01" , "Clipping: proportion of samples at the ADC rails that flags clipping" );
  add_param( "COMBINE-EMG" , "rms-th" , "300" , "Excess-noise: window RMS (uV) above this flags the window as too noisy; set well above expected genuine arousal-burst amplitude, since (unlike flatline/clipping) this metric can be tripped by real physiological bursts and is not a specific indicator of a dead/failed channel" );
  add_param( "COMBINE-EMG" , "line-bw" , "2" , "Line-noise: +/- Hz around 50/60 Hz used for the line-noise power estimate" );
  add_param( "COMBINE-EMG" , "line-lo" , "10" , "Line-noise/broadband: lower edge (Hz) of the broadband reference power band" );
  add_param( "COMBINE-EMG" , "line-hi" , "100" , "Line-noise/broadband: upper edge (Hz, Nyquist-capped) of the broadband reference power band" );
  add_param( "COMBINE-EMG" , "line-th" , "0.3" , "Line-noise: P_line/P_broad ratio above this flags excess line-noise" );
  add_param( "COMBINE-EMG" , "drift-hi" , "0.5" , "Low-frequency drift: upper edge (Hz) of the drift band (0 to this), scored (not hard-flagged) against broadband power" );
  add_param( "COMBINE-EMG" , "flat-penalty" , "10" , "Score penalty (in z-score-equivalent units) applied to a window flagged flatline -- the primary signal of a chronically dead/disconnected channel, and not confounded by genuine arousal bursts" );
  add_param( "COMBINE-EMG" , "clip-penalty" , "10" , "Score penalty applied to a window flagged clipped -- likewise a specific dead/saturated-channel signal, not confounded by arousal bursts" );
  add_param( "COMBINE-EMG" , "rms-penalty" , "2" , "Score penalty applied to a window flagged as excess RMS; kept low relative to flat/clip-penalty since excess RMS can reflect a genuine arousal burst rather than chronic channel failure" );
  add_param( "COMBINE-EMG" , "ln-penalty" , "3" , "Score penalty applied to a window flagged as excess line-noise" );
  add_param( "COMBINE-EMG" , "switch-margin" , "2.5" , "Minimum score advantage (z-score-equivalent units) an alternative candidate needs over the active one before switching is considered; set comfortably above the score swing a single arousal-burst window can produce (via rms-penalty/kurtosis), but well below flat-penalty/clip-penalty, so chronic channel failure still triggers a switch while a transient burst does not" );
  add_param( "COMBINE-EMG" , "min-dwell" , "180" , "Minimum seconds the active candidate must remain active before a switch is allowed; kept long relative to a typical arousal so an isolated burst cannot itself accumulate enough sustained advantage to trigger a switch" );
  add_param( "COMBINE-EMG" , "smooth-win" , "5" , "Width (in decision windows) of the majority-vote smoothing pass applied to the switch sequence" );
  add_param( "COMBINE-EMG" , "xfade" , "1.0" , "Raised-cosine crossfade duration (seconds) applied at each genuine switch point" );
  add_param( "COMBINE-EMG" , "norm" , "T" , "Locally normalize (median/MAD over norm-win) each window before stitching, then rescale to approximate physical units (default yes). This is appropriate when the output feeds relative/local-burst detection (e.g. arousal scoring), since a genuine burst is short relative to norm-win and still stands out. Set norm=F to skip local re-baselining and preserve each candidate's raw relative amplitude (including any true sustained cross-stage tone difference, e.g. REM-related atonia) if the output will instead feed absolute-amplitude analyses (staging models, tonic-EMG/atonia metrics) -- the trade-off is that switches between candidates of differing gain/contact quality will then show as amplitude discontinuities rather than being smoothed out" );
  add_param( "COMBINE-EMG" , "norm-win" , "60" , "Length (seconds) of the rolling window used to estimate each window's local normalization baseline/scale (only applies when norm=T)" );
  add_param( "COMBINE-EMG" , "clamp" , "8" , "Clamp normalized output samples to +/- this many MAD-units (only applies when norm=T)" );
  add_param( "COMBINE-EMG" , "use-staging" , "T" , "If sleep-stage annotations already exist, use REM as a soft scoring bonus (default yes-if-present; never required or auto-derived)" );
  add_param( "COMBINE-EMG" , "stage-weight" , "0.5" , "Weight of the REM figure-of-merit bonus (only applied if use-staging=T and staging is present)" );

  add_table( "COMBINE-EMG" , "CH" , "Per-candidate summary" );
  add_var( "COMBINE-EMG" , "CH" , "NE" , "Total number of decision windows evaluated" , VT_INTEGER );
  add_var( "COMBINE-EMG" , "CH" , "PCT_USED" , "Percentage of windows in which this candidate was the active (selected) one" , VT_REAL );
  add_var( "COMBINE-EMG" , "CH" , "PCT_FLAT" , "Percentage of windows flagged flatline for this candidate" , VT_REAL );
  add_var( "COMBINE-EMG" , "CH" , "PCT_CLIP" , "Percentage of windows flagged clipped for this candidate" , VT_REAL );
  add_var( "COMBINE-EMG" , "CH" , "PCT_HI_RMS" , "Percentage of windows flagged as excess RMS for this candidate" , VT_REAL );
  add_var( "COMBINE-EMG" , "CH" , "PCT_HI_LN" , "Percentage of windows flagged as excess line-noise for this candidate" , VT_REAL );
  add_var( "COMBINE-EMG" , "CH" , "MEAN_SCORE" , "Mean composite (z-scored, penalized) quality score across all evaluated windows for this candidate" , VT_REAL );

  add_table( "COMBINE-EMG" , "" , "Overall summary" );
  add_var( "COMBINE-EMG" , "" , "N_CAND" , "Number of candidate channels considered" , VT_INTEGER );
  add_var( "COMBINE-EMG" , "" , "N_SWITCH" , "Number of times the active candidate changed" , VT_INTEGER );
  add_var( "COMBINE-EMG" , "" , "SWITCH_RATE" , "Switches per hour" , VT_REAL );
  add_var( "COMBINE-EMG" , "" , "NEW" , "Label of the new combined output channel" , VT_TEXT );
  add_var( "COMBINE-EMG" , "" , "NEW_SR" , "Sample rate (Hz) of the new combined output channel" , VT_REAL );

  //
  // LM (leg movements / PLM)
  //

  add_cmd( "physio" , "LM" , "Leg-movement and periodic-leg-movement detection (WASM 2016)" );
  add_verb( "LM" ,
            "LM detects leg movements (LM), candidate leg movements (CLM) and periodic "
            "leg movements (PLM) following the WASM 2016 event grammar. Supply one signal "
            "(interpreted as a single LEG channel) or two signals (interpreted strictly as "
            "left then right anterior tibialis, LAT then RAT). Two low-level EMG event "
            "detectors are available: method=wasm uses literal fixed micro-volt excursions "
            "above a dynamic resting baseline; method=adaptive uses a robust local-scale "
            "detector. Both share the identical downstream WASM LM/CLM/bilateral/PLM "
            "classification. ECG suppression, if desired, must be performed upstream." );

  add_param( "LM" , "sig" , "LAT,RAT" , "One signal (LEG) or two signals (LAT,RAT); required" );
  add_param( "LM" , "method" , "wasm" , "Low-level detector: wasm (fixed uV) or adaptive (robust local scale)" );
  add_param( "LM" , "verbose" , "" , "Also emit event-level (COMP/LM/SEQ) rows" );
  add_param( "LM" , "onset" , "8" , "method=wasm onset excursion above baseline (uV)" );
  add_param( "LM" , "offset" , "2" , "method=wasm offset excursion above baseline (uV)" );
  add_param( "LM" , "offset-dur" , "0.5" , "Continuous below-offset duration confirming event end (s)" );
  add_param( "LM" , "min-dur" , "0.5" , "Minimum LM duration (s)" );
  add_param( "LM" , "max-clm-dur" , "10" , "Maximum CLM duration (s)" );
  add_param( "LM" , "k-on" , "6" , "method=adaptive onset threshold in robust-scale units" );
  add_param( "LM" , "k-off" , "2" , "method=adaptive offset threshold in robust-scale units" );
  add_param( "LM" , "k-morph" , "2" , "method=adaptive morphology threshold in robust-scale units" );
  add_param( "LM" , "bilateral-gap" , "0.5" , "Max L/R gap (strict <) to combine into a bilateral event (s)" );
  add_param( "LM" , "bilateral-max-components" , "4" , "Max component events in a bilateral CLM" );
  add_param( "LM" , "bilateral-max-dur" , "15" , "Max combined duration of a bilateral CLM (s)" );
  add_param( "LM" , "imi-min" , "10" , "Minimum periodic inter-movement interval (s)" );
  add_param( "LM" , "imi-max" , "90" , "Maximum periodic inter-movement interval (s)" );
  add_param( "LM" , "min-seq" , "4" , "Minimum consecutive CLMs forming a PLM sequence" );
  add_param( "LM" , "baseline-window" , "60" , "Dynamic baseline window (s)" );
  add_param( "LM" , "baseline-step" , "1" , "Dynamic baseline grid step (s)" );
  add_param( "LM" , "baseline-iter" , "3" , "Iterative baseline excursion-exclusion rounds" );
  add_param( "LM" , "baseline-exclude-k" , "3" , "Provisional-excursion cut (robust-scale units) for baseline estimation" );
  add_param( "LM" , "baseline-exclude-pad" , "0.5" , "Dilation applied to excluded excursions (s)" );
  add_param( "LM" , "prefix" , "LM" , "Annotation-class prefix" );
  add_param( "LM" , "f-lwr" , "10" , "Optional high-pass edge for internal working copy (Hz)" );
  add_param( "LM" , "f-upr" , "100" , "Optional low-pass edge for internal working copy (Hz)" );

  add_table( "LM" , "" , "Recording-level summary" );
  add_var( "LM" , "" , "MODE" , "Scoring mode (LEG or LR)" , VT_TEXT );
  add_var( "LM" , "" , "METHOD" , "Low-level detector (wasm or adaptive)" , VT_TEXT );
  add_var( "LM" , "" , "N_SIG" , "Number of input signals" , VT_INTEGER );
  add_var( "LM" , "" , "FS_MIN" , "Minimum input sample rate (Hz)" , VT_REAL );
  add_var( "LM" , "" , "FS_MAX" , "Maximum input sample rate (Hz)" , VT_REAL );
  add_var( "LM" , "" , "LOW_SR" , "Flag: sample rate below 100 Hz" , VT_BOOLEAN );
  add_var( "LM" , "" , "NONSTANDARD_BW" , "Flag: analysis bandwidth not the WASM-recommended 10-100 Hz" , VT_BOOLEAN );
  add_var( "LM" , "" , "NO_STAGING" , "Flag: no usable sleep staging present" , VT_BOOLEAN );
  add_var( "LM" , "" , "N_LM" , "Number of final evaluation-unit LMs" , VT_INTEGER );
  add_var( "LM" , "" , "N_CLM" , "Number of candidate leg movements" , VT_INTEGER );
  add_var( "LM" , "" , "N_PLM" , "Number of periodic leg movements" , VT_INTEGER );
  add_var( "LM" , "" , "N_PLM_SEQ" , "Number of PLM sequences" , VT_INTEGER );
  add_var( "LM" , "" , "PERIODICITY" , "N_PLM / N_CLM" , VT_REAL );
  add_var( "LM" , "" , "N_IMI" , "Number of measurable consecutive-CLM IMIs" , VT_INTEGER );
  add_var( "LM" , "" , "IMI_MEAN" , "Mean IMI (s)" , VT_REAL );
  add_var( "LM" , "" , "IMI_SD" , "SD of IMIs (s)" , VT_REAL );
  add_var( "LM" , "" , "IMI_MEDIAN" , "Median IMI (s)" , VT_REAL );
  add_var( "LM" , "" , "IMI_MIN" , "Minimum IMI (s)" , VT_REAL );
  add_var( "LM" , "" , "IMI_MAX" , "Maximum IMI (s)" , VT_REAL );
  add_var( "LM" , "" , "N_IMI_PERIODIC" , "Number of IMIs in the periodic range" , VT_INTEGER );
  add_var( "LM" , "" , "LOG_IMI_MEAN" , "Mean log(IMI) over periodic IMIs" , VT_REAL );
  add_var( "LM" , "" , "LOG_IMI_SD" , "SD of log(IMI) over periodic IMIs" , VT_REAL );
  add_var( "LM" , "" , "N_IMI_SHORT" , "Number of IMIs < imi-min" , VT_INTEGER );
  add_var( "LM" , "" , "N_IMI_LONG" , "Number of IMIs > imi-max" , VT_INTEGER );
  add_var( "LM" , "" , "N_LM_L" , "LR mode: final LMs, left" , VT_INTEGER );
  add_var( "LM" , "" , "N_LM_R" , "LR mode: final LMs, right" , VT_INTEGER );
  add_var( "LM" , "" , "N_LM_B" , "LR mode: final LMs, bilateral" , VT_INTEGER );
  add_var( "LM" , "" , "N_CLM_L" , "LR mode: CLMs, left" , VT_INTEGER );
  add_var( "LM" , "" , "N_CLM_R" , "LR mode: CLMs, right" , VT_INTEGER );
  add_var( "LM" , "" , "N_CLM_B" , "LR mode: CLMs, bilateral" , VT_INTEGER );
  add_var( "LM" , "" , "N_PLM_L" , "LR mode: PLMs, left" , VT_INTEGER );
  add_var( "LM" , "" , "N_PLM_R" , "LR mode: PLMs, right" , VT_INTEGER );
  add_var( "LM" , "" , "N_PLM_B" , "LR mode: PLMs, bilateral" , VT_INTEGER );
  add_var( "LM" , "" , "N_COMP_L" , "LR mode: raw left-channel component events" , VT_INTEGER );
  add_var( "LM" , "" , "N_COMP_R" , "LR mode: raw right-channel component events" , VT_INTEGER );
  add_var( "LM" , "" , "PLMI_L" , "LR mode: left PLM index (per sleep hour)" , VT_REAL );
  add_var( "LM" , "" , "PLMI_R" , "LR mode: right PLM index (per sleep hour)" , VT_REAL );
  add_var( "LM" , "" , "PLMI_B" , "LR mode: bilateral PLM index (per sleep hour)" , VT_REAL );
  add_var( "LM" , "" , "PLMI" , "PLM index in sleep (per sleep hour)" , VT_REAL );
  add_var( "LM" , "" , "PLMWI" , "PLM index in wake (per wake hour)" , VT_REAL );
  add_var( "LM" , "" , "PLMI_NREM" , "PLM index in NREM (per NREM hour)" , VT_REAL );
  add_var( "LM" , "" , "PLMI_REM" , "PLM index in REM (per REM hour)" , VT_REAL );

  add_table( "LM" , "SS" , "Stage/state-stratified indices" );
  add_var( "LM" , "SS" , "DUR_HR" , "Hours in this stage/state" , VT_REAL );
  add_var( "LM" , "SS" , "N_LM" , "LM count in this stratum" , VT_INTEGER );
  add_var( "LM" , "SS" , "N_CLM" , "CLM count in this stratum" , VT_INTEGER );
  add_var( "LM" , "SS" , "N_PLM" , "PLM count in this stratum" , VT_INTEGER );
  add_var( "LM" , "SS" , "N_ISOLATED_CLM" , "Isolated (non-PLM) CLM count" , VT_INTEGER );
  add_var( "LM" , "SS" , "N_SHORT_IMI_CLM" , "CLMs preceded by a short (<imi-min) IMI" , VT_INTEGER );
  add_var( "LM" , "SS" , "LM_INDEX" , "LMs per hour" , VT_REAL );
  add_var( "LM" , "SS" , "CLM_INDEX" , "CLMs per hour" , VT_REAL );
  add_var( "LM" , "SS" , "PLM_INDEX" , "PLMs per hour" , VT_REAL );
  add_var( "LM" , "SS" , "ISOLATED_CLM_INDEX" , "Isolated CLMs per hour" , VT_REAL );
  add_var( "LM" , "SS" , "SHORT_IMI_CLM_INDEX" , "Short-IMI CLMs per hour" , VT_REAL );
  add_var( "LM" , "SS" , "PLM_DUR_MEAN" , "Mean PLM duration (s)" , VT_REAL );

  add_table( "LM" , "TYPE,EVENT" , "Verbose event-level output (COMP/LM/SEQ)" );
  add_var( "LM" , "TYPE,EVENT" , "SIDE" , "Event laterality (L/R/B/LEG)" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "START" , "Event start (seconds from EDF start)" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "STOP" , "Event stop (seconds from EDF start)" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "DUR" , "Event duration (s)" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "CLM" , "CLM flag (final-event rows)" , VT_BOOLEAN );
  add_var( "LM" , "TYPE,EVENT" , "PLM" , "PLM flag (final-event rows)" , VT_BOOLEAN );
  add_var( "LM" , "TYPE,EVENT" , "STAGE" , "Sleep stage at onset" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "STATE" , "Sleep state at onset (W/S)" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "SIG" , "Channel label [COMP]" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "DETECTOR" , "Detector used [COMP/LM]" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "GRAMMAR" , "Event grammar (WASM2016) [COMP/LM]" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "MODE" , "Channel mode [LM]" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "BASE" , "Baseline level B(t) at onset [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "SCALE" , "Noise scale S(t) at onset [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "ON_THR" , "Onset threshold at onset [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "OFF_THR" , "Offset threshold at onset [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "PEAK" , "Maximum rectified amplitude [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "PEAK_EXC" , "Maximum excursion above baseline (y - B) [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "PEAK_Z" , "Maximum scaled excursion (y - B)/S [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "MORPH" , "Maximum 0.5 s window-median excursion [COMP]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "QC_BASE_HIGH" , "Baseline flagged as high [COMP/LM]" , VT_BOOLEAN );
  add_var( "LM" , "TYPE,EVENT" , "NCOMP" , "Number of contributing components [LM]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "COMP_IDS" , "IDs of contributing components [LM]" , VT_TEXT );
  add_var( "LM" , "TYPE,EVENT" , "N_L" , "Number of left-leg components [LM] or events [SEQ]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "N_R" , "Number of right-leg components [LM] or events [SEQ]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "N_B" , "Number of bilateral events [SEQ]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "N_LEG" , "Number of single-channel (LEG) events [SEQ]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "SEQ" , "PLM sequence ID (if in a sequence) [LM]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "SEQ_POS" , "Position within the PLM sequence (1-based) [LM]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "SEQ_N" , "Length of the PLM sequence [LM]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "IMI_PREV" , "Inter-movement interval to previous CLM (s) [LM]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "IMI_NEXT" , "Inter-movement interval to next CLM (s) [LM]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "PEAK_EXC_MAX" , "Maximum PEAK_EXC across components [LM]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "PEAK_Z_MAX" , "Maximum PEAK_Z across components [LM]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "N" , "Number of events in the sequence [SEQ]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "IMI_N" , "Number of IMIs in the sequence [SEQ]" , VT_INTEGER );
  add_var( "LM" , "TYPE,EVENT" , "IMI_MEAN" , "Mean IMI within the sequence (s) [SEQ]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "IMI_SD" , "SD of IMIs within the sequence (s) [SEQ]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "IMI_MIN" , "Minimum IMI within the sequence (s) [SEQ]" , VT_REAL );
  add_var( "LM" , "TYPE,EVENT" , "IMI_MAX" , "Maximum IMI within the sequence (s) [SEQ]" , VT_REAL );

  //
  // DESAT
  //

  add_cmd( "physio" , "DESAT" , "Oxygen desaturation (SpO2) event detection" );
  add_url( "DESAT" , "resp/#desat" );
  add_verb( "DESAT" ,
            "DESAT detects oxygen desaturation events from a SpO2 signal, using a "
            "forward-scanning algorithm with a rolling median baseline. The method is "
            "designed to be robust to the noise characteristics typical of overnight "
            "oximetry: heavy integer quantization, ~1 Hz sampling, dropouts, transient "
            "spikes, and slow drift.\n\n"
            "Processing steps:\n"
            "  1. Flag hard-artifact samples (SpO2 outside [low, 100]).\n"
            "  2. Flag spike samples (|delta| > spike threshold between consecutive valid samples).\n"
            "  3. Process each contiguous EDF segment independently.\n"
            "  4. Scan forward maintaining a rolling median baseline from the prior\n"
            "     'baseline' seconds of valid, non-artifact, non-desat samples.\n"
            "  5. A desaturation event starts when SpO2 drops >= 'drop' units below baseline.\n"
            "  6. The event ends when SpO2 recovers to >= baseline - drop * recovery_frac.\n"
            "  7. Events with duration >= 'dur' seconds are recorded.\n\n"
            "Artifact regions are annotated as 'spo2-artifact' (default). "
            "Desaturation events are annotated as 'desat' (default) with metadata fields "
            "nadir, baseline, drop and dur. "
            "Summary statistics are written at the individual level and per-event level." );

  // --- Required ---
  add_param( "DESAT" , "sig" , "SpO2" , "Signal label (required); expected on 0-100 % scale" );

  // --- Artifact thresholds ---
  add_param( "DESAT" , "low"      , "50"  , "Low artifact threshold: SpO2 below this value is flagged as hard artifact (default 50)" );
  add_param( "DESAT" , "spike"    , "10"  , "Spike threshold: |delta| > this value (SpO2 units) between consecutive valid samples flags as artifact (default 10)" );

  // --- Desaturation detection ---
  add_param( "DESAT" , "drop"     , "3"   , "Drop threshold: SpO2 must fall >= this many units below baseline to trigger event (default 3)" );
  add_param( "DESAT" , "dur"      , "10"  , "Minimum event duration in seconds (default 10)" );
  add_param( "DESAT" , "baseline" , "120" , "Baseline window: median computed from prior N seconds of valid signal (default 120)" );
  add_param( "DESAT" , "min-bsln" , "30"  , "Minimum number of valid samples required in baseline window before detection begins (default 30)" );
  add_param( "DESAT" , "recovery" , "0.5" , "Recovery fraction: event ends when SpO2 >= baseline - drop * recovery (default 0.5)" );

  // --- Output options ---
  add_param( "DESAT" , "pct-th"   , "90,88,85,80" , "Comma-separated list of SpO2 thresholds for time-below % metrics (default 90,88,85,80)" );
  add_param( "DESAT" , "annot"    , "desat"        , "Annotation label for desaturation events (default 'desat')" );
  add_param( "DESAT" , "art-annot", "spo2-artifact", "Annotation label for artifact regions (default 'spo2-artifact')" );

  // --- Individual-level output ---
  add_table( "DESAT" , "" , "Individual-level summary" );
  add_var( "DESAT" , "" , "N"         , "Number of desaturation events detected" , VT_INTEGER );
  add_var( "DESAT" , "" , "T_VALID"   , "Total valid (non-artifact) signal duration (seconds)" , VT_REAL );
  add_var( "DESAT" , "" , "T_ART"     , "Total artifact duration (seconds)" , VT_REAL );
  add_var( "DESAT" , "" , "T_DESAT"   , "Total time spent in desaturation events (seconds)" , VT_REAL );
  add_var( "DESAT" , "" , "MEAN_SPO2" , "Mean SpO2 over all valid samples (%)" , VT_REAL );
  add_var( "DESAT" , "" , "NADIR_MEAN", "Mean nadir (minimum SpO2) across all events (%)" , VT_REAL );
  add_var( "DESAT" , "" , "NADIR_MIN" , "Lowest SpO2 nadir across all events (%)" , VT_REAL );
  add_var( "DESAT" , "" , "DROP_MEAN" , "Mean drop magnitude (baseline - nadir) across events (SpO2 units)" , VT_REAL );
  add_var( "DESAT" , "" , "DUR_MEAN"  , "Mean event duration (seconds)" , VT_REAL );
  add_var( "DESAT" , "" , "DUR_TOTAL" , "Total event duration (seconds)" , VT_REAL );
  add_var( "DESAT" , "" , "PCT_LT90"  , "% valid time with SpO2 < 90%" , VT_REAL );
  add_var( "DESAT" , "" , "PCT_LT88"  , "% valid time with SpO2 < 88%" , VT_REAL );
  add_var( "DESAT" , "" , "PCT_LT85"  , "% valid time with SpO2 < 85%" , VT_REAL );
  add_var( "DESAT" , "" , "PCT_LT80"  , "% valid time with SpO2 < 80%" , VT_REAL );

  // --- Event-level output ---
  add_table( "DESAT" , "DESAT" , "Per-event desaturation output" );
  add_var( "DESAT" , "DESAT" , "START"    , "Event start time (seconds from recording start)" , VT_REAL );
  add_var( "DESAT" , "DESAT" , "STOP"     , "Event stop time (seconds from recording start)" , VT_REAL );
  add_var( "DESAT" , "DESAT" , "DUR"      , "Event duration (seconds)" , VT_REAL );
  add_var( "DESAT" , "DESAT" , "NADIR"    , "Minimum SpO2 during event (%)" , VT_REAL );
  add_var( "DESAT" , "DESAT" , "BASELINE" , "Local median baseline SpO2 at event onset (%)" , VT_REAL );
  add_var( "DESAT" , "DESAT" , "DROP"     , "Magnitude of drop (baseline - nadir, SpO2 units)" , VT_REAL );
  add_var( "DESAT" , "DESAT" , "SEG"      , "Segment index (0-based) in which event occurred" , VT_INTEGER );

  // --- Matlab mode (mode=matlab) ---
  add_param( "DESAT" , "mode"      , "matlab" , "Use peak-valley algorithm (Azarbarzin/Billauer) instead of forward-scan; add mode=matlab" );
  add_param( "DESAT" , "neighbor"  , "2"      , "[matlab mode] Expand artifact zones by ±N seconds (default 2)" );
  add_param( "DESAT" , "lp"        , "1"      , "[matlab mode] Butterworth low-pass cutoff Hz applied before artifact detection (default 1 Hz to match Matlab; set lp=0 to disable)" );
  add_param( "DESAT" , "lp-order"  , "2"      , "[matlab mode] LP filter order (default 2)" );
  add_param( "DESAT" , "no-round"  , ""       , "[matlab mode] If present, skip integer rounding after LP filter (rounding is on by default to match Matlab)" );
  add_param( "DESAT" , "mag-thres" , "1.5"    , "[matlab mode] Peak-valley pruning threshold in SpO2 units (default 1.5)" );

  add_table( "DESAT" , "DESATM" , "[matlab mode] Per-event desaturation output" );
  add_var( "DESAT" , "DESATM" , "START",    "Event start time (pre-peak, seconds from recording start)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "STOP",     "Event stop time (post-peak, seconds from recording start)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "DUR",      "Event duration (pre to post, seconds)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "NADIR_T",  "Time of nadir (seconds from recording start)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "NADIR",    "SpO2 at nadir (%)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "PRE",      "SpO2 at pre-event local peak (%)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "POST",     "SpO2 at post-event local peak (%)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "MAG_DOWN", "Drop magnitude: PRE - NADIR (SpO2 units)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "MAG_UP",   "Recovery magnitude: POST - NADIR (SpO2 units)" , VT_REAL );
  add_var( "DESAT" , "DESATM" , "SEG",      "Segment index (0-based)" , VT_INTEGER );
  add_var( "DESAT" , "DESATM" , "SLEEP",    "1 if nadir fell in a sleep epoch (requires staging annotations)" , VT_BOOLEAN );

  add_var( "DESAT" , "" , "N2",            "[matlab mode] Number of events with SpO2 drop >= 2%" , VT_INTEGER );
  add_var( "DESAT" , "" , "N3",            "[matlab mode] Number of events with SpO2 drop >= 3%" , VT_INTEGER );
  add_var( "DESAT" , "" , "N4",            "[matlab mode] Number of events with SpO2 drop >= 4%" , VT_INTEGER );
  add_var( "DESAT" , "" , "ODI2",          "[matlab mode] ODI2: events/hr of valid sleep (or all valid time if no staging)" , VT_REAL );
  add_var( "DESAT" , "" , "ODI3",          "[matlab mode] ODI3: events/hr" , VT_REAL );
  add_var( "DESAT" , "" , "ODI4",          "[matlab mode] ODI4: events/hr" , VT_REAL );
  add_var( "DESAT" , "" , "T_SLEEP_VALID", "[matlab mode] Valid signal duration within sleep epochs (seconds)" , VT_REAL );

  //
  // RESP-LINK
  //

  add_cmd( "physio" , "RESP-LINK" , "Link respiratory events to likely desaturation and arousal responses" );
  add_url( "RESP-LINK" , "resp/#desat-link" );
  add_verb( "RESP-LINK" ,
            "RESP-LINK performs event-centered response analysis rather than standalone desaturation detection. "
            "It starts from respiratory annotations, anchors each event on event end, learns a record-level delayed "
            "SpO2 response template when enough events are available, and then searches for each event's baseline, "
            "nadir and recovery inside fixed hard windows. It also links qualifying arousal annotations back to the "
            "same respiratory event using arousal onset timing. The design keeps the spirit of the Raichel/Azarbarzin "
            "MATLAB approach while remaining simpler and easier to reason about in Luna.\n\n"
            "Processing steps:\n"
            "  1. Resolve respiratory annotation classes from resp= (default apnea,hypopnea).\n"
            "  2. Resolve arousal annotation classes from arousal= (default arousal).\n"
            "  3. Optionally restrict to sleep events if staging annotations are present.\n"
            "  4. Apply a Matlab-style SpO2 preprocessing pass: optional 1 Hz low-pass, integer rounding,\n"
            "     artifact rejection for low/out-of-range values, spikes, and +/- neighbor expansion.\n"
            "  5. Extract wide windows around each event end and, if at least min-template events survive,\n"
            "     build a median event-centered template waveform.\n"
            "  6. Derive template baseline, nadir and recovery times. If the learned template is weak,\n"
            "     fall back to Raichel-style defaults: baseline -7 s, nadir +22 s, recovery +34 s.\n"
            "  7. For each event, search for baseline/nadir/recovery near the learned template times but clipped\n"
            "     to hard windows and trimmed to avoid neighboring events.\n"
            "  8. Link arousals whose onset is >= respiratory-event start and < respiratory-event end + 5 seconds.\n"
            "  9. Write linkage metadata back onto the source respiratory annotations and emit per-event output tables." );

  add_param( "RESP-LINK" , "sig"          , "SpO2"           , "Signal label for oxygen saturation (default SpO2)" );
  add_param( "RESP-LINK" , "resp"         , "apnea,hypopnea" , "Comma-separated respiratory annotation class labels. Matching is exact, case-insensitive, against annotation class names." );
  add_param( "RESP-LINK" , "arousal"      , "arousal"        , "Comma-separated arousal annotation class labels. Matching is exact, case-insensitive, against annotation class names." );
  add_param( "RESP-LINK" , "sleep"        , "yes"            , "If yes and staging is present, restrict both template building and linking to sleep events only (default yes)" );

  add_param( "RESP-LINK" , "low"          , "40"  , "Low artifact threshold for SpO2. This default follows the Raichel artifact rejector." );
  add_param( "RESP-LINK" , "spike"        , "10"  , "Spike threshold: |delta| greater than this between adjacent valid samples flags artifact" );
  add_param( "RESP-LINK" , "neighbor"     , "2"   , "Expand artifact regions by +/- N seconds. This default follows the Raichel artifact rejector." );
  add_param( "RESP-LINK" , "lp"           , "1"   , "Low-pass cutoff Hz applied before artifact detection. This default follows the Raichel artifact rejector." );
  add_param( "RESP-LINK" , "lp-order"     , "2"   , "Low-pass filter order (default 2, as in the Raichel artifact rejector)" );
  add_param( "RESP-LINK" , "no-round"     , ""    , "If present, skip integer rounding after low-pass filtering. Rounding is on by default to follow the Raichel preprocessing." );

  add_param( "RESP-LINK" , "template-pre" , "120" , "Seconds of pre-event-end signal used when building the learned template. This default follows Raichel's makeHBboxes range." );
  add_param( "RESP-LINK" , "template-post", "120" , "Seconds of post-event-end signal used when building the learned template. This default follows Raichel's makeHBboxes range." );
  add_param( "RESP-LINK" , "min-template" , "8"   , "Minimum number of usable events required to learn a template. This default follows the Raichel minimum-event rule." );
  add_param( "RESP-LINK" , "min-post-valid" , "0.70" , "Minimum fraction of valid SpO2 samples required in the post-event nadir-search region for an event to contribute to template learning. In low-sampling-rate mode (<= 2 Hz), the implicit default relaxes to 0.25 unless explicitly set." );
  add_param( "RESP-LINK" , "baseline-pre" , "30"  , "Hard maximum look-back window for baseline search (seconds before event end)" );
  add_param( "RESP-LINK" , "baseline-hw"  , "8"   , "Half-width of the learned baseline search window around the template baseline time (seconds)" );
  add_param( "RESP-LINK" , "nadir-min"    , "5"   , "Earliest allowed nadir time after event end (seconds)" );
  add_param( "RESP-LINK" , "nadir-max"    , "45"  , "Latest allowed nadir time after event end (seconds). The 45 s default follows Raichel's capped search range." );
  add_param( "RESP-LINK" , "nadir-hw"     , "12"  , "Half-width of the learned nadir search window around the template nadir time (seconds)" );
  add_param( "RESP-LINK" , "recovery-max" , "60"  , "Hard maximum recovery time after event end (seconds)" );
  add_param( "RESP-LINK" , "recovery-hw"  , "15"  , "Half-width of the learned recovery search window around the template recovery time (seconds)" );
  add_param( "RESP-LINK" , "recovery"     , "0.75", "Recovery fraction used to mark recovery after nadir: first sample reaching nadir + recovery * (baseline - nadir)" );
  add_param( "RESP-LINK" , "drop"         , "2"   , "Minimum baseline-to-nadir drop required for a link to be accepted (default 2%)" );
  add_param( "RESP-LINK" , "gap-tol"      , "2"   , "Neighbor-event guard tolerance in seconds when trimming search windows. This keeps the spirit of Raichel's overlap protection." );

  add_table( "RESP-LINK" , "" , "Individual-level summary" );
  add_var( "RESP-LINK" , "" , "N_RESP"            , "Number of respiratory events analyzed" , VT_INTEGER );
  add_var( "RESP-LINK" , "" , "N_TEMPLATE"        , "Number of events contributing to the learned template" , VT_INTEGER );
  add_var( "RESP-LINK" , "" , "N_LINKED"          , "Number of respiratory events assigned a linked desaturation" , VT_INTEGER );
  add_var( "RESP-LINK" , "" , "PCT_LINKED"        , "Percentage of analyzed respiratory events with a linked desaturation" , VT_REAL );
  add_var( "RESP-LINK" , "" , "TEMPLATE_LEARNED"  , "1 if a learned template was used; 0 if fallback timings were used" , VT_BOOLEAN );
  add_var( "RESP-LINK" , "" , "TEMPLATE_BASE_T"   , "Template baseline time relative to event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "" , "TEMPLATE_NADIR_T"  , "Template nadir time relative to event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "" , "TEMPLATE_REC_T"    , "Template recovery time relative to event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "" , "TEMPLATE_DROP"     , "Template baseline-to-nadir drop magnitude (%)" , VT_REAL );
  add_var( "RESP-LINK" , "" , "DROP_MEAN"         , "Mean linked desaturation magnitude across linked events (%)" , VT_REAL );
  add_var( "RESP-LINK" , "" , "DELAY_MEAN"        , "Mean event-end to nadir delay across linked events (seconds)" , VT_REAL );
  for ( const std::string r : { "NO_SEG" , "BAD_BASE_WINDOW" , "BAD_NADIR_WINDOW" , "NO_BASELINE" , "NO_NADIR" ,
				"NO_RECOVERY" , "ARTIFACT_BETWEEN" , "DROP_LT_TH" , "NADIR_PRE_END" , "UNLINKED" } )
    add_var( "RESP-LINK" , "" , "REJECT_" + r , "Number of events not linked, reason: " + r , VT_INTEGER );

  add_table( "RESP-LINK" , "TPL" , "Learned event-centered template profile" );
  add_var( "RESP-LINK" , "TPL" , "T"      , "Time relative to respiratory event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "TPL" , "D_SPO2" , "Robust-mean baseline-centered template SpO2 profile (%)" , VT_REAL );
  add_var( "RESP-LINK" , "TPL" , "D_SPO2_S" , "Smoothed robust-mean baseline-centered template SpO2 profile used for landmark detection (%)" , VT_REAL );

  add_table( "RESP-LINK" , "RDL" , "Per-event respiratory/desaturation/arousal linkage output" );
  add_var( "RESP-LINK" , "RDL" , "RESP_START" , "Respiratory event start time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "RESP_STOP"  , "Respiratory event stop time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "RESP_DUR"   , "Respiratory event duration (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "TYPE"       , "Source respiratory annotation label" , VT_TEXT );
  add_var( "RESP-LINK" , "RDL" , "SLEEP"      , "1 if the respiratory event occurred during sleep (or if no staging is available)" , VT_BOOLEAN );
  add_var( "RESP-LINK" , "RDL" , "LINKED"     , "1 if a desaturation was linked to this respiratory event" , VT_BOOLEAN );
  add_var( "RESP-LINK" , "RDL" , "REJECT"     , "Reason a respiratory event was not linked or could not be localized; '.' if linked" , VT_TEXT );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_LINKED" , "1 if a qualifying arousal was linked to this respiratory event" , VT_BOOLEAN );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_REJECT" , "Reason no arousal was linked; '.' if linked" , VT_TEXT );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_TYPE" , "Source arousal annotation label" , VT_TEXT );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_START" , "Linked arousal start time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_STOP" , "Linked arousal stop time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_DUR" , "Linked arousal duration (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_ONSET_FROM_START" , "Linked arousal onset relative to respiratory event start (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "AROUSAL_ONSET_FROM_STOP" , "Linked arousal onset relative to respiratory event stop (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "BASE_CENTER_T" , "Target baseline-center time relative to respiratory event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "NADIR_CENTER_T" , "Target nadir-center time relative to respiratory event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "REC_CENTER_T" , "Target recovery-center time relative to respiratory event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "PREV_REL_STOP" , "Previous respiratory event stop time relative to current respiratory event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "NEXT_REL_START" , "Next respiratory event start time relative to current respiratory event end (seconds)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "BASE_A"     , "Baseline-search window start time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "BASE_B"     , "Baseline-search window stop time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "NAD_A"      , "Nadir-search window start time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "NAD_B"      , "Nadir-search window stop time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "BASE_T"     , "Linked baseline time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "BASELINE"   , "Linked baseline SpO2 (%)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "NADIR_T"    , "Linked nadir time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "NADIR"      , "Linked nadir SpO2 (%)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "REC_T"      , "Linked recovery time (seconds from recording start)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "RECOVERY"   , "Linked recovery SpO2 (%)" , VT_REAL );
  add_var( "RESP-LINK" , "RDL" , "DROP"       , "Linked desaturation magnitude: baseline - nadir (%)" , VT_REAL );

  //
  // RESPBREATH
  //

  add_cmd( "physio" , "RESPBREATH" , "Respiratory breath segmentation for timing / phase-locking analyses" );
  add_url( "RESPBREATH" , "resp/#respbreath" );
  add_verb( "RESPBREATH" ,
            "RESPBREATH detects individual breaths from one or more respiratory PSG channels "
            "(nasal cannula, thermistor, effort belt) and emits breath-level timing annotations "
            "plus summary statistics. The primary goal is robust breath timing for downstream "
            "phase-locking / coupling analyses with EEG or other signals.\n\n"
            "Processing:\n"
            "  1. Each contiguous EDF segment is processed independently (no bridging across gaps).\n"
            "  2. Each channel is bandpass-filtered (Butterworth IIR) and lightly smoothed.\n"
            "  3. Signal polarity is auto-detected or user-specified so inspiration is upward.\n"
            "  4. Alternating local extrema (troughs and peaks) are detected and filtered by\n"
            "     prominence and physiologic timing constraints.\n"
            "  5. Each accepted trough-peak-trough triplet defines one breath.\n"
            "  6. Regions with no reliable timing are annotated as RESP_ART.\n"
            "  7. With multiple channels, results are fused: the best-quality channel is primary\n"
            "     and secondary channels boost confidence or rescue timing where the primary fails." );

  // --- Required ---
  add_param( "RESPBREATH" , "add" , "r_" , "Add per-sensor RR, AMP and OK on the shared HRV/PSD grid (continuous EDF, bidirectional filter, fusion off by default)" );
  add_param( "RESPBREATH" , "add-inc" , "1" , "Sample spacing in seconds (0.01 to 1, must divide record duration)" );
  add_param( "RESPBREATH" , "add-flow" , "FLOW" , "Flow-like inputs for breath VENT and centered 8-second ENV with ENV_OK" );
  add_param( "RESPBREATH" , "add-pressure" , "NASAL" , "Zero-referenced raw nasal pressure: signed square root before flow processing" );
  add_param( "RESPBREATH" , "add-belts" , "THOR,ABD" , "One or two effort belts for DUTY and XRATE; two also give SYNC and SYNC_OK. Expansion must be positive" );
  add_param( "RESPBREATH" , "add-invert" , "ABD" , "Invert listed inputs before processing in add mode" );
  add_param( "RESPBREATH" , "add-norm" , "T" , "Divide AMP, XRATE, VENT and ENV by each track's supported recording median" );
  add_param( "RESPBREATH" , "sig" , "NASAL,THOR" , "Comma-separated list of respiratory channel labels" );

  // --- Preprocessing ---
  add_param( "RESPBREATH" , "hp"     , "0.03" , "High-pass cutoff for bandpass filter (Hz)" );
  add_param( "RESPBREATH" , "lp"     , "1.5"  , "Low-pass cutoff for bandpass filter (Hz)" );
  add_param( "RESPBREATH" , "smooth" , "0.20" , "Box-car smoothing half-window (seconds) applied after filtering" );
  add_param( "RESPBREATH" , "flip"   , "auto" , "Polarity: auto (inferred), yes (invert), no (keep as-is)" );

  // --- Timing constraints ---
  add_param( "RESPBREATH" , "min-half-cycle" , "0.40" , "Minimum inspiratory or expiratory half-cycle duration (s)" );
  add_param( "RESPBREATH" , "max-half-cycle" , "6.00" , "Maximum inspiratory or expiratory half-cycle duration (s)" );
  add_param( "RESPBREATH" , "min-cycle"      , "0.80" , "Minimum total breath cycle duration (s)" );
  add_param( "RESPBREATH" , "max-cycle"      , "12.0" , "Maximum total breath cycle duration (s)" );

  // --- Quality thresholds ---
  add_param( "RESPBREATH" , "prom-z"  , "1.0"  , "Minimum extremum prominence (signal / local MAD)" );
  add_param( "RESPBREATH" , "amp-rel" , "0.15" , "Minimum breath amplitude relative to recent-good-breath median" );
  add_param( "RESPBREATH" , "conf"    , "0.40" , "Confidence threshold below which a breath is flagged low-confidence" );

  // --- Artifact handling ---
  add_param( "RESPBREATH" , "recover"   , "2.0" , "Artifact recovery window (s): breaths within this distance of artifact are flagged" );
  add_param( "RESPBREATH" , "merge-art" , "1.0" , "Gap (s) between artifact intervals to merge into one" );
  add_param( "RESPBREATH" , "min-art"   , "2.0" , "Minimum duration (s) for an artifact interval to be annotated" );
  add_param( "RESPBREATH" , "min-seg"   , "5.0" , "Minimum segment duration (s) required to attempt breath detection" );

  // --- Multi-channel fusion ---
  add_param( "RESPBREATH" , "primary"     , "first" , "Primary channel: 'first', 'auto' (best quality), or a channel label" );
  add_param( "RESPBREATH" , "fuse"        , "yes"   , "Fuse event output across channels (yes/no, default no with add, yes otherwise)" );
  add_param( "RESPBREATH" , "fuse-window" , "0.75"  , "Time window (s) for matching breath peaks across channels during fusion" );

  // --- Optional features ---
  add_param( "RESPBREATH" , "use-hilbert" , "no"  , "Use Hilbert envelope for amplitude/noise estimation (yes/no; currently placeholder)" );
  add_param( "RESPBREATH" , "verbose"     , "no"  , "Verbose logging (yes/no)" );

  // --- Annotation labels ---
  add_param( "RESPBREATH" , "annot-breath" , "BREATH"   , "Annotation label for breath intervals" );
  add_param( "RESPBREATH" , "annot-insp"   , "INSP"     , "Annotation label for inspiratory sub-intervals (omit to suppress)" );
  add_param( "RESPBREATH" , "annot-exp"    , "EXP"      , "Annotation label for expiratory sub-intervals (omit to suppress)" );
  add_param( "RESPBREATH" , "annot-art"    , "RESP_ART" , "Annotation label for artifact/unusable intervals" );

  // --- Individual-level output ---
  add_table( "RESPBREATH" , "" , "Individual-level summary (all segments combined)" );
  add_var( "RESPBREATH" , "" , "N_BREATH"    , "Total number of detected breaths" , VT_INTEGER );
  add_var( "RESPBREATH" , "" , "BREATH_RATE" , "Breaths per minute (over total valid recording time)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "MEAN_TTOT"   , "Mean total cycle duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "MEDIAN_TTOT" , "Median total cycle duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "SD_TTOT"     , "SD of total cycle duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "CV_TTOT"     , "CV of total cycle duration (SD/mean)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "MEDIAN_TINSP", "Median inspiratory duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "MEDIAN_TEXP" , "Median expiratory duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "IE_RATIO"    , "Median I:E ratio (TINSP / TEXP)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "MEDIAN_AMP"  , "Median breath amplitude (symmetric: peak - mean adjacent troughs)" , VT_REAL );
  add_var( "RESPBREATH" , "" , "LOWCONF_PCT" , "Percentage of breaths flagged as low confidence" , VT_REAL );
  add_var( "RESPBREATH" , "" , "ARTIFACT_PCT", "Percentage of recording time covered by RESP_ART" , VT_REAL );
  add_var( "RESPBREATH" , "" , "FUSED_PCT"   , "Percentage of breaths supported by multiple channels" , VT_REAL );

  // --- Per-breath output ---
  add_table( "RESPBREATH" , "CH,N" , "Per-breath event table (source channel x breath number)" );
  add_var( "RESPBREATH" , "CH,N" , "START"    , "Breath start (preceding trough) in seconds from recording start" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "PEAK"     , "Inspiratory peak time (seconds from recording start)" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "END"      , "Breath end (following trough) in seconds from recording start" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "TINSP"    , "Inspiratory duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "TEXP"     , "Expiratory duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "TTOT"     , "Total cycle duration (s)" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "AMP_INSP" , "Inspiratory amplitude (peak - preceding trough)" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "AMP_EXP"  , "Expiratory amplitude (peak - following trough)" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "AMP_SYM"  , "Symmetric amplitude (peak - mean adjacent troughs)" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "CONF"     , "Confidence score [0,1]" , VT_REAL );
  add_var( "RESPBREATH" , "CH,N" , "LOW_CONF" , "Low confidence flag (1=yes)" , VT_BOOLEAN );
  add_var( "RESPBREATH" , "CH,N" , "FUSED"    , "Multi-channel fusion flag (1=yes)" , VT_BOOLEAN );
  add_var( "RESPBREATH" , "CH,N" , "N_SUPPORT", "Number of channels supporting this breath" , VT_INTEGER );


  // --- Per-channel summary ---
  add_table( "RESPBREATH" , "CH" , "Per-channel summary (multi-channel only)" );
  add_var( "RESPBREATH" , "CH" , "PRIMARY_USED_PCT" , "% of total breaths sourced primarily from this channel" , VT_REAL );

  //
  // OTSU
  //

  add_cmd( "helpers" , "OTSU" , "Calculate thresholds based on Otsu's method (internal channel)" );
  add_verb( "OTSU" ,
            "OTSU estimates one or more binary thresholds directly from one or "
            "more EDF channels using Otsu's method. For each signal, it evaluates "
            "candidate cut-points over the observed data range and reports the "
            "threshold that maximizes the between-class variance.\n\n"
            "This is the in-EDF version of the helper: it operates on channel data "
            "from the current record and reports both the empirical threshold and "
            "the full threshold scan if requested through the standard output "
            "tables." );
  add_param( "OTSU" , "sig" , "C3,C4" , "Signals on which to estimate Otsu thresholds" );
  add_param( "OTSU" , "k" , "100" , "Number of candidate threshold bins" );
  add_param( "OTSU" , "verbose" , "" , "Verbose flag accepted by the implementation" );

  add_table( "OTSU" , "CH" , "Otsu threshold summary by channel" );
  add_var( "OTSU" , "CH" , "EMPTH" , "Estimated Otsu threshold" , VT_REAL );
  add_var( "OTSU" , "CH" , "EMPF" , "Empirical percentile at the estimated threshold" , VT_REAL );

  add_table( "OTSU" , "CH,TH" , "Threshold scan across candidate cut-points" );
  add_var( "OTSU" , "CH,TH" , "SIGMAB" , "Between-class variance at that threshold" , VT_REAL );
  add_var( "OTSU" , "CH,TH" , "F" , "Empirical percentile at that threshold" , VT_REAL );

  //
  // --otsu
  //

  add_cmd( "helpers" , "--otsu" , "Calculate thresholds based on Otsu's method (external data)" );
  add_verb( "--otsu" ,
            "--otsu is the command-line form of Otsu thresholding. It reads a "
            "numeric vector from external input, evaluates candidate thresholds, "
            "and reports the cut-point maximizing between-class variance.\n\n"
            "Unlike OTSU, this helper does not operate on EDF channels. It is a "
            "general-purpose threshold finder for externally supplied values." );
  add_param( "--otsu" , "slist" , "slist=s.lst" , "Specficy the sample list" );
  add_param( "--otsu" , "k" , "100" , "Number of candidate threshold bins" );

  add_table( "--otsu" , "TH" , "Threshold scan across candidate cut-points" );
  add_var( "--otsu" , "TH" , "SIGMAB" , "Between-class variance at that threshold" , VT_REAL );
  add_var( "--otsu" , "TH" , "F" , "Empirical percentile at that threshold" , VT_REAL );

  /////////////////////////////////////////////////////////////////////////////////
  //
  // EXPERIMENTAL
  //
  /////////////////////////////////////////////////////////////////////////////////

//   add_cmd( "exp" , "ICA" , "Implementation of fastICA" );
//   add_url( "ICA" , "exp/#mi" );
  
//   add_param( "ICA" , "tag" , "comp" , "Add tag 'comp' to new channels, defaults to 'ICA'" );

//   add_param( "ICA" , "file" , "path/to/
//   std::string component_tag = param.has( "tag" ) ? param.value( "tag" ) : "ICA";

//   bool write_S_matrix = param.has( "file" );

//   std::string S_matrix_fileroot = write_S_matrix ? param.value( "file" ) : "xxx";

//   bool original_signals = param.has( "original-signals" );

//   bool do_not_add_channels = param.has( "no-new-channels" );

//   int compc = param.has( "compc" ) ? param.requires_int( "compc" ) : ns ;

  //
  // POL
  //

  add_cmd( "artifact" , "POL" , "Signal polarity diagnostics" , true );
  add_verb( "POL" ,
            "POL evaluates whether an EEG-like signal appears to have the expected "
            "polarity by comparing upward and downward half-waves after slow-band "
            "filtering. It is a diagnostic command intended to flag channels whose "
            "sign may be inverted or whose slow-wave morphology is atypical.\n\n"
            "The default method extracts thresholded half-wave segments from a "
            "band-passed signal and compares Hjorth-style and spectral summaries "
            "between the two polarities. Several variants change how half-waves "
            "are defined: zc2zc controls whether full zero-crossing-to-zero-"
            "crossing segments are used, mirror/double alter the alignment of "
            "upward and downward segments, raw bypasses the band-passed waveform "
            "for some summaries, d-mode switches to delta-oriented up/down "
            "analysis, and ht invokes the Hilbert-based polarity check." );

  add_param( "POL" , "sig" , "C3,C4" , "Signals to analyze" );
  add_param( "POL" , "th" , "1.0" , "SD threshold for selecting candidate half-waves" );
  add_param( "POL" , "not-zc2zc" , "" , "Do not force extraction to span zero crossing to zero crossing" );
  add_param( "POL" , "flim" , "5.0" , "Upper frequency limit for PSD-based summaries" );
  add_param( "POL" , "f-lwr" , "0.5" , "Lower band-pass frequency" );
  add_param( "POL" , "f-upr" , "4.0" , "Upper band-pass frequency" );
  add_param( "POL" , "not-mirror" , "" , "Do not mirror opposite-polarity segments before comparison" );
  add_param( "POL" , "double" , "" , "Use doubled upward segments instead of mirrored segments" );
  add_param( "POL" , "raw" , "" , "Use the raw signal rather than the band-passed signal for selected summaries" );
  add_param( "POL" , "d-mode" , "" , "Use delta up/down mode rather than positive/negative polarity mode" );
  add_param( "POL" , "ht" , "" , "Use the Hilbert-transform-based polarity check" );

  add_table( "POL" , "CH" , "Channel-level polarity summary" );
  add_var( "POL" , "CH" , "UP_TIME" , "Mean duration of upward half-waves" , VT_REAL );
  add_var( "POL" , "CH" , "DOWN_TIME" , "Mean duration of downward half-waves" , VT_REAL );
  add_var( "POL" , "CH" , "MN" , "Mean signal level summary" , VT_REAL );
  add_var( "POL" , "CH" , "MD" , "Median signal level summary" , VT_REAL );
  add_var( "POL" , "CH" , "T_DIFF" , "t-statistic comparing upward versus downward signal level" , VT_REAL );
  add_var( "POL" , "CH" , "T_H1" , "t-statistic comparing Hjorth activity" , VT_REAL );
  add_var( "POL" , "CH" , "FLIP" , "Simple polarity call: 1=likely flipped, 0=unsure, -1=likely not flipped, based on agreement between T_DIFF and T_H1" , VT_INTEGER );
  add_var( "POL" , "CH" , "T_H2" , "t-statistic comparing Hjorth mobility" , VT_REAL );
  add_var( "POL" , "CH" , "T_H3" , "t-statistic comparing Hjorth complexity" , VT_REAL );
  add_var( "POL" , "CH" , "UP_H1" , "Mean upward Hjorth activity [d-mode]" , VT_REAL );
  add_var( "POL" , "CH" , "UP_H2" , "Mean upward Hjorth mobility [d-mode]" , VT_REAL );
  add_var( "POL" , "CH" , "UP_H3" , "Mean upward Hjorth complexity [d-mode]" , VT_REAL );
  add_var( "POL" , "CH" , "DOWN_H1" , "Mean downward Hjorth activity [d-mode]" , VT_REAL );
  add_var( "POL" , "CH" , "DOWN_H2" , "Mean downward Hjorth mobility [d-mode]" , VT_REAL );
  add_var( "POL" , "CH" , "DOWN_H3" , "Mean downward Hjorth complexity [d-mode]" , VT_REAL );
  add_var( "POL" , "CH" , "N_H" , "Number of half-wave comparisons used for time-domain summaries" , VT_INTEGER );
  add_var( "POL" , "CH" , "N_FFT" , "Number of half-wave comparisons used for spectral summaries" , VT_INTEGER );

  add_table( "POL" , "CH,F" , "Frequency-specific polarity summary" );
  add_var( "POL" , "CH,F" , "T_PSD" , "t-statistic comparing absolute PSD [if emitted]" , VT_REAL );
  add_var( "POL" , "CH,F" , "T_RELPSD" , "t-statistic comparing relative PSD" , VT_REAL );
  add_var( "POL" , "CH,F" , "UP_PSD" , "Mean upward PSD [d-mode]" , VT_REAL );
  add_var( "POL" , "CH,F" , "DOWN_PSD" , "Mean downward PSD [d-mode]" , VT_REAL );
  add_var( "POL" , "CH,F" , "UP_RELPSD" , "Mean upward relative PSD [d-mode]" , VT_REAL );
  add_var( "POL" , "CH,F" , "DOWN_RELPSD" , "Mean downward relative PSD [d-mode]" , VT_REAL );

  // A.txt
  // 

  // K : cols x compc                                                                                                                                       
  // A : compc x compc                                                                                                                                      
  // W : compc x compc                                                                                                                                      

  // S : as original data                                                                                                                                   


  // ICA   Independent component analysis
  // EMD   Empirical mode decomposition
  // ED    Diagnostic for electrical bridging
  // POL   Polarity check heuristic for sleep EEG
  // FIP   Frequency-interval plots

  // TSLIB Build library for SSS
  // SSS   Simple sleep stager
  // SLICE Short-time FFT for specified intervals


  // -----------------------------------------------------------------------
  // GED: Generalized Eigendecomposition
  // -----------------------------------------------------------------------

  add_cmd( "multi" , "GED" ,
           "Generalized eigendecomposition" );
  
  add_verb( "GED" ,
            "GED (Generalized Eigendecomposition) finds the multichannel spatial filter w "
            "that maximizes wT*S*w / wT*R*w, where S is a 'signal' covariance matrix "
            "(e.g. annotation-locked or narrowband) and R is a reference covariance "
            "(e.g. broadband or whole-recording). The resulting components isolate "
            "oscillatory sources, discriminate experimental conditions, or project "
            "individuals into a pre-computed group space.\n\n"
            "Two within-individual modes:\n"
            "  Mode 1 (filter-based): input=nb or input=env, no a1= — builds S from "
            "  a spectrally-transformed version of the data and R from the broadband signal.\n"
            "  Mode 2 (annotation-locked): a1= required — S from timepoints around "
            "  annotation events, R from whole trace or a second annotation.\n\n"
            "Group mode: use save-cov= to accumulate per-individual S/R matrices across "
            "a cohort, then luna --ged-group to average and solve, then load= to project "
            "each individual through the group solution." );


  // Core params
  add_param( "GED" , "sig"       , "C3,C4,F3,F4" , "Channels to include (all must share same SR)" );
  add_param( "GED" , "a1"        , "spindles"     , "Annotation label for S-matrix time-lock (mode 2)" );
  add_param( "GED" , "w1"        , "0.5"          , "Half-window (s) around each a1 event" );
  add_param( "GED" , "x1"        , ""             , "Flag: exclude (rather than include) a1 windows" );
  add_param( "GED" , "a2"        , "NREM2"        , "Annotation for R-matrix (absent = whole trace)" );
  add_param( "GED" , "w2"        , "0"            , "Half-window (s) around each a2 event" );
  add_param( "GED" , "x2"        , ""             , "Flag: exclude a2 windows" );

  // Input transform
  add_param( "GED" , "input"     , "raw"          , "Input transform: raw (default), nb (narrowband), env (amplitude envelope)" );
  add_param( "GED" , "nb-f"      , "13.5"         , "Narrowband center frequency (Hz); also accepts f1=" );
  add_param( "GED" , "nb-fwhm"   , "2"            , "Narrowband Gaussian FWHM (Hz); also accepts fwhm1=" );
  add_param( "GED" , "env-lwr"   , "12"           , "Envelope bandpass lower frequency (Hz)" );
  add_param( "GED" , "env-upr"   , "15"           , "Envelope bandpass upper frequency (Hz)" );
  add_param( "GED" , "env-ripple", "0.02"         , "Kaiser ripple for envelope bandpass FIR" );
  add_param( "GED" , "env-tw"    , "1.0"          , "Transition width (Hz) for envelope bandpass FIR" );
  add_param( "GED" , "z"         , ""             , "Flag: z-score each channel before covariance" );
  add_param( "GED" , "reg"       , "0.01"         , "Tikhonov regularization alpha for R (0 = none)" );

  // Output control
  add_param( "GED" , "nc"        , "3"            , "Number of components to output (-1 = all)" );
  add_param( "GED" , "ts"        , "GED_COMP"     , "Add top component time series as new EDF channel" );
  add_param( "GED" , "ts-comp"   , "1"            , "Which component (1-based) to use for ts=" );
  add_param( "GED" , "stages"    , ""             , "Flag: also run stage-stratified GED (requires prior STAGE command)" );
  add_param( "GED" , "clocs"     , "locs.txt"     , "Channel locations file (label ap lat) for spatial indices" );

  // Epoch power
  add_param( "GED" , "win"       , "30"           , "Epoch window (s) for temporal instability; uses existing epochs if 0" );

  // Group workflow
  add_param( "GED" , "save-cov"  , "group.bin"    , "Append per-individual S/R covariance matrices to this binary file" );
  add_param( "GED" , "load"      , "group.ged"    , "Load pre-computed group solution and project this individual" );

  // --ged-group standalone command
  add_cmd( "multi" , "--ged-group" ,
           "Reads per-individual covariance matrices written by GED save-cov=, "
           "computes group-average S and R, runs GED, and writes a group solution file." );
  add_param( "--ged-group" , "dat"        , "group.bin" , "Binary accumulation file (from GED save-cov=)" );
  add_param( "--ged-group" , "sol"        , "group.ged" , "Output group solution file" );
  add_param( "--ged-group" , "trace-norm" , ""          , "Flag: trace-normalize each individual's covariance before averaging" );
  add_param( "--ged-group" , "reg"        , "0.01"      , "Tikhonov regularization alpha for group R" );
  add_param( "--ged-group" , "nc"         , "-1"        , "Number of components to save (-1 = all)" );
  add_param( "--ged-group" , "min-n"      , "5"         , "Minimum number of individuals required" );

  // Output variables — whole-recording scalars
  add_table( "GED" , "" , "Whole-recording GED summaries" );
  add_var( "GED" , "" , "N_S"       , "Timepoints used to build S covariance matrix" , VT_INTEGER );
  add_var( "GED" , "" , "N_R"       , "Timepoints used to build R covariance matrix" , VT_INTEGER );
  add_var( "GED" , "" , "EPOW_MEAN" , "Mean epoch-level discriminant power (temporal mean)" , VT_REAL );
  add_var( "GED" , "" , "EPOW_SD"   , "SD of epoch-level discriminant power (temporal instability index)" , VT_REAL );
  add_var( "GED" , "" , "EPOW_CV"   , "Coefficient of variation of epoch-level power" , VT_REAL );

  // Per-component outputs
  add_table( "GED" , "COMP" , "Per-component GED outputs" );
  add_var( "GED" , "COMP" , "LAMBDA"       , "Eigenvalue (S/R power ratio) for this component" , VT_REAL );
  add_var( "GED" , "COMP" , "LAMBDA_R"     , "Eigenvalue ratio: lambda / sum(lambda)" , VT_REAL );
  add_var( "GED" , "COMP" , "LAMBDA_RANK"  , "Rank of component (1 = largest eigenvalue)" , VT_INTEGER );
  add_var( "GED" , "COMP" , "FOC"          , "Spatial focality index (0=diffuse, 1=point-source)" , VT_REAL );
  add_var( "GED" , "COMP" , "AP"           , "Anterior-posterior spatial index (requires clocs=)" , VT_REAL );
  add_var( "GED" , "COMP" , "LAT"          , "Lateralization index (requires clocs=)" , VT_REAL );

  // Group projection outputs
  add_var( "GED" , "COMP" , "POWER"        , "Individual power along group discriminant axis (wT*Ci*w)" , VT_REAL );
  add_var( "GED" , "COMP" , "POWER_R"      , "Individual power normalized by group eigenvalue" , VT_REAL );

  // Per-component × channel
  add_table( "GED" , "COMP,CH" , "Per-component per-channel spatial outputs" );
  add_var( "GED" , "COMP,CH" , "W"   , "Eigenvector (spatial filter) weight for this channel" , VT_REAL );
  add_var( "GED" , "COMP,CH" , "MAP" , "Forward model (topographic map) coefficient, sign-corrected" , VT_REAL );

  // Stage-stratified outputs
  add_table( "GED" , "COMP,SS" , "Stage-stratified per-component outputs (requires stages flag)" );
  add_var( "GED" , "COMP,SS" , "LAMBDA"      , "Stage-specific eigenvalue" , VT_REAL );
  add_var( "GED" , "COMP,SS" , "LAMBDA_R"    , "Stage-specific eigenvalue ratio" , VT_REAL );
  add_var( "GED" , "COMP,SS" , "N_S"         , "S timepoints within this stage" , VT_INTEGER );
  add_var( "GED" , "COMP,SS" , "N_R"         , "R timepoints within this stage" , VT_INTEGER );

  // Epoch-level outputs
  add_table( "GED" , "E" , "Epoch-level discriminant power" );
  add_var( "GED" , "E" , "EPOW"    , "Discriminant power of top component in this epoch (wT*C_epoch*w)" , VT_REAL );
  add_var( "GED" , "E" , "EPOW_SS" , "Sleep stage label for this epoch (if stages flag set)" , VT_TEXT );

}



tfac_t::tfac_t( const strata_t & s )
{
  if ( s.levels.size() == 0 ) return;
  
  std::map<factor_t,level_t>::const_iterator ff = s.levels.begin();
  while ( ff != s.levels.end() )
    {
      if ( ff->first.factor_name[0] != '_' && ! globals::cmddefs().is_tag( ff->first.factor_name ) )
   fac.insert( ff->first.factor_name );
      ++ff;
    }
}


tfac_t::tfac_t( const std::string & s , const std::string & delim ) { 
  std::vector<std::string> tok = Helper::parse( s , delim );
  for (int i=0;i<tok.size();i++) 
    {
      if ( tok[i][0] != '_' && ! globals::cmddefs().is_tag( tok[i] ) )
   fac.insert( tok[i] );
    } 
}

std::string tfac_t::as_string( const std::string & delim ) const { 
  if ( fac.size() == 0 ) return "{baseline}";
  std::stringstream ss;
  std::set<std::string>::const_iterator ii = fac.begin();
  while ( ii != fac.end() ) {
    if ( ii != fac.begin() )
      ss << delim;
    ss << *ii;
    ++ii;
  }
  return ss.str();
}


bool tfac_t::operator< ( const tfac_t & rhs ) const { 
  if ( fac.size() < rhs.fac.size() ) return true;
  if ( fac.size() > rhs.fac.size() ) return false;
  std::set<std::string>::const_iterator ii = fac.begin();
  std::set<std::string>::const_iterator jj = rhs.fac.begin();
  while ( ii != fac.end() ) {
    if ( *ii < *jj ) return true;
    if ( *ii > *jj ) return false;      
    ++ii;
    ++jj;
  }
  return false;
} 


bool tfac_t::operator== ( const tfac_t & rhs ) const { 
  if ( fac.size() != rhs.fac.size() ) return false;
  std::set<std::string>::const_iterator ii = fac.begin();
  std::set<std::string>::const_iterator jj = rhs.fac.begin();
  while ( ii != fac.end() ) {
    if ( *ii != *jj ) return false;
    ++ii;
    ++jj;
  }
  return true;
} 


//
// Help display commands
//

std::string cmddefs_t::help_domains( ) const
{
  std::stringstream ss;
  std::map<std::string,std::string>::const_iterator ii = domain_desc.begin();
  while ( ii != domain_desc.end() ) { 
    ss << std::left << std::setw( 10 ) << ii->first << " " 
       << std::setw( 28 ) << domain_label.find( ii->first )->second << "\n";
    //<< ii->second << "\n";
    ++ii;
  }
  return ss.str();
}

std::string cmddefs_t::help_domain( const std::string & d ) const
{
  std::map<std::string,std::string>::const_iterator ii = domain_desc.find( d );
  if ( ii != domain_desc.end() ) return ii->second;
  return "";
}

bool cmddefs_t::check( const std::string & cmd ) const
{
  return cmds.find( cmd ) != cmds.end() ;
}

bool cmddefs_t::check( const std::string & cmd , const std::set<std::string> & k , std::set<std::string> * unknown ) const
{

  if ( k.size() == 0 ) return true;
  
  if ( cmds.find( cmd ) == cmds.end() ) return false;

  if ( pdesc.find( cmd ) == pdesc.end() ) 
    {
      *unknown = k;
      return false;
    }

  bool okay = true;

  const std::map<std::string,std::string> & p = pdesc.find( cmd )->second ;


  // check if command allows wild-cards, i.e. TAG 
  // this is specified by having "" as a registered parameter. 
  // in this case, we let anything go
  
  if ( p.find( "" ) != p.end() ) return true;
  
  // otherwise, explicitly check, one-by-one
  
  std::set<std::string>::const_iterator kk = k.begin();
  
  while ( kk != k.end() )
    {
      if ( p.find( *kk ) == p.end() ) 
   {
     unknown->insert( *kk );
     okay = false; 
   }
      ++kk;
    }
  
  return okay;
}


// all commands
std::string cmddefs_t::help_commands() const
{
  std::stringstream ss;
  std::map<std::string,std::set<std::string> >::const_iterator ii = dcmds.begin();
  while ( ii != dcmds.end() ) { 
    const std::set<std::string> & dc = ii->second;
    std::set<std::string>::const_iterator jj = dc.begin();
    while ( jj != dc.end() ) {      
      ss << help( *jj , true , false ) ;
      ++jj;
    }
    ss << "\n";
    ++ii;
  }
  return ss.str();  
}

// all commands in a domain
std::string cmddefs_t::help_commands( const std::string & d , const bool primary ) const 
{
  std::stringstream ss;
  std::map<std::string,std::set<std::string> >::const_iterator ii = dcmds.find( d );
  if ( ii == dcmds.end() ) return "";
  const std::set<std::string> & c = ii->second;
  std::set<std::string>::const_iterator jj = c.begin();
  while ( jj != c.end() ) {
    if ( ( ! primary ) || is_primary_cmd( *jj ) ) 
      ss << help( *jj , false , false ) ;
    ++jj;
  }
  return ss.str();    
}
  
// verbose describe commands [cmd] 

std::string cmddefs_t::help( const std::string & cmd , bool show_domain_label , bool verbose , bool primary ) const
{
  if ( cmds.find( cmd ) == cmds.end() ) return "";
  
  std::stringstream ss;
  if ( ! verbose )
    {
      std::stringstream lbl;
      if ( show_domain_label )
        lbl << std::left << std::setw( 18 ) << domain_label.find( cdomain.find( cmd )->second )->second << " " ;
      lbl << std::left << std::setw( 12 ) << cmd;
      const std::string label = lbl.str();
      ss << help_row( label , (int)label.size() + 1 , cmds.find( cmd )->second );
    }
  else
    {
      ss << "\n";
      ss << cmd << " : " << cmds.find( cmd )->second 
	 << " (" << domain_label.find( cdomain.find( cmd )->second )->second  << ")\n"; 
      
      if ( curl.find( cmd ) != curl.end() ) 
	ss << std::string( cmd.size() , ' ' ) << " : " << url_root << curl.find( cmd )->second << "\n";

      if ( cverb.find( cmd ) != cverb.end() )
	ss << "\n" << wrap_text( cverb.find( cmd )->second , verbose_help_wrap ) << "\n";
      
      //
      // params
      //

      ss << "\nParameters:"
	 << "\n===========\n\n";

      std::map<std::string,std::map<std::string,std::string> >::const_iterator ii = pdesc.find( cmd );
      if ( ii == pdesc.end() ) ss << "   none\n";
      else
	{
	  std::map<std::string,std::string>::const_iterator jj = ii->second.begin();
	  while ( jj != ii->second.end() ) {
	    
	    if ( primary && ! is_primary_par( cmd , jj->first ) )
	      {
		++jj;
		continue;
	      }
	    
	    std::stringstream lbl;
	    lbl << "  " << std::left << std::setw( 24 ) << jj->first;
	    const std::string label = lbl.str();

	    std::string desc = jj->second;

	    // requirements?
	    std::string req = preq.find( cmd )->second.find( jj->first )->second ;
	    if ( req != "" )
	      desc += " [req. " + req + "]";

	    // example (if any)
	    std::string ex = px.find( cmd )->second.find( jj->first )->second ;
	    if ( ex != "" )
	      desc += "  e.g. " + jj->first + "=" + ex;

	    ss << help_row( label , (int)label.size() + 1 , desc ) << "\n";

	    ++jj;
	  }
	  ++ii;
	}


      //
      // outputs
      //

      ss << "\nOutputs:"
	 << "\n========\n\n";
      
      if ( otables.find( cmd ) == otables.end() )
	ss << "   none\n";
      else
	{
	  const std::map<tfac_t,std::string> & tab = otables.find( cmd )->second;
	  std::map<tfac_t,std::string>::const_iterator ii = tab.begin();
	  while ( ii != tab.end() )
	    {
	      const tfac_t & tfac = ii->first;

	      // skip if not primary?
	      if ( primary && ! is_primary_tbl( cmd , tfac ) )
		{
		  ++ii;
		  continue;
		}
	      
	      {
		const std::string label = "   " + tfac.as_string( " x " ) + " : ";
		ss << help_row( label , (int)label.size() , ii->second );
	      }

	      ss << "   " << std::left << std::string( 60 , '-' )
		<< "\n";

	      // dump as compressed text ?
	      bool tdump = false;
	      if ( allz ) tdump = true;
	      else if ( nonez ) tdump = false;
	      else tdump = ofacs.find( cmd ) != ofacs.end() && ofacs.find( cmd )->second.find( tfac )->second ;
	      
	      if ( tdump ) ss << "   (compressed output)\n";
	      
	      // variables?
	      if ( ovars.find( cmd ) != ovars.end() )
		{
		  const std::map<tfac_t,std::map<std::string,std::string> > & t = ovars.find( cmd )->second;
		  if ( t.find( ii->first ) != t.end() ) 
		    {
		      const std::map<std::string,std::string> & v = t.find( ii->first )->second;
		      std::map<std::string,std::string>::const_iterator vv = v.begin();
		      while ( vv != v.end() ) {

			if ( primary && ! is_primary_var( cmd , tfac , vv->first ) ) 
			  {
			    ++vv;
			    continue;
			  }
			
			std::stringstream lbl;
			lbl << "     " << std::left << std::setw(22) << vv->first;
			const std::string label = lbl.str();
			ss << help_row( label , (int)label.size() + 1 , vv->second );
			++vv;
		      }
		       
		    }
		}
	      
	      // spacer for next table
	      ss << "\n\n";
	      ++ii;
	    }
	  
	}

      // any notes? 
      std::map<std::string,std::string>::const_iterator nn = cnotes.find( cmd );
      if ( nn != cnotes.end() )
	ss << "\n" << nn->second << "\n";

    }

  
  return ss.str();
  
}



//
// test if a table exists
//

bool cmddefs_t::exists( const std::string & cmd ,
			const tfac_t & tfac ) const
{
  
  if ( cmds.find( cmd ) == cmds.end() )
      return false;

  if ( ofacs.find( cmd ) == ofacs.end() ) return false; 

  bool rv = ofacs.find( cmd )->second.find( tfac ) != ofacs.find( cmd )->second.end() ;

  return rv; 
}


//
// Output?
//

bool cmddefs_t::out_compressed( const std::string & cmd , const tfac_t & tfac ) const
{
  // all or none factors supplied?
  if ( allz ) return true;
  if ( nonez ) return false;

  // cmd not found [use ofacs instead of cmd, i.e. for commands w/ no registered tables, such as DESC
  //  if ( cmds.find( cmd ) == cmds.end() ) return false;
  
  // table not found 
  if ( ofacs.find( cmd ) == ofacs.end() ) return false;
  if ( ofacs.find( cmd )->second.find( tfac ) == ofacs.find( cmd )->second.end() ) return false;
  
  return ofacs.find( cmd )->second.find( tfac )->second ;
  
}


void cmddefs_t::set_compressed( const std::string & cmd , const tfac_t & tfac , const bool b )
{
  if ( cmds.find( cmd ) == cmds.end() ) return;
  if ( ofacs[ cmd ].find( tfac ) == ofacs[ cmd ].end() ) return;
  ofacs[ cmd ][ tfac ] = b;
}


void cmddefs_t::set_compressed( const std::string & cmd , const bool b )
{
  std::map<std::string,std::map<tfac_t,bool> >::iterator ii = ofacs.find( cmd );
  if ( ii == ofacs.end() ) return;

  std::map<tfac_t,bool>::iterator jj = ii->second.begin();
  while ( jj != ii->second.end() )
    {
      jj->second = b;
      ++jj;
    }
}


std::set<std::string> cmddefs_t::variables( const std::string & cmd ,  const param_t * param , const tfac_t & tfac  )
{
  // TODO: apply param-specified restriction on the variable list...
  //  --> REVISION: can now be done via REPORT hide/show mechanism, as added below
  std::set<std::string> r;

  // cmd is hidden
  if ( is_hidden_cmd( cmd ) ) return r;

  // cmd does not exist
  std::map<std::string,std::map<tfac_t,std::map<std::string,std::string> > >::const_iterator ii = ovars.find( cmd );
  if ( ii == ovars.end() ) return r;

  // table is hidden
  if ( is_hidden_table( cmd, tfac ) ) return r;

  // table does not exist
  const std::map<tfac_t,std::map<std::string,std::string> > & v2 = ii->second;
  std::map<tfac_t,std::map<std::string,std::string> >::const_iterator jj = v2.find( tfac );
  if ( jj == v2.end() ) return r;

  // hidden variables?  
  // std::map<std::string,std::map<tfac_t,std::map<std::string,bool> > > vhide;  // variables
  const std::map<std::string,bool> & hvars = vhide[ cmd ][ tfac ];
  const std::map<std::string,bool> & evars = otout[ cmd ][ tfac ];
  
  // get variables
  const std::map<std::string,std::string> & v3 = jj->second;
  std::map<std::string,std::string>::const_iterator kk = v3.begin();
  while ( kk != v3.end() )
    {
      std::map<std::string,bool>::const_iterator hh = hvars.find( kk->first );
      std::map<std::string,bool>::const_iterator ee = evars.find( kk->first );
      const bool enabled = ee == evars.end() ? true : ee->second;
      if ( enabled && hh != hvars.end() && ! hh->second )  // i.e. vhide says 'show'
	r.insert( kk->first );
      ++kk;
    }
  return r;
}

//
// 'primary' commands (for -h listing) 
//

bool cmddefs_t::is_primary_cmd( const std::string & cmd ) const
{
  return pri_cmd.find( cmd ) != pri_cmd.end() ;
}

bool cmddefs_t::is_primary_par( const std::string & cmd , const std::string & param ) const
{
  std::map<std::string,std::set<std::string> >::const_iterator ii = pri_par.find( cmd );
  if ( ii == pri_par.end() ) return false;
  return ii->second.find( param ) != ii->second.end();
}

bool cmddefs_t::is_primary_tbl( const std::string & cmd , const tfac_t & tfac ) const
{
  std::map<std::string,std::set<tfac_t> >::const_iterator ii = pri_tbl.find( cmd );
  if ( ii == pri_tbl.end() ) return false;
  return ii->second.find( tfac ) != ii->second.end();
}

bool cmddefs_t::is_primary_var( const std::string & cmd , const tfac_t & tfac , const std::string & var ) const
{
  std::map<std::string,std::map<tfac_t,std::set<std::string> > >::const_iterator ii = pri_var.find( cmd );
  if ( ii == pri_var.end() ) return false;
  std::map<tfac_t,std::set<std::string> >::const_iterator jj = ii->second.find( tfac );
  if ( jj == ii->second.end() ) return false;
  return jj->second.find( var ) != jj->second.end();
}


// domain description
void cmddefs_t::add_domain( const std::string & domain , const std::string & label ,  const std::string & desc )
{
  if ( domain_label.find( domain ) == domain_label.end() )
    domain_ordered.push_back( domain );  
  domain_label[ domain ] = label;
  domain_desc[ domain ] = desc;
}

bool cmddefs_t::is_domain( const std::string & d ) 
{
  return domain_label.find( d ) != domain_label.end();
}

// command description 
void cmddefs_t::add_cmd1( const std::string & domain , const std::string & cmd , const std::string & desc , const bool hide )
{
  pri_cmd.insert( cmd );
  add_cmd( domain, cmd, desc, hide );
}

void cmddefs_t::add_cmd( const std::string & domain , const std::string & cmd , const std::string & desc , const bool hide )
{
  dcmds[ domain ].insert( cmd );
  cmds[ cmd ] = desc ; 
  cdomain[ cmd ] = domain;
  chide[ cmd ] = hide ;
}

// hidden command description 
void cmddefs_t::hidden_cmd( const std::string & domain , const std::string & cmd , const std::string & desc )
{
  add_cmd( domain, cmd , desc , true );    
}

bool cmddefs_t::is_cmd( const std::string & c ) 
{
  return cmds.find( c ) != cmds.end();
}

std::string cmddefs_t::canonical_cmd( const std::string & c ) const
{
  if ( cmds.find( c ) != cmds.end() ) return c;
  std::string match;
  int n = 0;
  std::map<std::string,std::string>::const_iterator ii = cmds.begin();
  while ( ii != cmds.end() )
    {
      if ( Helper::iequals( ii->first , c ) ) { match = ii->first; ++n; }
      ++ii;
    }
  return n == 1 ? match : c;
}


// command URLs , e.g.  zzz.bwh.harvard.edu/luna/ref/
void cmddefs_t::add_url( const std::string & cmd , const std::string & url ) 
{
  if ( cmds.find( cmd ) == cmds.end() ) Helper::halt( cmd + " not registered" );
  curl[ cmd ] = url;
}

void cmddefs_t::add_verb( const std::string & cmd , const std::string & verb )
{
  if ( cmds.find( cmd ) == cmds.end() ) Helper::halt( cmd + " not registered" );
  cverb[ cmd ] = verb;
}

void cmddefs_t::add_note( const std::string & cmd , const std::string & note ) 
{
  if ( cmds.find( cmd ) == cmds.end() ) Helper::halt( cmd + " not registered" );
  cnotes[ cmd ] = note;
}

// parameters for this command
void cmddefs_t::add_param1( const std::string & cmd , const std::string & param , 
			    const std::string & ex ,  // "" if none
			    const std::string & desc , 
			    const std::string & requirements  ,
			    const bool hide  )
{
  pri_par[ cmd ].insert( param );
  add_param( cmd , param , ex , desc , requirements , hide );
}

void cmddefs_t::add_param( const std::string & cmd , const std::string & param , 
			   const std::string & ex ,  // "" if none
			   const std::string & desc , 
			   const std::string & requirements  ,
			   const bool hide  )
{
  pdesc[ cmd ][ param ] = desc;
  preq[ cmd ][ param ] = requirements;
  px[ cmd ][ param ] = ex;
  phide[ cmd ][ param ] = hide;
}


// hide parameter for this command
void cmddefs_t::hidden_param( const std::string & cmd , const std::string & param , 
			    const std::string & ex ,  // "" if none
			    const std::string & desc , 
			    const std::string & requirements )
{
  add_param( cmd , param , ex , desc , requirements , true );
}


// output from this command , "CMD" , "F,B,CH,E" , "desc" , is compressed Y/N
void cmddefs_t::add_table1( const std::string & cmd , const std::string & factors , const std::string & desc , bool isz , bool hide )
{
  pri_tbl[ cmd ].insert( tfac_t( factors ) );
  add_table( cmd , factors , desc , isz , hide );
}

void cmddefs_t::add_table( const std::string & cmd , const std::string & factors , const std::string & desc , bool isz , bool hide )
{
  tfac_t tfac( factors );
  otables[ cmd ][ tfac ] = desc ; 
  ofacs[ cmd ][ tfac ] = isz ; 
  ohide[ cmd ][ tfac ] = hide;
}

void cmddefs_t::hidden_table( const std::string & cmd , const std::string & factors , const std::string & desc , bool isz )
{
  add_table( cmd , factors , desc , isz , true );
}

// ensure table exists
void cmddefs_t::ensure_table( const std::string & cmd , const std::string & factors )
{

  std::map<std::string,std::map<tfac_t,std::string> >::const_iterator ff = otables.find( cmd );
  // first need to ensure command exists
  if ( ff == otables.end() )
    {
      // will add a dummy domain '.' but that should not matter      
      add_cmd( "." , cmd , "." );
    }
  
  tfac_t tfac( factors );

  // only add if doesn't already exist
  if ( ff->second.find( tfac ) == ff->second.end() )
    {
      otables[ cmd ][ tfac ] = "." ;
      ofacs[ cmd ][ tfac ] = false ; 
      ohide[ cmd ][ tfac ] = false ;
    }

}


// add variable
void cmddefs_t::add_var1( const std::string & cmd , const std::string & factors , const std::string & var , const std::string & desc , const vtype_t type , const bool hide )
{
  pri_var[ cmd ][ tfac_t( factors ) ].insert( var );
  add_var( cmd , factors , var , desc , type , hide );
}

void cmddefs_t::add_var( const std::string & cmd , const std::string & factors , const std::string & var , const std::string & desc , const vtype_t type , const bool hide )
{
  tfac_t tfac( factors );
  ovars[ cmd ][ tfac ][ var ] = desc;
  otypes[ cmd ][ tfac ][ var ] = type;
  vhide[ cmd ][ tfac ][ var ] = hide;
  otout[ cmd ][ tfac ][ var ] = true;  
}

// add hidden variable
void cmddefs_t::hidden_var( const std::string & cmd , const std::string & factors , const std::string & var , const std::string & desc , const vtype_t type )
{
  add_var( cmd , factors , var , desc , type , true );
}

// register (new) var for output
void cmddefs_t::register_var( const std::string & cmd , const std::string & factors , const std::string & var , const bool value )
{
  tfac_t tfac( factors );
  otout[ cmd ][ tfac ][ var ] = value;  
}


void cmddefs_t::all_compressed( bool b ) { allz = b; } 

bool cmddefs_t::all_compressed() const { return allz; }

void cmddefs_t::none_compressed( bool b ) { nonez = b; } 

bool cmddefs_t::none_compressed() const { return nonez; }


void cmddefs_t::add_tag( const std::string & tag ) { tags.insert( tag ); } 

void cmddefs_t::clear_tags() { tags.clear(); }

bool cmddefs_t::is_tag( const std::string & tag ) const { return tags.find( tag ) != tags.end(); } 



bool cmddefs_t::is_hidden_cmd( const std::string & c ) const
{
  std::map<std::string,bool>::const_iterator cc = chide.find( c );
  if ( cc == chide.end() ) return false;
  return cc->second;
}

bool cmddefs_t::is_hidden_param( const std::string & c , const std::string & p ) const
{
  std::map<std::string,std::map<std::string,bool> >::const_iterator cc = phide.find( c );
  if ( cc == phide.end() ) return false;
  std::map<std::string,bool>::const_iterator pp = cc->second.find( p );
  if ( pp == cc->second.end() ) return false;
  return pp->second;
}

bool cmddefs_t::is_hidden_table( const std::string & c , const tfac_t & tfac ) const
{
  std::map<std::string,std::map<tfac_t,bool> >::const_iterator cc = ohide.find( c );
  if ( cc == ohide.end() ) return false;
  std::map<tfac_t,bool>::const_iterator tt = cc->second.find( tfac );
  if ( tt == cc->second.end() ) return false;
  return tt->second;
}

bool cmddefs_t::is_hidden_var( const std::string & c , const tfac_t & tfac , const std::string & v ) const
{
  std::map<std::string,std::map<tfac_t,std::map<std::string,bool> > >::const_iterator cc = vhide.find( c );
  if ( cc == vhide.end() ) return false;
  std::map<tfac_t,std::map<std::string,bool> >::const_iterator tt = cc->second.find( tfac );
  if ( tt == cc->second.end() ) return false;
  std::map<std::string,bool>::const_iterator vv = tt->second.find( v );
  if ( vv == tt->second.end() ) return false;
  return vv->second;
}


// std::map<std::string,bool> chide;  // cmds
// std::map<std::string,std::map<tfac_t,bool> > ohide;  // tables
// std::map<std::string,std::map<tfac_t,std::map<std::string,bool> > > vhide;  // variables


void cmddefs_t::show_all( const bool show )
{
  std::map<std::string,bool>::iterator cc = chide.begin();
  while ( cc != chide.end() )
    {
      show_cmd( cc->first , show );
      ++cc;
    }  
}

void cmddefs_t::show_cmd( const std::string & cmd , const bool show )
{
  // don't worry whether this command is actually valid here
  chide[ cmd ] = ! show ;

  // hide/show all tales
  std::map<std::string,std::map<tfac_t,bool> >::iterator tt = ohide.find( cmd );
  if ( tt != ohide.end() )
    {
      std::map<tfac_t,bool> & table = tt->second;
      std::map<tfac_t,bool>::iterator qq = table.begin();
      while ( qq != table.end() )
   	{
   	  show_table( cmd , qq->first , show );
   	  ++qq;
   	}
    }
}

void cmddefs_t::show_table( const std::string & cmd , const tfac_t & factors , const bool show )
{
  ohide[ cmd ][ factors ] = ! show;
  
  // if showing this table, we need to make sure the cmd is shown too
  // if hiding this table, we can leave the cmd as is
  if ( show ) chide[ cmd ] = false;
    
  // and then also hide/show all variables in this table
  std::map<std::string,std::map<tfac_t,std::map<std::string,bool> > >::iterator it1 = vhide.find( cmd );
  if ( it1 == vhide.end() ) return;
  std::map<tfac_t,std::map<std::string,bool> >::iterator it2 = it1->second.find( factors );
  if ( it2 == it1->second.end() ) return;
  
  std::map<std::string,bool> & vars = it2->second;
  std::map<std::string,bool>::iterator vv = vars.begin();
  while ( vv != vars.end() )
    {
      show_var( cmd , factors , vv->first , show );
      ++vv;
    }
}

void cmddefs_t::show_table( const std::string & cmd , const std::string & factors , const bool show )
{
  show_table( cmd , tfac_t( factors ), show );
}


void cmddefs_t::show_var( const std::string & cmd , const tfac_t & factors , const std::string & var , const bool show )
{

  std::map<std::string,std::map<tfac_t,std::map<std::string,bool> > >::iterator it1 = vhide.find( cmd );
  if ( it1 == vhide.end() ) return;
  std::map<tfac_t,std::map<std::string,bool> >::iterator it2 = it1->second.find( factors );
  if ( it2 == it1->second.end() ) return;
  
  // always add
  it2->second[ var ] = ! show ;

  // if showing this variable, we need to make sure the cmd and table
  // are shown; but we don't want to run show_cmd() as that also recursively will 
  // set all tables/vars below; so just tweak the main vars here
  
  // if hiding this variable, we can leave as is

  if ( show ) 
    {
      chide[ cmd ] = false;
      ohide[ cmd ][ factors ] = false;
    }

}
  
void cmddefs_t::show_var( const std::string & cmd , const std::string & factors , const std::string & var , const bool show )
{
  show_var( cmd , tfac_t( factors ), var , show );
}


void cmddefs_t::hide_all()
{
  show_all( false );
}

void cmddefs_t::hide_cmd( const std::string & cmd )
{
  show_cmd( cmd , false );
}

void cmddefs_t::hide_table( const std::string & cmd , const std::string & factors )
{
  show_table( cmd, factors, false );
}

void cmddefs_t::hide_table( const std::string & cmd , const tfac_t & factors )
{
  show_table( cmd , factors , false );
}
  
void cmddefs_t::hide_var( const std::string & cmd , const std::string & factors , const std::string & var )
{
  show_var( cmd , factors , var , false );
}

void cmddefs_t::hide_var( const std::string & cmd , const tfac_t & factors , const std::string & var )
{
  show_var( cmd , factors , var , false );
}


//
// fetchers
//

std::vector<std::string> cmddefs_t::fetch_doms( const bool all ) const
{
  return domain_ordered;
}

std::vector<std::string> cmddefs_t::fetch_cmds( const std::string & dom , const bool all ) const
{
  std::vector<std::string> res;
  std::map<std::string,std::set<std::string> >::const_iterator ff = dcmds.find( dom );
  if ( ff != dcmds.end() )
    {
      const std::set<std::string> & s = ff->second;
      std::set<std::string>::const_iterator ss = s.begin();
      while ( ss != s.end() )
	{
	  res.push_back( *ss );
	  ++ss;
	}
    }  
  return res;
}

std::vector<std::string> cmddefs_t::fetch_params( const std::string & cmd, const bool all ) const
{
  std::map<std::string,std::map<std::string,std::string> >::const_iterator ff = pdesc.find( cmd );
  std::vector<std::string> res;
  if ( ff != pdesc.end() )
    {
      const std::map<std::string,std::string> & s = ff->second;
      std::map<std::string,std::string>::const_iterator ss = s.begin();
      while( ss != s.end() )
	{
	  res.push_back( ss->first );
	  ++ss;
	}
    }
  return res;  
}

std::vector<std::string> cmddefs_t::fetch_tbls( const std::string & cmd, const bool all ) const
{
  std::map<std::string,std::map<tfac_t,std::string> >::const_iterator ff = otables.find( cmd );
  std::vector<std::string> res;
  if ( ff != otables.end() )
    {
      const std::map<tfac_t,std::string> & s = ff->second;
      std::map<tfac_t,std::string>::const_iterator ss = s.begin();
      while ( ss != s.end() )
	{
	  res.push_back( ss->first.as_string() );
	  ++ss;
	}
    }
  return res;
}

std::vector<std::string> cmddefs_t::fetch_vars( const std::string & cmd, const std::string & tbl, const bool all ) const
{
  std::vector<std::string> res;
  std::map<std::string,std::map<tfac_t,std::map<std::string,std::string> > >::const_iterator ff = ovars.find( cmd );
  if ( ff == ovars.end() ) return res;
  std::map<tfac_t,std::map<std::string,std::string> >::const_iterator gg = ff->second.find( tfac_t( tbl ) );
  if ( gg == ff->second.end() ) return res;
  const std::map<std::string,std::string> & s = gg->second;
  std::map<std::string,std::string>::const_iterator ss = s.begin();
  while ( ss != s.end() )
    {
      res.push_back( ss->first );
      ++ss;
    }
  return res;
}


std::string cmddefs_t::fetch_desc_dom( const std::string & dom ) const
{
  std::map<std::string,std::string>::const_iterator ff = domain_desc.find( dom );
  return ff != domain_desc.end() ? ff->second : ".";
}

std::string cmddefs_t::fetch_label_dom( const std::string & dom ) const
{
  std::map<std::string,std::string>::const_iterator ff = domain_label.find( dom );
  return ff != domain_label.end() ? ff->second : ".";
}

std::string cmddefs_t::fetch_desc_cmd( const std::string & cmd ) const
{
  std::map<std::string,std::string>::const_iterator ff = cmds.find( cmd );
  return ff != cmds.end() ? ff->second : ".";
}

std::string cmddefs_t::fetch_desc_param( const std::string & cmd, const std::string & param ) const
{
  std::map<std::string,std::map<std::string,std::string> >::const_iterator ff = pdesc.find( cmd );
  if ( ff == pdesc.end() ) return "";
  const std::map<std::string,std::string> & s = ff->second;  
  std::map<std::string,std::string>::const_iterator ss = s.find( param );
  if ( ss == s.end() ) return "";
  return ss->second;
}

std::string cmddefs_t::fetch_desc_tbl( const std::string & cmd, const std::string & tbl ) const
{
  std::map<std::string,std::map<tfac_t,std::string> >::const_iterator ff = otables.find( cmd );
  if ( ff == otables.end() ) return "";
  const std::map<tfac_t,std::string> & s = ff->second;
  std::map<tfac_t,std::string>::const_iterator ss = s.find( tfac_t( tbl ) );
  if ( ss == s.end() ) return "";
  return ss->second;
}

std::string cmddefs_t::fetch_desc_var( const std::string & cmd, const std::string & tbl, const std::string & var ) const
{
  std::map<std::string,std::map<tfac_t,std::map<std::string,std::string> > >::const_iterator ff = ovars.find( cmd );
  if ( ff == ovars.end() ) return "";
  const	std::map<tfac_t,std::map<std::string,std::string> > & s = ff->second;
  std::map<tfac_t,std::map<std::string,std::string> >::const_iterator ss = s.find( tfac_t( tbl ) );
  if ( ss == s.end() ) return "";
  const std::map<std::string,std::string> & v = ss->second;
  std::map<std::string,std::string>::const_iterator vv = v.find( var );
  if ( vv == v.end() ) return "";
  return vv->second;
}


vtype_t cmddefs_t::fetch_type_var( const std::string & cmd, const std::string & tbl, const std::string & var ) const
{
  return fetch_type_var( cmd , tfac_t( tbl ) , var );
}

vtype_t cmddefs_t::fetch_type_var( const std::string & cmd, const tfac_t & tfac, const std::string & var ) const
{
  std::map<std::string,std::map<tfac_t,std::map<std::string,vtype_t> > >::const_iterator ff = otypes.find( cmd );
  if ( ff == otypes.end() ) return VT_UNDEFINED;
  std::map<tfac_t,std::map<std::string,vtype_t> >::const_iterator ss = ff->second.find( tfac );
  if ( ss == ff->second.end() ) return VT_UNDEFINED;
  std::map<std::string,vtype_t>::const_iterator vv = ss->second.find( var );
  if ( vv == ss->second.end() ) return VT_UNDEFINED;
  return vv->second;
}

std::string vtype_str( const vtype_t t )
{
  switch ( t )
    {
    case VT_INTEGER : return "integer";
    case VT_REAL    : return "real";
    case VT_TEXT    : return "text";
    case VT_BOOLEAN : return "boolean";
    default         : return "undefined";
    }
}


//#pragma GCC pop_options
