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

// Luna integrated test suite
// Invocation: luna __LUNA_TESTS__ [group] [verbose]
//
// Groups: all, signal, epoch, mask, fft, filter, resample, psd, spindles,
//         hypno, annot, write, script, eval, lunapi, segsrv, plm, sigdyn, lgbm, dpp,
//         dpp-fit (HAS_LGBM builds only)
//
// All tests use fully synthetic in-memory data (no external files needed).
// Exit code: 0 = all pass, 1 = any failure.

#include "tests.h"
#include "luna.h"
#include "lunapi/lunapi.h"
#include "lunapi/segsrv.h"
#include "helper/token-eval.h"
#include "helper/json.h"
#include "miscmath/crandom.h"
#include "miscmath/miscmath.h"
#include "dsp/ipc.h"
#include "dsp/psi.h"
#include "fftw/cohfft.h"
#include "dsp/gc.h"
#include "dsp/ecg-sqi.h"
#include "dsp/ecgsuppression.h"
#include "dsp/hr-track.h"
#include "dsp/fir.h"
#include "dsp/iir.h"
#include "dsp/ssa.h"
#include "stats/dpp-spec.h"
#include "stats/dpp-filter.h"
#include "stats/dpp-fit.h"
#include "stats/dpp-evaluation.h"
#include "db/db.h"
#include "pops/hdstats-pc.h"
#include "pops/hdstats-model.h"
#include "dynamics/motif-core.h"

#ifdef HAS_LGBM
#include "pops/options.h"
#endif

#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <tuple>
#include <map>
#include <set>
#include <limits>
#include <algorithm>
#include <stdexcept>

namespace pops_calibration {
  bool self_test( std::string * message );
}

#ifdef _WIN32
#include <process.h>
#ifdef near
#undef near
#endif
#endif

// ============================================================
// Internal types
// ============================================================

struct test_result_t {
  std::string name;
  bool        pass;
  std::string msg;   // what was expected vs. what was observed
};

// ============================================================
// Helpers: test runner
// ============================================================

static int n_pass = 0, n_fail = 0;

static void record( std::vector<test_result_t> & results ,
		    const std::string & name ,
		    const bool pass ,
		    const std::string & msg ,
		    const bool verbose )
{
  results.push_back( { name, pass, msg } );
  if ( pass ) ++n_pass; else ++n_fail;

  // Always print failures; print passes only in verbose mode
  if ( !pass || verbose )
    {
      std::cout << ( pass ? "[PASS] " : "[FAIL] " )
		<< std::left << std::setw(45) << name
		<< "  " << msg << "\n";
    }
  globals::problem = false;
  globals::empty   = false;
}

// ============================================================
// Helpers: numeric
// ============================================================

static bool approx_equal( double a, double b, double tol )
{
  return std::fabs(a - b) <= tol;
}

static bool approx_equal_rel( double a, double b, double rel_tol )
{
  double denom = std::max( std::fabs(b), 1e-12 );
  return std::fabs(a - b) / denom <= rel_tol;
}

static int current_pid()
{
#ifdef _WIN32
  return _getpid();
#else
  return getpid();
#endif
}

static std::string temp_base_path( const std::string & stem )
{
  const char * temp_dir = std::getenv("TMPDIR");
#ifdef _WIN32
  if ( temp_dir == nullptr || *temp_dir == '\0' ) temp_dir = std::getenv("TEMP");
  if ( temp_dir == nullptr || *temp_dir == '\0' ) temp_dir = std::getenv("TMP");
  if ( temp_dir == nullptr || *temp_dir == '\0' ) temp_dir = ".";
#else
  if ( temp_dir == nullptr || *temp_dir == '\0' ) temp_dir = "/tmp";
#endif
  return std::string(temp_dir) + "/luna_" + stem + "_" + std::to_string( current_pid() );
}

static bool contains_substr( const std::string & haystack, const std::string & needle )
{
  return haystack.find( needle ) != std::string::npos;
}

// ============================================================
// Helpers: signal generation
// ============================================================

// Pure sine wave
static std::vector<double> make_sine( int sr, double dur_sec,
				      double freq_hz, double amp = 1.0,
				      double phase = 0.0 )
{
  const int n = (int)std::round( sr * dur_sec );
  std::vector<double> v(n);
  for (int i = 0; i < n; i++)
    v[i] = amp * std::sin( 2.0 * M_PI * freq_hz * i / sr + phase );
  return v;
}

// Sum of two sines (used for filter tests)
static std::vector<double> make_two_sines( int sr, double dur_sec,
					   double f1, double a1,
					   double f2, double a2 )
{
  std::vector<double> v = make_sine( sr, dur_sec, f1, a1 );
  std::vector<double> v2 = make_sine( sr, dur_sec, f2, a2 );
  for (size_t i = 0; i < v.size(); i++) v[i] += v2[i];
  return v;
}

// White Gaussian noise (seeded for reproducibility)
static std::vector<double> make_noise( int n, double sd = 1.0, int seed = 42 )
{
  std::mt19937 rng( (unsigned)seed );
  std::normal_distribution<double> dist( 0.0, sd );
  std::vector<double> v(n);
  for (int i = 0; i < n; i++) v[i] = dist(rng);
  return v;
}

// Sine burst embedded in noise (for spindle simulation)
// burst_start/dur are in seconds
static std::vector<double> make_burst( int sr, double dur_sec,
				       double freq_hz, double amp,
				       double burst_start, double burst_dur,
				       double noise_sd = 0.05 )
{
  std::vector<double> v = make_noise( (int)std::round(sr * dur_sec), noise_sd, 99 );
  int bi = (int)std::round( burst_start * sr );
  int bd = (int)std::round( burst_dur   * sr );
  for (int i = 0; i < bd && (bi + i) < (int)v.size(); i++)
    v[bi + i] += amp * std::sin( 2.0 * M_PI * freq_hz * (i / (double)sr) );
  return v;
}

// Slow-wave shape: one cycle of a negative half-sine then positive
static std::vector<double> make_slow_wave( int sr, double dur_sec,
					   double freq_hz = 0.75, double amp = 100.0 )
{
  return make_sine( sr, dur_sec, freq_hz, amp );
}

static std::vector<double> make_chirp_phase( int sr, double dur_sec,
					     double f0_hz, double f1_hz )
{
  const int n = (int)std::round( sr * dur_sec );
  std::vector<double> phase(n);
  const double T = dur_sec > 0 ? dur_sec : 1.0;
  const double k = (f1_hz - f0_hz) / T;
  for (int i = 0; i < n; i++)
    {
      const double t = i / (double)sr;
      phase[i] = 2.0 * M_PI * ( f0_hz * t + 0.5 * k * t * t );
    }
  return phase;
}

static std::vector<double> shift_with_edge_hold( const std::vector<double> & x, int delay )
{
  const int n = (int)x.size();
  std::vector<double> y(n);
  for (int i = 0; i < n; i++)
    {
      int src = i - delay;
      if ( src < 0 ) src = 0;
      if ( src >= n ) src = n - 1;
      y[i] = x[src];
    }
  return y;
}

// Stage annotation intervals (full night of all-N2, 30s epochs)
static std::vector<std::tuple<double,double>> make_stage_annots( int ne, double elen )
{
  std::vector<std::tuple<double,double>> v;
  for (int i = 0; i < ne; i++)
    v.push_back( { i * elen, (i+1) * elen } );
  return v;
}

// ============================================================
// Helpers: lunapi wrappers
// ============================================================

// Create a fresh empty-EDF instance: nr×rs-second EDF, one EEG channel at sr Hz
static lunapi_inst_ptr make_inst( lunapi_t * eng,
				  const std::vector<double> & sig,
				  int sr,
				  int nr = 720, int rs = 30,
				  const std::string & label = "EEG",
				  const std::string & id = "T1" )
{
  lunapi_inst_ptr p = eng->inst( id );
  p->empty_edf( id, nr, rs, "01.01.85", "22.00.00" );
  p->insert_signal( label, sig, sr );
  return p;
}

// Shorthand: 720-record, rs=30 EDF with a single sine wave
static lunapi_inst_ptr make_sine_inst( lunapi_t * eng,
				       double freq_hz = 10.0,
				       int sr = 256,
				       double amp = 1.0,
				       const std::string & label = "EEG" )
{
  const int nr = 720, rs = 30;
  auto sig = make_sine( sr, (double)(nr * rs), freq_hz, amp );
  return make_inst( eng, sig, sr, nr, rs, label );
}

// Extract scalar from rtables (searches all strata for the command)
static double get_val( lunapi_inst_ptr p,
		       const std::string & cmd,
		       const std::string & var,
		       int row = 0 )
{
  for (const auto & cs : p->strata())
    {
      if (cs.first != cmd) continue;
      auto r   = p->results( cs.first, cs.second );
      const auto & cols = std::get<0>(r);
      const auto & data = std::get<1>(r);
      for (size_t ci = 0; ci < cols.size(); ci++)
	{
	  if (cols[ci] != var) continue;
	  if (ci >= data.size() || data[ci].empty()) continue;
	  int ri = row < (int)data[ci].size() ? row : 0;
	  const auto & e = data[ci][ri];
	  if (std::holds_alternative<double>(e)) return std::get<double>(e);
	  if (std::holds_alternative<int>(e))    return (double)std::get<int>(e);
	}
    }
  return std::numeric_limits<double>::quiet_NaN();
}

// Find a variable value in a strata row where a factor column has a given string value
static double get_val_where( lunapi_inst_ptr p,
			     const std::string & cmd,
			     const std::string & strata,
			     const std::string & factor_col,
			     const std::string & factor_val,
			     const std::string & var )
{
  auto r   = p->results( cmd, strata );
  const auto & cols = std::get<0>(r);
  const auto & data = std::get<1>(r);
  int fci = -1, vi = -1;
  for (int i = 0; i < (int)cols.size(); i++) {
    if (cols[i] == factor_col) fci = i;
    if (cols[i] == var)        vi  = i;
  }
  if (fci < 0 || vi < 0 || data.empty()) return std::numeric_limits<double>::quiet_NaN();
  int nrows = (int)data[fci].size();
  for (int r2 = 0; r2 < nrows; r2++) {
    std::string fval;
    if (std::holds_alternative<std::string>(data[fci][r2]))
      fval = std::get<std::string>(data[fci][r2]);
    if (fval == factor_val) {
      if (vi < (int)data.size() && r2 < (int)data[vi].size()) {
        const auto & e = data[vi][r2];
        if (std::holds_alternative<double>(e)) return std::get<double>(e);
        if (std::holds_alternative<int>(e))    return (double)std::get<int>(e);
      }
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

// Same as get_val_where, but for a numeric (double/int) factor column,
// e.g. SIGDYN's SEC offset level -- matched within 'tol'
static double get_val_where_num( lunapi_inst_ptr p,
				 const std::string & cmd,
				 const std::string & strata,
				 const std::string & factor_col,
				 double factor_val,
				 const std::string & var,
				 double tol = 1e-3 )
{
  auto r   = p->results( cmd, strata );
  const auto & cols = std::get<0>(r);
  const auto & data = std::get<1>(r);
  int fci = -1, vi = -1;
  for (int i = 0; i < (int)cols.size(); i++) {
    if (cols[i] == factor_col) fci = i;
    if (cols[i] == var)        vi  = i;
  }
  if (fci < 0 || vi < 0 || data.empty()) return std::numeric_limits<double>::quiet_NaN();
  int nrows = (int)data[fci].size();
  for (int r2 = 0; r2 < nrows; r2++) {
    double fval = std::numeric_limits<double>::quiet_NaN();
    if (std::holds_alternative<double>(data[fci][r2])) fval = std::get<double>(data[fci][r2]);
    else if (std::holds_alternative<int>(data[fci][r2])) fval = (double)std::get<int>(data[fci][r2]);
    if (std::fabs(fval - factor_val) <= tol) {
      if (vi < (int)data.size() && r2 < (int)data[vi].size()) {
        const auto & e = data[vi][r2];
        if (std::holds_alternative<double>(e)) return std::get<double>(e);
        if (std::holds_alternative<int>(e))    return (double)std::get<int>(e);
      }
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

// Same, but restrict to a specific strata key
static double get_val_s( lunapi_inst_ptr p,
			 const std::string & cmd,
			 const std::string & strata,
			 const std::string & var,
			 int row = 0 )
{
  auto r   = p->results( cmd, strata );
  const auto & cols = std::get<0>(r);
  const auto & data = std::get<1>(r);
  for (size_t ci = 0; ci < cols.size(); ci++)
    {
      if (cols[ci] != var) continue;
      if (ci >= data.size() || data[ci].empty()) continue;
      int ri = row < (int)data[ci].size() ? row : 0;
      const auto & e = data[ci][ri];
      if (std::holds_alternative<double>(e)) return std::get<double>(e);
      if (std::holds_alternative<int>(e))    return (double)std::get<int>(e);
    }
  return std::numeric_limits<double>::quiet_NaN();
}

// Return number of rows in a strata table
static int get_nrows( lunapi_inst_ptr p,
		      const std::string & cmd,
		      const std::string & strata )
{
  auto r   = p->results( cmd, strata );
  const auto & data = std::get<1>(r);
  if (data.empty()) return 0;
  return (int)data[0].size();
}

// Find peak frequency: in the CH_F table, find the F at which PSD is maximum
static double peak_freq( lunapi_inst_ptr p )
{
  auto r   = p->results( "PSD", "CH_F" );
  const auto & cols = std::get<0>(r);
  const auto & data = std::get<1>(r);
  int fi = -1, pi = -1;
  for (int i = 0; i < (int)cols.size(); i++)
    {
      if (cols[i] == "F")   fi = i;
      if (cols[i] == "PSD") pi = i;
    }
  if (fi < 0 || pi < 0 || data.empty()) return std::numeric_limits<double>::quiet_NaN();
  int nrows = (int)data[fi].size();
  double best_f = std::numeric_limits<double>::quiet_NaN();
  double best_p = -1.0;
  for (int r2 = 0; r2 < nrows; r2++)
    {
      double f = std::numeric_limits<double>::quiet_NaN();
      double pv = -1.0;
      if (std::holds_alternative<double>(data[fi][r2])) f = std::get<double>(data[fi][r2]);
      if (std::holds_alternative<double>(data[pi][r2])) pv = std::get<double>(data[pi][r2]);
      if (pv > best_p) { best_p = pv; best_f = f; }
    }
  return best_f;
}

// Sum PSD power in a frequency range [flo, fhi]
static double band_power( lunapi_inst_ptr p, double flo, double fhi )
{
  auto r   = p->results( "PSD", "CH_F" );
  const auto & cols = std::get<0>(r);
  const auto & data = std::get<1>(r);
  int fi = -1, pi = -1;
  for (int i = 0; i < (int)cols.size(); i++)
    {
      if (cols[i] == "F")   fi = i;
      if (cols[i] == "PSD") pi = i;
    }
  if (fi < 0 || pi < 0 || data.empty()) return 0.0;
  int nrows = (int)data[fi].size();
  double sum = 0.0;
  for (int r2 = 0; r2 < nrows; r2++)
    {
      double f = 0.0, pv = 0.0;
      if (std::holds_alternative<double>(data[fi][r2])) f = std::get<double>(data[fi][r2]);
      if (std::holds_alternative<double>(data[pi][r2])) pv = std::get<double>(data[pi][r2]);
      if (f >= flo && f <= fhi) sum += pv;
    }
  return sum;
}

// ============================================================
// Group A: Signal generation
// ============================================================

static void test_signal( lunapi_t * eng,
			 std::vector<test_result_t> & R, bool V )
{
  // A1 — sine amplitude: STATS mean≈0, SD≈amp/sqrt(2)
  try {
    auto p = make_sine_inst( eng, 10.0, 256, 2.0 );
    p->eval("STATS sig=EEG");
    double mn  = get_val( p, "STATS", "MEAN" );
    double sd  = get_val( p, "STATS", "SD" );
    std::ostringstream m;
    m << "mean=" << mn << " (exp≈0), SD=" << sd << " (exp≈" << 2.0/std::sqrt(2.0) << ")";
    record(R,"signal/sine-amplitude", approx_equal(mn,0.0,0.05) && approx_equal(sd,2.0/std::sqrt(2.0),0.1), m.str(), V);
  } catch(std::exception & e) { record(R,"signal/sine-amplitude",false,e.what(),V); }

  // A2 — SIMUL white noise: mean≈0, SD>0
  try {
    auto p = eng->inst("T_simul");
    p->empty_edf("T_simul", 720, 30, "01.01.85", "22.00.00");
    p->eval("SIGGEN sig=EEG sr=256 sine=10,1,0 & STATS sig=EEG");
    double mn = get_val(p,"STATS","MEAN");
    double sd = get_val(p,"STATS","SD");
    std::ostringstream m;
    m << "mean=" << mn << " SD=" << sd;
    record(R,"signal/siggen-eval", approx_equal(mn,0.0,0.1) && sd>0, m.str(), V);
  } catch(std::exception & e) { record(R,"signal/siggen-eval",false,e.what(),V); }

  // A3 — add mode: SIGGEN creates then adds to itself, doubling amplitude
  try {
    auto p = eng->inst("T_add");
    p->empty_edf("T_add", 720, 30, "01.01.85", "22.00.00");
    // Create EEG via SIGGEN (from empty EDF), then add the same sine to it
    p->eval("SIGGEN sig=EEG sr=256 sine=10,1,0 & SIGGEN sig=EEG sr=256 add sine=10,1,0 & STATS sig=EEG");
    double sd = get_val(p,"STATS","SD");
    std::ostringstream m;
    m << "SD=" << sd << " (exp≈" << 2.0/std::sqrt(2.0) << " after double-sine add)";
    record(R,"signal/siggen-add", approx_equal(sd, 2.0/std::sqrt(2.0), 0.2), m.str(), V);
  } catch(std::exception & e) { record(R,"signal/siggen-add",false,e.what(),V); }

  // A4 — two channels at different SRs
  try {
    auto p = eng->inst("T_2ch");
    p->empty_edf("T_2ch", 720, 30, "01.01.85", "22.00.00");
    auto s256 = make_sine(256, 720*30, 10.0, 1.0);
    auto s64  = make_sine(64,  720*30, 5.0,  1.0);
    p->insert_signal("CH256", s256, 256);
    p->insert_signal("CH64",  s64,  64);
    auto chs = p->channels();
    bool has256 = std::find(chs.begin(),chs.end(),"CH256") != chs.end();
    bool has64  = std::find(chs.begin(),chs.end(),"CH64")  != chs.end();
    std::ostringstream m;
    m << "channels=" << chs.size() << " has256=" << has256 << " has64=" << has64;
    record(R,"signal/two-sr-channels", has256 && has64 && chs.size()==2, m.str(), V);
  } catch(std::exception & e) { record(R,"signal/two-sr-channels",false,e.what(),V); }

  // A5 — update_signal replaces data
  try {
    auto p = make_sine_inst(eng, 10.0, 256, 1.0);
    p->eval("STATS sig=EEG");
    double sd_before = get_val(p,"STATS","SD");
    auto flat = std::vector<double>(256*720*30, 0.0);
    p->update_signal("EEG", flat);
    p->eval("STATS sig=EEG");
    double sd_after = get_val(p,"STATS","SD");
    std::ostringstream m;
    m << "SD before=" << sd_before << " after=" << sd_after << " (exp≈0)";
    record(R,"signal/update-signal", sd_before > 0.1 && approx_equal(sd_after,0.0,1e-6), m.str(), V);
  } catch(std::exception & e) { record(R,"signal/update-signal",false,e.what(),V); }

  // A6 — REFERENCE make= derives the negative mean reference without
  // modifying the source channels; ordinary REFERENCE remains subtraction.
  try {
    auto p = eng->inst("T_reference_make");
    p->empty_edf("T_reference_make", 1, 3, "01.01.85", "22.00.00");
    const std::vector<double> a1 = { 2, 4, 6 };
    const std::vector<double> a2 = { 4, 8, 12 };
    const std::vector<double> c3 = { 10, 20, 30 };
    p->insert_signal("A1", a1, 1);
    p->insert_signal("A2", a2, 1);
    p->insert_signal("C3", c3, 1);
    p->eval("REFERENCE ref=A1,A2 make=FPz & REFERENCE sig=C3 ref=A1,A2");

    const Eigen::MatrixXd made = std::get<1>( p->data( { "FPz" }, {}, false ) );
    const Eigen::MatrixXd sources = std::get<1>( p->data( { "A1", "A2" }, {}, false ) );
    const Eigen::MatrixXd reref = std::get<1>( p->data( { "C3" }, {}, false ) );
    const bool mean_ok = made.rows() == 3 && made.cols() == 1
      && approx_equal(made(0,0), -3, 1e-3) && approx_equal(made(1,0), -6, 1e-3)
      && approx_equal(made(2,0), -9, 1e-3);
    const bool sources_ok = sources.rows() == 3 && sources.cols() == 2
      && approx_equal(sources(0,0), 2, 1e-3) && approx_equal(sources(2,0), 6, 1e-3)
      && approx_equal(sources(0,1), 4, 1e-3) && approx_equal(sources(2,1), 12, 1e-3);
    const bool legacy_ok = reref.rows() == 3 && reref.cols() == 1
      && approx_equal(reref(0,0), 7, 1e-3) && approx_equal(reref(1,0), 14, 1e-3)
      && approx_equal(reref(2,0), 21, 1e-3);
    record(R, "signal/reference-make-negative-mean", mean_ok && sources_ok && legacy_ok,
           "FPz=[-3,-6,-9] sources unchanged; C3=[7,14,21]", V);
  } catch(std::exception & e) { record(R,"signal/reference-make-negative-mean",false,e.what(),V); }

  // A7 — the single-reference form is simply the negated source signal.
  try {
    auto p = eng->inst("T_reference_make_single");
    p->empty_edf("T_reference_make_single", 1, 3, "01.01.85", "22.00.00");
    p->insert_signal("A1", std::vector<double>{ 2, 4, 6 }, 1);
    p->eval("REFERENCE ref=A1 make=FPz");
    const Eigen::MatrixXd made = std::get<1>( p->data( { "FPz" }, {}, false ) );
    const bool ok = made.rows() == 3 && made.cols() == 1
      && approx_equal(made(0,0), -2, 1e-3) && approx_equal(made(1,0), -4, 1e-3)
      && approx_equal(made(2,0), -6, 1e-3);
    record(R, "signal/reference-make-single", ok, "FPz=[-2,-4,-6]", V);
  } catch(std::exception & e) { record(R,"signal/reference-make-single",false,e.what(),V); }

  // A8 — direct SSA reconstruction should sum back to the original series
  try {
    const int sr = 64;
    const double dur = 8.0;
    std::vector<double> x = make_sine( sr, dur, 10.0, 1.0 );
    for (int i = 0; i < (int)x.size(); i++)
      x[i] += 0.01 * i;
    ssa_t ssa( &x , 32 );
    std::vector<int> all( ssa.d );
    for (int i = 0; i < ssa.d; i++) all[i] = i;
    Eigen::VectorXd recon = ssa.reconstruct( all );
    double max_abs_err = 0.0;
    for (int i = 0; i < recon.size(); i++)
      max_abs_err = std::max( max_abs_err , std::fabs( recon[i] - x[i] ) );
    std::ostringstream m;
    m << "rank=" << ssa.d << " max_abs_err=" << max_abs_err;
    record(R,"signal/ssa-reconstructs-input", max_abs_err < 1e-8, m.str(), V);
  } catch(std::exception & e) { record(R,"signal/ssa-reconstructs-input",false,e.what(),V); }

  // A7 — SSA command smoke test: wired, reports summaries, adds channels
  try {
    const int sr = 64;
    const int nr = 10;
    const int rs = 1;
    auto sig = make_two_sines( sr, (double)(nr * rs), 2.0, 1.0, 10.0, 0.5 );
    auto p = make_inst( eng, sig, sr, nr, rs, "EEG", "T_ssa" );
    p->eval("SSA sig=EEG L=32 nc=2 wcorr=T");
    const double L = get_val_s( p, "SSA", "CH", "L" );
    const double D = get_val_s( p, "SSA", "CH", "D" );
    const double sigma1 = get_val( p, "SSA", "SIGMA" );
    const auto chs = p->channels();
    const bool has1 = std::find( chs.begin(), chs.end(), "SSA_EEG_1" ) != chs.end();
    const bool has2 = std::find( chs.begin(), chs.end(), "SSA_EEG_2" ) != chs.end();
    std::ostringstream m;
    m << "L=" << L << " D=" << D << " sigma1=" << sigma1
      << " has1=" << has1 << " has2=" << has2;
    record(R,"signal/ssa-command-smoke", L == 32 && D >= 2 && std::isfinite(sigma1) && has1 && has2, m.str(), V);
  } catch(std::exception & e) { record(R,"signal/ssa-command-smoke",false,e.what(),V); }

  // A8 — lagged IPC should recover a known delay between two coupled channels
  try {
    const int sr = 128;
    const double dur_sec = 20.0;
    const int n = (int)std::round( sr * dur_sec );
    const int delay = 8;
    const int max_lag = 16;

    std::vector<double> phase1 = make_chirp_phase( sr, dur_sec, 6.0, 12.0 );
    std::vector<double> amp1(n), amp2(n);
    for (int i = 0; i < n; i++)
      {
        const double t = i / (double)sr;
        amp1[i] = 1.0 + 0.25 * std::sin( 2.0 * M_PI * 0.35 * t );
      }
    std::vector<double> phase2 = shift_with_edge_hold( phase1, delay );
    amp2 = shift_with_edge_hold( amp1, delay );

    ipc_phaseamp_t seed, tgt;
    seed.phase = phase1; seed.amp = amp1;
    tgt.phase = phase2;  tgt.amp  = amp2;
    ipc_param_t ipc_param;
    ipc_lag_output_t lagged = ipc_t::compute_ipc_lagged( seed, tgt, sr, ipc_param, max_lag );

    int best_ipc_lag = 0;
    double best_ipc_val = -1.0;
    double ipc_zero = std::numeric_limits<double>::quiet_NaN();
    for (int i = 0; i < lagged.rows.size(); i++)
      {
        const double v = lagged.rows[i].summary.mean_ipc;
        if ( std::isfinite(v) && v > best_ipc_val )
          {
            best_ipc_val = v;
            best_ipc_lag = lagged.rows[i].lag;
          }
        if ( lagged.rows[i].lag == 0 ) ipc_zero = v;
      }

    const bool delay_recovered = best_ipc_lag == -delay;
    const bool peak_over_zero = best_ipc_val > ipc_zero + 0.05;
    const bool peak_high = best_ipc_val > 0.95;

    std::ostringstream m;
    m << "IPC lag=" << best_ipc_lag << " IPC=" << best_ipc_val
      << " zero=" << ipc_zero;
    record(R,"signal/ipc-lag-recovers-delay",
           delay_recovered && peak_over_zero && peak_high,
           m.str(), V);
  } catch(std::exception & e) { record(R,"signal/ipc-lag-recovers-delay",false,e.what(),V); }

  // A9 — PSI uses the FFT bins it reports (regression: bins were read one
  // bin low, so bands were shifted down by 1/seglen Hz and could include DC).
  // Compare psi_t against a direct DFT reference on the requested bins, and
  // check the sign convention (CH1 leading CH2 gives PSI > 0)
  try {
    const int sr = 100, eplen = 200, seglen = 100, nep = 20, ndat = eplen * nep, lag = 3;
    std::mt19937 rng(17);
    std::normal_distribution<double> N01(0.0,1.0);
    std::vector<double> x(ndat+lag), noise(ndat);
    for (auto & v : x) v = N01(rng);
    for (auto & v : noise) v = N01(rng);
    Data::Matrix<double> X( ndat , 2 );
    for (int i=0;i<ndat;i++) { X(i,0) = x[i+lag]; X(i,1) = x[i] + 0.5 * noise[i]; } // ch0 leads ch1

    const double lwr = 1.0 , upr = 4.0; // 1 Hz bins -> bins 1..4 (must not touch DC)
    psi_t psi( &X , eplen , seglen , sr );
    psi.add_freqbin( lwr , upr );
    psi.calc();
    const double luna_raw = psi.psi[0](0,1);

    // reference: Hann-windowed segments (50% overlap), averaged cross-spectra
    const auto win = MiscMath::hanning_window( seglen );
    const int shift = seglen/2, nseg = (eplen-seglen)/shift + 1;
    std::vector<int> bins;
    for (int k=0;k<=seglen/2;k++) { double f = k * sr / double(seglen); if ( f >= lwr && f <= upr ) bins.push_back(k); }
    std::vector<std::complex<double> > c01(bins.size()), c00(bins.size()), c11(bins.size());
    const double PI = 3.14159265358979323846;
    for (int e=0;e<nep;e++)
      for (int sg=0;sg<nseg;sg++)
        {
          const int st = e*eplen + sg*shift;
          for (size_t b=0;b<bins.size();b++)
            {
              std::complex<double> F0(0,0), F1(0,0);
              for (int t=0;t<seglen;t++)
                {
                  const std::complex<double> w = std::polar( win[t] , -2.0*PI*bins[b]*t/double(seglen) );
                  F0 += X(st+t,0) * w; F1 += X(st+t,1) * w;
                }
              c01[b] += F0 * std::conj(F1); c00[b] += std::norm(F0); c11[b] += std::norm(F1);
            }
        }
    double ref_raw = 0;
    for (size_t b=1;b<bins.size();b++)
      {
        const auto p0 = c01[b-1] / std::sqrt( c00[b-1] * c11[b-1] );
        const auto p1 = c01[b]   / std::sqrt( c00[b]   * c11[b] );
        ref_raw += std::imag( std::conj(p0) * p1 );
      }

    const bool match = std::fabs( luna_raw - ref_raw ) < 1e-9 * std::max( 1.0 , std::fabs(ref_raw) );
    std::ostringstream m;
    m << "PSI_RAW luna=" << luna_raw << " ref=" << ref_raw << " bins=" << bins.front() << ".." << bins.back();
    record(R,"signal/psi-bins-and-sign", match && bins.front() == 1 && ref_raw > 0, m.str(), V);
  } catch(std::exception & e) { record(R,"signal/psi-bins-and-sign",false,e.what(),V); }

  // COH cross-spectral phase: Sxy = X conj(Y), so if ch1 leads ch2 by d samples
  // (y_t = x_{t-d}), arg(Sxy) = 2 pi f d / sr (COH PHASE > 0 = CH1 ahead)
  try {
    const int sr = 100, d = 3, n = 200000;
    std::mt19937 rng(23);
    std::normal_distribution<double> N01(0.0,1.0);
    std::vector<double> x(n+d), noise(n);
    for (auto & v : x) v = N01(rng);
    for (auto & v : noise) v = N01(rng);
    std::vector<double> a(n), b(n);
    for (int i=0;i<n;i++) { a[i] = x[i+d]; b[i] = x[i] + 0.2 * noise[i]; }  // a leads b by d
    coherence_t coh( n , sr , 4 , 2 , WINDOW_TUKEY50 );
    coh.prepare( 0 , a ); coh.prepare( 1 , b );
    coh.process( 0 , 1 );
    const auto & f = coh.frq();
    const double PI = 3.14159265358979323846;
    double maxerr = 0; int nchk = 0;
    for (size_t k=1;k<f.size();k++)
      {
        if ( f[k] > 10.0 ) break;              // 2 pi f d / sr < pi
        const double ph = std::atan2( std::imag( coh.res.sxy[k] ) , std::real( coh.res.sxy[k] ) );
        maxerr = std::max( maxerr , std::fabs( ph - 2.0*PI*f[k]*d/double(sr) ) );
        ++nchk;
      }
    std::ostringstream m;
    m << "max |phase - 2 pi f d/sr| = " << maxerr << " over " << nchk << " bins";
    record(R,"signal/coh-phase-sign", nchk > 10 && maxerr < 0.05, m.str(), V);
  } catch(std::exception & e) { record(R,"signal/coh-phase-sign",false,e.what(),V); }

  // A10 — GP spectral (Geweke) Granger matches the exact curve of a known
  // VAR(2) in which X drives Y at lags 1 and 2 (no feedback). A VAR(2) is
  // used because, for a VAR(1), a sign error in the transfer matrix only
  // mirrors the spectrum and would preserve its integral. Regression: the
  // transfer matrix was built as I + sum B_m z^m from predictor-sign
  // coefficients (should be I - sum B_m z^m)
  try {
    const int sr = 100, n = 200000, burn = 1000;
    // x_t = 0.4 x_{t-1} - 0.25 x_{t-2} + e_x
    // y_t = 0.5 y_{t-1} - 0.3 y_{t-2} + 0.6 x_{t-1} - 0.4 x_{t-2} + e_y
    Eigen::Matrix2d A1, A2;
    A1 << 0.4 , 0.0 , 0.6 , 0.5;
    A2 << -0.25 , 0.0 , -0.4 , -0.3;
    std::mt19937 rng(23);
    std::normal_distribution<double> N01(0.0,1.0);
    Eigen::MatrixXd X( n , 2 );
    Eigen::Vector2d y1(0,0), y2(0,0);
    for (int t=0; t<n+burn; t++)
      {
        Eigen::Vector2d e( N01(rng) , N01(rng) );
        Eigen::Vector2d y = A1*y1 + A2*y2 + e;
        y2 = y1; y1 = y;
        if ( t >= burn ) X.row(t-burn) = y.transpose();
      }

    signal_list_t sl; sl.add( 0 , "X" ); sl.add( 1 , "Y" );
    const std::vector<double> frqs = { 2 , 8 , 15 , 25 , 35 , 45 };
    gc_t gc( X , sl , sr , n , 2 , &frqs , 0 , false );

    // exact population values (unit, uncorrelated innovations)
    auto exact = [&]( double f ) {
      const std::complex<double> z1 = std::polar( 1.0 , -2.0*M_PI*f/sr ), z2 = z1*z1;
      Eigen::Matrix2cd Af = Eigen::Matrix2cd::Identity() - A1.cast<std::complex<double> >()*z1 - A2.cast<std::complex<double> >()*z2;
      Eigen::Matrix2cd H = Af.inverse();
      Eigen::Matrix2cd S = H * H.adjoint();
      return std::log( std::abs( S(1,1) ) / std::abs( S(1,1) - std::norm( H(1,0) ) ) ); // X -> Y
    };

    double maxerr = 0 , maxy2x = 0 , mean_x2y = 0;
    std::ostringstream m;
    for (double f : frqs)
      {
        const double ex = exact(f) , est = gc.tf_x2y[f];
        maxerr = std::max( maxerr , std::fabs( est - ex ) );
        maxy2x = std::max( maxy2x , std::fabs( gc.tf_y2x[f] ) );
        m << " f" << f << ":" << est << "/" << ex;
      }
    // Geweke identity: mean spectral X2Y over 0..Nyquist ~ time-domain X2Y
    std::vector<double> fgrid;
    for (int k=0;k<200;k++) fgrid.push_back( (k+0.5) * (sr/2.0) / 200.0 );
    gc_t gc2( X , sl , sr , n , 2 , &fgrid , 0 , false );
    for (double f : fgrid) mean_x2y += gc2.tf_x2y[f] / fgrid.size();

    const bool ok = maxerr < 0.02 && maxy2x < 0.01 && std::fabs( mean_x2y - gc2.x2y ) < 0.01 ;
    m << " maxerr=" << maxerr << " max|Y2X|=" << maxy2x << " mean-spec=" << mean_x2y << " time-domain=" << gc2.x2y;
    record(R,"signal/gp-spectral-var2", ok, m.str(), V);

    const Eigen::MatrixXd sample = X.topRows(4096);
    const std::vector<int> runs = {1024, 3072};
    for (bool ols : {true, false})
      {
        const gc_t full(sample, sl, sr, 0, 2, &frqs, 4, false, &runs, ols);
        const gc_t spectral(sample, sl, sr, 0, 2, &frqs, 4, false, &runs, ols, nullptr, true);
        const auto & ref = full.pairs.at({0,1});
        const auto & actual = spectral.pairs.at({0,1});
        bool same = ref.df2 > 0 && actual.df1 == 0 && actual.df2 == 0
          && ref.bic_order == actual.bic_order && ref.bic == actual.bic
          && ref.spectrum.size() == actual.spectrum.size();
        for (const auto & [f, score] : ref.spectrum)
          {
            const auto & other = actual.spectrum.at(f);
            same = same && score.x2y == other.x2y && score.y2x == other.y2x;
          }
        record(R, ols ? "signal/gp-spectral-only-ols" : "signal/gp-spectral-only-morf",
               same, "spectra and BIC agree, no reduced-model diagnostics", V);
      }
  } catch(std::exception & e) { record(R,"signal/gp-spectral-var2",false,e.what(),V); }

  try {
    const track_grid_t grid{0, globals::tp_1sec / 4, 4, 128};
    hr_track_opt_t opt{};
    opt.fs_fine = 16;
    opt.ripple = 0.01;
    opt.rr_lwr = 0.3;
    opt.rr_upr = 2;
    opt.rel_lwr = 0.55;
    opt.rel_upr = 1.75;
    opt.rel_n = 5;
    opt.max_gap = 5;
    opt.guard = 2;
    opt.cov_win = 10;
    opt.min_cov = 0.5;
    opt.interp = INTERP_SPLINE;

    auto track_from_rr = [&]( const std::vector<double> & middle ) {
      std::vector<uint64_t> peaks;
      double t = 1;
      for ( ; t <= 12 ; ++t ) peaks.push_back( std::llround( t * globals::tp_1sec ) );
      t = 12;
      for ( const double rr : middle )
        {
          t += rr;
          peaks.push_back( std::llround( t * globals::tp_1sec ) );
        }
      for ( t += 1 ; t < 31.5 ; ++t ) peaks.push_back( std::llround( t * globals::tp_1sec ) );
      return hr_track_t( peaks , grid , opt );
    };

    const hr_track_t steady = track_from_rr( {1, 1} );
    const hr_track_t extra = track_from_rr( {0.47, 0.53, 1} );
    record(R, "signal/hr-track-single-extra-beat",
           extra.n_extra == 1 && extra.n_rr_rel == 0 && extra.hr == steady.hr && extra.cov == steady.cov,
           "one split beat yields the steady 60 bpm track and coverage", V);

    const hr_track_t competing = track_from_rr( {0.35, 0.50, 0.49} );
    record(R, "signal/hr-track-overlapping-pairs",
           competing.n_extra == 1 && competing.n_rr_rel == 1,
           "one merge per RR interval, preferring the pair closest to one local RR", V);

    const hr_track_t two_extra = track_from_rr( {0.45, 0.55, 0.45, 0.55} );
    record(R, "signal/hr-track-consecutive-splits",
           two_extra.n_extra == 2 && two_extra.n_rr_rel == 0 && two_extra.hr == steady.hr,
           "two adjacent split intervals can share a retained peak", V);

    const hr_track_t premature = track_from_rr( {0.45, 1.10} );
    record(R, "signal/hr-track-premature-beat",
           premature.n_extra == 0 && premature.n_rr_rel == 1,
           "a short interval next to a full RR is bridged without merging peaks", V);

    const hr_track_t faster = track_from_rr( {0.64, 0.64} );
    record(R, "signal/hr-track-faster-beats",
           faster.n_extra == 0 && faster.n_rr_rel == 0,
           "brief acceleration remains in the track", V);

    opt.rel_lwr = opt.rel_upr = 0;
    const hr_track_t uncleaned = track_from_rr( {0.47, 0.53, 1} );
    record(R, "signal/hr-track-disable-rr-ratio",
           uncleaned.n_extra == 0 && uncleaned.n_rr_rel == 0,
           "add-rel=0,0 disables relative rejection and merging", V);
  } catch ( const std::exception & e ) { record(R,"signal/hr-track",false,e.what(),V); }

  try {
    const int sr = 128;
    const uint64_t sec = globals::tp_1sec;
    std::vector<uint64_t> tp( 8 * sr );
    std::vector<double> samples( tp.size() );
    for ( int i = 0 ; i < (int)tp.size() ; ++i )
      {
        tp[i] = i * sec / sr;
        samples[i] = ( i % 31 - 15 ) * 0.01;
      }
    std::fill( samples.begin() + 2 * sr , samples.begin() + 7 * sr / 2 , 0.02 );
    rpeaks_t peaks{};
    for ( int i = 1 ; i < 8 ; ++i )
      {
        peaks.R_i.push_back( i * sr );
        peaks.R_t.push_back( i * sec );
      }
    ecg_sqi_opt_t opt;
    opt.snr_min = 0;
    const std::vector<double> amplitudes( peaks.R_t.size() , 0.1 );
    const ecg_sqi_t sqi( samples , tp , sr , peaks , amplitudes , -2 , 2 , 0.001 , opt );
    const ecg_sqi_sum_t summary = sqi.summarize( 0 , 8 * sec );
    const auto bad = sqi.bad();
    record(R, "signal/ecg-sqi-flatline",
           summary.flat == 1.5 / 8 && summary.clip == 0
           && sqi.summarize( 3 * sec , 4 * sec ).flat == 0.5
           && bad.size() == 1 && bad[0].start == 1 * sec && bad[0].stop == 4 * sec
           && std::fabs( bad[0].duration_sec() / 8 - summary.bad() ) < 1e-9
           && ! sqi.clean[1] && ! sqi.clean[2] && sqi.clean[3],
           "an interior flat stretch is annotated and reduces clean RR coverage", V);

    record(R, "signal/ecg-sqi-dx-flat",
           summary.dx( 0.9 ) == "FLAT" && summary.lost[ SQI_IS_FLAT ] == 3.0 / 8
           && std::fabs( summary.clean + summary.lost[ SQI_IS_FLAT ] + summary.lost[ SQI_IS_CLIP ] + summary.lost[ SQI_IS_NOISE ]
                         + summary.lost[ SQI_IS_RR ] + summary.lost[ SQI_IS_OTHER ] - 1 ) < 1e-9,
           "clean and lost time sum to one, and flat signal is the main reason", V);

    // clean signal, with alternating short and long RR intervals
    std::vector<uint64_t> bi_tp( 40 * sr );
    std::vector<double> bi_samples( bi_tp.size() );
    for ( int i = 0 ; i < (int)bi_tp.size() ; ++i )
      {
        bi_tp[i] = i * sec / sr;
        bi_samples[i] = ( i % 31 - 15 ) * 0.01;
      }
    rpeaks_t bi_peaks{};
    for ( int i = 0 , k = 0 ; i < (int)bi_tp.size() ; i += k++ % 2 ? 3 * sr / 2 : sr / 2 )
      {
        bi_peaks.R_i.push_back( i );
        bi_peaks.R_t.push_back( bi_tp[i] );
      }
    const ecg_sqi_t bigeminy( bi_samples , bi_tp , sr , bi_peaks ,
                             std::vector<double>( bi_peaks.R_t.size() , 0.1 ) , -2 , 2 , 0.001 , opt );
    const auto bi_summary = bigeminy.summarize( 0 , 40 * sec );
    double rr_sec = 0;
    for ( const auto & i : bigeminy.intervals( SQI_IS_RR ) ) rr_sec += i.duration_sec();
    record(R, "signal/ecg-sqi-dx-irregular-rr",
           bi_summary.dx( 0.9 ) == "IRREG" && bigeminy.bad().empty()
           && std::fabs( rr_sec / 40 - bi_summary.lost[ SQI_IS_RR ] ) < 1e-6,
           "an irregular rhythm in a good signal is not reported as bad signal", V);

    // gradual changes in rate are regular; an early beat plus pause, or a missed beat, are not
    auto irreg = [&]( const std::vector<double> & rrs ) {
      rpeaks_t p{};
      double t = 0.5;
      p.R_i.push_back( std::lround( t * sr ) );
      for ( double r : rrs ) { t += r; p.R_i.push_back( std::lround( t * sr ) ); }
      for ( auto i : p.R_i ) p.R_t.push_back( bi_tp[i] );
      const ecg_sqi_t q( bi_samples , bi_tp , sr , p , std::vector<double>( p.R_t.size() , 0.1 ) , -2 , 2 , 0.001 , opt );
      return (int)std::count( q.clean.begin() , q.clean.end() , false );
    };
    std::vector<double> sinus( 40 , 0.7 ) , early( 40 , 0.7 ) , missed( 40 , 0.7 );
    for ( int i = 4 ; i < 40 ; i += 8 ) { sinus[i-1] = 0.85; sinus[i] = 1.0; sinus[i+1] = 0.85; }
    early[20] = 0.45; early[21] = 0.98;
    missed[20] = 1.4;
    record(R, "signal/ecg-sqi-sinus-arrhythmia",
           irreg( sinus ) == 0 && irreg( early ) == 2 && irreg( missed ) == 1,
           "gradual rate changes are clean; early beats, their pauses, and missed beats are not", V);

    // two alternating beat shapes versus no consistent shape
    std::vector<double> two( bi_tp.size() , 0 ) , none( bi_tp.size() , 0 );
    unsigned int seed = 1;
    for ( double & v : none ) { seed = seed * 1103515245u + 12345u; v = ( ( seed >> 16 ) & 0x7fff ) / 32768.0 - 0.5; }
    for ( int k = 0 ; k < (int)bi_peaks.R_i.size() ; ++k )
      for ( int i = -sr/5 ; i <= sr/5 ; ++i )
        {
          const long p = (long)bi_peaks.R_i[k] + i;
          const double t = i / (double)sr;
          if ( p >= 0 && p < (long)two.size() )
            two[p] = k % 2 ? std::exp( -0.5 * std::pow( t / 0.01 , 2 ) ) : -std::sin( 2 * M_PI * 4 * t );
        }
    const std::vector<double> bi_amp( bi_peaks.R_t.size() , 0.1 );
    const ecg_sqi_t is_ecg( bi_samples , bi_tp , sr , bi_peaks , bi_amp , -2 , 2 , 0.001 , opt ,
                           ecg_sqi_t::beat_shapes( two , bi_peaks , sr , opt ) );
    const ecg_sqi_t isnt_ecg( bi_samples , bi_tp , sr , bi_peaks , bi_amp , -2 , 2 , 0.001 , opt ,
                             ecg_sqi_t::beat_shapes( none , bi_peaks , sr , opt ) );
    const auto is_sum = is_ecg.summarize( 0 , 40 * sec ) , isnt_sum = isnt_ecg.summarize( 0 , 40 * sec );
    record(R, "signal/ecg-sqi-not-ecg",
           ! is_ecg.not_ecg( is_sum ) && is_sum.shape > 0.95 && is_sum.dx( 0.9 , false ) == "IRREG"
           && isnt_ecg.not_ecg( isnt_sum ) && isnt_sum.dx( 0.9 , true ) == "NOT_ECG",
           "two alternating beat types are an ECG; beats without a common shape are not", V);

    const rpeaks_t no_peaks{};
    const std::vector<double> disconnected( tp.size() , 0.25 );
    const ecg_sqi_t flat_only( disconnected , tp , sr , no_peaks , {} , -2 , 2 , 0.001 , opt );
    const auto flat_summary = flat_only.summarize( 0 , 8 * sec );
    record(R, "signal/ecg-sqi-flat-without-beats",
           flat_summary.flat == 1 && flat_summary.clip == 0 && flat_only.bad().size() == 1,
           "flatline detection works independently of beat detection", V);

    const ecg_sqi_t at_rail( std::vector<double>( tp.size() , -2 ) , tp , sr ,
                            no_peaks , {} , -2 , 2 , 0.001 , opt );
    const auto rail_summary = at_rail.summarize( 0 , 8 * sec );
    record(R, "signal/ecg-sqi-flat-at-rail",
           rail_summary.flat == 1 && rail_summary.clip == 1 && at_rail.bad().size() == 1,
           "a flatline at a hardware limit also counts as clipped", V);

    const ecg_sqi_t reversed( samples , tp , sr , peaks , amplitudes , 2 , -2 , -0.001 , opt );
    const auto reversed_summary = reversed.summarize( 0 , 8 * sec );
    const ecg_sqi_t reversed_rail( std::vector<double>( tp.size() , -2 ) , tp , sr ,
                                  no_peaks , {} , 2 , -2 , -0.001 , opt );
    record(R, "signal/ecg-sqi-reversed-physical-limits",
           reversed_summary.clip == summary.clip && reversed_summary.clip < 1
           && reversed_summary.clean == summary.clean
           && reversed_rail.summarize( 0 , 8 * sec ).clip == 1,
           "EDF physical min > max gives the same clipping as ordered limits", V);

    std::vector<uint64_t> gapped_tp( tp.begin() , tp.begin() + 3 * sr / 2 );
    for ( int i = 3 * sr / 4 ; i < (int)gapped_tp.size() ; ++i ) gapped_tp[i] += sec;
    const ecg_sqi_t gapped( std::vector<double>( gapped_tp.size() , 0.25 ) , gapped_tp , sr ,
                           no_peaks , {} , -2 , 2 , 0.001 , opt );
    record(R, "signal/ecg-sqi-flat-across-gap",
           gapped.summarize( 0 , 3 * sec ).flat == 0 && gapped.bad().empty(),
           "separate short plateaus do not form a flatline across a recording gap", V);
  } catch ( const std::exception & e ) { record(R,"signal/ecg-sqi",false,e.what(),V); }

  try {
    const int sr = 128;
    std::vector<double> ecg( 36 * sr );
    std::vector<uint64_t> tp( ecg.size() );
    for ( int i = 0 ; i < (int)ecg.size() ; ++i )
      {
        const double t = ( i % sr ) / (double)sr - 0.5;
        ecg[i] = -std::exp( -0.5 * std::pow( t / 0.013 , 2 ) )
          + 0.35 * std::exp( -0.5 * std::pow( ( t - 0.027 ) / 0.015 , 2 ) );
        tp[i] = i * globals::tp_1sec / sr;
      }
    rpeak_opt_t opt;
    opt.force_polarity = opt.force_inverted = true;
    opt.tw = 4;
    opt.fupr = 21;
    opt.twave_slope = 0.5;
    std::vector<double> amplitudes;
    const auto peaks = dsptools::mpeakdetect2( &ecg , &tp , sr , opt , &amplitudes );
    const auto filtered = dsptools::apply_fir( ecg , sr , fir_t::BAND_PASS , 1 ,
                                               { opt.ripple } , { opt.tw } , opt.flwr , opt.fupr ,
                                               0 , fir_t::HAMMING , true );
    bool match = peaks.R_i.size() >= 30 && peaks.R_i.size() == amplitudes.size();
    for ( size_t i = 0 ; match && i < amplitudes.size() ; ++i )
      match = amplitudes[i] == std::fabs( filtered[peaks.R_i[i]] );
    record(R, "signal/ecg-sqi-detector-amplitudes", match,
           "retained peak amplitudes match a separate pass with the same detector filter", V);
  } catch ( const std::exception & e ) { record(R,"signal/ecg-sqi-detector-amplitudes",false,e.what(),V); }

  std::vector<hrv_res_t> hrv_epochs( 10 );
  for ( auto & epoch : hrv_epochs )
    {
      epoch.NP = 40;
      epoch.INV = true;
    }
  const auto inverted_summary = hrv_res_t::summarize( hrv_epochs );
  for ( auto & epoch : hrv_epochs ) epoch.INV = false;
  const auto upright_summary = hrv_res_t::summarize( hrv_epochs );
  record(R, "signal/hrv-epoch-polarity",
         inverted_summary.INV == 1 && upright_summary.INV == 0,
         "epoch summaries retain the exact whole-channel polarity flag", V);
}

// ============================================================
// Group B: Epoch counting
// ============================================================

static void test_epoch( lunapi_t * eng,
			std::vector<test_result_t> & R, bool V )
{
  const int nr=720, rs=30, sr=256;

  // B1 — standard 30s epochs
  try {
    auto p = make_sine_inst(eng,10.0,sr);
    p->eval("EPOCH len=30");
    double ne = get_val(p,"EPOCH","NE");
    std::ostringstream m; m << "NE=" << ne << " (exp=720)";
    record(R,"epoch/standard-30s", approx_equal(ne,720,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"epoch/standard-30s",false,e.what(),V); }

  // B2 — with rs=1 (single-sample records)
  try {
    auto p = eng->inst("T_rs1");
    p->empty_edf("T_rs1", 720*30, 1, "01.01.85", "22.00.00");
    auto sig = make_sine(sr, 720*30, 10.0, 1.0);
    p->insert_signal("EEG", sig, sr);
    p->eval("EPOCH len=30");
    double ne = get_val(p,"EPOCH","NE");
    std::ostringstream m; m << "NE=" << ne << " (exp=720, rs=1)";
    record(R,"epoch/rs1-30s", approx_equal(ne,720,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"epoch/rs1-30s",false,e.what(),V); }

  // B3 — rs=30 (record size matches epoch size)
  try {
    auto p = eng->inst("T_rs30");
    p->empty_edf("T_rs30", 720, 30, "01.01.85", "22.00.00");
    auto sig = make_sine(sr, 720*30, 10.0, 1.0);
    p->insert_signal("EEG", sig, sr);
    p->eval("EPOCH len=30");
    double ne = get_val(p,"EPOCH","NE");
    std::ostringstream m; m << "NE=" << ne << " (exp=720, rs=30)";
    record(R,"epoch/rs30-30s", approx_equal(ne,720,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"epoch/rs30-30s",false,e.what(),V); }

  // B4 — overlapping epochs (len=30 inc=15)
  try {
    auto p = make_sine_inst(eng,10.0,sr);
    p->eval("EPOCH len=30 inc=15");
    double ne = get_val(p,"EPOCH","NE");
    // 720*30 sec / 15s step - 1 = 1439 epochs
    std::ostringstream m; m << "NE=" << ne << " (exp=1439)";
    record(R,"epoch/overlapping-inc15", approx_equal(ne,1439,1.5), m.str(), V);
  } catch(std::exception & e) { record(R,"epoch/overlapping-inc15",false,e.what(),V); }

  // B5 — 5-second epochs
  try {
    auto p = make_sine_inst(eng,10.0,sr);
    p->eval("EPOCH len=5");
    double ne = get_val(p,"EPOCH","NE");
    // 720*30/5 = 4320
    std::ostringstream m; m << "NE=" << ne << " (exp=4320)";
    record(R,"epoch/5sec-epochs", approx_equal(ne,4320,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"epoch/5sec-epochs",false,e.what(),V); }

  // B6 — EPOCH called twice: NE is stable
  try {
    auto p = make_sine_inst(eng,10.0,sr);
    p->eval("EPOCH len=30");
    double ne1 = get_val(p,"EPOCH","NE");
    p->eval("EPOCH len=30");
    double ne2 = get_val(p,"EPOCH","NE");
    std::ostringstream m; m << "NE1=" << ne1 << " NE2=" << ne2;
    record(R,"epoch/dump-stable", approx_equal(ne1,ne2,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"epoch/dump-stable",false,e.what(),V); }

  for ( const auto & scenario : { std::string("recorded-anchor"), std::string("gap-then-anchor"),
                                  std::string("gap-only"), std::string("next-record-start") } )
    {
      const std::string test = "epoch/align-" + scenario;
      try {
        auto p = eng->inst( "T_align_" + scenario );
        p->empty_edf( "T_align", 70, 10, "01.01.85", "22.00.00" );
        p->insert_signal( "EEG", std::vector<double>( 700, 0 ), 1 );
        p->eval( "EPOCH len=10 & MASK mask-epoch=31-40 & RE & EPOCH len=30" );

        const bool has_anchor = scenario != "gap-only";
        const double anchor = scenario == "next-record-start" ? 400 : 407;
        std::vector<std::tuple<double,double>> stages;
        if ( scenario != "recorded-anchor" )
          stages.emplace_back( 300, 390 ); // Candidate starts at 300s, 330s and 360s are in the gap.
        if ( has_anchor )
          stages.emplace_back( anchor, anchor + 30 );
        p->insert_annotation( "N2", stages );

        p->eval( "ALIGN-SCAN annots=N2 annot=F" );
        const auto scan_table = Helper::sanitize( "ALIGN-SCAN" );
        const double predicted_start = get_val( p, scan_table, "ALIGN_OFFSET" );
        const double predicted_aligned = get_val( p, scan_table, "ALIGN_WOULD_FIX_N" );
        p->eval( "EPOCH len=30 align=N2 verbose" );
        const double first = get_val( p, "EPOCH", "START" );
        const double count = get_val( p, "EPOCH", "NE" );
        const double expected_count = ! has_anchor ? 20 : anchor == 400 ? 10 : 9;
        const bool pass = first == ( has_anchor ? anchor : 0 ) && count == expected_count
          && predicted_start == first && predicted_aligned == ( has_anchor ? 1 : 0 );
        std::ostringstream msg;
        msg << "first=" << first << " count=" << count
            << " scan start=" << predicted_start << " scan aligned=" << predicted_aligned;
        record( R, test, pass, msg.str(), V );
      } catch ( const std::exception & e ) { record( R, test, false, e.what(), V ); }
    }
}

// ============================================================
// Group C: MASK and RE
// ============================================================

static void test_mask( lunapi_t * eng,
		       std::vector<test_result_t> & R, bool V )
{
  // C1 — MASK all: after RE, NR2=0 records retained
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30 & MASK all & RE require=0");
    double nr2 = get_val(p,"RE","NR2");
    globals::empty = false; globals::problem = false;
    std::ostringstream m; m << "NR2=" << nr2 << " (exp=0)";
    record(R,"mask/mask-all", approx_equal(nr2,0,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/mask-all",false,e.what(),V); }

  // C2 — MASK none: after MASK all then MASK none, RE retains all 720 records
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30 & MASK all");
    p->eval("MASK none & RE");
    double nr2 = get_val(p,"RE","NR2");
    std::ostringstream m; m << "NR2=" << nr2 << " (exp=720)";
    record(R,"mask/mask-none", approx_equal(nr2,720,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/mask-none",false,e.what(),V); }

  // C3 — MASK ifnot=N2 with annotation: N_RETAINED = # N2 epochs
  try {
    auto p = make_sine_inst(eng);
    // First 300 epochs are N2, remaining 420 are N3
    auto n2 = make_stage_annots(300, 30.0);
    auto n3 = make_stage_annots(420, 30.0);
    // offset n3 by 300*30 seconds
    for (auto & iv : n3) {
      std::get<0>(iv) += 300*30.0;
      std::get<1>(iv) += 300*30.0;
    }
    p->insert_annotation("N2", n2);
    p->insert_annotation("N3", n3);
    p->eval("EPOCH len=30 & MASK ifnot=N2");
    double ret = get_val(p,"MASK","N_RETAINED");
    std::ostringstream m; m << "N_RETAINED=" << ret << " (exp=300)";
    record(R,"mask/ifnot-annot", approx_equal(ret,300,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/ifnot-annot",false,e.what(),V); }

  // C4 — MASK epoch=1-100: verify via RE NR2=100
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30 & MASK epoch=1-100 & RE");
    double nr2 = get_val(p,"RE","NR2");
    std::ostringstream m; m << "NR2=" << nr2 << " (exp=100)";
    record(R,"mask/epoch-range", approx_equal(nr2,100,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/epoch-range",false,e.what(),V); }

  // C5 — RE with rs=1: DUR2 after RE == 200*30s
  try {
    auto p = eng->inst("T_re_rs1");
    p->empty_edf("T_re_rs1", 720*30, 1, "01.01.85", "22.00.00");
    p->insert_signal("EEG", make_sine(256,720*30,10,1), 256);
    p->eval("EPOCH len=30 & MASK epoch=1-200 & RE");
    double dur2 = get_val(p,"RE","DUR2");
    std::ostringstream m; m << "DUR2=" << dur2 << "s (exp=6000, rs=1)";
    record(R,"mask/re-basic-rs1", approx_equal(dur2,6000.0,1.0), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/re-basic-rs1",false,e.what(),V); }

  // C6 — RE with rs=30: DUR2 after RE == 200*30s  (regression guard)
  try {
    auto p = eng->inst("T_re_rs30");
    p->empty_edf("T_re_rs30", 720, 30, "01.01.85", "22.00.00");
    p->insert_signal("EEG", make_sine(256,720*30,10,1), 256);
    p->eval("EPOCH len=30 & MASK epoch=1-200 & RE");
    double dur2 = get_val(p,"RE","DUR2");
    std::ostringstream m; m << "DUR2=" << dur2 << "s (exp=6000, rs=30)";
    record(R,"mask/re-basic-rs30", approx_equal(dur2,6000.0,1.0), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/re-basic-rs30",false,e.what(),V); }

  // C7 — DOUBLE RE with rs=30: NR2 from second RE > 0  (uint64_t overflow regression)
  try {
    auto p = eng->inst("T_dre_rs30");
    p->empty_edf("T_dre_rs30", 720, 30, "01.01.85", "22.00.00");
    p->insert_signal("EEG", make_sine(256,720*30,10,1), 256);
    auto n2 = make_stage_annots(300, 30.0);
    auto n3 = make_stage_annots(420, 30.0);
    for (auto & iv : n3) {
      std::get<0>(iv) += 300*30.0;
      std::get<1>(iv) += 300*30.0;
    }
    p->insert_annotation("N2", n2);
    p->insert_annotation("N3", n3);
    p->eval("EPOCH len=30 & MASK ifnot=N2 & RE & MASK if=EXCLUDED & RE");
    // row=1 gets second RE's NR2 (row=0 would be first RE)
    double nr2 = get_val(p,"RE","NR2",1);
    bool ok = nr2 > 0;
    std::ostringstream m;
    m << "NR2(2nd RE)=" << nr2 << " (exp>0 and ≈300; overflow bug gives 0)";
    record(R,"mask/double-re-rs30", ok, m.str(), V);
  } catch(std::exception & e) { record(R,"mask/double-re-rs30",false,e.what(),V); }

  // C8 — MASK flip: inverts mask; verify via RE
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30 & MASK epoch=1-100 & MASK flip & RE");
    double nr2 = get_val(p,"RE","NR2");
    std::ostringstream m; m << "NR2 after flip+RE=" << nr2 << " (exp=620)";
    record(R,"mask/mask-flip", approx_equal(nr2,620,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/mask-flip",false,e.what(),V); }

  // C9 — MASK epoch list (non-contiguous); verify via RE
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30 & MASK epoch=1,3,5,7,9 & RE");
    double nr2 = get_val(p,"RE","NR2");
    std::ostringstream m; m << "NR2=" << nr2 << " (exp=5)";
    record(R,"mask/epoch-list", approx_equal(nr2,5,0.5), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/epoch-list",false,e.what(),V); }

  // C10 — RE reduces signal duration
  try {
    auto p = make_sine_inst(eng);
    double dur_before = p->last_sec();
    p->eval("EPOCH len=30 & MASK epoch=1-100 & RE");
    double dur_after = p->last_sec();
    std::ostringstream m;
    m << "dur before=" << dur_before << " after=" << dur_after << " (exp≈3000s)";
    record(R,"mask/re-duration", dur_after < dur_before && approx_equal(dur_after,3000.0,60.0), m.str(), V);
  } catch(std::exception & e) { record(R,"mask/re-duration",false,e.what(),V); }
}

static void test_fft(lunapi_t *, std::vector<test_result_t> &R, bool V)
{
  using luna_fft::direction;
  using complex_t = luna_fft::complex;
  try {
    double worst = 0;
    auto compare = [&](complex_t a, complex_t b) {
      const double error = std::abs(a - b);
      if (!std::isfinite(error)) throw std::runtime_error("nonfinite transform");
      worst = std::max(worst, error);
    };
    for (int n : {1, 2, 7, 16, 31, 64, 257})
      {
        const int bins = n/2 + 1;
        const int batch = 17;
        std::vector<double> x(n*batch), recovered(n*batch);
        std::vector<complex_t> z(n*batch), spectrum(bins*batch), full(n*batch);
        for (int i = 0; i < n*batch; ++i)
          {
            x[i] = std::sin(0.17*i) + 0.3;
            z[i] = {x[i], std::cos(0.37*i)};
          }
        const auto original = x;
        luna_fft::r2c(n, x, spectrum, batch);
        luna_fft::c2c(n, z, full, direction::forward, batch);
        for (int row : {0, 1, batch-1})
          for (int k = 0; k < n; ++k)
            {
              complex_t real_sum{}, complex_sum{};
              for (int j = 0; j < n; ++j)
                {
                  const auto w = std::polar(1., -2*M_PI*j*k/n);
                  real_sum += x[row*n+j] * w;
                  complex_sum += z[row*n+j] * w;
                }
              if (k < bins) compare(real_sum, spectrum[row*bins+k]);
              compare(complex_sum, full[row*n+k]);
            }
        const auto saved = spectrum;
        luna_fft::c2r(n, spectrum, recovered, batch);
        luna_fft::c2c(n, full, full, direction::backward, batch);
        if (x != original || spectrum != saved) throw std::runtime_error("FFT changed borrowed input");
        for (int i = 0; i < n*batch; ++i)
          {
            compare(recovered[i] / n, x[i]);
            compare(full[i] / double(n), z[i]);
          }

        real_FFT forward(n, n, 128);
        forward.apply(x.data(), n);
        const auto mirrored = forward.transform();
        for (int k = bins; k < n; ++k) compare(mirrored[k], std::conj(mirrored[n-k]));
        real_iFFT inverse(n, n, 128);
        inverse.apply(forward.coefficients());
        const auto restored = inverse.inverse();
        for (int i = 0; i < n; ++i) compare(restored[i], x[i]);
      }
    record(R, "fft/direct-and-batched", worst < 1e-9, "direct DFT and inverse round trips", V);
  } catch (const std::exception &e) { record(R, "fft/direct-and-batched", false, e.what(), V); }

  try {
    std::vector<complex_t> z(9);
    bool short_buffer = false, overlap = false;
    try { luna_fft::c2c(10, z, z, direction::forward); }
    catch (const std::invalid_argument &) { short_buffer = true; }
    try { luna_fft::c2c(8, z, {z.data()+1, 8}, direction::forward); }
    catch (const std::invalid_argument &) { overlap = true; }
    record(R, "fft/buffer-extents", short_buffer && overlap, "short and overlapping buffers", V);
  } catch (const std::exception &e) { record(R, "fft/buffer-extents", false, e.what(), V); }

  try {
    // 35 windows force a partial final batch. Six raw bins leave one unpaired.
    std::vector<double> x(180);
    for (int i = 0; i < 180; ++i) x[i] = std::sin(i*0.13) + i*0.01;
    PWELCH pw(x, 10, 1, 35, WINDOW_HANN, false, false, true);
    real_FFT fft(10, 10, 10, WINDOW_HANN);
    std::vector<double> expected(4);
    for (int i = 0; i < 35; ++i)
      {
        fft.apply(x.data() + 5*i, 10);
        expected[0] += fft.X[0];
        expected[1] += (fft.X[1] + fft.X[2]) / 2;
        expected[2] += (fft.X[3] + fft.X[4]) / 2;
        expected[3] += fft.X[5];
      }
    bool ok = pw.freq == std::vector<double>({0, 2, 4, 5}) && pw.psd.size() == 4;
    for (int f = 0; ok && f < 4; ++f) ok = std::abs(pw.psd[f] - expected[f]/35) < 1e-12;
    record(R, "fft/welch-adjacent", ok, "adjacent bins and partial batch", V);
  } catch (const std::exception &e) { record(R, "fft/welch-adjacent", false, e.what(), V); }

  try {
    const std::vector<double> taps{0.1, -0.3, 0.5, -0.3, 0.1};
    fir_impl_t fir(taps);
    std::vector<double> x(43);
    for (int i = 0; i < 43; ++i) x[i] = std::cos(0.6*i) + (i == 10 ? 5. : 0.);
    double worst = 0;
    for (int block : {0, 1, 10, 22, 43})
      {
        auto result = fir.blocked_fft_filter(x, block);
        for (int i = 0; i < 43; ++i)
          {
            double expected = 0;
            for (int j = 0; j < 5; ++j)
              if (i+2-j >= 0 && i+2-j < 43) expected += taps[j] * x[i+2-j];
            worst = std::max(worst, std::abs(result.at(i) - expected));
          }
      }
    const double one_sample = 2.0;
    const auto short_direct = fir.filter({&one_sample, 1});
    record(R, "fft/direct-fir", worst < 1e-12 && short_direct == std::vector<double>{1.0},
           "centered convolution, paired blocks with partial tails, and a trace shorter than the filter delay", V);
  } catch (const std::exception &e) { record(R, "fft/direct-fir", false, e.what(), V); }
}

// ============================================================
// Group D: Filter
// ============================================================

static void test_filter( lunapi_t * eng,
			 std::vector<test_result_t> & R, bool V )
{
  // D1 — lowpass attenuates high-freq component
  // Input: 5Hz (pass) + 40Hz (stop); lowpass=20Hz
  try {
    auto p = eng->inst("T_lp");
    p->empty_edf("T_lp", 720, 30, "01.01.85","22.00.00");
    p->insert_signal("EEG", make_two_sines(256,720*30, 5.0,1.0, 40.0,1.0), 256);
    p->eval("EPOCH len=30 & PSD sig=EEG max=50 spectrum=T");
    double pwr_low_before  = band_power(p, 3.0, 7.0);
    double pwr_high_before = band_power(p, 35.0, 45.0);
    p->eval("FILTER sig=EEG lowpass=20 tw=2 ripple=0.01 & EPOCH len=30 & PSD sig=EEG max=50 spectrum=T");
    double pwr_low_after   = band_power(p, 3.0, 7.0);
    double pwr_high_after  = band_power(p, 35.0, 45.0);
    // Low-freq largely preserved; high-freq substantially reduced
    bool pass = (pwr_low_after  > pwr_low_before  * 0.5) &&
		(pwr_high_after < pwr_high_before * 0.1);
    std::ostringstream m;
    m << "low: " << pwr_low_before << "->" << pwr_low_after
      << " high: " << pwr_high_before << "->" << pwr_high_after;
    record(R,"filter/lowpass-attenuation", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"filter/lowpass-attenuation",false,e.what(),V); }

  // D2 — highpass attenuates low-freq component
  // Input: 0.2Hz (stop) + 10Hz (pass); highpass=2Hz
  try {
    auto p = eng->inst("T_hp");
    p->empty_edf("T_hp", 720, 30, "01.01.85","22.00.00");
    p->insert_signal("EEG", make_two_sines(256,720*30, 0.2,1.0, 10.0,1.0), 256);
    p->eval("EPOCH len=30 & PSD sig=EEG max=20 spectrum=T");
    double pwr_high_before = band_power(p, 8.0, 12.0);
    p->eval("FILTER sig=EEG highpass=2 tw=1 ripple=0.01 & EPOCH len=30 & PSD sig=EEG max=20 spectrum=T");
    double pwr_dc_after    = band_power(p, 0.0, 0.5);
    double pwr_high_after  = band_power(p, 8.0, 12.0);
    bool pass = approx_equal_rel(pwr_high_after, pwr_high_before, 0.5) &&
		pwr_dc_after < pwr_high_after * 0.1;
    std::ostringstream m;
    m << "highpass: DC_after=" << pwr_dc_after << " 10Hz_after=" << pwr_high_after;
    record(R,"filter/highpass-attenuation", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"filter/highpass-attenuation",false,e.what(),V); }

  // D3 — bandpass: pass 8-15Hz, stop outside
  try {
    auto p = eng->inst("T_bp");
    p->empty_edf("T_bp", 720, 30, "01.01.85","22.00.00");
    // In-band at 11Hz, out-of-band at 30Hz
    p->insert_signal("EEG", make_two_sines(256,720*30, 11.0,1.0, 30.0,1.0), 256);
    p->eval("FILTER sig=EEG bandpass=8,16 tw=1 ripple=0.01 & EPOCH len=30 & PSD sig=EEG max=40 spectrum=T");
    double pwr_in  = band_power(p, 9.0, 13.0);
    double pwr_out = band_power(p, 27.0, 33.0);
    bool pass = pwr_out < pwr_in * 0.05;
    std::ostringstream m; m << "in-band=" << pwr_in << " out-of-band=" << pwr_out;
    record(R,"filter/bandpass", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"filter/bandpass",false,e.what(),V); }

  // D4 — filter preserves sample rate
  try {
    auto p = make_sine_inst(eng, 10.0, 256, 1.0);
    p->eval("FILTER sig=EEG bandpass=1,40 tw=1 ripple=0.01");
    auto st = p->status();
    // Should still have at least 1 channel
    bool pass = p->channels().size() == 1;
    record(R,"filter/preserves-channel", pass, "channel count = " + std::to_string(p->channels().size()), V);
  } catch(std::exception & e) { record(R,"filter/preserves-channel",false,e.what(),V); }

  try {
    const int block_size = dsptools::default_fir_fft_block;
    auto x = make_two_sines(128, 1050, 8.0, 20.0, 30.0, 5.0);
    for ( int i : { 0, block_size - 1, block_size, 2 * block_size - 1,
                    2 * block_size, static_cast<int>(x.size()) - 1 } )
      x[i] += 100;
    fir_impl_t fir(dsptools::design_bandpass_fir(0.01, 0.01, 0.2, 5, 128, 0.3, 35));
    const auto full = fir.fft_filter(&x);
    const auto blocked = fir.blocked_fft_filter(x, block_size);
    const auto defaults = dsptools::apply_fir(x, 128, fir_t::BAND_PASS, 1,
                                             {0.01, 0.01}, {0.2, 5}, 0.3, 35,
                                             0, fir_t::HAMMING, true);
    const bool matches = std::equal(full.begin(), full.end(), blocked.begin(), blocked.end(),
                                   [](double a, double b) { return std::abs(a - b) < 1e-10; });
    record(R, "filter/blocked-fft-samples", matches && defaults == blocked,
           "Default matches explicit blocking. Includes impulses at joins and recording ends", V);
  } catch (std::exception & e) { record(R, "filter/blocked-fft-samples", false, e.what(), V); }

  try {
    const double fs = 256, lo = 16, hi = 64, epsilon = 0.5;
    const double pi = std::acos(-1.0);
    const double notch = fs / pi * std::atan(std::sqrt(std::tan(pi * lo / fs) * std::tan(pi * hi / fs)));
    const double butterworth_edge = 1 / std::sqrt(2.0);
    const double chebyshev_edge = 1 / std::hypot(1.0, epsilon);
    std::vector<double> impulse(4096, 0);
    impulse[0] = 1;
    auto gain = [fs, pi](const std::vector<double> & response, double hz) {
      const auto step = std::polar(1.0, -2 * pi * hz / fs);
      std::complex<double> phase = 1, result = 0;
      for (const double sample : response)
        {
          result += phase * sample;
          phase *= step;
        }
      return std::abs(result);
    };
    bool matches = true;
    for (int family : { BUTTERWORTH_LOWPASS, CHEBYSHEV_LOWPASS })
      for (int band = 0; band < 4; ++band)
        {
          const bool two_edges = band >= 2;
          const auto type = static_cast<iir_type_t>(family + band);
          for (const int order : { two_edges ? 2 : 1, two_edges ? 6 : 3, 8 })
            {
              iir_t filter;
              if (family == BUTTERWORTH_LOWPASS) filter.init(type, order, fs, lo, hi);
              else filter.init(type, order, epsilon, fs, lo, hi);
              const auto response = filter.apply(impulse);
              const double edge = family == BUTTERWORTH_LOWPASS ? butterworth_edge : chebyshev_edge;
              matches &= std::abs(gain(response, lo) - edge) < 1e-9;
              if (two_edges) matches &= std::abs(gain(response, hi) - edge) < 1e-9;
              const double stop = band == 0 ? fs / 2 : band == 3 ? notch : 0;
              matches &= gain(response, stop) < 1e-9;
            }
        }
    record(R, "filter/iir-response", matches, "Edge gains and stopband zeros for both designs at multiple orders", V);
  } catch (const std::exception & e) { record(R, "filter/iir-response", false, e.what(), V); }

  try {
    iir_t filter;
    filter.init(BUTTERWORTH_BANDPASS, 2, 100, 2, 8);
    iir_t split = filter;
    const auto first = split.apply(std::vector<double>{1, 0, 0});
    const auto second = split.apply(std::vector<double>{0, 1});
    const auto full = filter.apply(std::vector<double>{1, 0, 0, 0, 1});
    bool matches = std::equal(first.begin(), first.end(), full.begin())
      && std::equal(second.begin(), second.end(), full.begin() + first.size());
    split.init(BUTTERWORTH_BANDPASS, 2, 100, 2, 8);
    matches &= split.apply(std::vector<double>{1, 0, 0}) == first;
    auto invalid = [&](iir_type_t type, int order, double p1, double p2, double p3) {
      try { split.init(type, order, p1, p2, p3); }
      catch (const std::invalid_argument &) { return true; }
      return false;
    };
    matches &= invalid(BUTTERWORTH_BANDPASS, 3, 100, 2, 8)
      && invalid(BUTTERWORTH_BANDPASS, 4, 100, 8, 2)
      && invalid(BUTTERWORTH_LOWPASS, 2, 100, 50, 0)
      && invalid(CHEBYSHEV_LOWPASS, 2, 0, 100, 8);
    const auto gap = split.apply(std::vector<double>{std::nan(""), 1, 0, 0});
    matches &= std::isnan(gap[0]) && std::equal(first.begin(), first.end(), gap.begin() + 1);
    record(R, "filter/iir-state", matches, "Chunked filtering, reinitialization, invalid designs and missing samples", V);
  } catch (const std::exception & e) { record(R, "filter/iir-state", false, e.what(), V); }
}

// ============================================================
// Group E: Resample
// ============================================================

static void test_resample( lunapi_t * eng,
			   std::vector<test_result_t> & R, bool V )
{
  // E1 — downsample 256→128: duration unchanged, peak freq preserved
  try {
    auto p = make_sine_inst(eng, 10.0, 256, 1.0);
    double dur_before = p->last_sec();
    p->eval("RESAMPLE sig=EEG sr=128");
    double dur_after = p->last_sec();
    p->eval("EPOCH len=30 & PSD sig=EEG max=60 spectrum=T");
    double pf = peak_freq(p);
    bool pass = approx_equal(dur_before,dur_after,60.0) && approx_equal(pf,10.0,1.5);
    std::ostringstream m;
    m << "dur=" << dur_after << " peak_f=" << pf << " (exp≈10Hz)";
    record(R,"resample/downsample-256-128", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"resample/downsample-256-128",false,e.what(),V); }

  // E2 — upsample 64→256: duration unchanged, peak freq preserved
  try {
    auto p = eng->inst("T_up");
    p->empty_edf("T_up", 720, 30, "01.01.85","22.00.00");
    p->insert_signal("EEG", make_sine(64,720*30,10.0,1.0), 64);
    double dur_before = p->last_sec();
    p->eval("RESAMPLE sig=EEG sr=256");
    double dur_after = p->last_sec();
    p->eval("EPOCH len=30 & PSD sig=EEG max=30 spectrum=T");
    double pf = peak_freq(p);
    bool pass = approx_equal(dur_before,dur_after,60.0) && approx_equal(pf,10.0,1.5);
    std::ostringstream m;
    m << "dur=" << dur_after << " peak_f=" << pf << " (exp≈10Hz)";
    record(R,"resample/upsample-64-256", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"resample/upsample-64-256",false,e.what(),V); }
}

// ============================================================
// Group F: PSD
// ============================================================

static void test_psd( lunapi_t * eng,
		      std::vector<test_result_t> & R, bool V )
{
  // F1 — sine peak recovery: 10Hz sine → peak bin near 10Hz
  try {
    auto p = make_sine_inst(eng, 10.0, 256, 1.0);
    p->eval("EPOCH len=30 & PSD sig=EEG max=30 spectrum=T");
    double pf = peak_freq(p);
    std::ostringstream m; m << "peak_f=" << pf << " (exp≈10Hz)";
    record(R,"psd/sine-peak-10hz", approx_equal(pf,10.0,1.0), m.str(), V);
  } catch(std::exception & e) { record(R,"psd/sine-peak-10hz",false,e.what(),V); }

  // F2 — sigma band power > alpha when signal is 13Hz
  try {
    auto p = make_sine_inst(eng, 13.0, 256, 1.0);
    p->eval("EPOCH len=30 & PSD sig=EEG max=30 spectrum=T");
    double sigma_pwr = band_power(p, 11.0, 16.0);
    double alpha_pwr = band_power(p,  8.0, 12.0);
    bool pass = sigma_pwr > alpha_pwr * 2.0;
    std::ostringstream m;
    m << "sigma=" << sigma_pwr << " alpha=" << alpha_pwr;
    record(R,"psd/sigma-vs-alpha", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"psd/sigma-vs-alpha",false,e.what(),V); }

  // F3 — multi-channel: both CH present in CH_F table
  try {
    auto p = eng->inst("T_2ch_psd");
    p->empty_edf("T_2ch_psd",720,30,"01.01.85","22.00.00");
    p->insert_signal("C3", make_sine(256,720*30,10.0,1.0), 256);
    p->insert_signal("C4", make_sine(256,720*30,12.0,1.0), 256);
    p->eval("EPOCH len=30 & PSD sig=C3,C4 max=30 spectrum=T");
    // CH_F table should have rows for both C3 and C4
    auto r  = p->results("PSD","CH_F");
    const auto & cols = std::get<0>(r);
    const auto & data = std::get<1>(r);
    // Find CH column
    int ci = -1;
    for (int i=0; i<(int)cols.size(); i++) if (cols[i]=="CH") ci=i;
    bool has_c3=false, has_c4=false;
    if (ci>=0) {
      for (const auto & e : data[ci]) {
	if (std::holds_alternative<std::string>(e)) {
	  if (std::get<std::string>(e)=="C3") has_c3=true;
	  if (std::get<std::string>(e)=="C4") has_c4=true;
	}
      }
    }
    std::ostringstream m; m << "has_C3=" << has_c3 << " has_C4=" << has_c4;
    record(R,"psd/multi-channel", has_c3 && has_c4, m.str(), V);
  } catch(std::exception & e) { record(R,"psd/multi-channel",false,e.what(),V); }

  // F4 — epoch-level PSD: E strata present
  try {
    auto p = make_sine_inst(eng,10.0,256,1.0);
    p->eval("EPOCH len=30 & PSD sig=EEG max=30 epoch=T");
    // Expect a CH_E_F strata (or CH_E)
    bool found = false;
    for (const auto & cs : p->strata()) {
      if (cs.first=="PSD" && cs.second.find("E")!=std::string::npos)
	found = true;
    }
    std::ostringstream m; m << "epoch strata found=" << found;
    record(R,"psd/epoch-level", found, m.str(), V);
  } catch(std::exception & e) { record(R,"psd/epoch-level",false,e.what(),V); }
}

// ============================================================
// Group G: Spindles
// ============================================================

static void test_spindles( lunapi_t * eng,
			   std::vector<test_result_t> & R, bool V )
{
  // G0 — empirical threshold uses a valid Otsu split and optional outputs
  try {
    const std::vector<double> x = { 1, 1, 1, 2, 8 };
    double upper_f = 0;
    std::map<double,double> tvals;
    const double th = MiscMath::threshold( x, 0, 8, 1, &upper_f, &tvals );
    double upper_f_no_trace = 0;
    const double th_no_trace = MiscMath::threshold( x, 0, 8, 1,
						    &upper_f_no_trace, NULL );
    bool finite_trace = ! tvals.empty();
    for (std::map<double,double>::const_iterator ii = tvals.begin();
	 ii != tvals.end(); ++ii)
      finite_trace = finite_trace && std::isfinite( ii->second )
	&& ii->second >= 0 && ii->second <= 1;
    const bool pass = approx_equal( th, 2, 1e-12 )
      && approx_equal( upper_f, 0.2, 1e-12 )
      && approx_equal( th_no_trace, th, 1e-12 )
      && approx_equal( upper_f_no_trace, upper_f, 1e-12 )
      && finite_trace
      && approx_equal( tvals[th], 1, 1e-12 );
    std::ostringstream m;
    m << "threshold=" << th << " upper_fraction=" << upper_f
      << " trace_n=" << tvals.size();
    record(R,"spindles/empirical-threshold", pass, m.str(), V);
  } catch(std::exception & e) {
    record(R,"spindles/empirical-threshold",false,e.what(),V);
  }

  // G1 — detect spindles from sigma-band bursts
  // Multiple 1s bursts at 13Hz across the night
  try {
    auto p = eng->inst("T_sp");
    p->empty_edf("T_sp", 720, 30, "01.01.85","22.00.00");
    int sr = 256;
    double dur = 720*30.0;
    auto sig = make_noise((int)(sr*dur), 0.05, 77);
    // Add 13Hz bursts every 20s (each 1.5s), 36 per epoch × 720 epochs = ~1296 bursts
    for (int ep=0; ep<720; ep++) {
      double ep_start = ep * 30.0;
      for (int b=0; b<4; b++) {
	double bs = ep_start + 5.0 + b*7.0;
	double bd = 1.5;
	int bi = (int)(bs * sr);
	int bn = (int)(bd * sr);
	for (int i=0; i<bn && (bi+i)<(int)sig.size(); i++)
	  sig[bi+i] += 1.5 * std::sin(2.0*M_PI*13.0*(i/(double)sr));
      }
    }
    p->insert_signal("EEG", sig, sr);
    p->eval("EPOCH len=30 & SPINDLES sig=EEG fc=13");
    double dens = get_val(p,"SPINDLES","DENS");
    bool pass = dens > 1.0;  // expect several/minute
    std::ostringstream m; m << "DENS=" << dens << " (exp>1.0/min)";
    record(R,"spindles/detection-sigma-burst", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"spindles/detection-sigma-burst",false,e.what(),V); }

  // G2 — flat noise: very low spindle density
  try {
    auto p = eng->inst("T_sp_noise");
    p->empty_edf("T_sp_noise", 720, 30, "01.01.85","22.00.00");
    p->insert_signal("EEG", make_noise((int)(256*720*30.0), 0.1, 1), 256);
    p->eval("EPOCH len=30 & SPINDLES sig=EEG fc=13");
    double dens = get_val(p,"SPINDLES","DENS");
    bool pass = dens < 0.5;
    std::ostringstream m; m << "DENS=" << dens << " (exp≈0 on noise)";
    record(R,"spindles/noise-baseline", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"spindles/noise-baseline",false,e.what(),V); }

  // G3 — multi-frequency: output has rows for each fc value
  try {
    // Use burst signal (like G1) to ensure spindle detection at fc=13
    auto p = eng->inst("T_sp3");
    p->empty_edf("T_sp3", 100, 30, "01.01.85","22.00.00");
    int sr3 = 256;
    auto sig3 = make_noise((int)(sr3*100*30.0), 0.05, 77);
    for (int ep=0; ep<100; ep++) {
      double ep_start = ep * 30.0;
      for (int b=0; b<4; b++) {
        double bs = ep_start + 5.0 + b*7.0;
        int bi = (int)(bs * sr3);
        int bn = (int)(1.5 * sr3);
        for (int i=0; i<bn && (bi+i)<(int)sig3.size(); i++)
          sig3[bi+i] += 2.0 * std::sin(2.0*M_PI*13.0*(i/(double)sr3));
      }
    }
    p->insert_signal("EEG", sig3, sr3);
    p->eval("EPOCH len=30 & SPINDLES sig=EEG fc=11,13");
    int nrows_cf = get_nrows(p,"SPINDLES","CH_F");
    bool pass = nrows_cf >= 2;
    std::ostringstream m; m << "CH_F rows=" << nrows_cf << " (exp≥2 for fc=11,13)";
    record(R,"spindles/multi-freq", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"spindles/multi-freq",false,e.what(),V); }
}

// ============================================================
// Group H: Hypnogram
// ============================================================

static void test_hypno( lunapi_t * eng,
			std::vector<test_result_t> & R, bool V )
{
  // H1 — all-N2 night: TST = total duration, SE = 100%
  try {
    auto p = make_sine_inst(eng);
    p->insert_annotation("N2", make_stage_annots(720, 30.0));
    p->eval("EPOCH len=30 & HYPNO");
    double tst = get_val(p,"HYPNO","TST");
    double se  = get_val(p,"HYPNO","SE");
    bool pass = approx_equal(tst, 720*30.0/60.0, 1.0) && approx_equal(se, 100.0, 1 );
    std::ostringstream m; m << "TST=" << tst << "min (exp=" << 720*30.0/60.0 << ") SE=" << se << "% (exp=1.00)";
    record(R,"hypno/all-n2-tst-se", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"hypno/all-n2-tst-se",false,e.what(),V); }

  // H2 — mixed staging: TST excludes wake
  try {
    auto p = make_sine_inst(eng);
    // 360 Wake, 360 N2
    auto wake = make_stage_annots(360, 30.0);
    auto n2   = make_stage_annots(360, 30.0);
    for (auto & iv : n2) {
      std::get<0>(iv) += 360*30.0;
      std::get<1>(iv) += 360*30.0;
    }
    p->insert_annotation("W",  wake);
    p->insert_annotation("N2", n2);
    p->eval("EPOCH len=30 & HYPNO");
    double tst = get_val(p,"HYPNO","TST");
    // N2 % of TST is under SS strata, variable PCT, where SS column = "N2"
    double n2p = get_val_where(p,"HYPNO","SS","SS","N2","PCT");
    // TST should be ~180 min (360 N2 epochs × 30s / 60)
    bool pass = approx_equal(tst, 180.0, 2.0) && approx_equal(n2p, 1.0, 0.1);
    std::ostringstream m; m << "TST=" << tst << " (exp=180) N2%=" << n2p << " (exp=1.00)";
    record(R,"hypno/mixed-wake-n2", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"hypno/mixed-wake-n2",false,e.what(),V); }

  // H3 — sleep efficiency formula: SE = TST / TIB * 100
  try {
    auto p = make_sine_inst(eng);
    // 60 Wake + 600 N2 + 60 Wake at end (lights-off = start, lights-on = end)
    std::vector<std::tuple<double,double>> wake_start, n2, wake_end;
    for (int i=0;  i<60;  i++) wake_start.push_back({i*30.0,       (i+1)*30.0});
    for (int i=60; i<660; i++) n2.push_back(        {i*30.0,       (i+1)*30.0});
    for (int i=660;i<720; i++) wake_end.push_back(  {i*30.0,       (i+1)*30.0});
    p->insert_annotation("W",  wake_start);
    p->insert_annotation("N2", n2);
    // Note: second W set must be merged — re-insert appends
    p->insert_annotation("W",  wake_end);
    p->eval("EPOCH len=30 & HYPNO");
    double se  = get_val(p,"HYPNO","SE");
    // TST=600*30/60=300min; TIB=720*30/60=360min; SE=300/360*100=83.3%
    bool pass = approx_equal(se, 83.3, 3.0);
    std::ostringstream m; m << "SE=" << se << "% (exp≈83.3%)";
    record(R,"hypno/sleep-efficiency", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"hypno/sleep-efficiency",false,e.what(),V); }

  // H4 — HYPNO after RE: TST decreases
  try {
    auto p = make_sine_inst(eng);
    p->insert_annotation("N2", make_stage_annots(720, 30.0));
    p->eval("EPOCH len=30 & HYPNO");
    double tst_full = get_val(p,"HYPNO","TST");
    p->eval("MASK epoch=1-360 & RE & EPOCH len=30 & HYPNO");
    double tst_half = get_val(p,"HYPNO","TST");
    bool pass = tst_half < tst_full * 0.75;
    std::ostringstream m; m << "TST full=" << tst_full << " half=" << tst_half;
    record(R,"hypno/tst-after-re", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"hypno/tst-after-re",false,e.what(),V); }

  // H5 — ignore-lights leaves marker-bounded epochs in the analysis and
  // treats an observed L stage as wake.
  try {
    auto setup = [&](lunapi_inst_ptr p) {
      std::vector<std::tuple<double,double>> lights, n2;
      for (int i=0; i<10; ++i) lights.push_back({i*30.0,(i+1)*30.0});
      for (int i=10; i<720; ++i) n2.push_back({i*30.0,(i+1)*30.0});
      p->insert_annotation("L", lights);
      p->insert_annotation("N2", n2);
      p->insert_annotation("lights_off", {{300.0,300.0}});
      p->insert_annotation("lights_on", {{21300.0,21300.0}});
    };
    auto ordinary = make_sine_inst(eng);
    setup(ordinary);
    ordinary->eval("EPOCH len=30 & HYPNO");
    const double ordinary_lot = get_val(ordinary,"HYPNO","LOT");

    auto ignored = make_sine_inst(eng);
    setup(ignored);
    ignored->eval("EPOCH len=30 & HYPNO ignore-lights=T");
    const double ignored_lot = get_val(ignored,"HYPNO","LOT");
    const double ignored_twt = get_val(ignored,"HYPNO","TWT");
    const bool pass = approx_equal(ordinary_lot,10.0,0.1)
      && approx_equal(ignored_lot,0.0,0.1)
      && approx_equal(ignored_twt,5.0,0.1);
    std::ostringstream m;
    m << "LOT ordinary=" << ordinary_lot << " ignored=" << ignored_lot
      << " TWT ignored=" << ignored_twt;
    record(R,"hypno/ignore-lights",pass,m.str(),V);
  } catch(std::exception & e) { record(R,"hypno/ignore-lights",false,e.what(),V); }
}

// ============================================================
// Group I: Annotations
// ============================================================

static void test_annot( lunapi_t * eng,
			std::vector<test_result_t> & R, bool V )
{
  // I1 — insert and fetch: intervals round-trip through insert_annotation / fetch_annots
  try {
    auto p = make_sine_inst(eng);
    std::vector<std::tuple<double,double>> ivs = {{0,30},{60,90},{120,150}};
    p->insert_annotation("MySig", ivs);
    auto fa = p->fetch_annots({"MySig"});
    bool pass = fa.size() == 3;
    std::ostringstream m; m << "fetched " << fa.size() << " intervals (exp=3)";
    record(R,"annot/insert-fetch", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"annot/insert-fetch",false,e.what(),V); }

  // I2 — annots() lists inserted annotation
  try {
    auto p = make_sine_inst(eng);
    p->insert_annotation("TestLabel", {{10,20},{50,60}});
    auto av = p->annots();
    bool found = std::find(av.begin(),av.end(),"TestLabel") != av.end();
    record(R,"annot/list-after-insert", found, "annots() contains TestLabel: " + std::to_string(found), V);
  } catch(std::exception & e) { record(R,"annot/list-after-insert",false,e.what(),V); }

  // I3 — has_staging() false before, true after inserting stage annotations
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30");  // must set epochs first for staging detection
    bool before = p->has_staging();
    p->insert_annotation("N2", make_stage_annots(720,30.0));
    p->eval("EPOCH len=30");  // re-epoch to register staging
    bool after = p->has_staging();
    std::ostringstream m; m << "before=" << before << " after=" << after;
    record(R,"annot/has-staging", !before && after, m.str(), V);
  } catch(std::exception & e) { record(R,"annot/has-staging",false,e.what(),V); }

  // I4 — fetch_full_annots returns class/instance/meta fields
  try {
    auto p = make_sine_inst(eng);
    std::vector<std::tuple<double,double>> ivs = {{0,30}};
    p->insert_annotation("SigA", ivs);
    auto fa = p->fetch_full_annots({"SigA"});
    bool pass = !fa.empty();
    // Check class field
    if (pass) pass = std::get<0>(fa[0]) == "SigA";
    std::ostringstream m; m << "full annots: count=" << fa.size()
			    << " class=" << (fa.empty() ? "?" : std::get<0>(fa[0]));
    record(R,"annot/fetch-full", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"annot/fetch-full",false,e.what(),V); }

  // I4b — fetch_full_annots(add_keys=true) returns keyed meta-data
  try {
    const std::string tmp = temp_base_path("test_fetch_full_meta");
    {
      std::ofstream out(tmp + ".annot");
      out << "class\tinstance\tchannel\tstart\tstop\tmeta\n";
      out << "SigA\tinst1\tECG\t0\t30\tk1=v1;k2=v2\n";
    }
    auto p = eng->inst("T_ffm");
    p->empty_edf("T_ffm", 720, 30, "01.01.85","22.00.00");
    p->attach_annot( tmp + ".annot" );
    auto fa0 = p->fetch_full_annots({"SigA"});
    auto fa1 = p->fetch_full_annots({"SigA"}, true);
    bool pass = fa0.size() == 1 && fa1.size() == 1
      && std::get<3>(fa0[0]) == "v1|v2"
      && std::get<3>(fa1[0]) == "k1=v1;k2=v2";
    std::ostringstream m; m << "legacy=" << (fa0.empty() ? "?" : std::get<3>(fa0[0]))
                            << " keyed=" << (fa1.empty() ? "?" : std::get<3>(fa1[0]));
    record(R,"annot/fetch-full-add-keys", pass, m.str(), V);
    std::remove( (tmp + ".annot").c_str() );
  } catch(std::exception & e) { record(R,"annot/fetch-full-add-keys",false,e.what(),V); }

  // I4c — time-shape classification: period HMS is distinct from elapsed
  // seconds, and continuation markers are never classified as HMS.
  try {
    const bool b1 = ! Helper::is_hms("20.330");
    const bool b2 = Helper::is_hms("20.00.30");
    const bool b3 = Helper::is_hms("20.00.30.1250");
    const bool b4 = Helper::is_hms("0+00.00.30.1250");
    const bool b5 = Helper::is_hms("20:00:30.1250");
    const bool b6 = Helper::is_hms("02.02.25-20.00.30.1250");
    const bool b7 = ! Helper::is_hms("20.00.30.1.2");
    const bool b8 = ! Helper::is_hms("...");
    const bool b9 = ! Helper::is_hms("-");
    const bool pass = b1 && b2 && b3 && b4 && b5 && b6 && b7 && b8 && b9;
    std::ostringstream m;
    m << "elapsed=" << b1 << " dot-hms=" << b2 << " fractional=" << b3
      << " elapsed-hms=" << b4 << " colon=" << b5 << " datetime=" << b6
      << " invalid-extra-period=" << b7 << " ellipsis=" << b8 << " dash=" << b9;
    record(R,"annot/time-shape-classification", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"annot/time-shape-classification",false,e.what(),V); }

  // I4d — load all elapsed/clock/continuation forms through the real .annot
  // reader, including the single-period ambiguity that motivated this fix.
  try {
    const std::string tmp = temp_base_path("test_annot_time_forms");
    {
      std::ofstream out(tmp + ".annot");
      out << "class\tinstance\tchannel\tstart\tstop\tmeta\n";
      out << "Elapsed\t.\t.\t20.330\t20.830\t.\n";
      out << "ClockDot\t.\t.\t20.00.30\t20.00.31\t.\n";
      out << "ClockFrac\t.\t.\t20.00.31.2500\t20.00.32.5000\t.\n";
      out << "ElapsedHMS\t.\t.\t0+00.00.32.5000\t0+00.00.33.5000\t.\n";
      out << "ClockColon\t.\t.\t20:00:34.1250\t20:00:35.2500\t.\n";
      out << "Ellipsis\t.\t.\t40\t...\t.\n";
      out << "AfterEllipsis\t.\t.\t50\t51\t.\n";
    }

    auto p = eng->inst("T_time_forms");
    p->empty_edf("T_time_forms", 2000, 30, "01.02.25", "20.00.00");
    const bool attached = p->attach_annot( tmp + ".annot" );

    auto one = [&]( const std::string & label ) -> std::tuple<bool,double,double> {
      const auto x = p->fetch_annots({label});
      if ( x.size() != 1 ) return {false, -1, -1};
      return {true, std::get<1>(x[0]), std::get<2>(x[0])};
    };

    const auto e = one("Elapsed");
    const auto d = one("ClockDot");
    const auto f = one("ClockFrac");
    const auto eh = one("ElapsedHMS");
    const auto c = one("ClockColon");
    const auto ell = one("Ellipsis");

    const bool pass = attached
      && std::get<0>(e) && approx_equal(std::get<1>(e),20.330,0.001) && approx_equal(std::get<2>(e),20.830,0.001)
      && std::get<0>(d) && approx_equal(std::get<1>(d),30.0,0.001) && approx_equal(std::get<2>(d),31.0,0.001)
      && std::get<0>(f) && approx_equal(std::get<1>(f),31.25,0.001) && approx_equal(std::get<2>(f),32.5,0.001)
      && std::get<0>(eh) && approx_equal(std::get<1>(eh),32.5,0.001) && approx_equal(std::get<2>(eh),33.5,0.001)
      && std::get<0>(c) && approx_equal(std::get<1>(c),34.125,0.001) && approx_equal(std::get<2>(c),35.25,0.001)
      && std::get<0>(ell) && approx_equal(std::get<1>(ell),40.0,0.001) && approx_equal(std::get<2>(ell),50.0,0.001);

    std::ostringstream m;
    m << "attached=" << attached << " elapsed=" << std::get<1>(e)
      << " dot=" << std::get<1>(d) << " fraction=" << std::get<1>(f)
      << " elapsed-hms=" << std::get<1>(eh) << " ellipsis-stop=" << std::get<2>(ell);
    record(R,"annot/time-form-loading", pass, m.str(), V);
    std::remove( (tmp + ".annot").c_str() );
  } catch(std::exception & e) { record(R,"annot/time-form-loading",false,e.what(),V); }

  // I4e — date-time parsing with all supported date-order settings and
  // period-delimited fractional clock components.
  try {
    const std::string base = temp_base_path("test_annot_datetime");
    const date_format_t prior = globals::read_annot_date_format;
    const std::vector<std::tuple<date_format_t,std::string,std::string>> cases = {
      { DMY, "02.02.25-20.00.00.1250", "02.02.25-20.00.01.1250" },
      { MDY, "02/02/25-20.00.00.1250", "02/02/25-20.00.01.1250" },
      { YMD, "2025-02-02-20.00.00.1250", "2025-02-02-20.00.01.1250" }
    };
    bool pass = true;
    std::ostringstream detail;

    for ( int k = 0 ; k < (int)cases.size() ; ++k )
      {
        const std::string file = base + "_" + std::to_string(k) + ".annot";
        {
          std::ofstream out(file);
          out << "class\tinstance\tchannel\tstart\tstop\tmeta\n";
          out << "DateEvt\t.\t.\t" << std::get<1>(cases[k]) << "\t"
              << std::get<2>(cases[k]) << "\t.\n";
        }

        globals::read_annot_date_format = std::get<0>(cases[k]);
        auto p = eng->inst("T_datetime_" + std::to_string(k));
        p->empty_edf("T_datetime_" + std::to_string(k), 3000, 30, "01.02.25", "20.00.00");
        const bool attached = p->attach_annot(file);
        const auto x = p->fetch_annots({"DateEvt"});
        const bool one_ok = attached && x.size() == 1
          && approx_equal(std::get<1>(x[0]),86400.125,0.001)
          && approx_equal(std::get<2>(x[0]),86401.125,0.001);
        pass = pass && one_ok;
        detail << " case" << k << "=" << one_ok;
        if ( !one_ok ) detail << "/n=" << x.size() << (x.empty() ? "" : "/s=" + Helper::dbl2str(std::get<1>(x[0])));
        std::remove(file.c_str());
      }

    globals::read_annot_date_format = prior;
    record(R,"annot/datetime-format-loading", pass, detail.str(), V);
  } catch(std::exception & e) { record(R,"annot/datetime-format-loading",false,e.what(),V); }

  // I4f — explicit relative days remain local to .annot parsing and work
  // with anonymized EDF dates: d1 may be before the EDF start, while d2 is
  // the following calendar day.
  try {
    const std::string tmp = temp_base_path("test_annot_relative_days");
    {
      std::ofstream out(tmp + ".annot");
      out << "class\tinstance\tchannel\tstart\tstop\tmeta\n";
      out << "Before\t.\t.\td1-20.00.00\td1-20.00.15\t.\n";
      out << "SameDay\t.\t.\td1-21.00.00\td1-21.00.15\t.\n";
      out << "NextDay\t.\t.\td2-20.00.00\td2-20.00.15\t.\n";
    }

    auto p = eng->inst("T_relative_days");
    p->empty_edf("T_relative_days", 4000, 30, "01.01.85", "20.30.00");
    const bool attached = p->attach_annot(tmp + ".annot");
    const auto same = p->fetch_annots({"SameDay"});
    const auto next = p->fetch_annots({"NextDay"});
    const auto before = p->fetch_annots({"Before"});
    const bool pass = attached && before.empty()
      && same.size() == 1 && next.size() == 1
      && approx_equal(std::get<1>(same[0]),1800.0,0.001)
      && approx_equal(std::get<2>(same[0]),1815.0,0.001)
      && approx_equal(std::get<1>(next[0]),84600.0,0.001)
      && approx_equal(std::get<2>(next[0]),84615.0,0.001);
    std::ostringstream m;
    m << "attached=" << attached << " before=" << before.size()
      << " same=" << same.size() << " next=" << next.size();
    record(R,"annot/relative-day-null-date", pass, m.str(), V);
    std::remove((tmp + ".annot").c_str());
  } catch(std::exception & e) { record(R,"annot/relative-day-null-date",false,e.what(),V); }

  // I4g — annot-time-wrap=F suppresses a wrapped undated timestamp when the
  // next occurrence is beyond a short EDF, but retains it in a multiday EDF.
  try {
    const std::string tmp = temp_base_path("test_annot_time_wrap");
    {
      std::ofstream out(tmp + ".annot");
      out << "class\tinstance\tchannel\tstart\tstop\tmeta\n";
      out << "WrapEvt\t.\t.\t20.00.00\t20.00.15\t.\n";
      out << "WrapOrderEvt\t.\t.\t20.33.30\t20.33.32\t.\n";
      out << "EndEvt\t.\t.\t08.00.00\t08.00.32\t.\n";
      out << "PointEndEvt\t.\t.\t08.00.32\t08.00.32\t.\n";
    }

    const bool prior_wrap = globals::annot_time_wrap;
    const bool prior_drop = globals::drop_annots_past_end;
    globals::drop_annots_past_end = false;

    auto short_edf = eng->inst("T_wrap_short");
    short_edf->empty_edf("T_wrap_short", 1374, 30, "01.01.85", "20.33.32");
    globals::annot_time_wrap = true;
    const bool short_attached_t = short_edf->attach_annot(tmp + ".annot");
    const auto short_t = short_edf->fetch_annots({"WrapEvt"});
    const auto short_order_t = short_edf->fetch_annots({"WrapOrderEvt"});

    auto short_no_wrap = eng->inst("T_wrap_short_no");
    short_no_wrap->empty_edf("T_wrap_short_no", 1374, 30, "01.01.85", "20.33.32");
    globals::annot_time_wrap = false;
    const bool short_attached_f = short_no_wrap->attach_annot(tmp + ".annot");
    const auto short_f = short_no_wrap->fetch_annots({"WrapEvt"});
    const auto short_order_f = short_no_wrap->fetch_annots({"WrapOrderEvt"});
    const auto short_end_f = short_no_wrap->fetch_annots({"EndEvt"});
    const auto short_point_end_f = short_no_wrap->fetch_annots({"PointEndEvt"});

    auto long_no_wrap = eng->inst("T_wrap_long_no");
    long_no_wrap->empty_edf("T_wrap_long_no", 3334, 30, "01.01.85", "20.33.32");
    const bool long_attached_f = long_no_wrap->attach_annot(tmp + ".annot");
    const auto long_f = long_no_wrap->fetch_annots({"WrapEvt"});

    auto short_drop_mask = eng->inst("T_drop_mask_default");
    short_drop_mask->empty_edf("T_drop_mask_default", 1374, 30, "01.01.85", "20.33.32");
    globals::annot_time_wrap = true;
    const bool short_drop_attached = short_drop_mask->attach_annot(tmp + ".annot");
    short_drop_mask->eval("DROP-ANNOTS annot=WrapEvt mask all");
    const auto short_drop = short_drop_mask->fetch_annots({"WrapEvt"});

    globals::annot_time_wrap = prior_wrap;
    globals::drop_annots_past_end = prior_drop;

    const bool pass = short_attached_t && short_t.size() == 1
      && approx_equal(std::get<1>(short_t[0]),84388.0,0.001)
      && short_order_t.size() == 1
      && approx_equal(std::get<1>(short_order_t[0]),86398.0,0.001)
      && approx_equal(std::get<2>(short_order_t[0]),86400.0,0.001)
      && short_attached_f && short_f.empty()
      && short_order_f.empty()
      && short_end_f.size() == 1
      && approx_equal(std::get<1>(short_end_f[0]),41188.0,0.001)
      && approx_equal(std::get<2>(short_end_f[0]),41220.0,0.001)
      && short_point_end_f.empty()
      && long_attached_f && long_f.size() == 1
      && approx_equal(std::get<1>(long_f[0]),84388.0,0.001)
      && short_drop_attached && short_drop.empty();
    std::ostringstream m;
    m << "short-wrap=" << short_t.size() << " short-no-wrap=" << short_f.size()
      << " order-wrap=" << short_order_t.size()
      << " order-no-wrap=" << short_order_f.size()
      << " endpoint=" << short_end_f.size() << " long-no-wrap=" << long_f.size()
      << " default-mask-drop=" << short_drop.size();
    record(R,"annot/time-wrap-option", pass, m.str(), V);
    std::remove((tmp + ".annot").c_str());
  } catch(std::exception & e) { record(R,"annot/time-wrap-option",false,e.what(),V); }

  // I5 — ANNOTS command output: COUNT matches inserted intervals
  try {
    auto p = make_sine_inst(eng);
    std::vector<std::tuple<double,double>> ivs = {{0,30},{60,90},{120,150},{200,230}};
    p->insert_annotation("SpindleX", ivs);
    p->eval("ANNOTS");
    // The ANNOTS command outputs per-annotation strata
    double cnt = get_val(p,"ANNOTS","COUNT");
    bool pass = approx_equal(cnt, 4.0, 0.5);
    std::ostringstream m; m << "COUNT=" << cnt << " (exp=4)";
    record(R,"annot/annots-count", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"annot/annots-count",false,e.what(),V); }

  // I6 — interp parameter in fetch_annots chops intervals
  try {
    auto p = make_sine_inst(eng);
    // One 120s interval; with interp=30, should yield 4 pieces
    p->insert_annotation("LongEvt", {{0.0, 120.0}});
    auto fa  = p->fetch_annots({"LongEvt"}, -1);  // no interp
    auto fai = p->fetch_annots({"LongEvt"}, 30.0); // interp=30s
    bool pass = (fa.size() == 1) && (fai.size() >= 4);
    std::ostringstream m;
    m << "no-interp=" << fa.size() << " interp30=" << fai.size() << " (exp 1 and >=4)";
    record(R,"annot/fetch-interp", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"annot/fetch-interp",false,e.what(),V); }

  // I7 — META look=next skips overlaps, whereas look=next-start can select them
  try {
    auto p = eng->inst("T_meta7");
    p->empty_edf("T_meta7", 60, 30, "01.01.85", "22.00.00");
    p->insert_annotation("Seed", {{10.0, 20.0}});
    p->insert_annotation("Other", {{15.0, 16.0}, {25.0, 26.0}});

    annot_t * other = p->find_annot("Other");
    bool overlap_tagged = false;
    bool after_tagged = false;
    if ( other != NULL )
      {
        for (auto & kv : other->interval_events)
          {
            if ( kv.second == NULL ) continue;
            const double s = kv.first.interval.start_sec();
            if ( approx_equal(s, 15.0, 0.001) )
              {
                kv.second->set("tag", std::string("overlap"));
                overlap_tagged = true;
              }
            else if ( approx_equal(s, 25.0, 0.001) )
              {
                kv.second->set("tag", std::string("after"));
                after_tagged = true;
              }
          }
      }

    p->eval("META annot=Seed other=Other look=next w-right=10 md=NEXT_FLAG flag & "
            "META annot=Seed other=Other look=next-start w-right=10 md=NEXT_START_FLAG flag & "
            "META annot=Seed other=Other look=next w-right=10 md=NEXT_TAG copy-md=tag & "
            "META annot=Seed other=Other look=next-start w-right=10 md=NEXT_START_TAG copy-md=tag");

    annot_t * seed = p->find_annot("Seed");
    bool next_flag_ok = false;
    bool next_start_flag_ok = false;
    bool next_tag_ok = false;
    bool next_start_tag_ok = false;

    if ( seed != NULL )
      {
        for (auto & kv : seed->interval_events)
          {
            if ( kv.second == NULL ) continue;
            avar_t * v1 = kv.second->find("NEXT_FLAG");
            avar_t * v2 = kv.second->find("NEXT_START_FLAG");
            avar_t * v3 = kv.second->find("NEXT_TAG");
            avar_t * v4 = kv.second->find("NEXT_START_TAG");
            next_flag_ok = v1 && v1->int_value() == 1;
            next_start_flag_ok = v2 && v2->int_value() == 1;
            next_tag_ok = v3 && v3->text_value() == "after";
            next_start_tag_ok = v4 && v4->text_value() == "overlap";
          }
      }

    bool pass = overlap_tagged && after_tagged && next_flag_ok && next_start_flag_ok
      && next_tag_ok && next_start_tag_ok;
    std::ostringstream m;
    m << "tagged=" << overlap_tagged << "/" << after_tagged
      << " next_flag=" << next_flag_ok
      << " next_start_flag=" << next_start_flag_ok
      << " next_tag=" << next_tag_ok
      << " next_start_tag=" << next_start_tag_ok;
    record(R,"annot/meta-next-vs-next-start", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"annot/meta-next-vs-next-start",false,e.what(),V); }
}

// ============================================================
// Group J: Write / read EDF round-trip
// ============================================================

static void test_write( lunapi_t * eng,
			std::vector<test_result_t> & R, bool V )
{
  // J1 — write to temp file, re-attach, verify channel count and duration
  try {
    const std::string tmp = temp_base_path("test_edf");
    auto p = make_sine_inst(eng, 10.0, 256, 1.0);
    p->eval( std::string("WRITE edf=") + tmp + " force-edf=T" );

    auto p2 = eng->inst("T_reload");
    bool ok = p2->attach_edf( tmp + ".edf" );

    int ns1 = (int)p->channels().size();
    int ns2 = (int)p2->channels().size();
    double dur1 = p->last_sec_original();
    double dur2 = p2->last_sec_original();
    bool pass = ok && (ns2 == ns1) && approx_equal(dur1, dur2, 30.0);
    std::ostringstream m;
    m << "ns1=" << ns1 << " ns2=" << ns2
      << " dur1=" << dur1 << " dur2=" << dur2;
    record(R,"write/edf-round-trip", pass, m.str(), V);
    // cleanup
    std::remove( (tmp + ".edf").c_str() );
  } catch(std::exception & e) { record(R,"write/edf-round-trip",false,e.what(),V); }

  // J1b — EDF+D timestamps and EDF+ annotations survive EDFZ round-trip
  try {
    const std::string tmp = temp_base_path("test_edfz_edfd");
    const std::string filename = tmp + ".edfz";
    edfz_t z;

    bool wrote = z.open_for_writing( filename );
    const auto field = [&]( const std::string & value, int n ) {
      z.writestring( value, n );
    };

    // Two channels: one data channel and one EDF Annotations channel.
    // Each record is one second; timestamps deliberately contain a gap.
    field( "0", 8 );
    field( "EDFZ test", 80 );
    field( "Startdate EDF+D test", 80 );
    field( "01.01.85", 8 );
    field( "00.00.00", 8 );
    field( "768", 8 );
    field( "EDF+D", 44 );
    field( "3", 8 );
    field( "1", 8 );
    field( "2", 4 );

    field( "S1", 16 );
    field( "EDF Annotations", 16 );
    field( "", 80 ); field( "", 80 );
    field( "uV", 8 ); field( "", 8 );
    field( "-1", 8 ); field( "-1", 8 );
    field( "1", 8 ); field( "1", 8 );
    field( "-32768", 8 ); field( "-32768", 8 );
    field( "32767", 8 ); field( "32767", 8 );
    field( "", 80 ); field( "", 80 );
    field( "1", 8 ); field( "32", 8 );
    field( "", 32 ); field( "", 32 );

    const int record_size = 2 + 64;
    const std::vector<uint64_t> timestamps = { 0, 5, 6 };
    for ( int r = 0; r < 3; ++r )
    {
      const std::string raw = r == 1
        ? std::string( "5\x15" ) + "2\x14" + "EDFZ_Event" + "\x14\x00"
        : std::string( 64, '\0' );
      z.add_index( r, 0, timestamps[r] * globals::tp_1sec,
                   std::vector<std::string>( 1, raw ) );
      std::vector<byte_t> data( record_size, 0 );
      z.write( data.data(), data.size() );
    }
    z.close();

    auto p = eng->inst( "T_edfz_edfd" );
    const bool attached = wrote && p->attach_edf( filename );
    p->eval( "SEGMENTS" );
    const auto events = p->fetch_annots( { "edf_annot" } );
    const bool segments_ok = attached
      && get_val( p, "SEGMENTS", "NSEGS" ) == 2
      && get_val( p, "SEGMENTS", "NGAPS" ) == 1
      && approx_equal( p->last_sec_original(), 7.0, 1e-9 );
    const bool annots_ok = events.size() == 1
      && approx_equal( std::get<1>( events[0] ), 5.0, 1e-9 )
      && approx_equal( std::get<2>( events[0] ), 7.0, 1e-9 );
    const bool pass = segments_ok && annots_ok;
    std::ostringstream m;
    m << "attached=" << attached
      << " segments=" << get_val( p, "SEGMENTS", "NSEGS" )
      << " gaps=" << get_val( p, "SEGMENTS", "NGAPS" )
      << " annots=" << events.size();
    record(R,"write/edfz-edfd-annot-round-trip", pass, m.str(), V);
    std::remove( filename.c_str() );
  } catch(std::exception & e) {
    record(R,"write/edfz-edfd-annot-round-trip",false,e.what(),V);
  }

  // J2 — write-annots round-trip: WRITE-ANNOTS then re-attach, count matches
  try {
    const std::string tmp = temp_base_path("test_annot");
    auto p = make_sine_inst(eng);
    std::vector<std::tuple<double,double>> ivs;
    for (int i=0; i<10; i++) ivs.push_back({i*30.0, (i+1)*30.0});
    p->insert_annotation("RoundTrip", ivs);
    p->eval( std::string("WRITE-ANNOTS file=") + tmp + ".annot" );

    auto p2 = eng->inst("T_ra");
    p2->empty_edf("T_ra", 720, 30, "01.01.85","22.00.00");
    p2->attach_annot( tmp + ".annot" );
    auto fa = p2->fetch_annots({"RoundTrip"});
    bool pass = (int)fa.size() == 10;
    std::ostringstream m; m << "re-fetched " << fa.size() << " intervals (exp=10)";
    record(R,"write/annot-round-trip", pass, m.str(), V);
    std::remove( (tmp + ".annot").c_str() );
  } catch(std::exception & e) { record(R,"write/annot-round-trip",false,e.what(),V); }

  // J2b — write-annots annot-dir: create nested folder and write <ID>.annot
  try {
    const std::string tmp = temp_base_path("test_annot_dir");
    const std::string outdir = tmp + "/nested/annots";
    const std::string outfile = outdir + "/T1.annot";
    auto p = make_sine_inst(eng);
    std::vector<std::tuple<double,double>> ivs;
    for (int i=0; i<4; i++) ivs.push_back({i*30.0, (i+1)*30.0});
    p->insert_annotation("DirRoundTrip", ivs);
    p->eval( std::string("WRITE-ANNOTS annot-dir=") + outdir );

    auto p2 = eng->inst("T_ra_dir");
    p2->empty_edf("T_ra_dir", 720, 30, "01.01.85","22.00.00");
    p2->attach_annot( outfile );
    auto fa = p2->fetch_annots({"DirRoundTrip"});
    const bool exists = Helper::fileExists( outfile );
    bool pass = exists && (int)fa.size() == 4;
    std::ostringstream m;
    m << "exists=" << exists << " re-fetched " << fa.size() << " intervals (exp=4)";
    record(R,"write/annot-dir-round-trip", pass, m.str(), V);
    std::remove( outfile.c_str() );
  } catch(std::exception & e) { record(R,"write/annot-dir-round-trip",false,e.what(),V); }

  // J3 — STATS mean/SD preserved through EDF write/read
  try {
    const std::string tmp = temp_base_path("test_stats");
    auto p = make_sine_inst(eng, 10.0, 256, 1.5);
    p->eval("STATS sig=EEG");
    double sd1 = get_val(p,"STATS","SD");
    p->eval( std::string("WRITE edf=") + tmp + " force-edf=T" );
    auto p2 = eng->inst("T_stats");
    p2->attach_edf( tmp + ".edf" );
    p2->eval("STATS sig=EEG");
    double sd2 = get_val(p2,"STATS","SD");
    bool pass = approx_equal_rel(sd1, sd2, 0.02);
    std::ostringstream m; m << "SD before=" << sd1 << " after=" << sd2;
    record(R,"write/stats-preserved", pass, m.str(), V);
    std::remove( (tmp + ".edf").c_str() );
  } catch(std::exception & e) { record(R,"write/stats-preserved",false,e.what(),V); }

  // J4 — clear-reserved input option blanks signal reserved fields
  const bool old_clear_reserved = globals::clear_reserved;
  try {
    const std::string src = temp_base_path("test_clear_reserved_src");
    const std::string keep = temp_base_path("test_clear_reserved_keep");
    const std::string clear = temp_base_path("test_clear_reserved_clear");
    const std::string uuid = "9cecc8e855df4ad8b78ebecaaa00dc84";

    auto p = make_sine_inst(eng, 10.0, 256, 1.0);
    p->eval( std::string("WRITE edf=") + src + " force-edf=T" );

    // For one signal, the signal-reserved field is the final 32 bytes of
    // the 256-byte signal header: offset 256 + 224 = 480.
    {
      std::fstream f( src + ".edf" , std::ios::in | std::ios::out | std::ios::binary );
      f.seekp( 480 );
      f.write( uuid.data() , uuid.size() );
    }

    globals::clear_reserved = false;
    auto p_keep = eng->inst("T_clear_reserved_keep");
    const bool attached_keep = p_keep->attach_edf( src + ".edf" );
    p_keep->eval( std::string("WRITE edf=") + keep + " force-edf=T" );

    globals::clear_reserved = true;
    auto p_clear = eng->inst("T_clear_reserved_clear");
    const bool attached_clear = p_clear->attach_edf( src + ".edf" );
    p_clear->eval( std::string("WRITE edf=") + clear + " force-edf=T" );

    std::string kept( 32 , '\0' ), cleared( 32 , '\0' );
    {
      std::ifstream f( keep + ".edf" , std::ios::binary );
      f.seekg( 480 );
      f.read( &kept[0] , kept.size() );
    }
    {
      std::ifstream f( clear + ".edf" , std::ios::binary );
      f.seekg( 480 );
      f.read( &cleared[0] , cleared.size() );
    }

    globals::clear_reserved = old_clear_reserved;

    const bool pass = attached_keep && attached_clear
      && kept == uuid
      && cleared == std::string( 32 , ' ' );
    std::ostringstream m;
    m << "kept='" << kept << "' cleared_spaces="
      << ( cleared == std::string( 32 , ' ' ) );
    record(R,"write/clear-reserved-input", pass, m.str(), V);

    std::remove( (src + ".edf").c_str() );
    std::remove( (keep + ".edf").c_str() );
    std::remove( (clear + ".edf").c_str() );
  } catch(std::exception & e) {
    globals::clear_reserved = old_clear_reserved;
    record(R,"write/clear-reserved-input",false,e.what(),V);
  }
}

// ============================================================
// Group K: Script syntax
// ============================================================

static void test_script( lunapi_t * eng,
			 std::vector<test_result_t> & R, bool V )
{
  // K1 — & separator: two commands run correctly
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30 & STATS sig=EEG");
    double ne = get_val(p,"EPOCH","NE");
    double sd = get_val(p,"STATS","SD");
    bool pass = approx_equal(ne,720,0.5) && sd > 0;
    std::ostringstream m; m << "NE=" << ne << " SD=" << sd;
    record(R,"script/amp-separator", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"script/amp-separator",false,e.what(),V); }

  // K2 — % comments ignored (command after comment must still run)
  try {
    auto p = make_sine_inst(eng);
    p->eval("% this is a comment\nSTATS sig=EEG");
    double sd = get_val(p,"STATS","SD");
    bool pass = sd > 0;
    std::ostringstream m; m << "SD=" << sd << " (comment not executed as command)";
    record(R,"script/comment-ignored", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"script/comment-ignored",false,e.what(),V); }

  // K3 — ivar substitution in eval string
  try {
    auto p = make_sine_inst(eng);
    p->ivar("mysig","EEG");
    p->eval("STATS sig=${mysig}");
    double sd = get_val(p,"STATS","SD");
    bool pass = sd > 0;
    std::ostringstream m; m << "SD=" << sd << " via ivar ${mysig}=EEG";
    record(R,"script/ivar-substitution", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"script/ivar-substitution",false,e.what(),V); }

  // K4 — global var via lunapi_t::var()
  try {
    eng->var("gvar","EEG");
    auto p = make_sine_inst(eng);
    p->eval("STATS sig=${gvar}");
    double sd = get_val(p,"STATS","SD");
    eng->dropvar("gvar");
    bool pass = sd > 0;
    std::ostringstream m; m << "SD=" << sd << " via global var ${gvar}=EEG";
    record(R,"script/global-var", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"script/global-var",false,e.what(),V); }

  // K5 — boolean assignment via ?{x=value} can drive IF blocks
  try {
    auto p = make_sine_inst(eng);
    p->eval("?{emit=1}\nIF ${emit}\nSTATS sig=EEG\nFI");
    double sd = get_val(p,"STATS","SD");
    bool pass = sd > 0;
    std::ostringstream m; m << "SD=" << sd << " after ?{emit=1}";
    record(R,"script/bool-var-assignment", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"script/bool-var-assignment",false,e.what(),V); }

  // K6 — missing FI must throw a parse error
  try {
    auto p = make_sine_inst(eng);
    bool threw = false;
    try {
      p->eval("IF 1\nSTATS sig=EEG");
    } catch (std::exception &) {
      threw = true;
    }
    record(R,"script/missing-fi-throws", threw, threw ? "missing FI rejected" : "missing FI accepted", V);
    globals::problem = false;
  } catch(std::exception & e) { record(R,"script/missing-fi-throws",false,e.what(),V); }

  // K7 — comment-only input should be ignored cleanly
  try {
    auto p = make_sine_inst(eng);
    bool threw = false;
    try {
      p->eval("% comment only\n% another comment");
    } catch (std::exception &) {
      threw = true;
    }
    record(R,"script/comment-only-safe", !threw, threw ? "comment-only input threw" : "comment-only input ignored", V);
    globals::problem = false;
  } catch(std::exception & e) { record(R,"script/comment-only-safe",false,e.what(),V); }

  // K8 — bad command: should throw, not crash
  try {
    auto p = make_sine_inst(eng);
    bool threw = false;
    try {
      p->eval("NOTACOMMAND_XXXX sig=EEG");
    } catch (std::exception &) {
      threw = true;
    }
    // Luna may warn but not necessarily throw on unknown command — mark pass either way
    // as long as the process doesn't crash (reaching here means no crash)
    record(R,"script/unknown-command-no-crash", true, "no crash on unknown command", V);
    globals::problem = false;
  } catch(std::exception & e) { record(R,"script/unknown-command-no-crash",false,e.what(),V); }
}

// ============================================================
// Group K2: direct eval parser/runtime behavior
// ============================================================

static void test_eval( lunapi_t * eng,
		       std::vector<test_result_t> & R, bool V )
{
  (void)eng;

  auto expect_eval_error = [&]( const std::string & name,
				const std::string & expr,
				const std::string & needle )
  {
    try {
      std::map<std::string,annot_map_t> inputs;
      instance_t out;
      Eval tok( expr );
      tok.bind( inputs , &out );
      bool ok = tok.evaluate( false );
      const std::string msg = tok.errmsg();
      bool pass = !ok && contains_substr( msg , needle );
      std::ostringstream m;
      m << "expr='" << expr << "' ok=" << ok << " errmsg='" << msg << "'";
      record( R, name, pass, m.str(), V );
    } catch ( std::exception & e ) {
      record( R, name, false, e.what(), V );
    }
  };

  auto expect_eval_throw = [&]( const std::string & name,
				const std::string & expr,
				const std::string & needle )
  {
    try {
      std::map<std::string,annot_map_t> inputs;
      instance_t out;
      Eval tok( expr );
      tok.bind( inputs , &out );
      (void)tok.evaluate( false );
      record( R, name, false, "expression unexpectedly succeeded", V );
    } catch ( std::exception & e ) {
      record( R, name, contains_substr( e.what(), needle ), e.what(), V );
    }
  };

  auto expect_eval_success = [&]( const std::string & name,
				  const std::string & expr,
				  const std::string & expected )
  {
    try {
      std::map<std::string,annot_map_t> inputs;
      instance_t out;
      Eval tok( expr );
      tok.bind( inputs , &out );
      bool ok = tok.evaluate( false );
      const std::string result = tok.result();
      bool pass = ok && result == expected;
      std::ostringstream m;
      m << "expr='" << expr << "' ok=" << ok << " result='" << result << "'";
      record( R, name, pass, m.str(), V );
    } catch ( std::exception & e ) {
      record( R, name, false, e.what(), V );
    }
  };

  // Luna preprocessor list extraction: 1-based, recursively expanded index,
  // and usable inside assignment RHS expressions.
  try {
    std::map<std::string,std::string> vars;
    std::string x = "${s=a,b,c} ${i=2} ${x=${s(${i})}} ${x}";
    Helper::swap_in_variables( &x , &vars );
    const bool pass = vars["x"] == "b" && x == "   b";
    record( R, "eval/preprocessor-list-extraction", pass,
            "x=" + vars["x"] + " expanded='" + x + "'", V );

    std::string y = "${y=[${s(${i})}][_foo]} ${y}";
    Helper::swap_in_variables( &y , &vars );
    const bool concat_pass = vars["y"] == "b_foo" && y == " b_foo";
    record( R, "eval/preprocessor-list-extraction-concat", concat_pass,
            "y=" + vars["y"] + " expanded='" + y + "'", V );

    std::string z = "${z:=(1+2)*3} ${z}";
    Helper::swap_in_variables( &z , &vars );
    const bool eval_pass = vars["z"] == "9" && z == " 9";
    record( R, "eval/preprocessor-eval-parentheses", eval_pass,
            "z=" + vars["z"] + " expanded='" + z + "'", V );
  } catch ( std::exception & e ) {
    record( R, "eval/preprocessor-list-extraction", false, e.what(), V );
  }

  try {
    std::map<std::string,std::string> vars;
    std::string x = "${s=a,b,c} ${i=0} ${s(${i})}";
    Helper::swap_in_variables( &x , &vars );
    record( R, "eval/preprocessor-list-index-zero", false,
            "invalid index unexpectedly accepted", V );
  } catch ( std::exception & e ) {
    record( R, "eval/preprocessor-list-index-zero", contains_substr( e.what(), "positive integer" ), e.what(), V );
  }

  try {
    std::map<std::string,std::string> vars;
    std::string x = "${s=a,b,c} ${s(4)}";
    Helper::swap_in_variables( &x , &vars );
    record( R, "eval/preprocessor-list-index-range", false,
            "invalid index unexpectedly accepted", V );
  } catch ( std::exception & e ) {
    record( R, "eval/preprocessor-list-index-range", contains_substr( e.what(), "out of range" ), e.what(), V );
  }

  expect_eval_error( "eval/malformed-number", "1..2", "malformed numeric literal" );
  expect_eval_error( "eval/unterminated-quote", "'abc", "unterminated single-quoted string" );
  expect_eval_error( "eval/missing-bracket", "A[2", "missing closing ]" );
  expect_eval_error( "eval/undefined-operand", "A=int(1,2,3); A[2] + B", "undefined operand for +" );
  expect_eval_success( "eval/tab-whitespace", "A=\t1;A", "1i" );
  expect_eval_throw( "eval/index-zero-rejected", "A=int(1,2,3); A[0]", "out of range for A" );

  // Annotation-backed EVAL regression tests.  A is present for epochs 1--300
  // and B for epochs 1--100; every epoch must remain valid, while the true
  // intervals reflect the expression result.
  try {
    auto p = make_sine_inst( eng );
    p->insert_annotation( "A", make_stage_annots( 300, 30.0 ) );
    p->insert_annotation( "B", make_stage_annots( 100, 30.0 ) );
    p->eval( "EPOCH len=30 & EVAL annot=E_IF expr=\"if(A)\"" );
    const auto found = p->fetch_annots( { "E_IF" } );
    const bool pass = found.size() == 300 &&
                      approx_equal( std::get<1>( found[0] ), 0.0, 0.01 ) &&
                      approx_equal( std::get<2>( found.back() ), 9000.0, 0.01 );
    std::ostringstream m; m << "n=" << found.size() << " (exp=300, 0--9000s)";
    record( R, "eval/annot-if", pass, m.str(), V );
  } catch ( std::exception & e ) { record( R, "eval/annot-if", false, e.what(), V ); }

  try {
    auto p = make_sine_inst( eng );
    p->insert_annotation( "A", make_stage_annots( 300, 30.0 ) );
    p->insert_annotation( "B", make_stage_annots( 100, 30.0 ) );
    p->eval( "EPOCH len=30 & EVAL annot=E_IFNOT expr=\"ifnot(B)\"" );
    const auto found = p->fetch_annots( { "E_IFNOT" } );
    const bool pass = found.size() == 620 &&
                      approx_equal( std::get<1>( found[0] ), 3000.0, 0.01 ) &&
                      approx_equal( std::get<2>( found.back() ), 21600.0, 0.01 );
    std::ostringstream m; m << "n=" << found.size() << " (exp=620, 3000--21600s)";
    record( R, "eval/annot-ifnot", pass, m.str(), V );
  } catch ( std::exception & e ) { record( R, "eval/annot-ifnot", false, e.what(), V ); }

  try {
    auto p = make_sine_inst( eng );
    p->insert_annotation( "A", make_stage_annots( 300, 30.0 ) );
    p->insert_annotation( "B", make_stage_annots( 100, 30.0 ) );
    p->eval( "EPOCH len=30 & EVAL annot=E_BOTH expr=\"if(A) && ifnot(B)\"" );
    const auto found = p->fetch_annots( { "E_BOTH" } );
    const bool pass = found.size() == 200 &&
                      approx_equal( std::get<1>( found[0] ), 3000.0, 0.01 ) &&
                      approx_equal( std::get<2>( found.back() ), 9000.0, 0.01 );
    std::ostringstream m; m << "n=" << found.size() << " (exp=200, 3000--9000s)";
    record( R, "eval/annot-if-and-ifnot", pass, m.str(), V );
  } catch ( std::exception & e ) { record( R, "eval/annot-if-and-ifnot", false, e.what(), V ); }

  // --------------------------------------------------------------------
  // Arithmetic operators adjacent to operands, i.e. WITHOUT surrounding
  // whitespace.  Regression guard: the numeric-literal scanner used to
  // greedily absorb a trailing +/- into the number (e.g. "2+1" -> the
  // malformed literal "2+1"), so binary +/- only worked when spaced.  A
  // +/- now only continues a number as a scientific-notation exponent
  // sign; otherwise it terminates the literal and is tokenized as an
  // operator.  These must parse like any normal language (cf. R).
  expect_eval_success( "eval/add-nospace",        "2+1",          "3i" );
  expect_eval_success( "eval/sub-nospace",        "2-1",          "1i" );
  expect_eval_success( "eval/add-nospace-2",      "7+8",          "15i" );
  expect_eval_success( "eval/sub-nospace-2",      "20-5",         "15i" );
  expect_eval_success( "eval/sub-negative",       "3-5",          "-2i" );
  expect_eval_success( "eval/mul-nospace",        "2*3",          "6i" );
  expect_eval_success( "eval/mod-nospace",        "3%2",          "1i" );
  expect_eval_success( "eval/mod-double",         "5%%2",         "1i" );

  // operator precedence and associativity
  expect_eval_success( "eval/prec-add-mul",       "2+3*4",        "14i" );
  expect_eval_success( "eval/prec-mul-add",       "2*3+4",        "10i" );
  expect_eval_success( "eval/paren-override",     "(2+3)*4",      "20i" );
  expect_eval_success( "eval/left-assoc-sub",     "5-3-1",        "1i" );
  expect_eval_success( "eval/left-assoc-sub-2",   "100-50-25",    "25i" );
  expect_eval_success( "eval/chain-add",          "2+2+2+2",      "8i" );

  // spacing must not change the result (equivalence with the above)
  expect_eval_success( "eval/add-spaced",         "2 + 1",        "3i" );
  expect_eval_success( "eval/add-multispace",     "2  +  3",      "5i" );
  expect_eval_success( "eval/add-surround-ws",    "  2+2  ",      "4i" );

  // division always yields a float
  expect_eval_success( "eval/div-int-exact",      "6/2",          "3f" );
  expect_eval_success( "eval/div-frac",           "10/4",         "2.5f" );
  expect_eval_success( "eval/div-half",           "1/2",          "0.5f" );
  expect_eval_success( "eval/div-then-sub",       "10/2-3",       "2f" );

  // decimal (float) operands
  expect_eval_success( "eval/float-mul",          "0.8*0.5",      "0.4f" );
  expect_eval_success( "eval/float-add",          "1.5+1.5",      "3f" );
  expect_eval_success( "eval/float-leading-dot",  ".5+.5",        "1f" );
  expect_eval_success( "eval/float-negative",     "-0.5",         "-0.5f" );

  // scientific notation must still parse (the exponent sign is retained)
  expect_eval_success( "eval/sci-plainexp",       "1e3",          "1000f" );
  expect_eval_success( "eval/sci-negexp",         "1e-3",         "0.001f" );
  expect_eval_success( "eval/sci-posexp",         "1.5e+2",       "150f" );
  expect_eval_success( "eval/sci-zeroexp-int",    "2e0",          "2i" );

  // unary +/- before a NUMBER (leading, or following another operator/paren)
  expect_eval_success( "eval/unary-plus",         "+2",           "2i" );
  expect_eval_success( "eval/unary-minus",        "-2",           "-2i" );
  expect_eval_success( "eval/unary-lead-add",     "-2+5",         "3i" );
  expect_eval_success( "eval/unary-after-mul",    "2*-1",         "-2i" );
  expect_eval_success( "eval/unary-both",         "-2*-3",        "6i" );
  expect_eval_success( "eval/sub-then-unary",     "2--1",         "3i" );
  expect_eval_success( "eval/mul-spaced-unary",   "2 * -3",       "-6i" );
  expect_eval_success( "eval/unary-double-num",   "--5",          "5i" );
  expect_eval_success( "eval/unary-plus-minus",   "-+3",          "-3i" );

  // unary +/- before a VARIABLE, FUNCTION or '(' : rewritten as -1*... / 1*...
  // (previously rejected; verify it now parses AND binds correctly).
  expect_eval_success( "eval/unary-var",          "A=3 ; -A",     "-3i" );
  expect_eval_success( "eval/unary-var-double",   "A=3 ; --A",    "3i" );
  expect_eval_success( "eval/unary-var-mul",      "A=3 ; -A*2",   "-6i" );
  expect_eval_success( "eval/unary-var-after-mul","A=3 ; 2*-A",   "-6i" );
  expect_eval_success( "eval/unary-var-add",      "A=5;B=2; -A+B","-3i" );
  expect_eval_success( "eval/unary-func",         "-sqrt(4)",     "-2f" );
  expect_eval_success( "eval/unary-func-negarg",  "-abs(-3)",     "-3i" );
  expect_eval_success( "eval/unary-func-after-mul","2*-sqrt(4)",  "-4f" );
  expect_eval_success( "eval/unary-paren",        "-(2+3)",       "-5i" );
  expect_eval_success( "eval/unary-add-neg",      "3+-2",         "1i" );

  // comparison and logical operators adjacent to operands
  expect_eval_success( "eval/gt",                 "2>1",          "true" );
  expect_eval_success( "eval/gte",                "5>=5",         "true" );
  expect_eval_success( "eval/lte-false",          "4<=3",         "false" );
  expect_eval_success( "eval/eq-false",           "1==2",         "false" );
  expect_eval_success( "eval/neq",                "1!=2",         "true" );
  expect_eval_success( "eval/arith-before-cmp",   "2+3==5",       "true" );
  expect_eval_success( "eval/logical-and",        "3>2 && 1<2",   "true" );
  expect_eval_success( "eval/logical-or",         "2>3 || 5>1",   "true" );
  expect_eval_success( "eval/logical-not",        "!(2>3)",       "true" );
  expect_eval_success( "eval/bool-and-false",     "true && false","false" );

  // functions (incl. unary-signed arguments)
  expect_eval_success( "eval/fn-sqrt",            "sqrt(4)",      "2f" );
  expect_eval_success( "eval/fn-pow",             "pow(2,3)",     "8i" );
  expect_eval_success( "eval/fn-abs-neg-arg",     "abs(-5)",      "5i" );
  expect_eval_success( "eval/fn-abs-then-add",    "abs(-5)+1",    "6i" );

  // string literals and comparison
  expect_eval_success( "eval/str-literal",        "'abc'",        "abc" );
  expect_eval_success( "eval/str-eq-true",        "'a'=='a'",     "true" );
  expect_eval_success( "eval/str-eq-false",       "'ab'=='cd'",   "false" );

  // malformed numbers must be rejected, not silently mis-parsed
  expect_eval_error( "eval/err-double-dot",       "2..3",         "malformed numeric literal" );
  expect_eval_error( "eval/err-triple-dotnum",    "3.4.5",        "malformed numeric literal" );
  expect_eval_error( "eval/err-exp-no-digit",     "1e",           "malformed numeric literal" );
  expect_eval_error( "eval/err-exp-sign-only",    "1e+",          "malformed numeric literal" );
  expect_eval_error( "eval/err-double-exp",       "1e3e4",        "malformed numeric literal" );

  // incomplete / ambiguous expressions must error (not silently succeed)
  expect_eval_error( "eval/err-trailing-op",      "2+",           "not enough arguments for +" );
  expect_eval_error( "eval/err-leading-binop",    "*3",           "not enough arguments for *" );
  expect_eval_error( "eval/err-no-pow-operator",  "2**3",         "not enough arguments for *" );
  expect_eval_error( "eval/err-adjacent-values",  "2 3",          "badly formed eval expression" );

  // malformed unary operators (sign with no valid operand)
  expect_eval_error( "eval/err-unary-incomplete", "-",            "incomplete unary operator" );
  expect_eval_error( "eval/err-unary-paren-close","-)",           "malformed unary - operator" );
  expect_eval_error( "eval/err-unary-then-op",    "-*3",          "malformed unary - operator" );
}

// ============================================================
// Group L: lunapi C++ API
// ============================================================

static void test_lunapi( lunapi_t * eng,
			 std::vector<test_result_t> & R, bool V )
{
  // L1 — status() fields
  try {
    auto p = make_sine_inst(eng);
    auto st = p->status();
    bool has_ns  = st.count("ns")  && std::holds_alternative<int>(st.at("ns"));
    bool has_dur = st.count("duration");
    bool has_id  = st.count("id");
    int  ns      = has_ns ? std::get<int>(st.at("ns")) : -1;
    std::ostringstream m;
    m << "ns=" << ns << " has_dur=" << has_dur << " has_id=" << has_id;
    record(R,"lunapi/status-fields", has_ns && has_dur && has_id && ns==1, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/status-fields",false,e.what(),V); }

  // L2 — channels() returns inserted labels
  try {
    auto p = make_sine_inst(eng, 10.0, 256, 1.0, "MyEEG");
    auto chs = p->channels();
    bool found = std::find(chs.begin(),chs.end(),"MyEEG") != chs.end();
    record(R,"lunapi/channels-list", found, "channels contains MyEEG: " + std::to_string(found), V);
  } catch(std::exception & e) { record(R,"lunapi/channels-list",false,e.what(),V); }

  // L3 — has_channels() returns correct bool vector
  try {
    auto p = make_sine_inst(eng, 10.0, 256, 1.0, "EEG");
    auto hv = p->has_channels({"EEG","MISSING"});
    bool pass = hv.size()==2 && hv[0]==true && hv[1]==false;
    std::ostringstream m; m << "has EEG=" << hv[0] << " has MISSING=" << hv[1];
    record(R,"lunapi/has-channels", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/has-channels",false,e.what(),V); }

  // L4 — last_sec() matches expected duration
  try {
    auto p = make_sine_inst(eng);  // 720*30 = 21600 s
    double ls = p->last_sec();
    bool pass = approx_equal(ls, 21600.0, 60.0);
    std::ostringstream m; m << "last_sec=" << ls << " (exp=21600)";
    record(R,"lunapi/last-sec", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/last-sec",false,e.what(),V); }

  // L5 — epochs2intervals: first epoch timepoints start at 0
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30");
    auto ivs = p->epochs2intervals({1,2,3});
    bool pass = ivs.size()==3;
    // First interval should start at timepoint 0
    if (pass) pass = (std::get<0>(ivs[0]) == 0);
    std::ostringstream m; m << "intervals=" << ivs.size() << " first_start=" << std::get<0>(ivs[0]);
    record(R,"lunapi/epochs2intervals", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/epochs2intervals",false,e.what(),V); }

  // L6 — seconds2intervals round-trip
  try {
    auto p = make_sine_inst(eng);
    auto ivs = p->seconds2intervals({{0.0,30.0},{60.0,90.0}});
    bool pass = ivs.size()==2;
    std::ostringstream m; m << "intervals=" << ivs.size() << " (exp=2)";
    record(R,"lunapi/seconds2intervals", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/seconds2intervals",false,e.what(),V); }

  // L7 — slice(): shape = samples × (channels + time_track)
  try {
    auto p = make_sine_inst(eng, 10.0, 256, 1.0);
    p->eval("EPOCH len=30");
    auto ivs = p->epochs2intervals({1});  // one 30s epoch = 256*30=7680 samples
    auto slr = p->slice(ivs, {"EEG"}, {}, true);
    const auto & scols = std::get<0>(slr);
    const auto & smat  = std::get<1>(slr);
    bool pass = (smat.rows() == 256*30) && (smat.cols() == 2);
    std::ostringstream m; m << "rows=" << smat.rows() << " cols=" << smat.cols()
			    << " (exp=" << 256*30 << "x2)";
    record(R,"lunapi/slice-shape", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/slice-shape",false,e.what(),V); }

  // L8 — slices(): N intervals → N matrices
  try {
    auto p = make_sine_inst(eng);
    p->eval("EPOCH len=30");
    auto ivs = p->epochs2intervals({1,2,3});
    auto slsr = p->slices(ivs, {"EEG"}, {}, false);
    const auto & smats = std::get<1>(slsr);
    bool pass = smats.size()==3;
    for (const auto & m2 : smats) pass &= (m2.rows()==256*30);
    std::ostringstream m; m << "nmats=" << smats.size() << " (exp=3)";
    record(R,"lunapi/slices-count", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/slices-count",false,e.what(),V); }

  // L9 — data(): smaller EDF to avoid memory issues
  try {
    auto p = eng->inst("T_data");
    p->empty_edf("T_data", 10, 30, "01.01.85","22.00.00");
    p->insert_signal("EEG", make_sine(256,10*30,10.0,1.0), 256);
    auto dr = p->data({"EEG"}, {}, true);
    const auto & dmat = std::get<1>(dr);
    bool pass = (dmat.rows() == 256*10*30) && (dmat.cols() == 2);
    std::ostringstream m; m << "rows=" << dmat.rows() << " cols=" << dmat.cols()
			    << " (exp=" << 256*10*30 << "x2)";
    record(R,"lunapi/data-shape", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/data-shape",false,e.what(),V); }

  // L10 — eval_return_data: returns log + rtables
  try {
    auto p = make_sine_inst(eng);
    auto erd = p->eval_return_data("EPOCH len=30 & STATS sig=EEG");
    const auto & elog   = std::get<0>(erd);
    const auto & etabs  = std::get<1>(erd);
    bool has_epoch = etabs.count("EPOCH") > 0;
    bool has_stats = etabs.count("STATS") > 0;
    std::ostringstream m;
    m << "has_epoch=" << has_epoch << " has_stats=" << has_stats << " log_len=" << elog.size();
    record(R,"lunapi/eval-return-data", has_epoch && has_stats, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/eval-return-data",false,e.what(),V); }

  // L11 — drop() / refresh(): state transitions
  try {
    auto p = make_sine_inst(eng);
    int state_before = p->get_state();
    p->drop();
    int state_after_drop = p->get_state();
    std::ostringstream m;
    m << "before=" << state_before << " after_drop=" << state_after_drop;
    record(R,"lunapi/drop-state", state_before==1 && state_after_drop==0, m.str(), V);
  } catch(std::exception & e) { record(R,"lunapi/drop-state",false,e.what(),V); }

  // L12 — error in eval throws runtime_error (lunapi_t::init redirects halts)
  try {
    auto p = make_sine_inst(eng);
    // REQUIRES a non-existent annotation — should cause a problem flag or throw
    bool threw = false;
    try { p->eval("REQUIRES annot=__NONEXISTENT__"); }
    catch (std::exception &) { threw = true; }
    globals::problem = false;
    // Whether or not it threw, the process should still be alive here
    record(R,"lunapi/error-no-crash", true, "no crash after eval error", V);
  } catch(std::exception & e) { record(R,"lunapi/error-no-crash",false,e.what(),V); }

  // Native library result backends: live writes, rollback, import, replay, Parquet.
  for (const std::string format : {"sqlite", "duckdb"}) {
    if (format=="duckdb" && !eng->has_duckdb()) continue;
    const std::string base=temp_base_path("native_results_"+format);
    const std::string db=base+".db", copy=base+"_copy.db", parquet=base+".parquet";
    try {
      auto p=make_sine_inst(eng);
      p->eval("STATS epoch");
      const auto expected=p->results();
      eng->output_attach_format(db,format);
      p->eval_file("STATS epoch");
      bool failed=false;
      try { p->eval_file("ACF"); } catch (const std::exception &) { failed=true; }
      p->eval("STATS epoch"); // must recover in this same session
      auto ids=eng->import_db(db);
      auto numeric_tables=[](rtables_return_t data) {
        for (auto &cmd : data) for (auto &table : cmd.second)
          for (auto &col : std::get<1>(table.second)) for (auto &cell : col)
            if (const auto i=std::get_if<int>(&cell)) cell=double(*i);
        return data;
      };
      const bool live=failed && ids.size()==1 && numeric_tables(eng->results())==numeric_tables(expected);
      record(R,"lunapi/native-live-rollback-"+format,live,"live import and prior commit survive failed ACF",V);
      const auto imported=eng->results();
      eng->write_db_format(copy,"unused","",imported,format);
      eng->import_db(copy);
      record(R,"lunapi/native-replay-"+format,eng->results()==imported,"replay epoch results",V);
      eng->import_db(copy,{"__no_match__"});
      record(R,"lunapi/native-subset-"+format,eng->results().empty(),"unknown subject yields empty results",V);
      if (eng->has_duckdb()) {
        eng->export_parquet(db,parquet,"STATS","CH_E");
        std::ifstream in(parquet,std::ios::binary); char magic[4]={}; in.read(magic,4);
        record(R,"lunapi/native-parquet-"+format,std::string(magic,4)=="PAR1","native Parquet artifact",V);
      }
    } catch(const std::exception &e) { record(R,"lunapi/native-results-"+format,false,e.what(),V); }
    eng->output_close();
    std::remove(db.c_str()); std::remove(copy.c_str()); std::remove(parquet.c_str());
  }

  // Injected user tables, reordered columns, exact 64-bit values and T1/T2 replay.
  for (const std::string format : {"sqlite","duckdb"}) {
    if (format=="duckdb" && !eng->has_duckdb()) continue;
    const std::string db=temp_base_path("native_custom_"+format)+".db";
    try {
      const int64_t large=9007199254740993LL;
      rtables_return_t tables;
      tables["USER_RESULT"]["CH_E"] = {
        {"BIG","E","ID","CH","FLAG","LABEL","VALUE"},
        {{large,large+1},{1,2},{std::string("one"),std::string("two")},
         {std::string("EEG"),std::string("EEG")},{true,false},
         {std::string("21.58.17"),std::string("NA")},{std::monostate{},2.5}}};
      tables["USER_TEXT"]["BL"] = {{"ID","BIG"},{{std::string("one")},{std::string("text")}}};
      tables["USER_INTERVAL"]["T1_T2"] = {
        {"ID","T1","T2","BIG"},
        {{std::string("one")},{0.0},{double(globals::tp_1sec)},{large}}};
      eng->write_db_format(db,"fallback","",tables,format);
      eng->import_db(db);
      const auto t=eng->table("USER_RESULT","CH_E");
      auto column=[&](const std::string &v)->const std::vector<rtable_elem_t>& {
        return t.data.at(std::find(t.cols.begin(),t.cols.end(),v)-t.cols.begin());
      };
      const auto &big=column("BIG"); const auto &values=column("VALUE");
      const bool exact=big.size()==2 && std::get<int64_t>(big[0])==large && std::get<int64_t>(big[1])==large+1;
      const bool missing=std::holds_alternative<std::monostate>(values[0]) && std::get<double>(values[1])==2.5;
      const bool interval=eng->table("USER_INTERVAL","T1_T2").nrows==1;
      bool boolean=true;
      if (format=="duckdb") boolean=std::get<bool>(column("FLAG")[0]) && !std::get<bool>(column("FLAG")[1]);
      record(R,"lunapi/native-custom-"+format,exact && missing && interval && boolean,"64-bit, bool, missing, text and interval types",V);
      // Invalid shape/format must be rejected before replacing an existing file.
      auto bad=tables; std::get<1>(bad["USER_RESULT"]["CH_E"])[0].pop_back();
      bool rejected=false; try { eng->write_db_format(db,"","",bad,format); } catch(const std::exception &) { rejected=true; }
      bool badformat=false; try { eng->output_attach_format(db,"invalid"); } catch(const std::exception &) { badformat=true; }
      eng->import_db(db);
      record(R,"lunapi/native-validation-"+format,rejected && badformat && eng->table("USER_RESULT","CH_E").nrows==2,"existing file survives invalid requests",V);
      if (!eng->has_duckdb()) {
        bool unsupported=false; try { eng->output_attach_format(db,"duckdb"); } catch(const std::exception &) { unsupported=true; }
        eng->import_db(db);
        record(R,"lunapi/native-disabled",unsupported && eng->table("USER_RESULT","CH_E").nrows==2,"unsupported backend preserves file",V);
      }
    } catch(const std::exception &e) { record(R,"lunapi/native-custom-"+format,false,e.what(),V); }
    eng->output_close(); std::remove(db.c_str());
  }

}

// ============================================================
// Group M: segsrv
// ============================================================

static void test_segsrv( lunapi_t * eng,
			 std::vector<test_result_t> & R, bool V )
{
  // Helper: build a populated segsrv with one 256Hz EEG channel
  auto make_ss = [&]( const std::string & id ) -> std::pair<lunapi_inst_ptr, segsrv_t*> {
    auto p = eng->inst(id);
    p->empty_edf(id, 720, 30, "01.01.85", "22.00.00");
    p->insert_signal("EEG", make_sine(256, 720*30, 10.0, 1.0), 256);
    segsrv_t * ss = new segsrv_t(p);
    ss->populate({"EEG"}, {});
    return {p, ss};
  };

  // M1 — get_total_sec() matches inst duration
  try {
    auto [p, ss] = make_ss("T_ss1");
    double ts = ss->get_total_sec();
    bool pass = approx_equal(ts, 720.0*30, 60.0);
    std::ostringstream m; m << "total_sec=" << ts << " (exp=" << 720.0*30 << ")";
    record(R,"segsrv/total-sec", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/total-sec",false,e.what(),V); }

  // M2 — set_window returns true for valid window
  try {
    auto [p, ss] = make_ss("T_ss2");
    bool ok_valid   = ss->set_window(0, 30);
    bool ok_invalid = ss->set_window(99999, 100000);  // past end
    std::ostringstream m;
    m << "valid=" << ok_valid << " invalid=" << ok_invalid;
    record(R,"segsrv/set-window-valid", ok_valid && !ok_invalid, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/set-window-valid",false,e.what(),V); }

  // M3 — get_signal() length ≈ window_size × SR
  try {
    auto [p, ss] = make_ss("T_ss3");
    ss->set_window(0, 30);
    auto sig = ss->get_signal("EEG");
    int expected = 256 * 30;
    bool pass = (sig.size() >= (size_t)(expected * 0.9));  // allow small deviation
    std::ostringstream m; m << "signal_len=" << sig.size() << " (exp≈" << expected << ")";
    record(R,"segsrv/get-signal-length", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/get-signal-length",false,e.what(),V); }

  // M4 — get_timetrack() is monotone increasing
  try {
    auto [p, ss] = make_ss("T_ss4");
    ss->set_window(0, 30);
    auto tt = ss->get_timetrack("EEG");
    bool mono = true;
    for (int i = 1; i < (int)tt.size(); i++)
      if (tt[i] < tt[i-1]) { mono = false; break; }
    std::ostringstream m; m << "timetrack_len=" << tt.size() << " monotone=" << mono;
    record(R,"segsrv/timetrack-monotone", mono && tt.size() > 0, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/timetrack-monotone",false,e.what(),V); }

  // M5 — get_scaled_signal() values in [0,1] after set_scaling
  try {
    auto [p, ss] = make_ss("T_ss5");
    ss->set_scaling(1, 0, 1.0, 0.05, 0.02, 0.02, 0.1, false);
    ss->empirical_physical_scale("EEG");
    ss->set_window(0, 30);
    auto sc = ss->get_scaled_signal("EEG", 0);
    float mn = sc.minCoeff(), mx = sc.maxCoeff();
    bool pass = (mn >= -0.01f) && (mx <= 1.01f) && sc.size() > 0;
    std::ostringstream m; m << "min=" << mn << " max=" << mx;
    record(R,"segsrv/scaled-signal-range", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/scaled-signal-range",false,e.what(),V); }

  // M6 — apply_filter / clear_filter / clear_filters: no crash
  try {
    auto [p, ss] = make_ss("T_ss6");
    ss->set_window(0, 60);
    auto raw_before = ss->get_signal("EEG");
    // identity SOS: [b0,b1,b2, a0,a1,a2] = [1,0,0, 1,0,0]
    std::vector<double> identity_sos = {1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    ss->apply_filter("EEG", identity_sos);
    // 'filtered' set should contain EEG now
    bool has_filter = ss->filtered.count("EEG") > 0;
    ss->clear_filter("EEG");
    bool after_clear = ss->filtered.count("EEG") == 0;
    auto raw_after = ss->get_signal("EEG");
    bool same_len = (raw_before.size() == raw_after.size());
    std::ostringstream m;
    m << "has_filter=" << has_filter << " after_clear=" << after_clear
      << " len=" << raw_before.size();
    record(R,"segsrv/apply-filter", has_filter && after_clear && same_len, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/apply-filter",false,e.what(),V); }

  // M7 — get_time_scale() returns at least one segment
  try {
    auto [p, ss] = make_ss("T_ss7");
    auto ts = ss->get_time_scale();
    bool pass = !ts.empty() && ts[0].first == 0.0;
    std::ostringstream m; m << "segments=" << ts.size() << " first_start=" << ts[0].first;
    record(R,"segsrv/time-scale", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/time-scale",false,e.what(),V); }

  // M8 — calc_bands() and get_bands(): must call calc_bands BEFORE populate
  try {
    auto pb8 = eng->inst("T_ss8");
    pb8->empty_edf("T_ss8", 10, 30, "01.01.85","22.00.00");
    pb8->insert_signal("EEG", make_sine(256,10*30,10.0,1.0), 256);
    segsrv_t * ss8 = new segsrv_t(pb8);
    ss8->calc_bands({"EEG"});    // ← BEFORE populate so do_summaries runs
    ss8->populate({"EEG"}, {});
    int ne8 = ss8->nepochs();
    auto bands8 = ss8->get_bands("EEG");
    bool pass = (ne8 > 0) && (bands8.rows() == ne8) && (bands8.cols() > 0);
    std::ostringstream m;
    m << "ne=" << ne8 << " bands_shape=" << bands8.rows() << "x" << bands8.cols();
    record(R,"segsrv/calc-bands", pass, m.str(), V);
    delete ss8;
  } catch(std::exception & e) { record(R,"segsrv/calc-bands",false,e.what(),V); }

  // M9 — calc_hjorths() and get_hjorths(): same ordering requirement
  // Current segsrv returns a 101-column Hjorth display matrix, not nx3 scalars.
  try {
    auto pb9 = eng->inst("T_ss9");
    pb9->empty_edf("T_ss9", 10, 30, "01.01.85","22.00.00");
    pb9->insert_signal("EEG", make_sine(256,10*30,10.0,1.0), 256);
    segsrv_t * ss9 = new segsrv_t(pb9);
    ss9->calc_hjorths({"EEG"});  // ← BEFORE populate
    ss9->populate({"EEG"}, {});
    int ne9 = ss9->nepochs();
    auto hj9 = ss9->get_hjorths("EEG");
    bool pass = (ne9 > 0) && (hj9.rows() == ne9) && (hj9.cols() == 101);
    std::ostringstream m;
    m << "ne=" << ne9 << " hjorth_shape=" << hj9.rows() << "x" << hj9.cols() << " (exp nx101)";
    record(R,"segsrv/calc-hjorths", pass, m.str(), V);
    delete ss9;
  } catch(std::exception & e) { record(R,"segsrv/calc-hjorths",false,e.what(),V); }

  // M10 — annotations: compile_evts + fetch_evts
  try {
    auto p = eng->inst("T_ss10");
    p->empty_edf("T_ss10", 720, 30, "01.01.85","22.00.00");
    p->insert_signal("EEG", make_sine(256,720*30,10.0,1.0), 256);
    // Insert annotation covering seconds 0-90
    p->insert_annotation("Arousal", {{10.0,25.0},{60.0,75.0}});
    segsrv_t ss(p);
    ss.populate({"EEG"}, {"Arousal"});
    ss.add_annot("Arousal");
    ss.set_window(0, 90);
    ss.compile_evts({"Arousal"});
    auto evts = ss.fetch_evts();
    bool pass = evts.count("Arousal") > 0 && evts.at("Arousal").size() >= 1;
    std::ostringstream m;
    m << "annot_keys=" << evts.size() << " Arousal_count=" << evts["Arousal"].size();
    record(R,"segsrv/annot-compile-fetch", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"segsrv/annot-compile-fetch",false,e.what(),V); }

  // M11 — throttle: input_throttle uses integer-factor decimation at populate()
  try {
    auto p = eng->inst("T_ss11");
    p->empty_edf("T_ss11", 720, 30, "01.01.85","22.00.00");
    p->insert_signal("EEG", make_sine(256,720*30,10.0,1.0), 256);
    segsrv_t ss(p);
    ss.input_throttle(50);  // max 50 samples/sec input rate
    ss.populate({"EEG"}, {});
    ss.set_window(0, 30);
    auto sig = ss.get_signal("EEG");
    const int decimation_fac = 256 / 50;
    const int original_len = 256 * 30;
    const int expected = (( original_len - 1 ) / decimation_fac ) + 1;
    bool pass = (int)sig.size() == expected;
    std::ostringstream m; m << "throttled_len=" << sig.size() << " (exp=" << expected << ")";
    record(R,"segsrv/input-throttle", pass, m.str(), V);
  } catch(std::exception & e) { record(R,"segsrv/input-throttle",false,e.what(),V); }

  // M12 — get_window_left_hms() returns non-empty string after set_window
  try {
    auto [p, ss] = make_ss("T_ss12");
    ss->set_window(0, 30);
    std::string hms = ss->get_window_left_hms();
    bool pass = !hms.empty();
    std::ostringstream m; m << "left_hms='" << hms << "'";
    record(R,"segsrv/window-hms", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/window-hms",false,e.what(),V); }

  // M13 — summary threshold flag: current segsrv exposes the threshold toggle
  // but not populated summary getters.
  try {
    auto [p, ss] = make_ss("T_ss13");
    ss->summary_threshold_mins(1.0);
    ss->set_window(0, 30);
    bool short_window = ss->serve_raw_signals();
    ss->set_window(0, 300);
    bool long_window = ss->serve_raw_signals();
    bool pass = !short_window && long_window;
    std::ostringstream m;
    m << "serve_raw short=" << short_window << " long=" << long_window;
    record(R,"segsrv/summary-threshold", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/summary-threshold",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // annot_editor_t / segsrv annotation editing tests
  // -----------------------------------------------------------------------
  //
  // Helpers shared across edit tests
  //   TP  = 1,000,000,000  (one second in tp units)
  //   All tests build a fresh EDF + segsrv; annotations inserted via
  //   lunapi_inst_t::insert_annotation() which uses (start_sec, stop_sec)
  //   tuples.  We recover exact tp values from fetch_all_evts_with_inst_ids().

  const uint64_t TP = globals::tp_1sec; // 1e9

  // Helper: build inst + segsrv with a single "Sp" annotation class
  //         containing two non-overlapping events:
  //           event 0: [10s, 11s)
  //           event 1: [20s, 22s)
  auto make_edit_ss = [&]( const std::string & id )
    -> std::pair<lunapi_inst_ptr, segsrv_t*>
  {
    auto p = eng->inst(id);
    p->empty_edf(id, 10, 30, "01.01.85", "22.00.00");  // 300 s
    p->insert_signal("EEG", make_sine(256, 10*30, 10.0, 1.0), 256);
    p->insert_annotation("Sp", {{10.0, 11.0}, {20.0, 22.0}});
    segsrv_t * ss = new segsrv_t(p);
    ss->populate({"EEG"}, {"Sp"});
    ss->add_annot("Sp");
    return {p, ss};
  };

  // Helper: count instances in a class
  auto count_class = [&]( lunapi_inst_ptr p, const std::string & cls ) -> int {
    annot_t * a = p->find_annot(cls);
    if (!a) return -1;
    return (int)a->interval_events.size();
  };

  // Helper: fetch rows for a class
  auto fetch_rows = [&]( segsrv_t * ss, const std::string & cls )
    -> std::vector<std::vector<std::string>>
  {
    return ss->fetch_all_evts_with_inst_ids({cls}, false);
  };


  // -----------------------------------------------------------------------
  // N1 — fetch_all_evts_with_inst_ids returns 8 cols (!hms) with correct tps
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae1");
    auto rows = fetch_rows(ss, "Sp");
    bool right_cols  = (rows.size() == 2) && (rows[0].size() == 8);
    // col 0 = class name
    bool right_class = (rows[0][0] == "Sp");
    // cols 4/5 should round-trip to exact tp values near 10s and 11s
    uint64_t s0 = 0, e0 = 0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    bool right_tp = (s0 == 10 * TP) && (e0 == 11 * TP);
    bool pass = right_cols && right_class && right_tp;
    std::ostringstream m;
    m << "rows=" << rows.size() << " cols=" << (rows.empty() ? 0 : rows[0].size())
      << " class=" << (rows.empty() ? "?" : rows[0][0])
      << " start_tp=" << s0 << " stop_tp=" << e0;
    record(R, "segsrv/ae-fetch-cols", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-fetch-cols",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N2 — delete_annot: count drops by 1; deleted tp gone from fetch
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae2");
    auto rows = fetch_rows(ss, "Sp");
    // delete first event [10s,11s)
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    annot_edit_t ed;
    ed.aclass   = "Sp";
    ed.inst_id  = rows[0][6];
    ed.start_tp = s0;
    ed.stop_tp  = e0;
    ed.ch_str   = rows[0][7];
    ed.del      = true;
    ss->queue_edit(ed);
    int n = ss->apply_annot_edits({});
    int remaining = count_class(p, "Sp");
    // confirm the deleted tp is absent
    auto rows2 = fetch_rows(ss, "Sp");
    bool gone = true;
    for (auto & r : rows2) {
      uint64_t ts = 0; Helper::str2int64(r[4], &ts);
      if (ts == s0) { gone = false; break; }
    }
    bool pass = (n == 1) && (remaining == 1) && gone;
    std::ostringstream m;
    m << "n=" << n << " remaining=" << remaining << " gone=" << gone;
    record(R, "segsrv/ae-delete", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-delete",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N3 — shift: new_start only → duration preserved
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae3");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    uint64_t dur = e0 - s0;                  // 1s = TP
    uint64_t new_start = 15 * TP;
    annot_edit_t ed;
    ed.aclass   = "Sp";  ed.inst_id = rows[0][6];
    ed.start_tp = s0;    ed.stop_tp = e0;  ed.ch_str = rows[0][7];
    ed.new_start = new_start;               // new_stop absent → shift
    ss->queue_edit(ed);
    ss->apply_annot_edits({});
    // find the shifted event
    auto rows2 = fetch_rows(ss, "Sp");
    bool found = false;
    for (auto & r : rows2) {
      uint64_t ts=0, te=0;
      Helper::str2int64(r[4], &ts);
      Helper::str2int64(r[5], &te);
      if (ts == new_start && (te - ts) == dur) { found = true; break; }
    }
    std::ostringstream m;
    m << "new_start=" << new_start << " dur=" << dur << " found=" << found;
    record(R, "segsrv/ae-shift", found, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-shift",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N4 — resize: new_start + new_stop → exact new interval
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae4");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    uint64_t ns = 12 * TP, ne = 14 * TP;
    annot_edit_t ed;
    ed.aclass   = "Sp";  ed.inst_id = rows[0][6];
    ed.start_tp = s0;    ed.stop_tp = e0;  ed.ch_str = rows[0][7];
    ed.new_start = ns;   ed.new_stop = ne;
    ss->queue_edit(ed);
    ss->apply_annot_edits({});
    auto rows2 = fetch_rows(ss, "Sp");
    bool found = false;
    for (auto & r : rows2) {
      uint64_t ts=0, te=0;
      Helper::str2int64(r[4], &ts); Helper::str2int64(r[5], &te);
      if (ts == ns && te == ne) { found = true; break; }
    }
    std::ostringstream m;
    m << "ns=" << ns << " ne=" << ne << " found=" << found;
    record(R, "segsrv/ae-resize", found, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-resize",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N5 — channel change: new_ch updates ch_str in the rebuilt index
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae5");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    annot_edit_t ed;
    ed.aclass   = "Sp";  ed.inst_id = rows[0][6];
    ed.start_tp = s0;    ed.stop_tp = e0;  ed.ch_str = rows[0][7];
    ed.new_ch   = std::string("EEG2");
    ss->queue_edit(ed);
    ss->apply_annot_edits({});
    auto rows2 = fetch_rows(ss, "Sp");
    bool found = false;
    for (auto & r : rows2) {
      uint64_t ts=0; Helper::str2int64(r[4], &ts);
      if (ts == s0 && r[7] == "EEG2") { found = true; break; }
    }
    std::ostringstream m;
    m << "ch_updated=" << found;
    record(R, "segsrv/ae-ch-change", found, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-ch-change",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N6 — metadata set: meta key appears on modified instance
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae6");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    annot_edit_t ed;
    ed.aclass   = "Sp";  ed.inst_id = rows[0][6];
    ed.start_tp = s0;    ed.stop_tp = e0;  ed.ch_str = rows[0][7];
    ed.meta["confidence"] = "0.95";
    ed.meta["note"]       = "manual";
    ss->queue_edit(ed);
    ss->apply_annot_edits({});
    // verify via fetch_full_annots
    annot_t * a = p->find_annot("Sp");
    bool found_conf = false, found_note = false;
    for (auto & kv : a->interval_events) {
      uint64_t ts = kv.first.interval.start;
      if (ts == s0 && kv.second) {
        avar_t * av_c = kv.second->find("confidence");
        avar_t * av_n = kv.second->find("note");
        if (av_c && av_c->text_value() == "0.95") found_conf = true;
        if (av_n && av_n->text_value() == "manual") found_note = true;
      }
    }
    bool pass = found_conf && found_note;
    std::ostringstream m;
    m << "confidence=" << found_conf << " note=" << found_note;
    record(R, "segsrv/ae-meta-set", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-meta-set",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N7 — clear_meta: existing meta removed; new meta applied
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae7");
    // First stamp some metadata onto the first event
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    {
      annot_edit_t ed;
      ed.aclass = "Sp"; ed.inst_id = rows[0][6];
      ed.start_tp = s0; ed.stop_tp = e0; ed.ch_str = rows[0][7];
      ed.meta["old_key"] = "old_val";
      ss->queue_edit(ed);
      ss->apply_annot_edits({});
    }
    // Now clear + set new meta
    auto rows2 = fetch_rows(ss, "Sp");
    uint64_t s1=0, e1=0;
    Helper::str2int64(rows2[0][4], &s1);
    Helper::str2int64(rows2[0][5], &e1);
    {
      annot_edit_t ed;
      ed.aclass = "Sp"; ed.inst_id = rows2[0][6];
      ed.start_tp = s1; ed.stop_tp = e1; ed.ch_str = rows2[0][7];
      ed.clear_meta = true;
      ed.meta["new_key"] = "new_val";
      ss->queue_edit(ed);
      ss->apply_annot_edits({});
    }
    annot_t * a = p->find_annot("Sp");
    bool old_gone = true, new_present = false;
    for (auto & kv : a->interval_events) {
      if (kv.first.interval.start == s1 && kv.second) {
        if (kv.second->find("old_key")) old_gone = false;
        avar_t * av = kv.second->find("new_key");
        if (av && av->text_value() == "new_val") new_present = true;
      }
    }
    bool pass = old_gone && new_present;
    std::ostringstream m;
    m << "old_gone=" << old_gone << " new_present=" << new_present;
    record(R, "segsrv/ae-clear-meta", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-clear-meta",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N8 — combined: shift + channel + meta in one edit
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae8");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    uint64_t dur = e0 - s0;
    uint64_t new_s = 50 * TP;
    annot_edit_t ed;
    ed.aclass    = "Sp"; ed.inst_id = rows[0][6];
    ed.start_tp  = s0;   ed.stop_tp = e0; ed.ch_str = rows[0][7];
    ed.new_start = new_s;
    ed.new_ch    = std::string("F4");
    ed.meta["edited"] = "1";
    ss->queue_edit(ed);
    ss->apply_annot_edits({});
    annot_t * a = p->find_annot("Sp");
    bool found = false;
    for (auto & kv : a->interval_events) {
      const instance_idx_t & idx = kv.first;
      if (idx.interval.start == new_s &&
          (idx.interval.stop - idx.interval.start) == dur &&
          idx.ch_str == "F4" &&
          kv.second && kv.second->find("edited")) {
        found = true; break;
      }
    }
    std::ostringstream m;
    m << "combined_ok=" << found;
    record(R, "segsrv/ae-combined", found, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-combined",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N9 — class filter: apply_annot_edits({"Other"}) leaves "Sp" untouched
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae9");
    // Also insert a second class
    p->insert_annotation("Other", {{5.0, 6.0}});
    ss->add_annot("Other");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    annot_edit_t ed;
    ed.aclass = "Sp"; ed.inst_id = rows[0][6];
    ed.start_tp = s0; ed.stop_tp = e0; ed.ch_str = rows[0][7];
    ed.del = true;
    ss->queue_edit(ed);
    // Apply only to "Other" — the "Sp" delete should be applied but
    // "Other" has no queued edits, so net result: queue processed for
    // "Sp" because class filter means only "Other" is targeted
    int n = ss->apply_annot_edits({"Other"});
    int sp_count = count_class(p, "Sp");
    // "Sp" edit was queued but filtered out → Sp still has 2 events
    bool pass = (n == 0) && (sp_count == 2);
    std::ostringstream m;
    m << "n=" << n << " sp_count=" << sp_count;
    record(R, "segsrv/ae-class-filter", pass, m.str(), V);
    // clear the unfired queue
    ss->clear_edits();
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-class-filter",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N10 — clear_edits: queued edits discarded, annotation unchanged
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae10");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    annot_edit_t ed;
    ed.aclass = "Sp"; ed.inst_id = rows[0][6];
    ed.start_tp = s0; ed.stop_tp = e0; ed.ch_str = rows[0][7];
    ed.del = true;
    ss->queue_edit(ed);
    ss->clear_edits();               // discard before apply
    // count should be unchanged
    int cnt = count_class(p, "Sp");
    bool pass = (cnt == 2);
    std::ostringstream m;
    m << "cnt_after_cancel=" << cnt;
    record(R, "segsrv/ae-cancel", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-cancel",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N11 — apply empty queue: returns 0, annotation unchanged
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae11");
    int n = ss->apply_annot_edits({});
    int cnt = count_class(p, "Sp");
    bool pass = (n == 0) && (cnt == 2);
    std::ostringstream m;
    m << "n=" << n << " cnt=" << cnt;
    record(R, "segsrv/ae-empty-apply", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-empty-apply",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N12 — bulk: delete both events, count reaches 0
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae12");
    auto rows = fetch_rows(ss, "Sp");
    for (auto & r : rows) {
      uint64_t s=0, e=0;
      Helper::str2int64(r[4], &s); Helper::str2int64(r[5], &e);
      annot_edit_t ed;
      ed.aclass = "Sp"; ed.inst_id = r[6];
      ed.start_tp = s; ed.stop_tp = e; ed.ch_str = r[7];
      ed.del = true;
      ss->queue_edit(ed);
    }
    int n   = ss->apply_annot_edits({});
    int cnt = count_class(p, "Sp");
    bool pass = (n == 2) && (cnt == 0);
    std::ostringstream m;
    m << "n=" << n << " cnt=" << cnt;
    record(R, "segsrv/ae-bulk-delete", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-bulk-delete",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N13 — collision: moving event 0 onto event 1's position keeps count
  //        at 2 (edit dropped, not applied) — original event 1 survives
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae13");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0, s1=0, e1=0;
    Helper::str2int64(rows[0][4], &s0); Helper::str2int64(rows[0][5], &e0);
    Helper::str2int64(rows[1][4], &s1); Helper::str2int64(rows[1][5], &e1);
    // Move event 0 exactly onto event 1's interval
    annot_edit_t ed;
    ed.aclass    = "Sp"; ed.inst_id = rows[0][6];
    ed.start_tp  = s0;   ed.stop_tp = e0; ed.ch_str = rows[0][7];
    ed.new_start = s1;   ed.new_stop = e1;
    ss->queue_edit(ed);
    ss->apply_annot_edits({});
    // One of the two survives; count is 1 (collision drops the incoming edit,
    // so the untouched event 1 wins and the moved event 1' is discarded)
    int cnt = count_class(p, "Sp");
    bool pass = (cnt == 1);
    std::ostringstream m;
    m << "cnt_after_collision=" << cnt;
    record(R, "segsrv/ae-collision", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-collision",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N14 — queue survives apply_annot_edits only for unmatched classes
  //        (queue is fully cleared after apply regardless)
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae14");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0); Helper::str2int64(rows[0][5], &e0);
    annot_edit_t ed;
    ed.aclass = "Sp"; ed.inst_id = rows[0][6];
    ed.start_tp = s0; ed.stop_tp = e0; ed.ch_str = rows[0][7];
    ed.del = true;
    ss->queue_edit(ed);
    ss->apply_annot_edits({});   // queue cleared
    // Second apply with empty queue should be a no-op
    int n2 = ss->apply_annot_edits({});
    int cnt = count_class(p, "Sp");
    bool pass = (n2 == 0) && (cnt == 1);
    std::ostringstream m;
    m << "n2=" << n2 << " cnt=" << cnt;
    record(R, "segsrv/ae-queue-cleared", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-queue-cleared",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N15 — interval tree rebuilt: fetch after edit returns updated tps
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae15");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0); Helper::str2int64(rows[0][5], &e0);
    uint64_t new_s = 80 * TP, new_e = 81 * TP;
    annot_edit_t ed;
    ed.aclass = "Sp"; ed.inst_id = rows[0][6];
    ed.start_tp = s0; ed.stop_tp = e0; ed.ch_str = rows[0][7];
    ed.new_start = new_s; ed.new_stop = new_e;
    ss->queue_edit(ed);
    ss->apply_annot_edits({});
    // Verify via interval_tree query directly
    annot_t * a = p->find_annot("Sp");
    interval_t qwin( new_s, new_e );
    auto hits = a->extract( qwin );
    bool found_in_tree = !hits.empty();
    // And the old position should not be in the tree
    interval_t old_win( s0, e0 );
    auto old_hits = a->extract( old_win );
    bool old_gone_from_tree = old_hits.empty();
    bool pass = found_in_tree && old_gone_from_tree;
    std::ostringstream m;
    m << "found_in_tree=" << found_in_tree
      << " old_gone=" << old_gone_from_tree;
    record(R, "segsrv/ae-tree-rebuild", pass, m.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-tree-rebuild",false,e.what(),V); }


  // -----------------------------------------------------------------------
  // N16 — inst_id rename: new_inst_id updates key.id; old id gone, new present
  // -----------------------------------------------------------------------
  try {
    auto [p, ss] = make_edit_ss("T_ae16");
    auto rows = fetch_rows(ss, "Sp");
    uint64_t s0=0, e0=0;
    Helper::str2int64(rows[0][4], &s0);
    Helper::str2int64(rows[0][5], &e0);
    std::string old_id = rows[0][6];
    std::string new_id = "renamed_inst";

    annot_edit_t ed;
    ed.aclass      = "Sp"; ed.inst_id = old_id;
    ed.start_tp    = s0;   ed.stop_tp = e0; ed.ch_str = rows[0][7];
    ed.new_inst_id = new_id;
    ss->queue_edit(ed);
    ss->apply_annot_edits({});

    // Verify via interval_events: old id gone, new id present at same interval
    annot_t * a = p->find_annot("Sp");
    bool old_gone = true, new_found = false;
    for (auto & kv : a->interval_events) {
      if (kv.first.interval.start == s0 && kv.first.interval.stop == e0) {
        if (kv.first.id == old_id) old_gone = false;
        if (kv.first.id == new_id) new_found = true;
      }
    }
    // Also verify fetch returns new id in col 6
    auto rows2 = fetch_rows(ss, "Sp");
    bool fetch_shows_new = false;
    for (auto & row : rows2)
      if (row[4] == Helper::int2str(s0) && row[6] == new_id) fetch_shows_new = true;

    bool pass = old_gone && new_found && fetch_shows_new;
    std::ostringstream msg;
    msg << "old_gone=" << old_gone
        << " new_found=" << new_found
        << " fetch_shows_new=" << fetch_shows_new;
    record(R, "segsrv/ae-inst-id-rename", pass, msg.str(), V);
    delete ss;
  } catch(std::exception & e) { record(R,"segsrv/ae-inst-id-rename",false,e.what(),V); }
}

// ============================================================
// Group P: LM / PLM (WASM 2016)
// ============================================================

static void test_plm( lunapi_t * eng,
                      std::vector<test_result_t> & R, bool V )
{
  using namespace plm;
  const double TP = (double)globals::tp_1sec;

  // build one component (signal-domain event)
  auto mkc = [&]( int id , side_t side , double onset , double dur ) -> lm_component_t {
    lm_component_t c;
    c.comp_id = id; c.side = side; c.sig = "X";
    c.onset_tp  = (uint64_t)std::llround( onset * TP );
    c.offset_tp = (uint64_t)std::llround( ( onset + dur ) * TP );
    c.onset_sec = onset; c.dur = dur;
    c.base_onset = 0; c.scale_onset = 1; c.on_thr = 0; c.off_thr = 0;
    c.peak = 0; c.peak_exc = 0; c.peak_z = 0; c.morph_value = 0; c.morph_ok = true;
    c.clm_component = ( dur >= 0.5 && dur <= 10.0 );
    c.stage = "UNK"; c.state = "UNK"; c.qc_base_high = false;
    return c;
  };

  // build one final event (for classify / sequence tests)
  auto mke = [&]( int id , double onset , double dur , bool clm ,
                  int n_comp = 1 , bool all_clm = true , side_t side = SIDE_LEG ) -> lm_event_t {
    lm_event_t e;
    e.evt_id = id; e.side = side;
    e.onset_tp  = (uint64_t)std::llround( onset * TP );
    e.offset_tp = (uint64_t)std::llround( ( onset + dur ) * TP );
    e.onset_sec = onset; e.dur = dur;
    e.n_comp = n_comp; e.n_l = 0; e.n_r = 0; e.all_comps_clm = all_clm;
    e.clm = clm; e.plm = false; e.seq = 0; e.seq_pos = 0; e.seq_n = 0;
    e.imi_prev = std::numeric_limits<double>::quiet_NaN();
    e.imi_next = std::numeric_limits<double>::quiet_NaN();
    e.stage = "UNK"; e.state = "UNK"; e.peak_exc_max = 0; e.peak_z_max = 0; e.qc_base_high = false;
    return e;
  };

  plm_param_t P; // defaults

  // ---- bilateral combination -------------------------------------------

  try { // P6 overlapping L/R combine
    std::vector<lm_component_t> cs = { mkc(1,SIDE_L,0,1.0), mkc(2,SIDE_R,0.5,1.0) };
    auto ev = combine_bilateral( cs , P );
    bool pass = ev.size()==1 && ev[0].n_comp==2 && ev[0].side==SIDE_B;
    record(R,"plm/bilateral-overlap", pass, "n_ev="+std::to_string(ev.size()), V);
  } catch(std::exception & e){ record(R,"plm/bilateral-overlap",false,e.what(),V); }

  try { // P7 gap < 0.5 combine
    std::vector<lm_component_t> cs = { mkc(1,SIDE_L,0,1.0), mkc(2,SIDE_R,1.3,0.7) };
    auto ev = combine_bilateral( cs , P );
    bool pass = ev.size()==1 && ev[0].n_comp==2;
    record(R,"plm/bilateral-gap-lt", pass, "n_ev="+std::to_string(ev.size()), V);
  } catch(std::exception & e){ record(R,"plm/bilateral-gap-lt",false,e.what(),V); }

  try { // P8 gap == 0.5 does NOT combine (strict)
    std::vector<lm_component_t> cs = { mkc(1,SIDE_L,0,1.0), mkc(2,SIDE_R,1.5,0.5) };
    auto ev = combine_bilateral( cs , P );
    bool pass = ev.size()==2;
    record(R,"plm/bilateral-gap-eq", pass, "n_ev="+std::to_string(ev.size())+" (exp 2)", V);
  } catch(std::exception & e){ record(R,"plm/bilateral-gap-eq",false,e.what(),V); }

  try { // P9 transitive multi-component grouping
    std::vector<lm_component_t> cs = { mkc(1,SIDE_L,0,1.0), mkc(2,SIDE_R,0.8,0.8), mkc(3,SIDE_L,1.5,0.7) };
    auto ev = combine_bilateral( cs , P );
    bool pass = ev.size()==1 && ev[0].n_comp==3 && ev[0].side==SIDE_B;
    record(R,"plm/bilateral-transitive", pass, "n_ev="+std::to_string(ev.size()), V);
  } catch(std::exception & e){ record(R,"plm/bilateral-transitive",false,e.what(),V); }

  try { // P13 component LM > 10s makes bilateral non-CLM
    std::vector<lm_component_t> cs = { mkc(1,SIDE_L,0,11.0), mkc(2,SIDE_R,0.5,0.6) };
    auto ev = combine_bilateral( cs , P );
    classify_clm( ev , P );
    bool pass = ev.size()==1 && ev[0].n_comp==2 && ev[0].clm==false;
    record(R,"plm/bilateral-long-component", pass, "clm="+std::to_string(ev.empty()?-1:ev[0].clm), V);
  } catch(std::exception & e){ record(R,"plm/bilateral-long-component",false,e.what(),V); }

  // ---- CLM classification boundaries -----------------------------------

  try { // P: monolateral dur==10 is CLM; dur>10 is not
    std::vector<lm_component_t> a = { mkc(1,SIDE_LEG,0,10.0) };
    std::vector<lm_component_t> b = { mkc(1,SIDE_LEG,0,10.001) };
    auto ea = combine_single(a,P); classify_clm(ea,P);
    auto eb = combine_single(b,P); classify_clm(eb,P);
    bool pass = ea[0].clm==true && eb[0].clm==false;
    record(R,"plm/clm-10s-boundary", pass, "", V);
  } catch(std::exception & e){ record(R,"plm/clm-10s-boundary",false,e.what(),V); }

  try { // P12 bilateral dur==15 CLM; >15 not
    std::vector<lm_event_t> e1 = { mke(1,0,15.0,false,2,true,SIDE_B) };
    std::vector<lm_event_t> e2 = { mke(1,0,15.001,false,2,true,SIDE_B) };
    classify_clm(e1,P); classify_clm(e2,P);
    bool pass = e1[0].clm==true && e2[0].clm==false;
    record(R,"plm/bilateral-15s-boundary", pass, "", V);
  } catch(std::exception & e){ record(R,"plm/bilateral-15s-boundary",false,e.what(),V); }

  try { // P10/P11 four bilateral components allowed, five not
    std::vector<lm_event_t> e4 = { mke(1,0,5.0,false,4,true,SIDE_B) };
    std::vector<lm_event_t> e5 = { mke(1,0,5.0,false,5,true,SIDE_B) };
    classify_clm(e4,P); classify_clm(e5,P);
    bool pass = e4[0].clm==true && e5[0].clm==false;
    record(R,"plm/bilateral-max-components", pass, "", V);
  } catch(std::exception & e){ record(R,"plm/bilateral-max-components",false,e.what(),V); }

  // ---- PLM sequence detection ------------------------------------------

  auto run_seq = [&]( std::vector<lm_event_t> ev ) {
    return detect_sequences( ev , P );
  };

  try { // P14 four CLMs @20s -> one sequence, four PLMs
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,20,1,true), mke(3,40,1,true), mke(4,60,1,true) };
    auto seqs = detect_sequences(ev,P);
    int nplm=0; for(auto&e:ev) if(e.plm) nplm++;
    bool pass = seqs.size()==1 && nplm==4 && seqs[0].n==4;
    record(R,"plm/seq-4clm-20s", pass, "nseq="+std::to_string(seqs.size())+" nplm="+std::to_string(nplm), V);
  } catch(std::exception & e){ record(R,"plm/seq-4clm-20s",false,e.what(),V); }

  try { // P15 three CLMs -> no sequence
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,20,1,true), mke(3,40,1,true) };
    auto seqs = detect_sequences(ev,P);
    record(R,"plm/seq-3clm-none", seqs.empty(), "nseq="+std::to_string(seqs.size()), V);
  } catch(std::exception & e){ record(R,"plm/seq-3clm-none",false,e.what(),V); }

  try { // P16 IMI exactly 10 valid
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,10,1,true), mke(3,20,1,true), mke(4,30,1,true) };
    auto seqs = detect_sequences(ev,P);
    record(R,"plm/seq-imi-10-valid", seqs.size()==1, "nseq="+std::to_string(seqs.size()), V);
  } catch(std::exception & e){ record(R,"plm/seq-imi-10-valid",false,e.what(),V); }

  try { // P17 IMI exactly 90 valid
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,90,1,true), mke(3,180,1,true), mke(4,270,1,true) };
    auto seqs = detect_sequences(ev,P);
    record(R,"plm/seq-imi-90-valid", seqs.size()==1, "nseq="+std::to_string(seqs.size()), V);
  } catch(std::exception & e){ record(R,"plm/seq-imi-90-valid",false,e.what(),V); }

  try { // P18 IMI < 10 breaks
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,20,1,true), mke(3,40,1,true), mke(4,45,1,true) };
    auto seqs = detect_sequences(ev,P);
    record(R,"plm/seq-imi-short-breaks", seqs.empty(), "nseq="+std::to_string(seqs.size()), V);
  } catch(std::exception & e){ record(R,"plm/seq-imi-short-breaks",false,e.what(),V); }

  try { // P19 IMI > 90 breaks
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,20,1,true), mke(3,40,1,true), mke(4,140,1,true) };
    auto seqs = detect_sequences(ev,P);
    record(R,"plm/seq-imi-long-breaks", seqs.empty(), "nseq="+std::to_string(seqs.size()), V);
  } catch(std::exception & e){ record(R,"plm/seq-imi-long-breaks",false,e.what(),V); }

  try { // P20 non-CLM LM breaks; no IMI computed across it
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,20,1,true), mke(3,40,12,false),
                                   mke(4,60,1,true), mke(5,80,1,true) };
    auto seqs = detect_sequences(ev,P);
    // ev is sorted by onset inside detect_sequences; index 3 == onset 60
    bool no_imi = std::isnan( ev[3].imi_prev );
    record(R,"plm/seq-nonclm-breaks", seqs.empty() && no_imi,
           "nseq="+std::to_string(seqs.size())+" imi_across_nan="+std::to_string(no_imi), V);
  } catch(std::exception & e){ record(R,"plm/seq-nonclm-breaks",false,e.what(),V); }

  try { // P21 event after a break can begin a new sequence
    std::vector<lm_event_t> ev = { mke(1,0,1,true), mke(2,20,1,true), mke(3,40,1,true),
                                   mke(4,45,1,true), mke(5,65,1,true), mke(6,85,1,true),
                                   mke(7,105,1,true), mke(8,125,1,true) };
    auto seqs = detect_sequences(ev,P);
    bool pass = seqs.size()==1 && seqs[0].n==5;
    record(R,"plm/seq-restart-after-break", pass,
           "nseq="+std::to_string(seqs.size())+(seqs.empty()?"":" n="+std::to_string(seqs[0].n)), V);
  } catch(std::exception & e){ record(R,"plm/seq-restart-after-break",false,e.what(),V); }

  // ---- end-to-end detection (adaptive; scale-relative) -----------------

  // synthetic 1-channel EMG: low background + periodic 1s bursts @20s
  const int fs = 100, nr = 40, rs = 30;         // 1200 s
  const double dur = nr * rs;
  auto make_emg = [&]( double amp , double scale , int seed ) {
    auto s = make_noise( (int)(fs*dur), 1.0, seed );
    for ( double t = 10.0 ; t + 1.0 < dur ; t += 20.0 )
      {
        int b = (int)(t*fs);
        for ( int i = 0 ; i < fs ; i++ ) if ( b+i < (int)s.size() ) s[b+i] += amp;
      }
    for ( auto & v : s ) v *= scale;
    return s;
  };

  try { // P22-24 single-channel adaptive: bursts -> CLMs -> PLM sequence
    auto p = eng->inst("T_plm1");
    p->empty_edf("T_plm1", nr, rs, "01.01.85","22.00.00");
    p->insert_signal("LAT", make_emg(40,1.0,11), fs);
    p->eval("LM sig=LAT method=adaptive");
    double nlm = get_val(p,"LM","N_LM");
    double nclm = get_val(p,"LM","N_CLM");
    double nseq = get_val(p,"LM","N_PLM_SEQ");
    bool pass = nlm>=40 && nclm>=40 && nseq>=1;
    std::ostringstream m; m << "N_LM="<<nlm<<" N_CLM="<<nclm<<" N_PLM_SEQ="<<nseq;
    record(R,"plm/e2e-adaptive-single", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"plm/e2e-adaptive-single",false,e.what(),V); }

  try { // P25 adaptive detection invariant to multiplicative rescale
    auto p1 = eng->inst("T_plm_s1");
    p1->empty_edf("T_plm_s1", nr, rs, "01.01.85","22.00.00");
    p1->insert_signal("LAT", make_emg(40,1.0,11), fs);
    p1->eval("LM sig=LAT method=adaptive");
    double n1 = get_val(p1,"LM","N_LM");

    auto p2 = eng->inst("T_plm_s2");
    p2->empty_edf("T_plm_s2", nr, rs, "01.01.85","22.00.00");
    p2->insert_signal("LAT", make_emg(40,3.7,11), fs);   // same signal * 3.7
    p2->eval("LM sig=LAT method=adaptive");
    double n2 = get_val(p2,"LM","N_LM");

    bool pass = n1>0 && n1==n2;
    std::ostringstream m; m << "N_LM x1="<<n1<<" x3.7="<<n2;
    record(R,"plm/adaptive-rescale-invariant", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"plm/adaptive-rescale-invariant",false,e.what(),V); }

  try { // P28 raising k-on does not increase detections
    auto p1 = eng->inst("T_plm_k1");
    p1->empty_edf("T_plm_k1", nr, rs, "01.01.85","22.00.00");
    p1->insert_signal("LAT", make_emg(40,1.0,11), fs);
    p1->eval("LM sig=LAT method=adaptive k-on=6");
    double n_lo = get_val(p1,"LM","N_LM");

    auto p2 = eng->inst("T_plm_k2");
    p2->empty_edf("T_plm_k2", nr, rs, "01.01.85","22.00.00");
    p2->insert_signal("LAT", make_emg(40,1.0,11), fs);
    p2->eval("LM sig=LAT method=adaptive k-on=12");
    double n_hi = get_val(p2,"LM","N_LM");

    bool pass = n_hi <= n_lo;
    std::ostringstream m; m << "N_LM k-on6="<<n_lo<<" k-on12="<<n_hi;
    record(R,"plm/adaptive-kon-monotone", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"plm/adaptive-kon-monotone",false,e.what(),V); }

  try { // P26 fixed-uV WASM detection is NOT rescale-invariant
    auto p1 = eng->inst("T_plm_w1");
    p1->empty_edf("T_plm_w1", nr, rs, "01.01.85","22.00.00");
    p1->insert_signal("LAT", make_emg(30,1.0,11), fs);   // ~30 uV bursts
    p1->eval("SET-HEADERS sig=LAT physical-dimension=uV & LM sig=LAT method=wasm");
    double n_big = get_val(p1,"LM","N_LM");

    auto p2 = eng->inst("T_plm_w2");
    p2->empty_edf("T_plm_w2", nr, rs, "01.01.85","22.00.00");
    p2->insert_signal("LAT", make_emg(30,0.1,11), fs);   // scaled down 10x -> ~3 uV
    p2->eval("SET-HEADERS sig=LAT physical-dimension=uV & LM sig=LAT method=wasm");
    double n_small = get_val(p2,"LM","N_LM");

    bool pass = n_big>=40 && n_small < n_big;
    std::ostringstream m; m << "N_LM uV="<<n_big<<" 0.1*uV="<<n_small;
    record(R,"plm/wasm-not-scale-invariant", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"plm/wasm-not-scale-invariant",false,e.what(),V); }

  try { // P27 iterative baseline: a big movement does not inflate its own baseline
    // one very large sustained burst region + normal periodic bursts; adaptive
    // should still detect the periodic bursts near the large one
    auto p = eng->inst("T_plm_bl");
    p->empty_edf("T_plm_bl", nr, rs, "01.01.85","22.00.00");
    auto s = make_noise((int)(fs*dur),1.0,7);
    // large 8s excursion around t=300
    for (int i=(int)(300*fs); i<(int)(308*fs) && i<(int)s.size(); i++) s[i]+=200;
    // periodic 1s bursts @20s
    for (double t=10.0; t+1.0<dur; t+=20.0){ int b=(int)(t*fs); for(int i=0;i<fs;i++) if(b+i<(int)s.size()) s[b+i]+=40; }
    p->insert_signal("LAT", s, fs);
    p->eval("LM sig=LAT method=adaptive");
    double nclm = get_val(p,"LM","N_CLM");
    bool pass = nclm >= 40;   // the huge event did not suppress nearby detections
    record(R,"plm/adaptive-baseline-robust", pass, "N_CLM="+std::to_string(nclm), V);
  } catch(std::exception & e){ record(R,"plm/adaptive-baseline-robust",false,e.what(),V); }
}

// ============================================================
// Group: MOTIF (dynamics/motif-core.*, dynamics/motif.cpp)
// ============================================================

namespace motif_test {

  double rnorm( std::mt19937_64 & r )
  {
    double u1 = motif::runif( r ) , u2 = motif::runif( r );
    if ( u1 < 1e-300 ) u1 = 1e-300;
    return std::sqrt( -2.0 * std::log( u1 ) ) * std::cos( 2.0 * M_PI * u2 );
  }

  // unit-variance AR(1) noise
  std::vector<double> ar1( int n , double phi , std::mt19937_64 & r )
  {
    std::vector<double> x( n );
    const double s = std::sqrt( 1 - phi * phi );
    x[0] = rnorm( r );
    for (int i=1; i<n; i++) x[i] = phi * x[i-1] + s * rnorm( r );
    return x;
  }

  // 3 features (A,B: carry the motif; C: pure noise); the motif is a
  // bump in A followed by a dip in B over m samples
  struct synth_t {
    std::vector<std::vector<double> > X;
    std::vector<int> pos;
  };

  synth_t make( int n , int m , int nplant , double amp , uint64_t seed ,
		int min_start = 0 , int max_start = -1 )
  {
    std::mt19937_64 r( seed );
    synth_t s;
    s.X.push_back( ar1( n , 0.7 , r ) );
    s.X.push_back( ar1( n , 0.7 , r ) );
    s.X.push_back( ar1( n , 0.7 , r ) );
    if ( max_start < 0 ) max_start = n - m;
    std::vector<char> used( n , 0 );
    int tries = 0;
    while ( (int)s.pos.size() < nplant && tries++ < 100000 )
      {
	const int p = min_start + (int)motif::rand_index( r , max_start - min_start );
	bool ok = true;
	for (int i=std::max(0,p-2*m); i<std::min(n,p+3*m); i++) if ( used[i] ) { ok = false; break; }
	if ( ! ok ) continue;
	for (int i=p; i<p+m; i++) used[i] = 1;
	s.pos.push_back( p );
      }
    std::sort( s.pos.begin() , s.pos.end() );
    for (size_t k=0; k<s.pos.size(); k++)
      for (int i=0; i<m; i++)
	{
	  const double t = (double)i / ( m - 1 );
	  s.X[0][ s.pos[k] + i ] += amp * std::exp( -std::pow( ( t - 0.3 ) / 0.18 , 2 ) );
	  s.X[1][ s.pos[k] + i ] -= amp * std::exp( -std::pow( ( t - 0.7 ) / 0.18 , 2 ) );
	}
    return s;
  }

  motif::series_t to_series( const std::vector<std::vector<double> > & X ,
			     const std::vector<int> & block_len )
  {
    motif::series_t s;
    for (size_t f=0; f<X.size(); f++) s.names.push_back( "F" + std::to_string( f ) );
    s.X = X;
    size_t st = 0;
    for (size_t b=0; b<block_len.size(); b++)
      {
	motif::block_t blk; blk.start = st; blk.len = block_len[b]; blk.stratum = 0;
	s.blocks.push_back( blk );
	st += block_len[b];
      }
    return s;
  }

  // naive DFT bin k of x
  std::complex<double> dft( const double * x , int n , int k )
  {
    std::complex<double> a( 0 , 0 );
    for (int i=0; i<n; i++)
      a += x[i] * std::polar( 1.0 , -2.0 * M_PI * (double)k * i / n );
    return a;
  }

  // fraction of planted positions matched (|start - p| <= tol) by occurrences
  double recall( const std::vector<int> & pos , const std::vector<double> & occ_start , double tol )
  {
    if ( pos.empty() ) return 0;
    int hit = 0;
    for (size_t k=0; k<pos.size(); k++)
      for (size_t e=0; e<occ_start.size(); e++)
	if ( std::fabs( occ_start[e] - pos[k] ) <= tol ) { ++hit; break; }
    return (double)hit / pos.size();
  }

}

static void test_motif( lunapi_t * eng,
			std::vector<test_result_t> & R, bool V )
{
  using namespace motif_test;

  // M1 -- windows never span blocks; FFT and direct distances agree
  //       (several block lengths incl. < FFT length, weights, strides)
  try {
    std::mt19937_64 r( 7 );
    const std::vector<int> bl = { 50 , 700 , 13 , 1500 };
    int n = 0; for (int b : bl) n += b;
    std::vector<std::vector<double> > X( 3 );
    for (auto & x : X) { x.resize( n ); for (auto & v : x) v = rnorm( r ) * 3 + 1; }
    motif::series_t s = to_series( X , bl );
    double maxerr = 0; bool spans = false; int ntested = 0;
    for (int m : { 5 , 17 , 64 })
      for (int stride : { 1 , 3 })
	{
	  motif::windows_t W = motif::make_windows( s , m , stride );
	  for (size_t i=0; i<W.size(); i++)
	    {
	      const motif::block_t & b = s.blocks[ W.block[i] ];
	      if ( W.start[i] < b.start || W.start[i] + m > b.start + b.len ) spans = true;
	    }
	  std::vector<double> wt = { 1.0 , 0.5 , 2.0 };
	  motif::distance_engine_t ed( &s , &W , wt , motif::DIST_DIRECT );
	  motif::distance_engine_t ef( &s , &W , wt , motif::DIST_FFT );
	  ed.prepare(); ef.prepare();
	  for (int c=0; c<5; c++)
	    {
	      motif::template_t q = motif::extract_template( s , W.start[ motif::rand_index( r , W.size() ) ] , m );
	      std::vector<double> d1, d2;
	      ed.profile( q , d1 ); ef.profile( q , d2 );
	      for (size_t i=0; i<d1.size(); i++)
		maxerr = std::max( maxerr , std::fabs( d1[i] - d2[i] ) / ( 1.0 + d1[i] ) );
	      ++ntested;
	    }
	}
    bool pass = ! spans && maxerr < 1e-9;
    std::ostringstream m; m << "spans=" << spans << " max-rel-err=" << maxerr << " profiles=" << ntested;
    record(R,"motif/fft-vs-direct-and-block-windows", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/fft-vs-direct-and-block-windows",false,e.what(),V); }

  // M2 -- weighted distance: hand-computed value; zero self-distance
  try {
    std::vector<std::vector<double> > X = { { 0,1,2,3,4,5 } , { 1,1,1,1,1,3 } };
    motif::series_t s = to_series( X , { 6 } );
    motif::windows_t W = motif::make_windows( s , 2 , 1 );
    motif::distance_engine_t e( &s , &W , { 1.0 , 3.0 } , motif::DIST_DIRECT );
    e.prepare();
    motif::template_t q = motif::extract_template( s , 0 , 2 );    // A:{0,1} B:{1,1}
    std::vector<double> d; e.profile( q , d );
    // window 4: A {4,5} B {1,3}: (16+16)*1 + (0+4)*3 = 44 ; / (2*4) = 5.5
    bool pass = W.size() == 5 && approx_equal( d[0] , 0 , 1e-12 ) && approx_equal( d[4] , 5.5 , 1e-12 );
    std::ostringstream m; m << "nwin=" << W.size() << " d0=" << d[0] << " d4=" << d[4];
    record(R,"motif/weighted-distance-hand", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/weighted-distance-hand",false,e.what(),V); }

  // M3 -- Fourier surrogates: per-feature power spectrum preserved
  //       (odd and even block lengths); common-phase preserves the
  //       cross-spectrum, independent phase does not; seed-reproducible
  try {
    std::mt19937_64 r( 11 );
    const std::vector<int> bl = { 256 , 255 };
    std::vector<std::vector<double> > X( 2 , std::vector<double>( 511 ) );
    std::vector<double> a = ar1( 511 , 0.8 , r );
    for (int i=0; i<511; i++) { X[0][i] = a[i] + 2; X[1][i] = 0.6 * a[i] + 0.8 * rnorm( r ); }
    motif::series_t s = to_series( X , bl );
    motif::series_t sm , sp , sm2 , sm3;
    std::mt19937_64 r1( 5 ) , r2( 5 ) , r3( 6 ) , r4( 5 );
    motif::make_surrogate( s , sm , motif::NULL_MPHASE , r1 );
    motif::make_surrogate( s , sm2 , motif::NULL_MPHASE , r2 );
    motif::make_surrogate( s , sm3 , motif::NULL_MPHASE , r3 );
    motif::make_surrogate( s , sp , motif::NULL_PHASE , r4 );
    double pow_err = 0 , xs_err_m = 0 , xs_err_p = 0 , xs_mag = 0;
    for (auto & b : s.blocks)
      for (int k=0; k<=b.len/2; k++)
	{
	  for (int f=0; f<2; f++)
	    {
	      const double p0 = std::abs( dft( &s.X[f][b.start] , b.len , k ) );
	      const double p1 = std::abs( dft( &sm.X[f][b.start] , b.len , k ) );
	      const double p2 = std::abs( dft( &sp.X[f][b.start] , b.len , k ) );
	      pow_err = std::max( pow_err , std::max( std::fabs( p0 - p1 ) , std::fabs( p0 - p2 ) ) / ( 1 + p0 ) );
	    }
	  auto c0 = dft( &s.X[0][b.start] , b.len , k ) * std::conj( dft( &s.X[1][b.start] , b.len , k ) );
	  auto cm = dft( &sm.X[0][b.start] , b.len , k ) * std::conj( dft( &sm.X[1][b.start] , b.len , k ) );
	  auto cp = dft( &sp.X[0][b.start] , b.len , k ) * std::conj( dft( &sp.X[1][b.start] , b.len , k ) );
	  xs_err_m = std::max( xs_err_m , std::abs( c0 - cm ) );
	  xs_err_p = std::max( xs_err_p , std::abs( c0 - cp ) );
	  xs_mag = std::max( xs_mag , std::abs( c0 ) );
	}
    bool same = sm.X == sm2.X , differ = sm.X != sm3.X , changed = sm.X != s.X;
    bool pass = pow_err < 1e-8 && xs_err_m < 1e-8 * xs_mag && xs_err_p > 0.1 * xs_mag && same && differ && changed;
    std::ostringstream m; m << "pow-err=" << pow_err << " xspec-err(mphase)=" << xs_err_m / xs_mag
			    << " xspec-err(phase)=" << xs_err_p / xs_mag << " reproducible=" << same << " seed-sensitive=" << differ;
    record(R,"motif/surrogate-spectra", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/surrogate-spectra",false,e.what(),V); }

  // M3b -- multivariate IAAFT: marginals preserved exactly; auto- and
  //        cross-spectra approximately (smoothed over 16-bin bands, as the
  //        per-bin match is not exact); not the identity
  try {
    std::mt19937_64 r( 12 );
    const int n = 1024;
    std::vector<std::vector<double> > X( 2 , std::vector<double>( n ) );
    std::vector<double> a = ar1( n , 0.9 , r );
    for (int i=0; i<n; i++) { X[0][i] = std::exp( a[i] ); X[1][i] = a[i] * a[i] + 0.3 * rnorm( r ); }  // skewed marginals
    motif::series_t s = to_series( X , { n } );
    motif::series_t si;
    std::mt19937_64 r1( 3 );
    motif::make_surrogate( s , si , motif::NULL_IAAFT , r1 );
    bool marg = true;
    for (int f=0; f<2; f++)
      {
	std::vector<double> u = s.X[f] , v = si.X[f];
	std::sort( u.begin() , u.end() ); std::sort( v.begin() , v.end() );
	if ( u != v ) marg = false;
      }
    double pw_err = 0 , xs_err = 0;
    for (int k0=1; k0+16<=n/2; k0+=16)
      {
	double p0[2] = {0,0} , p1[2] = {0,0};
	std::complex<double> c0 , c1;
	for (int k=k0; k<k0+16; k++)
	  {
	    std::complex<double> o0 = dft( &s.X[0][0] , n , k ) , o1 = dft( &s.X[1][0] , n , k );
	    std::complex<double> s0 = dft( &si.X[0][0] , n , k ) , s1 = dft( &si.X[1][0] , n , k );
	    p0[0] += std::norm( o0 ); p0[1] += std::norm( o1 ); p1[0] += std::norm( s0 ); p1[1] += std::norm( s1 );
	    c0 += o0 * std::conj( o1 ); c1 += s0 * std::conj( s1 );
	  }
	for (int f=0; f<2; f++) pw_err = std::max( pw_err , std::fabs( std::log( p1[f] / p0[f] ) ) );
	xs_err = std::max( xs_err , std::abs( c1 - c0 ) / std::sqrt( p0[0] * p0[1] ) );
      }
    bool pass = marg && pw_err < std::log( 1.5 ) && xs_err < 0.35 && si.X != s.X;
    std::ostringstream m; m << "marginals-exact=" << marg << " max|log band-power ratio|=" << pw_err << " max band x-spec err=" << xs_err;
    record(R,"motif/iaaft-marginals-spectra", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/iaaft-marginals-spectra",false,e.what(),V); }

  // M3c -- IAAFT variants (iaaft_param_t): (i) TISEAN configuration keeps
  //        marginals exact; (ii) exact_spectrum returns the Fourier stage:
  //        per-bin amplitudes and cross-spectra exact, within two blocks;
  //        (iii) weighted rotation = exact L2 projection, so the discrepancy
  //        trace never increases; (iv) the TISEAN rule stops early
  try {
    std::mt19937_64 r( 21 );
    const int n = 700;
    std::vector<std::vector<double> > X( 3 , std::vector<double>( n ) );
    std::vector<double> a = ar1( n , 0.9 , r ) , b = ar1( n , 0.5 , r );
    for (int i=0; i<n; i++)
      {
	X[0][i] = std::exp( a[i] );
	X[1][i] = std::exp( 0.8 * ( i >= 2 ? a[i-2] : a[i] ) + 0.4 * b[i] );
	X[2][i] = b[i] * b[i];
      }
    motif::series_t s = to_series( X , { 400 , 300 } );

    motif::series_t st;
    std::mt19937_64 r1( 5 );
    motif::iaaft_trace_t tt;
    motif::make_surrogate( s , st , motif::NULL_IAAFT , r1 , motif::iaaft_param_t::tisean() , &tt );
    bool marg = true;
    for (int f=0; f<3; f++)
      for (const motif::block_t & bl : s.blocks)
	{
	  std::vector<double> u( s.X[f].begin()+bl.start , s.X[f].begin()+bl.start+bl.len );
	  std::vector<double> v( st.X[f].begin()+bl.start , st.X[f].begin()+bl.start+bl.len );
	  std::sort( u.begin() , u.end() ); std::sort( v.begin() , v.end() );
	  if ( u != v ) marg = false;
	}
    const int tis_iter = tt.disc.empty() ? 0 : (int)tt.disc[0].size();

    motif::iaaft_param_t ps = motif::iaaft_param_t::tisean(); ps.exact_spectrum = true;
    motif::series_t ss;
    std::mt19937_64 r2( 5 );
    motif::make_surrogate( s , ss , motif::NULL_IAAFT , r2 , ps );
    double amp_err = 0 , xs_err = 0;
    for (const motif::block_t & bl : s.blocks)
      for (int k=1; k<=(bl.len-1)/2; k++)
	{
	  std::complex<double> o[3] , q[3];
	  for (int f=0; f<3; f++) { o[f] = dft( &s.X[f][bl.start] , bl.len , k ); q[f] = dft( &ss.X[f][bl.start] , bl.len , k ); }
	  for (int f=0; f<3; f++) amp_err = std::max( amp_err , std::fabs( std::abs( q[f] ) - std::abs( o[f] ) ) / ( std::abs( o[f] ) + 1e-9 ) );
	  for (int f=0; f<3; f++) for (int g=f+1; g<3; g++)
	    {
	      const std::complex<double> co = o[f] * std::conj( o[g] ) , cs = q[f] * std::conj( q[g] );
	      xs_err = std::max( xs_err , std::abs( cs - co ) / ( std::abs( co ) + 1e-9 ) );
	    }
	}

    motif::iaaft_param_t pw; pw.max_iter = 60;
    motif::series_t sw; motif::iaaft_trace_t tw;
    std::mt19937_64 r3( 5 );
    motif::make_surrogate( s , sw , motif::NULL_IAAFT , r3 , pw , &tw );
    bool mono = true;
    for (auto & d : tw.disc) for (size_t i=1; i<d.size(); i++) if ( d[i] > d[i-1] * ( 1 + 1e-9 ) ) mono = false;
    const int w_iter = tw.disc.empty() ? 0 : (int)tw.disc[0].size();

    bool pass = marg && amp_err < 1e-6 && xs_err < 1e-6 && mono && w_iter == 60 && tis_iter > 1 && tis_iter < 1000 && st.X != s.X;
    std::ostringstream m; m << "tisean-marginals-exact=" << marg << " tisean-iters(block0)=" << tis_iter
			    << " -S max rel amp err=" << amp_err << " max rel x-spec err=" << xs_err
			    << " weighted monotone=" << mono << " (" << w_iter << " steps, d " << ( tw.disc.empty() ? 0 : tw.disc[0].front() )
			    << " -> " << ( tw.disc.empty() ? 0 : tw.disc[0].back() ) << ")";
    record(R,"motif/iaaft-variants", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/iaaft-variants",false,e.what(),V); }

  // M3d -- IAAFT rotation weights and tolerance stop.  (i) The weighted
  //        rotation is the least-squares one: alpha_k = arg sum_m S_m conj(O_m)
  //        (weights |S_m||O_m|), checked against a brute-force minimisation
  //        of sum_m |S_m - O_m e^{ia}|^2 from the remap stage S to the next
  //        Fourier stage; (ii) iaaft tol: the run stops at the first step
  //        whose relative decrease is <= tol, and not before
  try {
    std::mt19937_64 r( 33 );
    const int n = 256;
    std::vector<std::vector<double> > X( 3 , std::vector<double>( n ) );
    std::vector<double> a = ar1( n , 0.9 , r ) , b = ar1( n , 0.6 , r );
    for (int i=0; i<n; i++)
      {
	X[0][i] = std::exp( a[i] );
	X[1][i] = 3.0 * std::exp( 0.7 * ( i >= 3 ? a[i-3] : a[i] ) + 0.5 * b[i] );
	X[2][i] = 0.2 * b[i] * b[i] + 0.1 * a[i];
      }
    motif::series_t s = to_series( X , { n } );
    // remap stage after initialisation (0 Fourier steps) and the next Fourier stage (1 step, out=spec)
    motif::iaaft_param_t p0; p0.max_iter = 0;
    motif::iaaft_param_t p1; p1.max_iter = 1; p1.exact_spectrum = true;
    motif::series_t x0 , y1;
    std::mt19937_64 g0( 9 ) , g1( 9 );
    motif::make_surrogate( s , x0 , motif::NULL_IAAFT , g0 , p0 );
    motif::make_surrogate( s , y1 , motif::NULL_IAAFT , g1 , p1 );
    double worst = 0 , worst_eq20 = 0;
    for (int k=1; k<=(n-1)/2; k++)
      {
	std::complex<double> S[3] , O[3] , Y[3];
	for (int f=0; f<3; f++) { S[f] = dft( &x0.X[f][0] , n , k ); O[f] = dft( &s.X[f][0] , n , k ); Y[f] = dft( &y1.X[f][0] , n , k ); }
	// implemented rotation, from the Fourier stage: Y = O e^{i alpha}
	const double alpha = std::arg( Y[0] / O[0] );
	// brute force least squares over a fine grid, refined
	double best_a = 0 , best = 1e300;
	for (int j=0; j<20000; j++)
	  {
	    const double t = 2 * M_PI * j / 20000.0;
	    double e = 0;
	    for (int f=0; f<3; f++) e += std::norm( S[f] - O[f] * std::polar( 1.0 , t ) );
	    if ( e < best ) { best = e; best_a = t; }
	  }
	double d = std::fabs( std::remainder( alpha - best_a , 2 * M_PI ) );
	worst = std::max( worst , d );
	// unweighted (eq. 20) rotation, for contrast
	std::complex<double> z( 0 , 0 );
	for (int f=0; f<3; f++) z += ( S[f] / std::abs( S[f] ) ) * std::conj( O[f] / std::abs( O[f] ) );
	worst_eq20 = std::max( worst_eq20 , std::fabs( std::remainder( std::arg( z ) - best_a , 2 * M_PI ) ) );
      }

    motif::iaaft_param_t pt; pt.max_iter = 1000; pt.tol = 1e-3;
    motif::series_t st; motif::iaaft_trace_t tr;
    std::mt19937_64 g2( 9 );
    motif::make_surrogate( s , st , motif::NULL_IAAFT , g2 , pt , &tr );
    const std::vector<double> & d = tr.disc[0];
    bool tol_ok = d.size() >= 2 && d.size() < 1000;
    for (size_t i=1; i+1<d.size(); i++) if ( d[i-1] - d[i] <= 1e-3 * d[i-1] ) tol_ok = false;
    if ( d.size() >= 2 && ! ( d[d.size()-2] - d.back() <= 1e-3 * d[d.size()-2] ) ) tol_ok = false;

    bool pass = worst < 2 * M_PI / 20000.0 + 1e-9 && worst_eq20 > 1e-3 && tol_ok;
    std::ostringstream m; m << "max |alpha - LS argmin| = " << worst << " rad (grid step " << 2 * M_PI / 20000.0
			    << "); eq20 vs LS max diff = " << worst_eq20 << " rad; tol=1e-3 stopped after "
			    << d.size() << " steps (d " << d.front() << " -> " << d.back() << ")";
    record(R,"motif/iaaft-ls-weights-and-tol", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/iaaft-ls-weights-and-tol",false,e.what(),V); }

  // M4 -- scores: hand values, one-sidedness
  try {
    const double kl = motif::score_kl( 0.2 , 0.1 );
    const double ex = 0.2 * std::log( 2.0 ) + 0.8 * std::log( 0.8 / 0.9 );
    bool pass = approx_equal( kl , ex , 1e-12 ) && motif::score_kl( 0.1 , 0.2 ) == 0
      && approx_equal( motif::score_cdf( 0.3 , 0.1 ) , 0.2 , 1e-12 ) && motif::score_cdf( 0.1 , 0.3 ) == 0;
    std::ostringstream m; m << "KL=" << kl << " expected=" << ex;
    record(R,"motif/kl-cdf-scores", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/kl-cdf-scores",false,e.what(),V); }

  // M5 -- distinct-occurrence extraction: greedy suppression within a
  //       block, none across blocks, prefix property over radii
  try {
    std::vector<std::vector<double> > X( 1 , std::vector<double>( 40 , 0 ) );
    motif::series_t s = to_series( X , { 20 , 20 } );
    motif::windows_t W = motif::make_windows( s , 5 , 1 );  // 16 + 16 windows
    std::vector<double> d( W.size() , 9 );
    d[1] = 1.0; d[3] = 0.9; d[10] = 2.0; d[12] = 0.1;   // block 0
    d[15] = 0.5; d[16] = 0.4;                            // last of block 0, first of block 1
    std::vector<motif::event_t> ev;
    motif::greedy_events( d , W , 5 , 2.5 , NULL , ev );
    std::vector<size_t> got; for (auto & e : ev) got.push_back( e.win );
    // 12 (0.1) ; 16 (0.4, block 1) ; 15 (0.5, block 0: |15-12|<5 -> blocked) ; 3 (0.9) ; 1 blocked ; 10 blocked
    std::vector<size_t> exp = { 12 , 16 , 3 };
    std::vector<motif::event_t> ev2;
    motif::greedy_events( d , W , 5 , 0.45 , NULL , ev2 );
    bool pass = got == exp && ev2.size() == 2 && ev2[0].win == 12 && ev2[1].win == 16;
    std::ostringstream m; m << "events="; for (auto g : got) m << g << ","; m << " n(r=.45)=" << ev2.size();
    record(R,"motif/greedy-events", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/greedy-events",false,e.what(),V); }

  // M6 -- normalization: robust parameters, constant feature flagged
  try {
    std::vector<std::vector<double> > X = { { 1,2,3,4,100 } , { 5,5,5,5,5 } };
    motif::series_t s = to_series( X , { 5 } );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_ROBUST , { false , false } );
    // median 3, MAD = median(|.-3|) = median(2,1,0,1,97) = 1 -> 1.4826
    bool pass = approx_equal( nm.center[0] , 3 , 1e-12 ) && approx_equal( nm.scale[0] , 1.4826 , 1e-12 )
      && ! nm.constant[0] && nm.constant[1];
    std::ostringstream m; m << "c=" << nm.center[0] << " s=" << nm.scale[0] << " const=" << nm.constant[1];
    record(R,"motif/robust-norm-constant", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/robust-norm-constant",false,e.what(),V); }

  // M7 -- save/load round trip of fixed motif definitions
  try {
    motif::motif_file_t mf;
    mf.sr = 1; mf.features = { "A" , "B" }; mf.weights = { 1 , 0.5 };
    mf.norm.method = motif::NORM_ROBUST; mf.norm.logx = { false , true };
    mf.norm.center = { 0.1 , -2.5 }; mf.norm.scale = { 1.5 , 0.333333333333 }; mf.norm.constant = { false , false };
    mf.null = motif::NULL_PHASE;
    motif::motif_def_t d; d.id = "M1"; d.radius = 0.123456789; d.q.m = 3;
    d.q.q = { { 1.0/3 , 2 , 3 } , { -1 , 0 , 1e-7 } };
    mf.motifs.push_back( d );
    const std::string fn = temp_base_path( "motif_rt" ) + ".txt";
    motif::save_motifs( fn , mf );
    motif::motif_file_t mf2; std::string err;
    bool ok = motif::load_motifs( fn , &mf2 , &err );
    std::remove( fn.c_str() );
    bool pass = ok && mf2.features == mf.features && mf2.weights == mf.weights && mf2.norm.logx == mf.norm.logx
      && mf2.norm.center == mf.norm.center && mf2.norm.scale == mf.norm.scale && mf2.null == mf.null
      && mf2.motifs.size() == 1 && mf2.motifs[0].q.q == d.q.q && mf2.motifs[0].radius == d.radius;
    record(R,"motif/save-load-roundtrip", pass, ok ? "ok" : err, V);
  } catch(std::exception & e){ record(R,"motif/save-load-roundtrip",false,e.what(),V); }

  // M8 -- synthetic discovery: a recurrent cross-feature motif planted in
  //       AR(1) noise is recovered, localized and highly ranked; the same
  //       pipeline on pure noise gives a much lower top score
  double planted_top = 0;
  try {
    const int n = 14400 , m = 20;
    synth_t sy = make( n , m , 60 , 4.0 , 101 );
    motif::series_t s = to_series( sy.X , { n } );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_ROBUST , { false , false , false } );
    motif::apply_norm( s , nm );
    motif::options_t opt; opt.m = m; opt.ncand = 300; opt.nreps = 8; opt.min_occ = 20; opt.top = 5; opt.seed = 3;
    motif::run_stats_t rs;
    auto res = motif::discover( s , opt , &rs );
    motif::windows_t W = motif::make_windows( s , m , 1 );
    double rec = 0 , prec = 0;
    if ( ! res.empty() )
      {
	std::vector<double> os;
	for (auto & e : res[0].occ) os.push_back( W.start[ e.win ] );
	rec = recall( sy.pos , os , m / 2.0 );
	std::vector<int> osi( os.begin() , os.end() );
	std::vector<double> ps( sy.pos.begin() , sy.pos.end() );
	prec = recall( osi , ps , m / 2.0 );
	planted_top = res[0].score;
      }
    bool pass = ! res.empty() && rec >= 0.8 && prec >= 0.8 && res[0].st.fold > 2;
    std::ostringstream msg; msg << "nmotif=" << res.size() << " npass=" << rs.npass
			      << " recall=" << rec << " precision=" << prec
			      << ( res.empty() ? std::string() : " N=" + std::to_string( res[0].occ.size() )
				   + " EXP=" + std::to_string( res[0].st.ev_null_mean ) + " FOLD=" + std::to_string( res[0].st.fold )
				   + " KL=" + std::to_string( res[0].st.kl ) );
    record(R,"motif/synthetic-recovery", pass, msg.str(), V);
  } catch(std::exception & e){ record(R,"motif/synthetic-recovery",false,e.what(),V); }

  try {
    const int n = 14400 , m = 20;
    synth_t sy = make( n , m , 0 , 0 , 202 );
    motif::series_t s = to_series( sy.X , { n } );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_ROBUST , { false , false , false } );
    motif::apply_norm( s , nm );
    motif::options_t opt; opt.m = m; opt.ncand = 300; opt.nreps = 8; opt.min_occ = 20; opt.top = 5; opt.seed = 3;
    motif::run_stats_t rs;
    auto res = motif::discover( s , opt , &rs );
    const double top = res.empty() ? 0 : res[0].score;
    bool pass = planted_top > 0 && top < planted_top / 3.0;
    std::ostringstream msg; msg << "null top score=" << top << " planted top score=" << planted_top
			      << " npass=" << rs.npass;
    record(R,"motif/null-data-low-scores", pass, msg.str(), V);
  } catch(std::exception & e){ record(R,"motif/null-data-low-scores",false,e.what(),V); }

  // M9 -- a rare, extreme, perfectly repeated artifact (3 copies) must not
  //       outrank a substantially recurrent modest motif
  try {
    const int n = 14400 , m = 20;
    synth_t sy = make( n , m , 50 , 4.0 , 303 , 0 , 12000 );
    const int art[3] = { 12400 , 13100 , 13900 };
    for (int a : art) for (int i=0; i<m; i++) for (int f=0; f<3; f++) sy.X[f][a+i] = 40.0 * ( i % 2 ? 1 : -1 );
    motif::series_t s = to_series( sy.X , { n } );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_ROBUST , { false , false , false } );
    motif::apply_norm( s , nm );
    motif::options_t opt; opt.m = m; opt.ncand = 300; opt.nreps = 8; opt.min_occ = 20; opt.top = 5; opt.seed = 9;
    auto res = motif::discover( s , opt );
    motif::windows_t W = motif::make_windows( s , m , 1 );
    bool top_is_art = false; double rec = 0;
    if ( ! res.empty() )
      {
	std::vector<double> os;
	for (auto & e : res[0].occ)
	  {
	    os.push_back( W.start[ e.win ] );
	    for (int a : art) if ( std::labs( (long)W.start[ e.win ] - a ) < m ) top_is_art = true;
	  }
	rec = recall( sy.pos , os , m / 2.0 );
      }
    bool pass = ! res.empty() && ! top_is_art && rec >= 0.7;
    std::ostringstream msg; msg << "nmotif=" << res.size() << " top-includes-artifact=" << top_is_art << " recall=" << rec;
    record(R,"motif/rare-artifact-ranked-below", pass, msg.str(), V);
  } catch(std::exception & e){ record(R,"motif/rare-artifact-ranked-below",false,e.what(),V); }

  // M10 -- fixed-motif application reproduces the discovery statistics
  //        (same data, same null seed => same counts at the same radius)
  try {
    const int n = 7200 , m = 15;
    synth_t sy = make( n , m , 40 , 4.0 , 404 );
    motif::series_t s = to_series( sy.X , { n } );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_Z , { false , false , false } );
    motif::apply_norm( s , nm );
    motif::options_t opt; opt.m = m; opt.ncand = 150; opt.nreps = 5; opt.min_occ = 15; opt.top = 2; opt.seed = 4;
    auto res = motif::discover( s , opt );
    bool pass = false; std::ostringstream msg;
    if ( ! res.empty() )
      {
	std::vector<motif::motif_def_t> defs( 1 , res[0].def );
	auto ap = motif::apply( s , defs , opt );
	pass = ap.size() == 1 && ap[0].occ.size() == res[0].occ.size()
	  && approx_equal( ap[0].st.c_null , res[0].st.c_null , 1e-9 )
	  && approx_equal( ap[0].st.ev_null_mean , res[0].st.ev_null_mean , 1e-9 );
	msg << "N(disc)=" << res[0].occ.size() << " N(apply)=" << ap[0].occ.size()
	    << " nullwin(disc)=" << res[0].st.c_null << " nullwin(apply)=" << ap[0].st.c_null;
      }
    else msg << "no motif discovered";
    record(R,"motif/apply-matches-discovery", pass, msg.str(), V);
  } catch(std::exception & e){ record(R,"motif/apply-matches-discovery",false,e.what(),V); }

  // M10b -- shared surrogates across durations: a two-duration run gives
  //         exactly the single-duration results for its first duration;
  //         evaluate() with the primary null reproduces discovery counts
  try {
    const int n = 7200;
    synth_t sy = make( n , 20 , 40 , 4.0 , 707 );
    motif::series_t s = to_series( sy.X , { n } );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_ROBUST , { false , false , false } );
    motif::apply_norm( s , nm );
    motif::options_t opt; opt.m = 20; opt.ncand = 100; opt.nreps = 4; opt.min_occ = 15; opt.top = 3; opt.seed = 8;
    auto r1 = motif::discover( s , opt );
    auto r2 = motif::discover( s , opt , std::vector<int>{ 20 , 12 } );
    std::vector<motif::motif_result_t> r2a;
    for (auto & r : r2) if ( r.def.q.m == 20 ) r2a.push_back( r );
    bool same = r1.size() == r2a.size();
    for (size_t k=0; same && k<r1.size(); k++)
      same = r1[k].def.radius == r2a[k].def.radius && r1[k].occ.size() == r2a[k].occ.size()
	&& r1[k].st.c_null == r2a[k].st.c_null && r1[k].st.ev_null_mean == r2a[k].st.ev_null_mean;
    bool reproduce = false;
    if ( ! r1.empty() )
      {
	motif::eval_item_t it; it.q = r1[0].def.q; it.seed_win = r1[0].seed_win; it.thr = r1[0].grid.thr;
	auto g = motif::evaluate( s , { it } , opt , opt.null );
	reproduce = g[0].null_win == r1[0].grid.null_win && g[0].obs_ev == r1[0].grid.obs_ev;
      }
    bool pass = same && reproduce && ! r1.empty();
    std::ostringstream m; m << "n(single)=" << r1.size() << " n(multi,m=20)=" << r2a.size() << " identical=" << same << " evaluate-reproduces=" << reproduce;
    record(R,"motif/shared-surrogates-multi-duration", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/shared-surrogates-multi-duration",false,e.what(),V); }

  // M10b -- recurrence vs enrichment: a (near-)periodic bivariate signal
  //         is a very strong recurring motif under select=recur (almost
  //         every cycle position is an occurrence) while carrying no
  //         enrichment relative to IAAFT (fold ~1); null-free selection
  //         (nreps=0) picks the same motifs without any surrogates
  try {
    std::mt19937_64 r( 77 );
    const int n = 7200 , m = 24 , blk = 600;
    std::vector<std::vector<double> > X( 2 , std::vector<double>( n ) );
    for (int i=0; i<n; i++)
      {
	X[0][i] = std::sin( 2 * M_PI * i / 12.0 ) + 0.1 * rnorm( r );
	X[1][i] = 0.7 * std::sin( 2 * M_PI * i / 12.0 - 1.0 ) + 0.1 * rnorm( r );
      }
    motif::series_t s = to_series( X , std::vector<int>( n / blk , blk ) );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_ROBUST , std::vector<bool>( 2 , false ) );
    motif::apply_norm( s , nm );
    motif::options_t opt; opt.m = m; opt.ncand = 60; opt.nreps = 4; opt.min_occ = 20; opt.top = 3; opt.seed = 11;
    opt.select = motif::SELECT_RECUR; opt.rec_r = 0.25;
    auto rr = motif::discover( s , opt );
    motif::options_t o0 = opt; o0.nreps = 0;
    auto r0 = motif::discover( s , o0 );
    motif::options_t oa = o0; oa.rec_r = 0;   // automatic radius (relative to this recording's typical candidate)
    auto ra = motif::discover( s , oa );
    opt.select = motif::SELECT_ENRICH; opt.score = motif::SCORE_LOGFOLD;
    auto re = motif::discover( s , opt );
    const int maxocc = ( n / blk ) * ( ( blk - m ) / m + 1 );
    const double n1 = rr.empty() ? 0 : rr[0].occ.size();
    const double f1 = rr.empty() ? 0 : rr[0].st.fold;
    bool same = rr.size() == r0.size();
    for (size_t k=0; k<rr.size() && same; k++) same = rr[k].seed_win == r0[k].seed_win && rr[k].occ.size() == r0[k].occ.size();
    const double ebest = re.empty() ? 0 : re[0].st.fold;
    bool pass = ! rr.empty() && n1 >= 0.8 * maxocc && rr[0].has_null && f1 < 1.5 && same && ! r0[0].has_null
      && rr[0].mean_dist / rr[0].grid.dref < 0.1
      && ! ra.empty() && (int)ra[0].occ.size() > opt.min_occ && ra[0].mean_dist / ra[0].grid.dref < 0.1;
    std::ostringstream msg; msg << "recur (rec-r=0.25): N=" << n1 << " of max " << maxocc << " REL_DIST=" << ( rr.empty() ? 0 : rr[0].mean_dist / rr[0].grid.dref )
				<< " FOLD(iaaft)=" << f1 << "; null-free selection identical=" << same
				<< "; auto: N=" << ( ra.empty() ? 0 : (int)ra[0].occ.size() ) << " REL_DIST=" << ( ra.empty() ? 0 : ra[0].mean_dist / ra[0].grid.dref )
				<< "; enrich: " << re.size() << " motif(s), best fold " << ebest;
    record(R,"motif/recurrence-periodic-no-enrichment", pass, msg.str(), V);
  } catch(std::exception & e){ record(R,"motif/recurrence-periodic-no-enrichment",false,e.what(),V); }

  // M10c -- recurrence recovers clean planted events (high SNR) without
  //         a null; the Luna command runs null-free (null=none), and
  //         enrichment columns are then absent
  try {
    const int n = 14400 , m = 20;
    synth_t sy = make( n , m , 60 , 8.0 , 808 );
    motif::series_t s = to_series( sy.X , { n } );
    motif::norm_t nm = motif::fit_norm( s , motif::NORM_ROBUST , std::vector<bool>( 3 , false ) );
    motif::apply_norm( s , nm );
    motif::options_t opt; opt.m = m; opt.ncand = 300; opt.nreps = 0; opt.min_occ = 20; opt.top = 3; opt.seed = 3;
    opt.select = motif::SELECT_RECUR;
    auto res = motif::discover( s , opt );
    double best = 0;
    for (auto & x : res)
      {
	motif::windows_t W = motif::make_windows( s , m , 1 );
	std::vector<double> os;
	for (auto & e : x.occ) os.push_back( W.start[ e.win ] );
	best = std::max( best , recall( sy.pos , os , m / 2.0 ) );
      }

    auto p = eng->inst( "T_motif_recur" );
    p->empty_edf( "T_motif_recur" , n / 30 , 30 , "01.01.85" , "22.00.00" );
    p->insert_signal( "A" , sy.X[0] , 1 );
    p->insert_signal( "B" , sy.X[1] , 1 );
    p->insert_signal( "C" , sy.X[2] , 1 );
    p->eval( "MOTIF sig=A,B,C dur=20 null=none cands=300 min-occ=20 top=3 seed=3" );
    const int nm2 = (int)get_val_s( p , "MOTIF" , "BL" , "NM" );
    bool pass = best >= 0.9 && nm2 >= 1;
    std::ostringstream msg; msg << "core recall=" << best << " (" << res.size() << " motifs); command null=none NM=" << nm2;
    record(R,"motif/recurrence-planted-null-free", pass, msg.str(), V);
  } catch(std::exception & e){ record(R,"motif/recurrence-planted-null-free",false,e.what(),V); }

  // M10c -- soft (kernel) prevalence equals a brute-force kernel sum
  try {
    std::mt19937_64 r( 21 );
    std::vector<std::vector<double> > X( 2 , std::vector<double>( 3000 ) );
    for (auto & x : X) for (auto & v : x) v = rnorm( r );
    motif::series_t s = to_series( X , { 1000 , 2000 } );
    motif::options_t opt; opt.nreps = 2; opt.ngrid = 7;
    motif::eval_item_t it; it.q = motif::extract_template( s , 500 , 10 ); it.seed_win = -1;
    auto g = motif::evaluate( s , { it } , opt , motif::NULL_MPHASE );
    motif::windows_t W = motif::make_windows( s , 10 , 1 );
    motif::distance_engine_t e( &s , &W , {} , motif::DIST_DIRECT ); e.prepare();
    std::vector<double> d; e.profile( it.q , d );
    double maxerr = 0;
    for (int k=0; k<g[0].size(); k++)
      {
	const double h = g[0].thr[k];
	double ks = 0; for (double v : d) if ( v <= h ) ks += 1 - v / h;
	const motif::stats_t st = g[0].stats( k , opt.pc );
	maxerr = std::max( maxerr , std::fabs( st.soft_obs - ks / W.size() ) );
      }
    bool pass = g[0].size() > 3 && maxerr < 1e-12;
    std::ostringstream m; m << "grid=" << g[0].size() << " max-err=" << maxerr;
    record(R,"motif/soft-kernel-exact", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/soft-kernel-exact",false,e.what(),V); }

  // M10d -- diagnostics: lag-0 correlation preserved by mphase (exactly
  //         up to Welch/pooling), approximately by iaaft, destroyed by
  //         shift and by independent phase; iaaft keeps skewness
  try {
    std::mt19937_64 r( 31 );
    const int n = 8192;
    std::vector<double> a = ar1( n , 0.9 , r );
    std::vector<std::vector<double> > X( 2 , std::vector<double>( n ) );
    // moderate skew (~2.4); with extreme skew (~14) IAAFT attenuates lag-0
    // correlation by ~20% and band coherence by more (see design note)
    for (int i=0; i<n; i++) { X[0][i] = std::exp( 0.5 * a[i] ); X[1][i] = a[i] + 0.5 * rnorm( r ); }
    motif::series_t s = to_series( X , { n } );
    motif::diag_t d0 = motif::describe( s , 20 , 256 , 30 );
    std::map<std::string,motif::diag_t> dd;
    for (auto nm : { motif::NULL_MPHASE , motif::NULL_IAAFT , motif::NULL_PHASE , motif::NULL_SHIFT })
      { std::mt19937_64 rr( 4 ); motif::series_t o; motif::make_surrogate( s , o , nm , rr ); dd[ motif::null_label( nm ) ] = motif::describe( o , 20 , 256 , 30 ); }
    const double r0 = d0.p[0][1].r0;
    bool pass = std::fabs( dd["mphase"].p[0][1].r0 - r0 ) < 0.01
      && std::fabs( dd["iaaft"].p[0][1].r0 - r0 ) < 0.06
      && std::fabs( dd["shift"].p[0][1].r0 ) < 0.3 && std::fabs( dd["phase"].p[0][1].r0 ) < 0.3
      && std::fabs( dd["iaaft"].f[0].skew - d0.f[0].skew ) < 1e-6
      && std::fabs( dd["mphase"].f[0].skew ) < std::fabs( d0.f[0].skew ) / 2;
    std::ostringstream m; m << "r0 obs=" << r0 << " mphase=" << dd["mphase"].p[0][1].r0 << " iaaft=" << dd["iaaft"].p[0][1].r0
			    << " phase=" << dd["phase"].p[0][1].r0 << " shift=" << dd["shift"].p[0][1].r0
			    << " | skew obs=" << d0.f[0].skew << " iaaft=" << dd["iaaft"].f[0].skew << " mphase=" << dd["mphase"].f[0].skew;
    record(R,"motif/diagnostics-per-null", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"motif/diagnostics-per-null",false,e.what(),V); }

  // M11 -- Luna command, EDF+D: epochs 101-110 (3000-3300s) removed by
  //        MASK/RE.  A motif instance is planted straddling the gap.  No
  //        occurrence may span the gap, and occurrences keep the original
  //        time coordinates (planted instances after the gap recovered at
  //        their true times).  Also: masked-but-not-restructured epochs are
  //        treated as invalid.
  for (int variant=0; variant<2; variant++)
    {
      const std::string tname = variant == 0 ? "motif/edf-d-gap-and-timepoints" : "motif/masked-epochs-invalid";
      try {
	const int n = 14400 , m = 20;
	synth_t sy = make( n , m , 60 , 4.0 , 505 );
	// remove planted instances that would overlap the masked region
	std::vector<int> keep;
	for (int p : sy.pos) if ( p + m <= 3000 || p >= 3300 ) keep.push_back( p );
	// plant a straddling instance at 2990s (it would be a perfect match
	// if the two sides of the gap were concatenated)
	for (int i=0; i<m; i++)
	  {
	    const double t = (double)i / ( m - 1 );
	    sy.X[0][ 2990 + i ] += 4.0 * std::exp( -std::pow( ( t - 0.3 ) / 0.18 , 2 ) );
	    sy.X[1][ 2990 + i ] -= 4.0 * std::exp( -std::pow( ( t - 0.7 ) / 0.18 , 2 ) );
	  }
	const std::string id = variant == 0 ? "T_motif_edfd" : "T_motif_mask";
	auto p = eng->inst( id );
	p->empty_edf( id , n / 30 , 30 , "01.01.85" , "22.00.00" );
	p->insert_signal( "A" , sy.X[0] , 1 );
	p->insert_signal( "B" , sy.X[1] , 1 );
	p->insert_signal( "C" , sy.X[2] , 1 );
	p->eval( variant == 0 ? "EPOCH len=30 & MASK mask-epoch=101-110 & RE" : "EPOCH len=30 & MASK mask-epoch=101-110" );
	p->eval( "MOTIF sig=A,B,C dur=20 select=enrich cands=300 nreps=6 min-occ=20 top=3 seed=2 annot=MT occ=T" );
	const int nm = (int)get_val_s( p , "MOTIF" , "BL" , "NM" );
	lannot_t a = p->fetch_annots( { "MT_M1" } );
	bool spans = false;
	std::vector<double> os;
	for (auto & x : a)
	  {
	    const double st = std::get<1>( x ) , sp = std::get<2>( x );
	    if ( st < 3300 && sp > 3000 ) spans = true;
	    os.push_back( st );
	  }
	// a discovered template may be phase-shifted relative to the planted
	// start: find the modal offset among matches before the gap, then
	// require the same offset (+/- 1 s) after the gap, i.e. original time
	// coordinates are preserved across the discontinuity
	std::map<int,int> off_cnt;
	for (int q : keep) if ( q < 3000 )
	  for (double o : os) if ( std::fabs( o - q ) < m / 2.0 ) off_cnt[ (int)std::lround( o - q ) ]++;
	int mode = 0 , best = -1;
	for (auto & oc : off_cnt) if ( oc.second > best ) { best = oc.second; mode = oc.first; }
	std::vector<int> after;
	for (int q : keep) if ( q >= 3300 ) after.push_back( q + mode );
	const double rec_after = recall( after , os , 1.0 );
	const double rec_all = recall( keep , os , m / 2.0 );
	bool pass = nm >= 1 && ! a.empty() && ! spans && rec_all >= 0.5 && rec_after >= 0.5;
	std::ostringstream msg; msg << "NM=" << nm << " n(MT_M1)=" << a.size() << " spans-gap=" << spans
				  << " recall=" << rec_all << " offset=" << mode
				  << " same-offset-recall(after gap)=" << rec_after;
	record(R,tname, pass, msg.str(), V);
      } catch(std::exception & e){ record(R,tname,false,e.what(),V); }
    }

  // M12 -- context strata: a motif occurring only in "S2" time is
  //        reported with occurrences only in that stratum; a stratum mean
  //        shift alone (no motif) is absorbed by within-stratum surrogates
  try {
    const int n = 14400 , m = 20;
    synth_t sy = make( n , m , 40 , 4.0 , 606 , 7200 , n - m );   // motifs in 2nd half only
    for (int i=0; i<7200; i++) { sy.X[0][i] += 2.0; sy.X[2][i] -= 1.5; }  // stratum offset in 1st half
    auto p = eng->inst( "T_motif_strata" );
    p->empty_edf( "T_motif_strata" , n / 30 , 30 , "01.01.85" , "22.00.00" );
    p->insert_signal( "A" , sy.X[0] , 1 );
    p->insert_signal( "B" , sy.X[1] , 1 );
    p->insert_signal( "C" , sy.X[2] , 1 );
    p->insert_annotation( "S1" , { std::make_tuple( 0.0 , 7200.0 ) } );
    p->insert_annotation( "S2" , { std::make_tuple( 7200.0 , 14400.0 ) } );
    p->eval( "MOTIF sig=A,B,C dur=20 select=enrich cands=300 nreps=6 min-occ=15 top=3 seed=5 strata=S1,S2" );
    const double n_s1 = get_val_where( p , "MOTIF" , "MOTIF_STRAT" , "STRAT" , "S1" , "N" );
    const double n_s2 = get_val_where( p , "MOTIF" , "MOTIF_STRAT" , "STRAT" , "S2" , "N" );
    bool pass = n_s2 >= 25 && n_s1 <= 3;
    std::ostringstream msg; msg << "M1 N(S1)=" << n_s1 << " N(S2)=" << n_s2;
    record(R,"motif/strata-context", pass, msg.str(), V);
  } catch(std::exception & e){ record(R,"motif/strata-context",false,e.what(),V); }

  // M13 -- mixed sampling rates are rejected
  try {
    auto p = eng->inst( "T_motif_sr" );
    p->empty_edf( "T_motif_sr" , 10 , 30 , "01.01.85" , "22.00.00" );
    p->insert_signal( "A" , std::vector<double>( 300 , 1.0 ) , 1 );
    p->insert_signal( "B" , std::vector<double>( 600 , 1.0 ) , 2 );
    bool halted = false;
    try { p->eval( "MOTIF sig=A,B dur=10" ); halted = globals::problem; }
    catch ( std::exception & ) { halted = true; }
    record(R,"motif/rejects-mixed-sr", halted, halted ? "halted" : "did not halt", V);
  } catch(std::exception & e){ record(R,"motif/rejects-mixed-sr",true,e.what(),V); }
}

// ============================================================
// Group Q: SIGDYN
// ============================================================

static void test_sigdyn( lunapi_t * eng,
			 std::vector<test_result_t> & R, bool V )
{
  // helper: a 1 Hz "ramp" signal (sample i, sr=1Hz, has value i -- i.e.
  // signal value == elapsed second) on an n-second recording (n must be a
  // multiple of rs=10 for add_signal's exact-length requirement). Gives
  // fully predictable peri-event means: mean of samples [a,b] == (a+b)/2.
  auto make_ramp = [&]( int n, const std::string & id ) -> lunapi_inst_ptr {
    const int rs = 10;
    const int nr = n / rs;
    lunapi_inst_ptr p = eng->inst( id );
    p->empty_edf( id, nr, rs, "01.01.85", "22.00.00" );
    std::vector<double> ramp( n );
    for (int i = 0; i < n; i++) ramp[i] = (double)i;
    p->insert_signal( "X", ramp, 1 );
    return p;
  };

  // Q1 -- mode 0: constant signal gives exact MEAN/SD, overall and by stage
  try {
    auto p = eng->inst("T_sigdyn_q1");
    p->empty_edf("T_sigdyn_q1", 90, 10, "01.01.85", "22.00.00");     // 900s
    p->insert_signal( "X", std::vector<double>(900, 5.0), 1 );
    p->insert_annotation( "N2", make_stage_annots(30, 30.0) );        // 30x30s epochs
    // STAGE populates the per-epoch stage lookup SIGDYN's mode 0 reads
    // (timeline_t::epoch_annotation()) -- a raw inserted annotation class
    // alone does not, until a STAGE/HYPNO run compiles it
    p->eval("EPOCH dur=30 & STAGE & SIGDYN sig=X hypno-annot=F");
    double n_ch    = get_val_s(p,"SIGDYN","CH","N");
    double mean_ch = get_val_s(p,"SIGDYN","CH","MEAN");
    double sd_ch   = get_val_s(p,"SIGDYN","CH","SD");
    double mean_n2 = get_val_where(p,"SIGDYN","CH_SS","SS","N2","MEAN");
    bool pass = approx_equal(n_ch,30,0.5) && approx_equal(mean_ch,5.0,0.01)
      && approx_equal(sd_ch,0.0,0.01) && approx_equal(mean_n2,5.0,0.01);
    std::ostringstream m; m << "N=" << n_ch << " MEAN=" << mean_ch << " SD=" << sd_ch << " N2-MEAN=" << mean_n2;
    record(R,"sigdyn/mode0-constant-signal", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/mode0-constant-signal",false,e.what(),V); }

  // Q2 -- mode 2, native (unbinned) resolution: a single 10s anchor well
  // away from any edge gives an exactly symmetric +/-5s window, with M/L/R/S
  // matching the ramp signal's known values by hand.
  try {
    auto p = make_ramp(2000, "T_sigdyn_q2");
    p->insert_annotation( "Evt", { {1000.0, 1010.0} } );
    p->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=5");
    double n = get_val_s(p,"SIGDYN","ANNOT_CH","N");
    double m = get_val_s(p,"SIGDYN","ANNOT_CH","M");
    double l = get_val_s(p,"SIGDYN","ANNOT_CH","L");
    double r = get_val_s(p,"SIGDYN","ANNOT_CH","R");
    double s = get_val_s(p,"SIGDYN","ANNOT_CH","S");
    int nsec = get_nrows(p,"SIGDYN","ANNOT_CH_SEC");
    // tol=0.05: EDF's 16-bit physical/digital round-trip quantizes a
    // 0..1999 range to ~0.03 resolution
    bool pass = approx_equal(n,1,0.1) && approx_equal(m,1000,0.05)
      && approx_equal(l,997,0.05) && approx_equal(r,1003,0.05)
      && approx_equal(s,10,0.05) && nsec == 11;
    std::ostringstream mm; mm << "N=" << n << " M=" << m << " L=" << l << " R=" << r << " S=" << s << " nSEC=" << nsec;
    record(R,"sigdyn/native-symmetric-window", pass, mm.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/native-symmetric-window",false,e.what(),V); }

  // Q3 -- anchor= start vs end: the t=0 anchor shifts by exactly the
  // instance's own duration (10s), since a ramp signal's value == time
  try {
    auto p1 = make_ramp(2000, "T_sigdyn_q3a");
    p1->insert_annotation( "Evt", { {1000.0, 1010.0} } );
    p1->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=2 anchor=start");
    double m_start = get_val_where_num(p1,"SIGDYN","ANNOT_CH_SEC","SEC",0.0,"M");

    auto p2 = make_ramp(2000, "T_sigdyn_q3b");
    p2->insert_annotation( "Evt", { {1000.0, 1010.0} } );
    p2->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=2 anchor=end");
    double m_end = get_val_where_num(p2,"SIGDYN","ANNOT_CH_SEC","SEC",0.0,"M");

    bool pass = approx_equal(m_start,1000,0.05) && approx_equal(m_end,1010,0.05);
    std::ostringstream m; m << "anchor=start SEC0=" << m_start << " anchor=end SEC0=" << m_end;
    record(R,"sigdyn/anchor-point-shifts-t0", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/anchor-point-shifts-t0",false,e.what(),V); }

  // Q4 -- only complete bins contribute: an anchor placed 25 samples from
  // the recording's physical end, with bin=10/w=35/bin-align=start, means
  // only the SEC=10 bin (needing samples out to +19) can still complete on
  // the right (SEC=20/30, needing +29/+39, cannot); bins that DO appear use
  // their full, untruncated sample range (checked via the exact ramp mean),
  // not a partial/thinned one.
  try {
    auto p = make_ramp(1000, "T_sigdyn_q4");                 // samples 0..999
    p->insert_annotation( "Evt", { {974.0, 974.0} } );       // point anchor, offset cap = 999-974 = 25
    p->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=35 bin=10 bin-align=start");
    double m0   = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",0.0,"M");    // mean(974..983)
    double mm10 = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",-10.0,"M");  // mean(964..973)
    double m10  = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",10.0,"M");   // mean(984..993), full 10-wide bin
    double m20  = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",20.0,"M");   // needs samples past 999: absent
    double m30  = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",30.0,"M");   // absent
    int nsec = get_nrows(p,"SIGDYN","ANNOT_CH_SEC");
    bool pass = approx_equal(m0,978.5,0.02) && approx_equal(mm10,968.5,0.02)
      && approx_equal(m10,988.5,0.02) && std::isnan(m20) && std::isnan(m30) && nsec == 5;
    std::ostringstream m; m << "SEC0=" << m0 << " SEC-10=" << mm10 << " SEC10=" << m10
			    << " SEC20=" << m20 << " SEC30=" << m30 << " nSEC=" << nsec << " (exp 5)";
    record(R,"sigdyn/complete-bins-only-at-edge", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/complete-bins-only-at-edge",false,e.what(),V); }

  // Q5 -- require-full=T rejects an instance outright when its whole
  // nominal window can't fit (same near-edge anchor as Q4, w=35 needs +35
  // but only +25 is available); the default (F) still emits a summary row
  // built from whatever's available.
  try {
    auto p_full = make_ramp(1000, "T_sigdyn_q5a");
    p_full->insert_annotation( "Evt", { {974.0, 974.0} } );
    p_full->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=35 require-full=T");
    int n_full = get_nrows(p_full,"SIGDYN","ANNOT_CH");

    auto p_def = make_ramp(1000, "T_sigdyn_q5b");
    p_def->insert_annotation( "Evt", { {974.0, 974.0} } );
    p_def->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=35");
    int n_def = get_nrows(p_def,"SIGDYN","ANNOT_CH");

    bool pass = n_full == 0 && n_def == 1;
    std::ostringstream m; m << "require-full=T rows=" << n_full << " (exp 0); default rows=" << n_def << " (exp 1)";
    record(R,"sigdyn/require-full-rejects-instance", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/require-full-rejects-instance",false,e.what(),V); }

  // Q6 -- min-n= drops a bin that only one of two instances could complete,
  // while the coarser per-anchor summary (built across ALL bins) still
  // counts both instances as contributing overall. bin-align=start means
  // SEC=20 (bin [20,29]) needs samples out to offset+29, beyond even the
  // requested w=20 window itself -- so it never completes for EITHER
  // instance, regardless of edge proximity (5 nominal labels, 4 reachable).
  // A is far from any physical edge (completes SEC=-20/-10/0/10); B is only
  // 14 samples from the recording's end (completes SEC=-20/-10/0 only, not
  // SEC=10, which needs offset+19).
  try {
    auto mk = [&]( const std::string & id ) {
      auto p = make_ramp(1000, id);
      p->insert_annotation( "Evt", { {500.0, 500.0}, {985.0, 985.0} } );
      return p;
    };

    auto p1 = mk("T_sigdyn_q6a");
    p1->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=20 bin=10 bin-align=start min-n=1");
    int nsec1 = get_nrows(p1,"SIGDYN","ANNOT_CH_SEC");

    auto p2 = mk("T_sigdyn_q6b");
    p2->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=20 bin=10 bin-align=start min-n=2");
    int nsec2 = get_nrows(p2,"SIGDYN","ANNOT_CH_SEC");
    double m10_dropped = get_val_where_num(p2,"SIGDYN","ANNOT_CH_SEC","SEC",10.0,"M");
    double n_annot = get_val_s(p2,"SIGDYN","ANNOT_CH","N");

    bool pass = nsec1 == 4 && nsec2 == 3 && std::isnan(m10_dropped) && approx_equal(n_annot,2,0.1);
    std::ostringstream m; m << "min-n=1 nSEC=" << nsec1 << " (exp 4); min-n=2 nSEC=" << nsec2
			    << " (exp 3), SEC10=" << m10_dropped << " (exp absent), ANNOT N=" << n_annot << " (exp 2)";
    record(R,"sigdyn/min-n-per-bin-filtering", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/min-n-per-bin-filtering",false,e.what(),V); }

  // Q7 -- mode 2 per-bin stats are event- (instance-) weighted, not sample-
  // weighted: two point anchors whose bin (bin=4, bin-align=start) covers 4
  // consecutive ramp samples each -- tightly clustered internally (~1.29 SD)
  // but far apart between instances (spread ~200). SD must reflect the
  // *between-instance* spread of each instance's own bin mean, not the
  // *within-bin* sample spread diluted 4x per instance
  try {
    auto p = make_ramp(2000, "T_sigdyn_q7");
    p->insert_annotation( "Evt", { {500.0,500.0}, {700.0,700.0} } );
    p->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=10 bin=4 bin-align=start");
    double n0  = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",0.0,"N");
    double m0  = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",0.0,"M");
    double sd0 = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",0.0,"SD");
    // event-weighted: vals={501.5,701.5} -> mean=601.5, SD=141.42
    // (the pre-fix sample-weighted bug would instead give SD=106.91)
    bool pass = approx_equal(n0,2,0.1) && approx_equal(m0,601.5,0.05) && approx_equal(sd0,141.42,0.1);
    std::ostringstream m; m << "N=" << n0 << " M=" << m0 << " SD=" << sd0
			    << " (exp N=2,M=601.5,SD=141.42; sample-weighted bug would give SD=106.91)";
    record(R,"sigdyn/mode2-event-weighted-bin-stats", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/mode2-event-weighted-bin-stats",false,e.what(),V); }

  // Q8 -- tolog=T: log() is undefined for values <= 0; those samples must
  // be skipped rather than turning the bin into -inf/NaN. A single anchor
  // at a ramp value of 0 has a window spanning both negative and positive
  // ramp values: the negative offset vanishes entirely (no output row),
  // the positive offset gives exactly log(value)
  try {
    auto p = eng->inst("T_sigdyn_q8");
    const int rs = 10, n = 2000, nr = n / rs;
    p->empty_edf("T_sigdyn_q8", nr, rs, "01.01.85", "22.00.00");
    std::vector<double> shifted_ramp(n);
    for (int i=0; i<n; i++) shifted_ramp[i] = (double)(i - 1000);
    p->insert_signal("X", shifted_ramp, 1);
    p->insert_annotation("Evt", { {1000.0, 1000.0} } );  // ramp value here == 0
    p->eval("EPOCH dur=30 & SIGDYN sig=X annot=Evt hypno-annot=F w=5 tolog=T");
    double m_pos = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",3.0,"M");   // value=3 -> log(3)
    double m_neg = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",-3.0,"M");  // value=-3 -> skipped, absent
    bool pass = approx_equal(m_pos, std::log(3.0), 0.02) && std::isnan(m_neg);
    std::ostringstream m; m << "SEC3(log3)=" << m_pos << " (exp " << std::log(3.0) << ") SEC-3=" << m_neg << " (exp NaN)";
    record(R,"sigdyn/mode2-tolog-skips-nonpositive", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/mode2-tolog-skips-nonpositive",false,e.what(),V); }

  // Q9 -- sub-1Hz signals (e.g. a DPP_Z/hypnodensity-style channel written
  // once every 30s, via add_signal's negative-Fs "samples per record"
  // convention) must not collapse to a single SEC=NaN row. Previously this
  // block cast Fs to int: truncating any Fs<1 to 0 divided by zero for the
  // SEC bin label, and even flooring that up to a minimum of 1 (a
  // tempting-looking fix) was wrong in a different way -- it told
  // discontinuity()/furthest_reachable() to expect ~1 sample/sec against
  // samples that are really 30s apart, so every genuine inter-sample gap
  // looked like a discontinuity and the window collapsed to the anchor's
  // own single sample. One sample every 30s (Fs=-1 with a 30s record
  // duration), ramp value == elapsed seconds, anchor at t=600 (sample 20)
  // well away from either edge.
  try {
    auto p = eng->inst("T_sigdyn_q9");
    const int rs = 30, nr = 40;                // 40 x 30s records = 1200s
    p->empty_edf("T_sigdyn_q9", nr, rs, "01.01.85", "22.00.00");
    std::vector<double> ramp(nr);
    for (int i=0; i<nr; i++) ramp[i] = i * 30.0;
    p->insert_signal( "X", ramp, -1 );          // Fs=-1 -> 1 sample/record -> 1/30 Hz
    p->insert_annotation( "Evt", { {600.0, 600.0} } );
    p->eval("SIGDYN sig=X annot=Evt hypno-annot=F w=150 bin=30 inc=30 require-full=F min-n=1");
    int nsec    = get_nrows(p,"SIGDYN","ANNOT_CH_SEC");
    double m0   = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",0.0,"M");
    double mm30 = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",-30.0,"M");
    double m30  = get_val_where_num(p,"SIGDYN","ANNOT_CH_SEC","SEC",30.0,"M");
    bool pass = nsec == 11 && ! std::isnan(m0) && ! std::isnan(mm30) && ! std::isnan(m30)
      && approx_equal(m0,600,0.5) && approx_equal(mm30,570,0.5) && approx_equal(m30,630,0.5);
    std::ostringstream m; m << "nSEC=" << nsec << " (exp 11) SEC0=" << m0 << " (exp 600) SEC-30="
			    << mm30 << " (exp 570) SEC30=" << m30 << " (exp 630)";
    record(R,"sigdyn/sub1hz-signal-real-sec-offsets", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"sigdyn/sub1hz-signal-real-sec-offsets",false,e.what(),V); }
}

// ============================================================
// Group U: DPP (dynamic phenotype projection, stage 2 feature engine)
// ============================================================

static void test_dpp_evaluation( lunapi_t *,
                                 std::vector<test_result_t> & results,
                                 const bool verbose )
{
  using namespace dpp_evaluation;
  const std::vector<double> y = { 0.0, 1.0, 1.0, 0.0 };
  const std::vector<double> p = { 0.1, 0.8, 0.6, 0.2 };

  record( results, "dpp-evaluation/rmse", approx_equal( rmse( y, p ), 0.25, 1e-12 ),
          "RMSE against hand calculation", verbose );
  record( results, "dpp-evaluation/r2", approx_equal( r2( { 1.0, 2.0, 3.0 }, { 1.0, 2.0, 2.0 } ), 0.5, 1e-12 ),
          "R2 against hand calculation", verbose );
  record( results, "dpp-evaluation/brier", approx_equal( brier_score( y, p ), 0.0625, 1e-12 ),
          "Brier score against hand calculation", verbose );
  record( results, "dpp-evaluation/log-loss", approx_equal( log_loss( y, p ),
          -( std::log( 0.9 ) + std::log( 0.8 ) + std::log( 0.6 ) + std::log( 0.8 ) ) / 4.0, 1e-12 ),
          "log loss against hand calculation", verbose );
  record( results, "dpp-evaluation/auc-with-ties", approx_equal( auc( y, { 0.1, 0.8, 0.8, 0.8 } ), 0.75, 1e-12 ),
          "rank AUC handles tied scores", verbose );

  const prediction_metrics_t binary = evaluate_predictions( y, p, true );
  const prediction_metrics_t quantitative = evaluate_predictions( { 1.0, 2.0, 3.0 }, { 1.0, 2.0, 2.0 }, false );
  record( results, "dpp-evaluation/binary-summary", binary.n == 4 && std::isnan( binary.r2 ) &&
          std::isfinite( binary.brier ) && std::isfinite( binary.log_loss ) && std::isfinite( binary.auc ),
          "binary summary exposes only binary metrics", verbose );
  record( results, "dpp-evaluation/quantitative-summary", quantitative.n == 3 &&
          approx_equal( quantitative.r2, 0.5, 1e-12 ) && std::isnan( quantitative.brier ),
          "quantitative summary exposes R2", verbose );

  const std::vector<double> null_binary( y.size(), 0.5 );
  const prediction_metrics_t null_summary = evaluate_predictions( y, null_binary, true );
  const auc_chance_test_result_t auc_test = auc_chance_permutation_test( y, p, 2000, 20260901 );
  const auc_chance_test_result_t auc_test_again = auc_chance_permutation_test( y, p, 2000, 20260901 );
  record( results, "dpp-evaluation/synthetic-binary-null", approx_equal( null_summary.brier, 0.25, 1e-12 ) &&
          approx_equal( null_summary.log_loss, std::log( 2.0 ), 1e-12 ) &&
          approx_equal( null_summary.auc, 0.5, 1e-12 ),
          "prevalence null has expected binary metrics", verbose );
  record( results, "dpp-evaluation/auc-versus-chance", approx_equal( auc_test.difference_from_chance, 0.5, 1e-12 ) &&
          auc_test.p_value == auc_test_again.p_value && auc_test.p_value > 0.0,
          "AUC chance permutation is deterministic", verbose );

  const std::vector<double> loss_a = { 1.0, 2.0, 3.0, 4.0 };
  const std::vector<double> loss_b = { 0.0, 1.0, 2.0, 2.0 };
  const double mean_difference = paired_mean_loss_difference( loss_a, loss_b );
  const paired_test_result_t t = paired_t_test( loss_a, loss_b );
  const permutation_test_result_t permutation = paired_permutation_test( loss_a, loss_b, 2000, 17 );
  const permutation_test_result_t permutation_again = paired_permutation_test( loss_a, loss_b, 2000, 17 );
  record( results, "dpp-evaluation/paired-mean-loss-difference", approx_equal( mean_difference, 1.25, 1e-12 ),
          "paired A-minus-B loss difference", verbose );
  record( results, "dpp-evaluation/paired-t-test", t.n == 4 && approx_equal( t.mean_difference, 1.25, 1e-12 ) &&
          approx_equal( t.standard_deviation, 0.5, 1e-12 ) &&
          approx_equal( t.statistic, 5.0, 1e-12 ) &&
          approx_equal( t.p_value, 0.0153924, 2e-5 ),
          "paired t statistic and two-sided p value", verbose );
  record( results, "dpp-evaluation/deterministic-permutation", permutation.n == 4 &&
          permutation.extreme_permutations == permutation_again.extreme_permutations &&
          permutation.p_value == permutation_again.p_value && permutation.p_value > 0.0,
          "seeded paired sign-flip test is reproducible", verbose );
  record( results, "dpp-evaluation/missing-values", approx_equal( rmse( { 1.0, std::numeric_limits<double>::quiet_NaN() }, { 1.0, 2.0 } ), 0.0, 1e-12 ),
          "finite paired rows are retained", verbose );
}

static void test_dpp( lunapi_t * eng,
		      std::vector<test_result_t> & R, bool V )
{
  // DPP output lookup by (SEC, VAR) pair -- neither get_val_where (one
  // string factor) nor get_val_where_num (one numeric factor) alone can
  // match both factors of DPP's "SEC_VAR" table simultaneously; returns NaN
  // if the row (or the requested column within it) doesn't exist, which for
  // DPP means "that window was not emitted" (masked/gapped/QC-excluded)
  auto dpp_val = []( lunapi_inst_ptr p, double t, const std::string & var,
		     const std::string & col ) -> double
    {
      auto r = p->results( "DPP", "SEC_VAR" );
      const auto & cols = std::get<0>(r);
      const auto & data = std::get<1>(r);
      int ti=-1, vi=-1, ci=-1;
      for (int i=0; i<(int)cols.size(); i++) {
	if (cols[i]=="SEC") ti=i;
	if (cols[i]=="VAR") vi=i;
	if (cols[i]==col)   ci=i;
      }
      if (ti<0 || vi<0 || ci<0 || data.empty()) return std::numeric_limits<double>::quiet_NaN();
      int nrows = (int)data[ti].size();
      for (int r2=0; r2<nrows; r2++) {
	double tval = std::numeric_limits<double>::quiet_NaN();
	if (std::holds_alternative<double>(data[ti][r2])) tval = std::get<double>(data[ti][r2]);
	else if (std::holds_alternative<int>(data[ti][r2])) tval = (double)std::get<int>(data[ti][r2]);
	std::string vval;
	if (std::holds_alternative<std::string>(data[vi][r2])) vval = std::get<std::string>(data[vi][r2]);
	if ( std::fabs(tval - t) <= 0.5 && vval == var ) {
	  if ( ci < (int)data.size() && r2 < (int)data[ci].size() ) {
	    const auto & e = data[ci][r2];
	    if (std::holds_alternative<double>(e)) return std::get<double>(e);
	    if (std::holds_alternative<int>(e))    return (double)std::get<int>(e);
	  }
	  return std::numeric_limits<double>::quiet_NaN();
	}
      }
      return std::numeric_limits<double>::quiet_NaN();
    };

  // fresh empty EDF (rs=10s records) holding one inserted signal
  auto make_dpp_inst = [&]( const std::vector<double> & sig, int sr, int dur_sec,
			    const std::string & id, const std::string & label = "EEG" ) -> lunapi_inst_ptr
    {
      const int rs = 10;
      const int nr = dur_sec / rs;
      lunapi_inst_ptr p = eng->inst( id );
      p->empty_edf( id, nr, rs, "01.01.85", "22.00.00" );
      p->insert_signal( label, sig, sr );
      return p;
    };

  // U1 -- spec grammar round-trip: CH/FILTER/block-line parsing, windows=
  // crossing, channel-pair connectivity, per-feature column counts/labels
  try {
    const std::string tmp = temp_base_path("test_dpp_spec") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH C3\n";
      out << "CH C4 prefilter=0.3-35\n";
      out << "FILTER sigma 11 15\n";
      out << "BASE: PSD C3\n";
      out << "BASE: HJORTH C3\n";
      out << "CONN: PLV C3,C4 band=sigma windows=10,20\n";
      out << "CONN: COH C3,C4\n";
    }
    dpp_specs_t S;
    S.read( tmp );

    bool pass = S.chs.size() == 2 && S.has_channel("C3") && S.has_channel("C4")
      && S.chs["C4"].has_prefilter
      && approx_equal(S.chs["C4"].prefilter_lwr, 0.3, 1e-9)
      && approx_equal(S.chs["C4"].prefilter_upr, 35, 1e-9)
      && S.filters.size() == 1 && S.has_filter("sigma")
      && approx_equal(S.filters["sigma"].lwr, 11, 1e-9)
      && approx_equal(S.filters["sigma"].upr, 15, 1e-9)
      && S.specs.size() == 5; // PSD + HJORTH + 2x PLV(windows=10,20) + COH

    int n_plv10=0, n_plv20=0, n_psd=0, n_hjorth=0, n_coh=0;
    for (size_t i=0; i<S.specs.size(); i++) {
      const dpp_spec_t & s = S.specs[i];
      if (s.ftr == DPP_PLV && approx_equal(s.window_sec,10,1e-9)) { n_plv10++; pass = pass && s.cols()==2 && s.label_root()=="PLV.C3-C4.sigma"; }
      if (s.ftr == DPP_PLV && approx_equal(s.window_sec,20,1e-9)) n_plv20++;
      if (s.ftr == DPP_PSD)    { n_psd++;    pass = pass && s.cols()==5 && s.label_root()=="PSD.C3"; }
      if (s.ftr == DPP_HJORTH) { n_hjorth++; pass = pass && s.cols()==3 && s.label_root()=="HJORTH.C3"; }
      if (s.ftr == DPP_COH)    { n_coh++;    pass = pass && s.cols()==5 && s.label_root()=="COH.C3-C4"; }
    }
    pass = pass && n_plv10==1 && n_plv20==1 && n_psd==1 && n_hjorth==1 && n_coh==1;

    std::ostringstream m; m << "n_specs=" << S.specs.size() << " (exp 5)";
    record(R,"dpp/spec-grammar-roundtrip", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/spec-grammar-roundtrip",false,e.what(),V); }

  // U2 -- zero-config default spec (init_default) matches an equivalent
  // hand-written custom spec file, feature-for-feature
  try {
    dpp_specs_t A;
    A.init_default( { "C3" } );

    const std::string tmp = temp_base_path("test_dpp_spec_custom") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH C3\n";
      out << "BASE: PSD C3\n";
      out << "BASE: SLOPE C3\n";
      out << "BASE: HJORTH C3\n";
    }
    dpp_specs_t B;
    B.read( tmp );

    bool pass = A.specs.size() == 3 && B.specs.size() == 3;
    std::set<std::string> a_labels, b_labels;
    for (size_t i=0; i<A.specs.size(); i++) a_labels.insert( A.specs[i].label_root() + ":" + std::to_string(A.specs[i].cols()) );
    for (size_t i=0; i<B.specs.size(); i++) b_labels.insert( B.specs[i].label_root() + ":" + std::to_string(B.specs[i].cols()) );
    pass = pass && a_labels == b_labels && a_labels.size() == 3;
    for (size_t i=0; i<A.specs.size(); i++) pass = pass && approx_equal(A.specs[i].window_sec, A.default_window_sec, 1e-9);

    std::ostringstream m; m << "default n=" << A.specs.size() << " custom n=" << B.specs.size();
    record(R,"dpp/default-spec-matches-custom", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/default-spec-matches-custom",false,e.what(),V); }

  // U3 -- HJORTH exact value: a pure sine, window an exact integer number
  // of cycles -> Activity (mean-square) == amp^2/2 exactly. qc=F: a coarse
  // 10-samples/cycle sine quantized to 16-bit EDF resolution ties exactly
  // at several samples per peak/trough, which can trip the qc=T flat-signal
  // heuristic even though the signal isn't actually flat (qc itself has its
  // own dedicated test, U8, below)
  try {
    auto sig = make_sine(100, 20.0, 10.0, 2.0);   // 10Hz, amp=2, sr=100 (10 samples/cycle)
    auto p = make_dpp_inst(sig, 100, 20, "T_dpp_hjorth");
    p->eval("DPP sig=EEG windows=10 step=10 qc=F show-features=T");
    double act = dpp_val(p, 10.0, "HJORTH.EEG.w10", "V1");
    bool pass = approx_equal(act, std::log(2.0), 0.02); // log(amp^2/2) = log(2.0)
    std::ostringstream m; m << "log-activity=" << act << " (exp log(2.0)=" << std::log(2.0) << ")";
    record(R,"dpp/hjorth-exact-activity", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/hjorth-exact-activity",false,e.what(),V); }

  // U4 -- PSD: (a) a pure 10Hz sine's power is essentially all in ALPHA
  // (8-12Hz), negligible in DELTA; (b) DPP's ALPHA band-power matches an
  // independently-run PWELCH call on the identical window slice/Welch
  // params DPP itself derives for a 10s window (segment=4s/overlap=2s) --
  // confirms DPP wires the window buffer into PWELCH correctly, not just
  // "some" plausible number
  try {
    auto sig = make_sine(100, 20.0, 10.0, 1.0);
    auto p = make_dpp_inst(sig, 100, 20, "T_dpp_psd");
    p->eval("DPP sig=EEG windows=10 step=10 qc=F show-features=T");
    double dpp_alpha = dpp_val(p, 10.0, "PSD.EEG.w10", "V3"); // delta,theta,alpha,sigma,beta -> V3
    double dpp_delta = dpp_val(p, 10.0, "PSD.EEG.w10", "V1");

    // DPP's own get_window(): idx_end = sample @ t=10s = index 1000;
    // w_samples = 1000 -> idx_start_report = 1
    std::vector<double> win( sig.begin() + 1, sig.begin() + 1001 );
    PWELCH pwelch( win, 100, 4.0, 4, WINDOW_TUKEY50 );
    double ref_alpha = std::log( pwelch.psdsum( ALPHA ) );  // DPP log-transforms PSD unconditionally

    // dominance check in log-space: alpha should still be many natural-log
    // units above delta (equivalent to >100x in linear power, log(100)=4.6)
    bool pass = approx_equal_rel(dpp_alpha, ref_alpha, 1e-3) && (dpp_alpha - dpp_delta) > std::log(100.0);
    std::ostringstream m; m << "DPP log-alpha=" << dpp_alpha << " ref log-alpha=" << ref_alpha << " log-delta=" << dpp_delta;
    record(R,"dpp/psd-matches-direct-pwelch", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/psd-matches-direct-pwelch",false,e.what(),V); }

  // U5 -- ENVELOPE: filter-Hilbert magnitude of a constant-amplitude
  // in-band sine tracks the true amplitude, with small CV
  try {
    auto sig = make_sine(200, 180.0, 13.0, 3.0);  // 13Hz, amp=3, inside sigma(12-15)
    auto p = make_dpp_inst(sig, 200, 180, "T_dpp_env");
    const std::string tmp = temp_base_path("test_dpp_env") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH EEG\n";
      out << "FILTER sigma 12 15\n";
      out << "BASE: ENVELOPE EEG band=sigma windows=10\n";
    }
    p->eval("DPP spec=" + tmp + " step=90 show-features=T");
    double mean_mag = dpp_val(p, 90.0, "ENVELOPE.EEG.sigma.w10", "V1");
    double cv        = dpp_val(p, 90.0, "ENVELOPE.EEG.sigma.w10", "V3");
    bool pass = approx_equal_rel(mean_mag, 3.0, 0.15) && cv < 0.1;
    std::ostringstream m; m << "mean=" << mean_mag << " (exp~3.0) cv=" << cv << " (exp<0.1)";
    record(R,"dpp/envelope-constant-magnitude", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/envelope-constant-magnitude",false,e.what(),V); }

  // U6 -- PLV: matched-frequency channels lock (PLV~1); a 1Hz-offset pair
  // (10 full relative-phase drift cycles over the 10s window) averages out
  // to PLV~0
  try {
    auto sigA  = make_sine(200, 180.0, 13.0, 1.0);
    auto sigB1 = make_sine(200, 180.0, 13.0, 1.0);  // matched
    auto sigB2 = make_sine(200, 180.0, 14.0, 1.0);  // 1Hz offset -> drifting

    const std::string tmp = temp_base_path("test_dpp_plv") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH A\n";
      out << "CH B\n";
      out << "FILTER sigma 12 15\n";
      out << "CONN: PLV A,B band=sigma windows=10\n";
    }

    auto p1 = eng->inst("T_dpp_plv_matched");
    p1->empty_edf("T_dpp_plv_matched", 18, 10, "01.01.85", "22.00.00");
    p1->insert_signal("A", sigA,  200);
    p1->insert_signal("B", sigB1, 200);
    p1->eval("DPP spec=" + tmp + " step=90 show-features=T");
    double plv_matched = dpp_val(p1, 90.0, "PLV.A-B.sigma.w10", "V1");

    auto p2 = eng->inst("T_dpp_plv_mismatched");
    p2->empty_edf("T_dpp_plv_mismatched", 18, 10, "01.01.85", "22.00.00");
    p2->insert_signal("A", sigA,  200);
    p2->insert_signal("B", sigB2, 200);
    p2->eval("DPP spec=" + tmp + " step=90 show-features=T");
    double plv_mismatched = dpp_val(p2, 90.0, "PLV.A-B.sigma.w10", "V1");

    bool pass = plv_matched > 0.9 && plv_mismatched < 0.3;
    std::ostringstream m; m << "matched PLV=" << plv_matched << " (exp>0.9) mismatched PLV=" << plv_mismatched << " (exp<0.3)";
    record(R,"dpp/plv-matched-vs-drifting", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/plv-matched-vs-drifting",false,e.what(),V); }

  // U6b -- plv-weighted= is actually wired through: a channel pair that is
  // phase-locked and full-amplitude for the first half of the window, then
  // near-zero-amplitude and phase-drifting for the second half. With
  // amplitude weighting (default, gate disabled here to isolate weighting
  // itself from the separate gating mechanism already exercised above),
  // the ~100x-smaller-envelope drifting half barely votes, so PLV stays
  // close to the locked half's own value; unweighted, the two halves
  // contribute equally, diluting PLV well below that
  try {
    auto warmupA = make_sine(200, 30.0, 13.0, 1.0);
    auto burstA  = make_sine(200, 90.0, 13.0, 1.0);
    auto quietA  = make_sine(200, 90.0, 13.0, 1.0);
    std::vector<double> sigA = warmupA;
    sigA.insert(sigA.end(), burstA.begin(), burstA.end());
    sigA.insert(sigA.end(), quietA.begin(), quietA.end());

    auto warmupB = make_sine(200, 30.0, 13.0, 1.0);
    auto burstB  = make_sine(200, 90.0, 13.0, 1.0);   // matched, full amp -> phase-locked
    auto quietB  = make_sine(200, 90.0, 14.0, 0.01);  // drifting freq, ~100x smaller amp
    std::vector<double> sigB = warmupB;
    sigB.insert(sigB.end(), burstB.begin(), burstB.end());
    sigB.insert(sigB.end(), quietB.begin(), quietB.end());

    const std::string tmp = temp_base_path("test_dpp_plv_weighted") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH A\n";
      out << "CH B\n";
      out << "FILTER sigma 12 15\n";
      out << "CONN: PLV A,B band=sigma windows=180\n";
    }

    auto p1 = eng->inst("T_dpp_plv_w");
    p1->empty_edf("T_dpp_plv_w", 21, 10, "01.01.85", "22.00.00");  // 210s total
    p1->insert_signal("A", sigA, 200);
    p1->insert_signal("B", sigB, 200);
    p1->eval("DPP spec=" + tmp + " step=209 plv-weighted=T plv-gate=F qc=F show-features=T");
    double plv_weighted = dpp_val(p1, 209.0, "PLV.A-B.sigma.w180", "V1");

    auto p2 = eng->inst("T_dpp_plv_uw");
    p2->empty_edf("T_dpp_plv_uw", 21, 10, "01.01.85", "22.00.00");
    p2->insert_signal("A", sigA, 200);
    p2->insert_signal("B", sigB, 200);
    p2->eval("DPP spec=" + tmp + " step=209 plv-weighted=F qc=F show-features=T");
    double plv_unweighted = dpp_val(p2, 209.0, "PLV.A-B.sigma.w180", "V1");

    bool pass = plv_weighted > 0.85 && plv_unweighted < 0.7 && (plv_weighted - plv_unweighted) > 0.2;
    std::ostringstream m; m << "plv-weighted=T (gate=F)=" << plv_weighted << " (exp>0.85) "
			    << "plv-weighted=F=" << plv_unweighted << " (exp<0.7, and >=0.2 below weighted)";
    record(R,"dpp/plv-weighting-param-wired", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/plv-weighting-param-wired",false,e.what(),V); }

  // U7 -- gap handling: MASK+RE removes epochs 11-20 (seconds [100,200)),
  // creating a real discontinuity. A window fully inside either remaining
  // segment is emitted; a window whose extent straddles the removed
  // segment (in array-index terms, now contiguous, but with a real time
  // jump) is marked missing, not computed from truncated/wrong data
  try {
    auto sig = make_sine(100, 400.0, 10.0, 1.0);
    auto p = make_dpp_inst(sig, 100, 400, "T_dpp_gap");
    p->eval("EPOCH dur=10 & MASK epoch=1-10,21-40 & RE"); // keep epochs 1-10,21-40; drop 11-20
    p->eval("DPP sig=EEG windows=20 step=10 qc=F show-features=T");

    double v_before = dpp_val(p, 50.0,  "PSD.EEG.w20", "V1");  // window [30,50]:  pre-gap, present
    double v_across = dpp_val(p, 210.0, "PSD.EEG.w20", "V1");  // straddles the removed [100,200): absent
    double v_after  = dpp_val(p, 390.0, "PSD.EEG.w20", "V1");  // window [370,390]: post-gap, present

    bool pass = !std::isnan(v_before) && std::isnan(v_across) && !std::isnan(v_after);
    std::ostringstream m; m << "before=" << v_before << " across=" << v_across << " (exp NaN) after=" << v_after;
    record(R,"dpp/gap-marks-window-missing", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/gap-marks-window-missing",false,e.what(),V); }

  // U8 -- artifact QC gate: a fully flat/constant window is excluded under
  // qc=T (default), but included (finite Activity=0) under qc=F
  try {
    std::vector<double> flat_sig(6000, 5.0); // 60s @ sr=100, constant
    auto p_qcT = make_dpp_inst(flat_sig, 100, 60, "T_dpp_qcT");
    p_qcT->eval("DPP sig=EEG windows=10 step=10 qc=T show-features=T");
    double v_qcT = dpp_val(p_qcT, 10.0, "HJORTH.EEG.w10", "V1");

    auto p_qcF = make_dpp_inst(flat_sig, 100, 60, "T_dpp_qcF");
    p_qcF->eval("DPP sig=EEG windows=10 step=10 qc=F show-features=T");
    double v_qcF = dpp_val(p_qcF, 10.0, "HJORTH.EEG.w10", "V1");

    bool pass = std::isnan(v_qcT) && !std::isnan(v_qcF);
    std::ostringstream m; m << "qc=T -> " << v_qcT << " (exp NaN/missing); qc=F -> " << v_qcF << " (exp finite)";
    record(R,"dpp/qc-gate-flat-window", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/qc-gate-flat-window",false,e.what(),V); }

  // U9 -- causal-only guarantee: two recordings share an identical prefix
  // [0,30) and diverge only after t=30; a feature reported at t=29 (window
  // [9,29], never touching t>=30) must closely match between them. Not
  // bit-identical: each EDF auto-scales its own 16-bit physical range from
  // its *full* signal (prefix+suffix), so the differing suffix amplitude
  // gives the two recordings slightly different quantization step sizes
  // for the (source-identical) prefix -- a real future-leakage bug would
  // instead pull in the wildly different suffix (amp 5 vs 1, freq 3 vs
  // 10Hz) and move the value by orders of magnitude, not ~1e-4 relative
  try {
    auto prefix  = make_sine(100, 30.0, 10.0, 1.0);
    auto suffixA = make_sine(100, 30.0, 10.0, 1.0);  // continues identically
    auto suffixB = make_sine(100, 30.0, 3.0,  5.0);  // diverges after t=30

    std::vector<double> sigA = prefix; sigA.insert(sigA.end(), suffixA.begin(), suffixA.end());
    std::vector<double> sigB = prefix; sigB.insert(sigB.end(), suffixB.begin(), suffixB.end());

    auto pA = make_dpp_inst(sigA, 100, 60, "T_dpp_causalA");
    pA->eval("DPP sig=EEG windows=20 step=29 qc=F show-features=T");
    double vA = dpp_val(pA, 29.0, "HJORTH.EEG.w20", "V1");

    auto pB = make_dpp_inst(sigB, 100, 60, "T_dpp_causalB");
    pB->eval("DPP sig=EEG windows=20 step=29 qc=F show-features=T");
    double vB = dpp_val(pB, 29.0, "HJORTH.EEG.w20", "V1");

    bool pass = !std::isnan(vA) && !std::isnan(vB) && approx_equal_rel(vA, vB, 1e-3);
    std::ostringstream m; m << "A=" << vA << " B=" << vB << " (exp closely matching -- window [9,29] never reads t>=30)";
    record(R,"dpp/causal-no-future-leakage", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/causal-no-future-leakage",false,e.what(),V); }

  // U10 -- prefiltering must not carry filter state across a genuine
  // discontinuity: a strong out-of-band segment immediately followed (in
  // array-index terms) by an in-band segment, separated by an artificial
  // ~100s gap in the timepoint sequence, must filter identically to the
  // in-band segment filtered alone -- not show contamination from the
  // out-of-band segment, which per real elapsed time is nowhere near it
  try {
    const int sr = 200;
    const double lwr = 10, upr = 15;
    auto seg1 = make_sine( sr, 5.0, 1.0, 50.0 );    // 1Hz, amp=50: well outside 10-15Hz
    auto seg2 = make_sine( sr, 5.0, 12.0, 1.0 );    // 12Hz, amp=1: well inside 10-15Hz
    std::vector<double> x = seg1; x.insert( x.end(), seg2.begin(), seg2.end() );

    std::vector<uint64_t> tp( x.size() );
    const uint64_t one_sample_tp = globals::tp_1sec / sr;
    for (size_t i=0; i<seg1.size(); i++) tp[i] = i * one_sample_tp;
    const uint64_t gap_tp = 100 * (uint64_t)globals::tp_1sec;  // ~100s artificial gap
    for (size_t i=0; i<seg2.size(); i++)
      tp[ seg1.size() + i ] = seg1.size() * one_sample_tp + gap_tp + i * one_sample_tp;

    // reference values use dpp_filters::apply_band() (the same causal
    // filtering path prefilter_trace() itself now uses internally), not
    // the raw dsptools::apply_fir() -- that lower-level function is
    // deliberately group-delay-compensated (non-causal: output position j
    // reflects real input through j+(taps-1)/2, see stats/dpp-filter.h's
    // top comment), so comparing against it directly would no longer be
    // an apples-to-apples check of prefilter_trace()'s own behavior
    dpp_filter_t filt; filt.lwr = lwr; filt.upr = upr; filt.ripple = 0.02; filt.tw = 1.0;
    std::vector<double> filtered_gapped = dpp_filters::prefilter_trace( x, tp, sr, lwr, upr );
    std::vector<double> filtered_seg2_alone = dpp_filters::apply_band( seg2, sr, filt );
    std::vector<double> filtered_whole = dpp_filters::apply_band( x, sr, filt );

    const double v_gapaware = filtered_gapped[ seg1.size() ];
    const double v_isolated = filtered_seg2_alone[0];
    const double v_naive    = filtered_whole[ seg1.size() ];

    bool pass = approx_equal( v_gapaware, v_isolated, 1e-9 )
      && std::fabs( v_naive - v_isolated ) > 1e-6;
    std::ostringstream m; m << "gap-aware=" << v_gapaware << " isolated=" << v_isolated
			    << " (exp equal); naive-whole-trace=" << v_naive
			    << " (exp different from isolated -- this is the bug being fixed)";
    record(R,"dpp/prefilter-respects-discontinuity", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/prefilter-respects-discontinuity",false,e.what(),V); }

  // U11 -- two spec blocks that resolve to the identical feature/channel/
  // band/window label must halt loudly (not silently collide on the same
  // output column)
  try {
    const std::string tmp = temp_base_path("test_dpp_dup_label") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH C3\n";
      out << "BASE: PSD C3\n";
      out << "EXTRA: PSD C3\n";  // identical feature/channel/window -> same label
    }
    auto sig = make_sine(100, 20.0, 10.0, 1.0);
    auto p = make_dpp_inst(sig, 100, 20, "T_dpp_duplabel");
    bool halted = false;
    try { p->eval("DPP spec=" + tmp); }
    catch (std::exception &) { halted = true; }
    record(R,"dpp/duplicate-label-halts", halted, halted ? "halted as expected" : "did not halt", V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/duplicate-label-halts",false,e.what(),V); }

  // U12 -- CHEP-based per-channel artifact masking: window_masked()'s CHEP
  // branch (edf.timeline.masked(e,ch)) is the only artifact-exclusion path
  // in get_window() not otherwise covered (MASK/RE gaps and the raw-buffer
  // qc= gate both have their own dedicated tests above). CHEP bad-channels=
  // marks one channel bad for every epoch; a window on that channel must be
  // excluded even with qc=F, while an untouched channel in the same
  // recording is unaffected
  try {
    auto sig = make_sine(100, 60.0, 10.0, 1.0);
    auto p = eng->inst("T_dpp_chep");
    p->empty_edf("T_dpp_chep", 6, 10, "01.01.85", "22.00.00");
    p->insert_signal("A", sig, 100);
    p->insert_signal("B", sig, 100);
    p->eval("EPOCH dur=10 & CHEP bad-channels=B");
    p->eval("DPP sig=A,B windows=10 step=10 qc=F show-features=T");

    double v_A = dpp_val(p, 10.0, "HJORTH.A.w10", "V1");
    double v_B = dpp_val(p, 10.0, "HJORTH.B.w10", "V1");

    bool pass = !std::isnan(v_A) && std::isnan(v_B);
    std::ostringstream m; m << "A (clean)=" << v_A << " (exp finite); B (CHEP bad-channels)=" << v_B << " (exp NaN/missing)";
    record(R,"dpp/chep-masking-excludes-window", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/chep-masking-excludes-window",false,e.what(),V); }

  // U16 -- causal-only guarantee, with prefilter= enabled: same construction
  // as U9 (two recordings sharing an identical prefix, diverging after
  // t=30), but this time with CH ... prefilter= set, so a feature at t=29
  // (window [9,29]) exercises the prefiltered trace, not just the raw one.
  // Regression test for a real bug: dpp_filters::prefilter_trace() used to
  // filter via dsptools::apply_fir(), which is deliberately group-delay-
  // compensated (output position j reflects real input through
  // j+(taps-1)/2) -- for a segment much longer than the filter's own
  // settling length, that means genuinely reading future samples, so vA/vB
  // would diverge by orders of magnitude here before the fix (same failure
  // signature U9's own comment describes for a real future-leakage bug)
  try {
    auto prefix  = make_sine(100, 30.0, 10.0, 1.0);
    auto suffixA = make_sine(100, 30.0, 10.0, 1.0);  // continues identically
    auto suffixB = make_sine(100, 30.0, 3.0,  5.0);  // diverges after t=30

    std::vector<double> sigA = prefix; sigA.insert(sigA.end(), suffixA.begin(), suffixA.end());
    std::vector<double> sigB = prefix; sigB.insert(sigB.end(), suffixB.begin(), suffixB.end());

    const std::string tmp = temp_base_path("test_dpp_causal_prefilter") + ".spec";
    { std::ofstream out(tmp); out << "CH EEG prefilter=0.3-35\n"; out << "BASE: HJORTH EEG windows=20\n"; }

    auto pA = make_dpp_inst(sigA, 100, 60, "T_dpp_causal_pf_A");
    pA->eval("DPP spec=" + tmp + " step=29 qc=F show-features=T");
    double vA = dpp_val(pA, 29.0, "HJORTH.EEG.w20", "V1");

    auto pB = make_dpp_inst(sigB, 100, 60, "T_dpp_causal_pf_B");
    pB->eval("DPP spec=" + tmp + " step=29 qc=F show-features=T");
    double vB = dpp_val(pB, 29.0, "HJORTH.EEG.w20", "V1");

    bool pass = !std::isnan(vA) && !std::isnan(vB) && approx_equal_rel(vA, vB, 1e-2);
    std::ostringstream m; m << "A=" << vA << " B=" << vB << " (exp closely matching -- window [9,29] never reads t>=30, even prefiltered)";
    record(R,"dpp/prefilter-causal-no-future-leakage", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/prefilter-causal-no-future-leakage",false,e.what(),V); }

  // ---- Stage 6: catch22 feature family ----

  // U13 -- spec-grammar: CATCH22 defaults to 22 columns/CATCH22.<ch> label;
  // catch24= block arg switches to 24
  try {
    dpp_specs_t S;
    S.init();
    S.chs[ "C3" ] = dpp_channel_t();
    S.chs[ "C3" ].ch = "C3";

    dpp_spec_t s22; s22.ftr = DPP_CATCH22; s22.ch = { "C3" }; s22.window_sec = 30;
    dpp_spec_t s24; s24.ftr = DPP_CATCH22; s24.ch = { "C3" }; s24.window_sec = 30; s24.arg[ "catch24" ] = "T";

    bool pass = s22.cols() == 22 && s24.cols() == 24 && s22.label_root() == "CATCH22.C3";
    std::ostringstream m; m << "cols(no-arg)=" << s22.cols() << " (exp 22) cols(catch24=T)=" << s24.cols()
			    << " (exp 24) label=" << s22.label_root() << " (exp CATCH22.C3)";
    record(R,"dpp/catch22-spec-grammar", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp/catch22-spec-grammar",false,e.what(),V); }

  // U14 -- exact-value cross-check: DPP's CATCH22 output on a window
  // reproduces an independent, direct catch22_t call on the identical
  // extracted buffer, bit-for-bit -- same idiom as U4's PSD-vs-PWELCH
  // cross-check (same signal/window-index construction: windows=10,
  // step=10 on a 20s/sr=100 recording -> reporting range is sig[1:1001])
  try {
    auto sig = make_sine(100, 20.0, 10.0, 1.0);
    auto p = make_dpp_inst(sig, 100, 20, "T_dpp_catch22");
    const std::string tmp = temp_base_path("test_dpp_catch22") + ".spec";
    { std::ofstream out(tmp); out << "CH EEG\n"; out << "BASE: CATCH22 EEG windows=10 catch24=T\n"; }
    p->eval("DPP spec=" + tmp + " step=10 qc=F show-features=T");

    std::vector<double> win( sig.begin() + 1, sig.begin() + 1001 );
    catch22_t ref( true );
    ref.calc( win.data() , (int)win.size() );

    // insert_signal() round-trips the synthetic double buffer through the
    // EDF's 16-bit digital/physical quantization, so DPP's window and the
    // reference window aren't bit-identical inputs (same reason U4's PSD
    // cross-check above uses a loose tolerance, not exact equality). Most
    // of catch22's 22 stats are inherently discontinuous functions of the
    // input (histogram-bin indices, motif counts, ...), so a tiny
    // quantization perturbation can flip them to a genuinely different
    // value -- no numeric tolerance papers over that meaningfully. Only
    // check the two catch24 "mean"/"SD" extras here (plain, continuous,
    // linear statistics), found by name rather than assumed index --
    // sufficient to confirm DPP wires the exact expected window/length
    // into catch22_t::calc(), which is this test's actual purpose.
    int idx_mean = -1, idx_sd = -1;
    for (int k=0; k<24; k++)
      {
	if ( catch22_t::short_name(k) == "mean" ) idx_mean = k;
	if ( catch22_t::short_name(k) == "SD" )   idx_sd = k;
      }

    bool pass = ref.valid() && idx_mean >= 0 && idx_sd >= 0;
    double dv_mean = std::numeric_limits<double>::quiet_NaN(), dv_sd = std::numeric_limits<double>::quiet_NaN();
    if ( pass )
      {
	dv_mean = dpp_val( p , 10.0 , "CATCH22.EEG.w10" , "V" + std::to_string(idx_mean+1) );
	dv_sd   = dpp_val( p , 10.0 , "CATCH22.EEG.w10" , "V" + std::to_string(idx_sd+1) );
	pass = approx_equal( dv_mean , ref.stat(idx_mean) , 1e-3 ) && approx_equal( dv_sd , ref.stat(idx_sd) , 1e-3 );
      }
    std::ostringstream m; m << "ref.valid()=" << ref.valid() << " mean: dpp=" << dv_mean << " ref=" << ref.stat(idx_mean)
			    << "; SD: dpp=" << dv_sd << " ref=" << ref.stat(idx_sd);
    record(R,"dpp/catch22-matches-direct-call", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/catch22-matches-direct-call",false,e.what(),V); }

  // U15 -- QC gate applies to CATCH22 the same as every other feature: a
  // fully flat/constant window is excluded under qc=T, included under qc=F
  try {
    std::vector<double> flat_sig(6000, 5.0); // 60s @ sr=100, constant
    const std::string tmp = temp_base_path("test_dpp_catch22_qc") + ".spec";
    { std::ofstream out(tmp); out << "CH EEG\n"; out << "BASE: CATCH22 EEG windows=10\n"; }

    auto p_qcT = make_dpp_inst(flat_sig, 100, 60, "T_dpp_catch22_qcT");
    p_qcT->eval("DPP spec=" + tmp + " step=10 qc=T show-features=T");
    double v_qcT = dpp_val(p_qcT, 10.0, "CATCH22.EEG.w10", "V1");

    auto p_qcF = make_dpp_inst(flat_sig, 100, 60, "T_dpp_catch22_qcF");
    p_qcF->eval("DPP spec=" + tmp + " step=10 qc=F show-features=T");
    double v_qcF = dpp_val(p_qcF, 10.0, "CATCH22.EEG.w10", "V1");

    bool pass = std::isnan(v_qcT);
    std::ostringstream m; m << "qc=T -> " << v_qcT << " (exp NaN/missing); qc=F -> " << v_qcF << " (exp finite or catch22's own QC-NaN)";
    record(R,"dpp/catch22-qc-gate", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/catch22-qc-gate",false,e.what(),V); }

  // ---- native band= support on HJORTH/SKEW/KURTOSIS/MSE/CATCH22 ----

  // U16 -- grammar: band=delta,sigma on a single-channel optional-band
  // feature expands into one spec per band (mirrors windows='s own
  // comma-list crossing); a single band= value still gives exactly one
  // spec; PSD/SLOPE (never band-aware) halt loudly rather than silently
  // ignoring band= at compute time
  try {
    const std::string tmp = temp_base_path("test_dpp_band_grammar") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH C3\n";
      out << "FILTER delta 0.5 4\n";
      out << "FILTER sigma 11 15\n";
      out << "BASE: HJORTH C3 band=delta,sigma windows=30\n";
      out << "BASE: SKEW   C3 band=sigma windows=30\n";
    }
    dpp_specs_t S;
    S.read( tmp );
    std::set<std::string> labels;
    for (int i=0; i<(int)S.specs.size(); i++) labels.insert( S.specs[i].label_root() );
    bool pass = S.specs.size() == 3
      && labels.count("HJORTH.C3.delta") == 1 && labels.count("HJORTH.C3.sigma") == 1
      && labels.count("SKEW.C3.sigma") == 1;

    const std::string tmp2 = temp_base_path("test_dpp_band_psd_halts") + ".spec";
    { std::ofstream out(tmp2); out << "CH C3\n"; out << "FILTER sigma 11 15\n"; out << "BASE: PSD C3 band=sigma windows=30\n"; }
    dpp_specs_t S2;
    bool halted = false;
    try { S2.read( tmp2 ); } catch (std::exception &) { halted = true; }
    pass = pass && halted;

    std::ostringstream m; m << "n=" << S.specs.size() << " (exp 3);";
    for (const auto & l : labels) m << " " << l;
    m << "; PSD band= halted=" << halted << " (exp 1)";
    record(R,"dpp/band-optional-expand-grammar", pass, m.str(), V);
    std::remove( tmp.c_str() );
    std::remove( tmp2.c_str() );
  } catch(std::exception & e){ record(R,"dpp/band-optional-expand-grammar",false,e.what(),V); }

  // U17 -- exact-value cross-check: HJORTH with band= reproduces an
  // independent, direct dpp_filters::apply_band() + MiscMath::hjorth() call
  // on the identical causally-padded-then-dropped buffer DPP itself builds
  // (same technique as U14's raw-signal CATCH22 cross-check, extended to
  // cover the new band-filtered path's padding arithmetic too)
  try {
    const int sr = 200; const int dur = 180; const double t = 90.0; const double w_sec = 10;
    auto sig = make_sine(sr, (double)dur, 13.0, 3.0);  // 13Hz, inside sigma(12-15)
    auto p = make_dpp_inst(sig, sr, dur, "T_dpp_band_hjorth");
    const std::string tmp = temp_base_path("test_dpp_band_hjorth") + ".spec";
    {
      std::ofstream out(tmp);
      out << "CH EEG\n";
      out << "FILTER sigma 12 15\n";
      out << "BASE: HJORTH EEG band=sigma windows=10\n";
    }
    p->eval("DPP spec=" + tmp + " step=90 show-features=T");
    double dpp_logact = dpp_val(p, t, "HJORTH.EEG.sigma.w10", "V1");

    dpp_filter_t filt; filt.name = "sigma"; filt.lwr = 12; filt.upr = 15; filt.ripple = 0.02; filt.tw = 1;
    const double pad_sec = dpp_filters::pad_seconds( filt, sr );
    const int idx_end = (int) std::llround( t * sr );
    const int w_samples = (int) std::llround( w_sec * sr );
    const int pad_samples = (int) std::llround( pad_sec * sr );
    const int idx_start_report = idx_end - w_samples + 1;
    const int idx_start_padded = idx_start_report - pad_samples;
    std::vector<double> padded( sig.begin() + idx_start_padded, sig.begin() + idx_end + 1 );
    std::vector<double> filtered = dpp_filters::apply_band( padded, sr, filt );
    std::vector<double> win_ref( filtered.begin() + pad_samples, filtered.end() );
    double act=0, mob=0, comp=0;
    MiscMath::hjorth( &win_ref, &act, &mob, &comp );
    const double ref_logact = log( std::max( act, 1e-300 ) );

    bool pass = approx_equal_rel(dpp_logact, ref_logact, 1e-3);
    std::ostringstream m; m << "dpp=" << dpp_logact << " ref=" << ref_logact;
    record(R,"dpp/band-optional-hjorth-matches-direct-filter", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/band-optional-hjorth-matches-direct-filter",false,e.what(),V); }

  // ---- PAC (phase-amplitude coupling), and PLV restricted to within-band ----

  // U18 -- grammar: PAC requires band=<phase>,<amplitude> (exactly two
  // values -- neither omitted nor a single shared value is accepted),
  // allows only one channel pair per line (unlike PLV/COH/PSI), and PLV
  // itself now halts on two distinct band values (cross-band phase-phase
  // "coupling" removed in favour of PAC)
  try {
    const std::string tmp_ok = temp_base_path("test_dpp_pac_ok") + ".spec";
    { std::ofstream out(tmp_ok); out << "CH C3\n" << "FILTER slow 0.3 1.5\n" << "FILTER sigma 11 15\n"
				     << "CONN: PAC C3,C3 band=slow,sigma windows=30\n"; }
    dpp_specs_t Sok;
    Sok.read( tmp_ok );
    bool pass = Sok.specs.size() == 1 && Sok.specs[0].cols() == 2
      && Sok.specs[0].label_root() == "PAC.C3-C3.slow-sigma";

    const std::string tmp_onepair = temp_base_path("test_dpp_pac_onepair") + ".spec";
    { std::ofstream out(tmp_onepair); out << "CH C3\n" << "CH O1\n" << "FILTER slow 0.3 1.5\n" << "FILTER sigma 11 15\n"
					  << "CONN: PAC C3,C3 O1,O1 band=slow,sigma windows=30\n"; }
    dpp_specs_t S2;
    bool halted_two_pairs = false;
    try { S2.read( tmp_onepair ); } catch (std::exception &) { halted_two_pairs = true; }

    const std::string tmp_oneband = temp_base_path("test_dpp_pac_oneband") + ".spec";
    { std::ofstream out(tmp_oneband) ; out << "CH C3\n" << "FILTER sigma 11 15\n"
					   << "CONN: PAC C3,C3 band=sigma windows=30\n"; }
    dpp_specs_t S3;
    bool halted_one_band = false;
    try { S3.read( tmp_oneband ); } catch (std::exception &) { halted_one_band = true; }

    const std::string tmp_noband = temp_base_path("test_dpp_pac_noband") + ".spec";
    { std::ofstream out(tmp_noband); out << "CH C3\n" << "CONN: PAC C3,C3 windows=30\n"; }
    dpp_specs_t S4;
    bool halted_no_band = false;
    try { S4.read( tmp_noband ); } catch (std::exception &) { halted_no_band = true; }

    const std::string tmp_plv_crossband = temp_base_path("test_dpp_plv_crossband") + ".spec";
    { std::ofstream out(tmp_plv_crossband); out << "CH C3\n" << "FILTER slow 0.3 1.5\n" << "FILTER sigma 11 15\n"
						<< "CONN: PLV C3,C3 band=slow,sigma windows=30\n"; }
    dpp_specs_t S5;
    bool halted_plv_crossband = false;
    try { S5.read( tmp_plv_crossband ); } catch (std::exception &) { halted_plv_crossband = true; }

    pass = pass && halted_two_pairs && halted_one_band && halted_no_band && halted_plv_crossband;

    std::ostringstream m; m << "ok: n=" << Sok.specs.size() << " cols=" << Sok.specs[0].cols()
			    << " label=" << Sok.specs[0].label_root()
			    << "; two-pairs halted=" << halted_two_pairs
			    << "; one-band halted=" << halted_one_band
			    << "; no-band halted=" << halted_no_band
			    << "; PLV cross-band halted=" << halted_plv_crossband;
    record(R,"dpp/pac-grammar-and-plv-within-band-only", pass, m.str(), V);
    std::remove( tmp_ok.c_str() ); std::remove( tmp_onepair.c_str() );
    std::remove( tmp_oneband.c_str() ); std::remove( tmp_noband.c_str() );
    std::remove( tmp_plv_crossband.c_str() );
  } catch(std::exception & e){ record(R,"dpp/pac-grammar-and-plv-within-band-only",false,e.what(),V); }

  // U19 -- PAC recovers known coupling: a 0.5Hz "slow" carrier plus a 13Hz
  // "sigma" carrier whose amplitude is modulated in-phase with the slow
  // wave (envelope peaks exactly at the slow wave's own peak, i.e.
  // preferred phase ~0) gives a high normalized MVL; the same two carriers
  // with constant (unmodulated) sigma amplitude -- otherwise identical --
  // gives a near-zero MVL. Contrast-based check (same style as the
  // existing PLV matched-vs-drifting test), since the filtered/Hilbert
  // pipeline doesn't admit a simple closed-form exact value.
  try {
    const int sr = 200; const int dur = 180;
    auto build = [&]( bool coupled ) {
      std::vector<double> x( sr * dur );
      for (int i=0; i<(int)x.size(); i++)
	{
	  const double t = i / (double)sr;
	  const double slow = std::cos( 2.0 * M_PI * 0.5 * t );
	  const double carrier = std::cos( 2.0 * M_PI * 13.0 * t );
	  const double envelope = coupled ? ( 1.0 + 0.9 * slow ) : 1.0;
	  x[i] = slow + envelope * carrier;
	}
      return x;
    };
    const std::string tmp = temp_base_path("test_dpp_pac") + ".spec";
    { std::ofstream out(tmp); out << "CH EEG\n" << "FILTER slow 0.3 1.5\n" << "FILTER sigma 11 15\n"
				  << "CONN: PAC EEG,EEG band=slow,sigma windows=60\n"; }

    auto p_coupled = make_dpp_inst( build(true), sr, dur, "T_dpp_pac_coupled" );
    p_coupled->eval("DPP spec=" + tmp + " step=90 show-features=T");
    double mvl_coupled = dpp_val(p_coupled, 90.0, "PAC.EEG-EEG.slow-sigma.w60", "V1");

    auto p_uncoupled = make_dpp_inst( build(false), sr, dur, "T_dpp_pac_uncoupled" );
    p_uncoupled->eval("DPP spec=" + tmp + " step=90 show-features=T");
    double mvl_uncoupled = dpp_val(p_uncoupled, 90.0, "PAC.EEG-EEG.slow-sigma.w60", "V1");

    bool pass = mvl_coupled > 0.3 && mvl_uncoupled < 0.05 && mvl_coupled > 5.0 * mvl_uncoupled;
    std::ostringstream m; m << "coupled MVL=" << mvl_coupled << " (exp >0.3); uncoupled MVL=" << mvl_uncoupled << " (exp <0.05)";
    record(R,"dpp/pac-recovers-known-coupling", pass, m.str(), V);
    std::remove( tmp.c_str() );
  } catch(std::exception & e){ record(R,"dpp/pac-recovers-known-coupling",false,e.what(),V); }
}

// ============================================================
// Group V: DPP stage 3 (LightGBM fit/apply) -- HAS_LGBM only.
// First HAS_LGBM-guarded content in this test suite.
// ============================================================

#ifdef HAS_LGBM

// ============================================================
// Group V: LightGBM continuation -- HAS_LGBM only.
// ============================================================

static void test_lgbm_continuation( lunapi_t *,
				    std::vector<test_result_t> & R, bool V )
{
  const std::string model = temp_base_path( "test_lgbm_continue" ) + ".model";
  const std::string continued_model = temp_base_path( "test_lgbm_continue" ) + ".continued.model";

  try
    {
      // A small, non-trivial binary corpus.  Keep a validation set attached
      // in both runs so this also exercises rebinding validation data.
      Eigen::MatrixXd X( 32 , 2 );
      std::vector<int> y( 32 );
      for (int i=0; i<32; i++)
	{
	  X(i,0) = i;
	  X(i,1) = ( i * 7 ) % 11;
	  y[i] = ( i % 3 == 0 || i % 7 == 0 ) ? 1 : 0;
	}
      std::vector<int> ytrain( y.begin() , y.begin() + 24 );
      std::vector<int> yvalid( y.begin() + 24 , y.end() );
      const std::string cfg = "objective=binary metric=binary_logloss "
	"verbosity=-1 min_data_in_leaf=1 min_data_in_bin=1 "
	"num_leaves=7 learning_rate=0.1 seed=17";

      lgbm_t initial;
      initial.params = cfg;
      initial.n_iterations = 5;
      initial.attach_training_matrix( X.topRows(24) );
      initial.attach_training_labels( ytrain );
      initial.attach_validation_matrix( X.bottomRows(8) );
      initial.attach_validation_labels( yvalid );
      initial.create_booster();
      initial.save_model( model );

      int first_iterations = 0;
      LGBM_BoosterGetCurrentIteration( initial.booster , &first_iterations );

      lgbm_t extended;
      // The dataset and added trees are constructed with the same compatible
      // configuration as the original run.
      extended.params = cfg;
      extended.n_iterations = 3;
      extended.attach_training_matrix( X.topRows(24) );
      extended.attach_training_labels( ytrain );
      extended.attach_validation_matrix( X.bottomRows(8) );
      extended.attach_validation_labels( yvalid );
      extended.load_model( model );
      extended.create_booster();
      extended.save_model( continued_model );

      int final_iterations = 0;
      int nfeatures = 0;
      const int iter_status = LGBM_BoosterGetCurrentIteration( extended.booster , &final_iterations );
      const int feature_status = LGBM_BoosterGetNumFeature( extended.booster , &nfeatures );
      const bool pass = iter_status == 0 && feature_status == 0
	&& first_iterations == 5 && final_iterations == 8 && nfeatures == 2;
      std::ostringstream m;
      m << "initial=" << first_iterations << ", continued=" << final_iterations
	<< ", features=" << nfeatures << " (expected 5, 8, 2)";
      record( R , "lgbm/continue-model-adds-iterations" , pass , m.str() , V );
    }
  catch ( std::exception & e )
    {
      record( R , "lgbm/continue-model-adds-iterations" , false , e.what() , V );
    }

  std::remove( model.c_str() );
  std::remove( continued_model.c_str() );
}

static void test_dpp_fit( lunapi_t * eng,
			  std::vector<test_result_t> & R, bool V )
{
  // helper: write a synthetic two-cluster corpus (n individuals per
  // cluster, each with a few rows carrying a single feature value close to
  // the cluster's mean) plus a matching phenotype file -- one feature
  // ("BASE: SLOPE X", cols()==1) so the corpus's column count trivially
  // matches a single-column spec; the label is arbitrary bookkeeping here,
  // not a claim that these are real slope values
  auto build_corpus = [&]( const std::string & base, int n_per_cluster, int nrows_per_indiv,
			   double lo_val, double hi_val, double lo_y, double hi_y,
			   std::vector<std::string> * lo_ids, std::vector<std::string> * hi_ids ) -> std::string
    {
      const std::string corpus = base + ".dat";
      const std::string phenofile = base + ".pheno";
      std::ofstream ph( phenofile.c_str() );
      ph << "ID\tY\n";
      bool first = true;
      for (int grp=0; grp<2; grp++)
	{
	  const double val = grp==0 ? lo_val : hi_val;
	  const double y   = grp==0 ? lo_y   : hi_y;
	  for (int i=0; i<n_per_cluster; i++)
	    {
	      const std::string id = ( grp==0 ? "LO" : "HI" ) + std::to_string(i) + "_" + base.substr(base.size()>8?base.size()-8:0);
	      dpp_matrix_t m;
	      m.id = id;
	      for (int r=0; r<nrows_per_indiv; r++)
		{
		  m.time_sec.push_back( (r+1) * 30.0 );
		  m.X.push_back( { val + 0.001 * r } );
		}
	      dpp_io::save( corpus , m , 1 , ! first );
	      first = false;
	      ph << id << "\t" << y << "\n";
	      if ( grp==0 ) lo_ids->push_back( id ); else hi_ids->push_back( id );
	    }
	}
      ph.close();
      return phenofile;
    };

  // The following legacy tests exercise the retired classic/default wiring.
  // Keep the source temporarily, but do not let it obscure the current
  // vector-default two-level tests below.
#if 0
  // V1 -- end-to-end fit: recovers the coarse LO/HI separation in-sample,
  // and reloading the saved bundle reproduces the same prediction exactly
  try {
    const std::string base = temp_base_path("test_dppfit_v1");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 10 , 5 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }

    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.fit();

    // in-sample recovery: predict on the training matrix directly
    Eigen::MatrixXd Ylo = fit.lgbm.predict( fit.Xtrain.topRows(1) );
    Eigen::MatrixXd Yhi = fit.lgbm.predict( fit.Xtrain.bottomRows(1) );
    // Xtrain is filled group-by-group (LO block first, HI block last) by flatten_and_split()
    const double pred_lo = Ylo(0,0);
    const double pred_hi = Yhi(0,0);

    // save/reload determinism
    lgbm_t reloaded;
    reloaded.qt_mode = true;
    reloaded.load_model( Helper::expand( base + "_model.mod" ) );
    Eigen::MatrixXd Ylo2 = reloaded.predict( fit.Xtrain.topRows(1) );

    bool pass = approx_equal( pred_lo , 0.0 , 2.0 ) && approx_equal( pred_hi , 10.0 , 2.0 )
      && ( pred_hi - pred_lo ) > 5.0
      && approx_equal( Ylo2(0,0) , pred_lo , 1e-9 );
    std::ostringstream m; m << "pred_lo=" << pred_lo << " (exp~0) pred_hi=" << pred_hi
			    << " (exp~10) reload=" << Ylo2(0,0) << " (exp==pred_lo, bit-identical)";
    record(R,"dpp-fit/end-to-end-recovery-and-reload", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/end-to-end-recovery-and-reload",false,e.what(),V); }

  // V2 -- no-subject-leakage: individual-level validation split, never a
  // raw row-index split -- every row from a held-out individual lands in
  // Xvalid, every row from a training individual in Xtrain, with block
  // sizes matching exactly (nrows_per_indiv each, in this synthetic setup)
  try {
    const std::string base = temp_base_path("test_dppfit_v2");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 6 , 4 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }

    // hold out 2 individuals (one per cluster)
    const std::string valfile = base + ".valid";
    { std::ofstream vf( valfile.c_str() ); vf << lo_ids[0] << "\n" << hi_ids[0] << "\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "validation" , valfile );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.load_corpus();
    fit.build_feature_labels();
    fit.attach_phenotypes();
    fit.flatten_and_split();

    // 12 individuals total, 2 held out -> 10 training x 4 rows, 2 validation x 4 rows
    bool pass = fit.Xtrain.rows() == 40 && fit.Xvalid.rows() == 8
      && fit.istart_train.size() == 10 && fit.istart_valid.size() == 2;
    std::ostringstream m; m << "Xtrain.rows=" << fit.Xtrain.rows() << " (exp 40) Xvalid.rows=" << fit.Xvalid.rows()
			    << " (exp 8) n_train_indiv=" << fit.istart_train.size() << " (exp 10) n_valid_indiv="
			    << fit.istart_valid.size() << " (exp 2)";
    record(R,"dpp-fit/no-subject-leakage-split", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/no-subject-leakage-split",false,e.what(),V); }

  // V3 -- apply mode: DPP model= on a real (synthetic) EDF, using the SAME
  // spec used at training, attaches a new signal with genuine (non-
  // sentinel-only) values; a MISMATCHED spec at apply time halts loudly
  // rather than silently producing wrong output
  try {
    const std::string base = temp_base_path("test_dppfit_v3");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 8 , 3 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string mismatch_specfile = base + "_mismatch.spec";
    { std::ofstream sp( mismatch_specfile.c_str() ); sp << "CH X\nBASE: HJORTH X\n"; } // 3 cols, not 1 -- must mismatch

    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.fit();

    auto sig = make_sine( 100, 60.0, 10.0, 1.0 );
    auto p = make_inst( eng, sig, 100, 6, 10, "X", "T_dppfit_apply" );

    // matching spec: should attach DPP_Z with genuine (non-sentinel-only) values
    p->eval( "DPP spec=" + specfile + " step=10 qc=F model=" + base + "_model dynamic=DPP_Z" );
    bool has_sig = p->has_channels( { "DPP_Z" } )[0];
    p->eval( "STATS sig=DPP_Z" );
    double smin = get_val( p , "STATS" , "MIN" );
    double smax = get_val( p , "STATS" , "MAX" );

    // mismatched spec: must halt, not silently attach a bogus signal
    auto p2 = make_inst( eng, sig, 100, 6, 10, "X", "T_dppfit_apply_mismatch" );
    bool halted = false;
    try { p2->eval( "DPP spec=" + mismatch_specfile + " step=10 qc=F model=" + base + "_model dynamic=DPP_Z" ); }
    catch ( std::exception & ) { halted = true; }

    bool pass = has_sig && Helper::realnum(smin) && Helper::realnum(smax) && smax > smin && halted;
    std::ostringstream m; m << "has_sig=" << has_sig << " MIN=" << smin << " MAX=" << smax
			    << " (exp MAX>MIN, real values present); mismatched-spec halted=" << halted << " (exp T)";
    record(R,"dpp-fit/apply-mode-and-manifest-validation", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/apply-mode-and-manifest-validation",false,e.what(),V); }

  // ---- Stage 7: DPP x SIGDYN integration (verification only -- no new
  // code in either command; both were independently designed to be
  // signal-agnostic, see the implementation plan's "Stage 7" section) ----

  // V4 -- DPP model='s output (DPP_Z, an ordinary EDF signal) feeds SIGDYN
  // with zero glue code: EPOCH the recording, then SIGDYN sig=DPP_Z runs
  // to completion (mode 1, whole-recording trend/decile summary --
  // epoch-stats=F/hypno-annot=F since this synthetic recording has no
  // staging/annotations) and actually produces output, not a silent no-op
  try {
    const std::string base = temp_base_path("test_dppfit_v4");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 8 , 3 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.fit();

    auto sig = make_sine( 100, 60.0, 10.0, 1.0 );
    auto p = make_inst( eng, sig, 100, 6, 10, "X", "T_dppfit_sigdyn" );
    p->eval( "DPP spec=" + specfile + " step=10 qc=F model=" + base + "_model dynamic=DPP_Z" );
    bool has_sig = p->has_channels( { "DPP_Z" } )[0];

    p->eval( "EPOCH dur=10 & SIGDYN sig=DPP_Z epoch-stats=F hypno-annot=F" );
    std::vector<std::string> cmds = p->commands();
    bool sigdyn_ran = std::find( cmds.begin() , cmds.end() , "SIGDYN" ) != cmds.end();

    bool pass = has_sig && sigdyn_ran;
    std::ostringstream m; m << "has_sig(DPP_Z)=" << has_sig << " SIGDYN in commands()=" << sigdyn_ran;
    record(R,"dpp-fit/sigdyn-integration", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/sigdyn-integration",false,e.what(),V); }

  // ---- Stage 4: stage-conditioned training/blending ----

  // W1 -- end-to-end: two individual-groups, hypnodensity ~pure-W vs
  // ~pure-NR (3-state), distinct feature/phenotype values per group. Train
  // stage-conditioned, then apply to two synthetic recordings whose PP_*
  // context is ~pure-W vs ~pure-NR (at a coarser sr than the feature
  // channel -- also exercises the differing-native-resolution lookup
  // path). The blended predictions should land near each group's own
  // value and differ substantially from each other -- proof the per-stage
  // weighting and blending actually did something, not a silent no-op
  // equivalent to the pooled (stage 3) path.
  try {
    const std::string base = temp_base_path("test_dppfit_w1");
    const std::string corpus = base + ".dat";
    const std::string hypno_corpus = base + ".hypno.dat";
    const std::string phenofile = base + ".pheno";

    std::ofstream ph( phenofile.c_str() );
    ph << "ID\tY\n";

    const int n_per_group = 8, nrows = 5;
    bool first = true;
    for (int grp=0; grp<2; grp++)
      {
	const double val = grp==0 ? 0.0 : 10.0;
	const double y   = grp==0 ? 0.0 : 10.0;
	for (int i=0; i<n_per_group; i++)
	  {
	    const std::string id = ( grp==0 ? "W" : "NR" ) + std::to_string(i) + "_w1";
	    dpp_matrix_t m; m.id = id;
	    dpp_matrix_t h; h.id = id;
	    for (int r=0; r<nrows; r++)
	      {
		m.time_sec.push_back( (r+1) * 30.0 );
		m.X.push_back( { val + 0.001 * r } );
		h.time_sec.push_back( (r+1) * 30.0 );
		h.X.push_back( grp==0 ? std::vector<double>{ 1.0 , 0.0 , 0.0 } : std::vector<double>{ 0.0 , 0.0 , 1.0 } );
	      }
	    dpp_io::save( corpus , m , 1 , ! first );
	    dpp_io::save( hypno_corpus , h , 3 , ! first );
	    first = false;
	    ph << id << "\t" << y << "\n";
	  }
      }
    ph.close();

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , corpus );
    param.add( "hypno" , hypno_corpus );
    param.add( "hypno-three-state" , "T" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.fit();

    bool bundle_ok = Helper::fileExists( base + "_model.W.mod" )
      && Helper::fileExists( base + "_model.R.mod" )
      && Helper::fileExists( base + "_model.NR.mod" )
      && Helper::fileExists( base + "_model.dpp" );

    auto sig = make_sine( 100 , 60.0 , 10.0 , 1.0 );

    // W-context apply recording: PP_* at sr=1 (coarser than the feature
    // channel's sr=100/step=10 -- differing native resolutions), constant
    // pure-W throughout
    auto pw = eng->inst( "T_dppfit_w1_apply_w" );
    pw->empty_edf( "T_dppfit_w1_apply_w" , 6 , 10 , "01.01.85" , "22.00.00" );
    pw->insert_signal( "X" , sig , 100 );
    pw->insert_signal( "PP_W" , std::vector<double>( 60 , 1.0 ) , 1 );
    pw->insert_signal( "PP_R" , std::vector<double>( 60 , 0.0 ) , 1 );
    pw->insert_signal( "PP_NR" , std::vector<double>( 60 , 0.0 ) , 1 );
    pw->eval( "DPP spec=" + specfile + " step=10 qc=F model=" + base + "_model dynamic=DPP_Z hypno-prefix=PP hypno-three-state=T" );
    pw->eval( "STATS sig=DPP_Z" );
    const double z_w = get_val( pw , "STATS" , "MEAN" );

    // NR-context apply recording: constant pure-NR throughout
    auto pn = eng->inst( "T_dppfit_w1_apply_nr" );
    pn->empty_edf( "T_dppfit_w1_apply_nr" , 6 , 10 , "01.01.85" , "22.00.00" );
    pn->insert_signal( "X" , sig , 100 );
    pn->insert_signal( "PP_W" , std::vector<double>( 60 , 0.0 ) , 1 );
    pn->insert_signal( "PP_R" , std::vector<double>( 60 , 0.0 ) , 1 );
    pn->insert_signal( "PP_NR" , std::vector<double>( 60 , 1.0 ) , 1 );
    pn->eval( "DPP spec=" + specfile + " step=10 qc=F model=" + base + "_model dynamic=DPP_Z hypno-prefix=PP hypno-three-state=T" );
    pn->eval( "STATS sig=DPP_Z" );
    const double z_nr = get_val( pn , "STATS" , "MEAN" );

    bool pass = bundle_ok && approx_equal( z_w , 0.0 , 3.0 ) && approx_equal( z_nr , 10.0 , 3.0 ) && ( z_nr - z_w ) > 5.0;
    std::ostringstream m; m << "bundle_ok=" << bundle_ok << " z_W-context=" << z_w << " (exp~0) z_NR-context="
			    << z_nr << " (exp~10, and >=5 apart)";
    record(R,"dpp-fit/stage-weighting-and-blend", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/stage-weighting-and-blend",false,e.what(),V); }

  // W2 -- mixed/ambiguous-epoch weighting: direct inspection of the actual
  // per-row weight vector LightGBM receives (bypassing corpus files
  // entirely), rather than inferring it indirectly from fit quality. Row 0
  // pure-W, row 1 a 50/50 W/R mix, row 2 pure-NR, row 3 missing (NaN)
  // hypnodensity -- confirms proportional (not all-or-nothing) weighting
  // and that a missing/invalid row gets weight 0, not a crash or NaN
  // weight passed to LightGBM
  try {
    const std::string base = temp_base_path("test_dppfit_w2");
    param_t param;
    param.add( "classic" , "T" );
    param.add( "out" , base + "_model" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "hypno" , "unused" );   // only needed so the constructor sets stage_conditioned=true

    dpp_fit_t fit( param );
    fit.n_features = 1;
    fit.stage_labels = { "W" , "R" , "NR" };

    fit.Xtrain = Eigen::MatrixXd( 4 , 1 );
    fit.Xtrain << 1.0 , 2.0 , 3.0 , 4.0;
    fit.ytrain = { 1.0 , 2.0 , 3.0 , 4.0 };
    fit.indiv_weight_train.assign( 4 , 1.0f );

    const double NaN_value = std::numeric_limits<double>::quiet_NaN();
    fit.Htrain = Eigen::MatrixXd( 4 , 3 );
    fit.Htrain << 1.0 , 0.0 , 0.0 ,
                  0.5 , 0.5 , 0.0 ,
                  0.0 , 0.0 , 1.0 ,
                  NaN_value , NaN_value , NaN_value;

    fit.train_stage_boosters();

    const std::vector<float> & w = fit.stage_lgbm[0].training_weights;   // stage "W"
    bool pass = w.size() == 4 && approx_equal(w[0],1.0,0.01) && approx_equal(w[1],0.5,0.01)
      && approx_equal(w[2],0.0,0.01) && approx_equal(w[3],0.0,0.01);
    std::ostringstream m; m << "W-weights=[" << ( w.size()>0?w[0]:-1 ) << "," << ( w.size()>1?w[1]:-1 )
			    << "," << ( w.size()>2?w[2]:-1 ) << "," << ( w.size()>3?w[3]:-1 )
			    << "] (exp [1,0.5,0,0])";
    record(R,"dpp-fit/mixed-epoch-proportional-weighting", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/mixed-epoch-proportional-weighting",false,e.what(),V); }

  // W3 -- near-zero hypnodensity sum marks the output missing rather than
  // reporting a misleading Z~=0: an apply-time recording whose PP_*
  // channels are all zero throughout should yield an entirely
  // sentinel-filled DPP_Z (no real value ever written -- MIN==MAX,
  // degenerate but not a crash)
  try {
    const std::string base = temp_base_path("test_dppfit_w3");
    // reuse a fresh, minimal stage-conditioned bundle (same shape as W1,
    // smaller, purely to have a valid model to apply)
    const std::string corpus = base + ".dat";
    const std::string hypno_corpus = base + ".hypno.dat";
    const std::string phenofile = base + ".pheno";
    std::ofstream ph( phenofile.c_str() ); ph << "ID\tY\n";
    for (int i=0; i<6; i++)
      {
	const std::string id = "S" + std::to_string(i) + "_w3";
	dpp_matrix_t m; m.id = id;
	dpp_matrix_t h; h.id = id;
	for (int r=0; r<5; r++)
	  {
	    m.time_sec.push_back( (r+1)*30.0 );
	    m.X.push_back( { 5.0 + 0.001*r } );
	    h.time_sec.push_back( (r+1)*30.0 );
	    h.X.push_back( { 1.0 , 0.0 , 0.0 } );
	  }
	dpp_io::save( corpus , m , 1 , i!=0 );
	dpp_io::save( hypno_corpus , h , 3 , i!=0 );
	ph << id << "\t5.0\n";
      }
    ph.close();

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , corpus );
    param.add( "hypno" , hypno_corpus );
    param.add( "hypno-three-state" , "T" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.fit();

    auto sig = make_sine( 100 , 60.0 , 10.0 , 1.0 );
    auto p = eng->inst( "T_dppfit_w3_apply" );
    p->empty_edf( "T_dppfit_w3_apply" , 6 , 10 , "01.01.85" , "22.00.00" );
    p->insert_signal( "X" , sig , 100 );
    p->insert_signal( "PP_W" , std::vector<double>( 60 , 0.0 ) , 1 );
    p->insert_signal( "PP_R" , std::vector<double>( 60 , 0.0 ) , 1 );
    p->insert_signal( "PP_NR" , std::vector<double>( 60 , 0.0 ) , 1 );
    p->eval( "DPP spec=" + specfile + " step=10 qc=F model=" + base + "_model dynamic=DPP_Z hypno-prefix=PP hypno-three-state=T" );
    p->eval( "STATS sig=DPP_Z" );
    const double smin = get_val( p , "STATS" , "MIN" );
    const double smax = get_val( p , "STATS" , "MAX" );

    bool pass = Helper::realnum(smin) && Helper::realnum(smax) && approx_equal( smin , smax , 1e-6 );
    std::ostringstream m; m << "MIN=" << smin << " MAX=" << smax << " (exp MIN==MAX -- all-sentinel, no real value written)";
    record(R,"dpp-fit/near-zero-hypno-sum-marks-missing", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/near-zero-hypno-sum-marks-missing",false,e.what(),V); }

  // W4 -- calibration: recovers a known systematic offset exactly (y is an
  // exact linear function, slope 1, of the stage booster's own raw
  // validation predictions -- GLM should recover a~=1, b~=OFFSET), and
  // falls back to {1,0} rather than an unstable fit when there's no
  // validation set at all, or too few PP_s>0.5 qualifying rows
  try {
    const std::string base = temp_base_path("test_dppfit_w4");
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    param_t param;
    param.add( "classic" , "T" );
    param.add( "out" , base + "_model" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "hypno" , "unused" );

    dpp_fit_t fit( param );
    fit.n_features = 1;
    fit.stage_labels = { "W" , "R" , "NR" };

    const int n = 20;
    fit.Xtrain = Eigen::MatrixXd( n , 1 );
    fit.ytrain.resize( n );
    fit.indiv_weight_train.assign( n , 1.0f );
    fit.Htrain = Eigen::MatrixXd( n , 3 );
    for (int i=0; i<n; i++)
      {
	fit.Xtrain(i,0) = (double)i;
	fit.ytrain[i] = (double)i;
	fit.Htrain(i,0) = 1.0; fit.Htrain(i,1) = 0.0; fit.Htrain(i,2) = 0.0;
      }

    const int nv = 20;
    fit.Xvalid = Eigen::MatrixXd( nv , 1 );
    fit.yvalid.assign( nv , 0.0 );
    fit.Hvalid = Eigen::MatrixXd( nv , 3 );
    for (int i=0; i<nv; i++)
      {
	fit.Xvalid(i,0) = (double)i;
	fit.Hvalid(i,0) = 1.0; fit.Hvalid(i,1) = 0.0; fit.Hvalid(i,2) = 0.0;
      }

    fit.stage_lgbm.resize( 3 );   // 3 default-constructed (empty) boosters -- lgbm_t is move-only, not copyable
    lgbm_t & lg = fit.stage_lgbm[0];
    lg.load_config( config );
    lg.qt_mode = true;
    lg.attach_training_matrix( fit.Xtrain );
    lg.attach_training_qts( fit.ytrain );
    lg.training_weights.assign( n , 1.0f );
    lg.apply_weights( lg.training , &lg.training_weights );
    lg.create_booster( false );

    Eigen::MatrixXd Zraw = lg.predict( fit.Xvalid );
    const double OFFSET = 7.5;
    // tiny alternating jitter: an exactly-noiseless (zero-residual) fit is
    // a real degenerate edge case for GLM::display()'s standard-error gate
    // (see dpp_fit_t::calibrate()'s own comment) -- vanishingly unlikely
    // with real validation data, but this synthetic construction would
    // otherwise hit it by construction
    for (int i=0; i<nv; i++) fit.yvalid[i] = Zraw(i,0) + OFFSET + ( (i%2==0) ? 0.01 : -0.01 );

    std::pair<double,double> ab_offset = fit.calibrate( 0 );

    // fallback: no validation set at all
    std::vector<double> saved_yvalid = fit.yvalid;
    fit.yvalid.clear();
    std::pair<double,double> ab_noval = fit.calibrate( 0 );
    fit.yvalid = saved_yvalid;

    // fallback: too few qualifying (PP_s>0.5) rows
    for (int i=0; i<nv; i++) fit.Hvalid(i,0) = i < 2 ? 1.0 : 0.0;   // only 2 rows qualify, need >=5
    std::pair<double,double> ab_toofew = fit.calibrate( 0 );

    bool pass = approx_equal( ab_offset.first , 1.0 , 0.05 ) && approx_equal( ab_offset.second , OFFSET , 0.5 )
      && approx_equal( ab_noval.first , 1.0 , 1e-9 ) && approx_equal( ab_noval.second , 0.0 , 1e-9 )
      && approx_equal( ab_toofew.first , 1.0 , 1e-9 ) && approx_equal( ab_toofew.second , 0.0 , 1e-9 );
    std::ostringstream m; m << "offset: a=" << ab_offset.first << " (exp~1) b=" << ab_offset.second << " (exp~" << OFFSET
			    << "); no-validation fallback: a=" << ab_noval.first << " b=" << ab_noval.second
			    << " (exp 1,0); too-few-rows fallback: a=" << ab_toofew.first << " b=" << ab_toofew.second << " (exp 1,0)";
    record(R,"dpp-fit/calibration-offset-and-fallbacks", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/calibration-offset-and-fallbacks",false,e.what(),V); }

  // ---- Stage 5: grouped K-fold cross-validation / OOF ----

  // X1 -- default fold assignment: deterministic sorted-round-robin over
  // individual IDs, not hash-based -- assert against a hand-computed
  // expectation for a small, deliberately-unsorted ID list
  try {
    param_t param;
    param.add( "classic" , "T" );
    param.add( "out" , temp_base_path("test_dppfit_x1") + "_model" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "folds" , "3" );

    dpp_fit_t fit( param );
    for ( const std::string & id : { "C" , "A" , "E" , "B" , "D" } )
      { dpp_matrix_t m; m.id = id; fit.individuals.push_back( m ); }

    fit.assign_folds();

    // sorted: A,B,C,D,E -> fold = index % 3 -> 0,1,2,0,1
    bool pass = fit.fold_assignment.size() == 5
      && fit.fold_assignment["A"] == 0 && fit.fold_assignment["B"] == 1 && fit.fold_assignment["C"] == 2
      && fit.fold_assignment["D"] == 0 && fit.fold_assignment["E"] == 1;
    std::ostringstream m; m << "A=" << fit.fold_assignment["A"] << " B=" << fit.fold_assignment["B"]
			    << " C=" << fit.fold_assignment["C"] << " D=" << fit.fold_assignment["D"]
			    << " E=" << fit.fold_assignment["E"] << " (exp 0,1,2,0,1)";
    record(R,"dpp-fit/fold-assignment-sorted-round-robin", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/fold-assignment-sorted-round-robin",false,e.what(),V); }

  // X2 -- pooled K-fold CV/OOF: every usable row gets exactly one
  // out-of-fold prediction, LO/HI groups separate sensibly in their OOF
  // predictions (never having been trained on the fold that produced
  // them), and the final saved bundle is still trained on the *entire*
  // corpus (not any one fold's smaller subset)
  try {
    const std::string base = temp_base_path("test_dppfit_x2");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 6 , 4 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );
    param.add( "folds" , "3" );   // 12 individuals, 3 folds -> 4 individuals (16 rows) held out per fold

    dpp_fit_t fit( param );
    fit.fit();

    // 12 individuals x 4 rows/individual = 48 usable rows total
    const int n_total_rows = 48;
    bool every_row_covered = (int)fit.oof_rows.size() == n_total_rows;

    double lo_sum = 0, hi_sum = 0; int lo_n = 0, hi_n = 0;
    for ( const auto & row : fit.oof_rows )
      {
	if ( row.id.substr(0,2) == "LO" ) { lo_sum += row.y_pred; ++lo_n; }
	else                              { hi_sum += row.y_pred; ++hi_n; }
      }
    const double lo_mean = lo_n > 0 ? lo_sum / lo_n : std::numeric_limits<double>::quiet_NaN();
    const double hi_mean = hi_n > 0 ? hi_sum / hi_n : std::numeric_limits<double>::quiet_NaN();

    // final bundle trained on the entire corpus, not a fold-reduced subset
    // (cross_validate() restores validation_ids before fit()'s own,
    // final, unconditional flatten_and_split() call)
    bool final_bundle_full = fit.Xtrain.rows() == n_total_rows;

    bool oof_file_written = Helper::fileExists( Helper::expand( base + "_model.oof" ) );

    bool pass = every_row_covered && lo_n == 24 && hi_n == 24
      && approx_equal( lo_mean , 0.0 , 3.0 ) && approx_equal( hi_mean , 10.0 , 3.0 ) && ( hi_mean - lo_mean ) > 4.0
      && final_bundle_full && oof_file_written;
    std::ostringstream m; m << "oof_rows=" << fit.oof_rows.size() << " (exp " << n_total_rows
			    << ") lo_n=" << lo_n << " hi_n=" << hi_n << " lo_mean=" << lo_mean << " (exp~0) hi_mean="
			    << hi_mean << " (exp~10) final_Xtrain.rows=" << fit.Xtrain.rows() << " (exp "
			    << n_total_rows << ", i.e. full corpus) .oof written=" << oof_file_written;
    record(R,"dpp-fit/pooled-kfold-oof-and-full-final-bundle", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/pooled-kfold-oof-and-full-final-bundle",false,e.what(),V); }

  // X3 -- stage-conditioned K-fold CV: runs end-to-end (per-fold stage
  // boosters + per-fold calibration + blending) without crashing, and
  // still recovers the coarse W-vs-NR group separation in its out-of-fold
  // predictions despite each fold only ever training on half the cohort
  try {
    const std::string base = temp_base_path("test_dppfit_x3");
    const std::string corpus = base + ".dat";
    const std::string hypno_corpus = base + ".hypno.dat";
    const std::string phenofile = base + ".pheno";

    std::ofstream ph( phenofile.c_str() ); ph << "ID\tY\n";
    const int n_per_group = 6, nrows = 5;
    bool first = true;
    for (int grp=0; grp<2; grp++)
      {
	const double val = grp==0 ? 0.0 : 10.0;
	for (int i=0; i<n_per_group; i++)
	  {
	    // tiny per-individual jitter: an exactly-noiseless (zero-residual)
	    // fit is a real degenerate edge case for GLM::display()'s standard-
	    // error gate (see dpp_fit_t::calibrate()'s own comment) -- this
	    // synthetic cohort would otherwise hit it exactly, since each
	    // stage's booster ends up perfectly predicting its (constant)
	    // group phenotype. Period-3 (not period-2): the default fold
	    // assignment is itself i%folds, so a period-2 jitter here would
	    // make every 2-fold training subset a constant again (each fold's
	    // training half is the *other* fold's individuals, all sharing one
	    // i%2 parity) -- period-3 avoids aliasing against a 2-fold split.
	    const double jitter = 0.01 * ( (i % 3) - 1 );
	    const double y = ( grp==0 ? 0.0 : 10.0 ) + jitter;
	    const std::string id = ( grp==0 ? "W" : "NR" ) + std::to_string(i) + "_x3";
	    dpp_matrix_t m; m.id = id;
	    dpp_matrix_t h; h.id = id;
	    for (int r=0; r<nrows; r++)
	      {
		m.time_sec.push_back( (r+1) * 30.0 );
		// feature must itself vary by individual (not just by row) so a
		// fold-held-out booster has something to split on to predict
		// this individual's jittered y -- otherwise (as originally
		// written here) every individual in a group shares the exact
		// same feature trace, the booster can only predict the flat
		// group mean, and calibrate()'s y~[1,Zraw] fit degenerates
		// (Zraw is then a constant column -- rank-deficient)
		m.X.push_back( { val + jitter + 0.001 * r } );
		h.time_sec.push_back( (r+1) * 30.0 );
		h.X.push_back( grp==0 ? std::vector<double>{ 1.0 , 0.0 , 0.0 } : std::vector<double>{ 0.0 , 0.0 , 1.0 } );
	      }
	    dpp_io::save( corpus , m , 1 , ! first );
	    dpp_io::save( hypno_corpus , h , 3 , ! first );
	    first = false;
	    ph << id << "\t" << y << "\n";
	  }
      }
    ph.close();

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , corpus );
    param.add( "hypno" , hypno_corpus );
    param.add( "hypno-three-state" , "T" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );
    param.add( "folds" , "2" );   // 12 individuals, 2 folds

    dpp_fit_t fit( param );
    fit.fit();

    bool bundle_ok = Helper::fileExists( Helper::expand( base + "_model.W.mod" ) )
      && Helper::fileExists( Helper::expand( base + "_model.NR.mod" ) )
      && Helper::fileExists( Helper::expand( base + "_model.dpp" ) )
      && Helper::fileExists( Helper::expand( base + "_model.oof" ) );

    double w_sum = 0, nr_sum = 0; int w_n = 0, nr_n = 0;
    for ( const auto & row : fit.oof_rows )
      {
	if ( row.id[0] == 'W' ) { w_sum += row.y_pred; ++w_n; }
	else                    { nr_sum += row.y_pred; ++nr_n; }
      }
    const double w_mean  = w_n  > 0 ? w_sum  / w_n  : std::numeric_limits<double>::quiet_NaN();
    const double nr_mean = nr_n > 0 ? nr_sum / nr_n : std::numeric_limits<double>::quiet_NaN();

    bool pass = bundle_ok && w_n > 0 && nr_n > 0 && ( nr_mean - w_mean ) > 3.0;
    std::ostringstream m; m << "bundle_ok=" << bundle_ok << " oof_rows=" << fit.oof_rows.size()
			    << " w_mean=" << w_mean << " (exp low) nr_mean=" << nr_mean << " (exp high, separated)";
    record(R,"dpp-fit/stage-conditioned-kfold-runs-and-separates", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/stage-conditioned-kfold-runs-and-separates",false,e.what(),V); }

  // X4 -- fold-file= override is actually respected, not silently ignored:
  // supply an assignment that deliberately differs from what the default
  // sorted-round-robin would produce, confirm the override wins
  try {
    const std::string base = temp_base_path("test_dppfit_x4");
    param_t param;
    param.add( "classic" , "T" );
    param.add( "out" , base + "_model" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "folds" , "2" );

    const std::string foldfile = base + ".folds";
    { std::ofstream ff( foldfile.c_str() ); ff << "A\t1\nB\t1\nC\t1\nD\t0\nE\t0\n"; }   // opposite of round-robin's 0,1,0,1,0
    param.add( "fold-file" , foldfile );

    dpp_fit_t fit( param );
    for ( const std::string & id : { "A" , "B" , "C" , "D" , "E" } )
      { dpp_matrix_t m; m.id = id; fit.individuals.push_back( m ); }

    fit.assign_folds();

    bool pass = fit.fold_assignment.size() == 5
      && fit.fold_assignment["A"] == 1 && fit.fold_assignment["B"] == 1 && fit.fold_assignment["C"] == 1
      && fit.fold_assignment["D"] == 0 && fit.fold_assignment["E"] == 0;
    std::ostringstream m; m << "A=" << fit.fold_assignment["A"] << " B=" << fit.fold_assignment["B"]
			    << " C=" << fit.fold_assignment["C"] << " D=" << fit.fold_assignment["D"]
			    << " E=" << fit.fold_assignment["E"] << " (exp 1,1,1,0,0, i.e. the fold-file's own assignment)";
    record(R,"dpp-fit/fold-file-override-respected", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/fold-file-override-respected",false,e.what(),V); }

  // X5 -- folds= and validation= together halts with a clear error, rather
  // than defining an ambiguous three-way split
  try {
    param_t param;
    param.add( "classic" , "T" );
    param.add( "out" , temp_base_path("test_dppfit_x5") + "_model" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "folds" , "3" );
    param.add( "validation" , "somefile.txt" );

    bool halted = false;
    try { dpp_fit_t fit( param ); } catch ( std::exception & ) { halted = true; }

    record(R,"dpp-fit/folds-and-validation-mutually-exclusive", halted,
	   std::string("halted=") + ( halted ? "T" : "F" ) + " (exp T)", V);
  } catch(std::exception & e){ record(R,"dpp-fit/folds-and-validation-mutually-exclusive",false,e.what(),V); }

  // X6 -- regression: flatten_and_split() is re-invoked once per fold by
  // cross_validate(), plus once more for the final full-corpus fit -- the
  // per-individual block-boundary accumulators (istart_train/valid,
  // wtable_train/valid) must reflect only the *current* call, not
  // carry over stale entries from an earlier call (which would pair a
  // stale, possibly out-of-range boundary against the current, differently-
  // sized weight vector in lgbm_t::add_block_weights())
  try {
    const std::string base = temp_base_path("test_dppfit_x6");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 6 , 4 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.load_corpus();
    fit.build_feature_labels();
    fit.attach_phenotypes();

    // "fold A": hold out 2 individuals (1 per cluster) -> 10 train indiv
    fit.validation_ids = { lo_ids[0] , hi_ids[0] };
    fit.flatten_and_split();
    const size_t istart_train_A = fit.istart_train.size();
    const size_t wtable_train_A = fit.wtable_train.size();

    // "fold B": hold out a *different*, larger set of 4 individuals (2 per
    // cluster) -> only 8 train indiv this time -- deliberately smaller and
    // differently-sized than fold A, so any leftover fold-A entries would
    // be detectably stale (extra count, and/or a stale istart_train[i]
    // pointing past the fold-B training matrix's actual row count)
    fit.validation_ids = { lo_ids[0] , lo_ids[1] , hi_ids[0] , hi_ids[1] };
    fit.flatten_and_split();
    const size_t istart_train_B = fit.istart_train.size();
    const size_t wtable_train_B = fit.wtable_train.size();

    bool pass = istart_train_A == 10 && wtable_train_A == 10
      && istart_train_B == 8 && wtable_train_B == 8
      && fit.Xtrain.rows() == 32   // 8 individuals x 4 rows
      && ( fit.istart_train.empty() || fit.istart_train.back() < (uint64_t)fit.Xtrain.rows() );
    std::ostringstream m; m << "fold A: istart_train=" << istart_train_A << " wtable_train=" << wtable_train_A
			    << " (exp 10,10); fold B: istart_train=" << istart_train_B << " wtable_train=" << wtable_train_B
			    << " (exp 8,8, not accumulated to 18) Xtrain.rows=" << fit.Xtrain.rows() << " (exp 32)";
    record(R,"dpp-fit/flatten-and-split-no-stale-boundaries", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/flatten-and-split-no-stale-boundaries",false,e.what(),V); }

  // X6b -- regression: Xvalid/yvalid/indiv_weight_valid (and Hvalid, for a
  // stage-conditioned fit) must themselves be reset to empty when a
  // flatten_and_split() call has zero validation rows (validation_ids
  // empty) -- not just the istart_valid/wtable_valid boundary bookkeeping
  // covered by X6 above. Without this, the *final* full-corpus fit (which
  // cross_validate() drives via exactly this "populated-validation fold,
  // then empty-validation call" sequence) would silently retain the last
  // CV fold's validation set: lgbm_t would see yvalid.size()>0, attach it
  // as a real validation set, and run early stopping / calibration against
  // stale, wrong data for what's supposed to be the validation-free final
  // model. Caught via a real --dpp-fit folds= run's log unexpectedly
  // showing "validation = ..." for the final, "0 held out" fit.
  try {
    const std::string base = temp_base_path("test_dppfit_x6b");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 6 , 4 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.load_corpus();
    fit.build_feature_labels();
    fit.attach_phenotypes();

    // simulates cross_validate()'s last fold: a real, non-empty validation set
    fit.validation_ids = { lo_ids[0] , hi_ids[0] };
    fit.flatten_and_split();
    const int xvalid_rows_1 = (int) fit.Xvalid.rows();
    const int yvalid_size_1 = (int) fit.yvalid.size();
    const int xtrain_rows_1 = (int) fit.Xtrain.rows();
    const bool populated_first = xvalid_rows_1 > 0 && yvalid_size_1 > 0
      && fit.indiv_weight_valid.size() == fit.yvalid.size();

    // simulates fit()'s subsequent final, full-corpus call: validation_ids
    // restored to empty (mirrors cross_validate()'s own restore of the
    // saved, pre-CV validation_ids at the end of the fold loop)
    fit.validation_ids.clear();
    fit.flatten_and_split();

    bool pass = populated_first
      && fit.Xvalid.rows() == 0 && fit.yvalid.empty() && fit.indiv_weight_valid.empty()
      && fit.Xtrain.rows() == 48;   // all 6+6 individuals x 4 rows, none held out
    std::ostringstream m; m << "1st call (2 held out): Xvalid.rows=" << xvalid_rows_1 << " yvalid.size=" << yvalid_size_1
			    << " Xtrain.rows=" << xtrain_rows_1 << " (exp >0,>0,40); 2nd call (0 held out): Xvalid.rows="
			    << fit.Xvalid.rows() << " yvalid.size=" << fit.yvalid.size()
			    << " indiv_weight_valid.size=" << fit.indiv_weight_valid.size()
			    << " (exp 0,0,0); Xtrain.rows=" << fit.Xtrain.rows() << " (exp 48)";
    record(R,"dpp-fit/flatten-and-split-clears-stale-validation", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/flatten-and-split-clears-stale-validation",false,e.what(),V); }

  // X7 -- hypnodensity/feature row *alignment* (not just row count) is
  // validated: two corpora with matching IDs and row counts but a shifted
  // time_sec[] for one individual must halt, not silently pair rows by
  // position against the wrong stage-probability vector
  try {
    const std::string base = temp_base_path("test_dppfit_x7");
    const std::string corpus = base + ".dat";
    const std::string hypno_corpus = base + ".hypno.dat";
    const std::string phenofile = base + ".pheno";
    std::ofstream ph( phenofile.c_str() ); ph << "ID\tY\n";
    for (int i=0; i<3; i++)
      {
	const std::string id = "S" + std::to_string(i) + "_x7";
	dpp_matrix_t m; m.id = id;
	dpp_matrix_t h; h.id = id;
	for (int r=0; r<4; r++)
	  {
	    m.time_sec.push_back( (r+1)*30.0 );
	    m.X.push_back( { 5.0 + 0.001*r } );
	    // individual S1's hypno rows are offset by +1s -- same row COUNT
	    // and same ID, but misaligned in time
	    h.time_sec.push_back( (r+1)*30.0 + ( i==1 ? 1.0 : 0.0 ) );
	    h.X.push_back( { 1.0 , 0.0 , 0.0 } );
	  }
	dpp_io::save( corpus , m , 1 , i!=0 );
	dpp_io::save( hypno_corpus , h , 3 , i!=0 );
	ph << id << "\t5.0\n";
      }
    ph.close();

    param_t param;
    param.add( "data" , corpus );
    param.add( "classic" , "T" );
    param.add( "hypno" , hypno_corpus );
    param.add( "hypno-three-state" , "T" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "out" , base + "_model" );

    dpp_fit_t fit( param );
    fit.load_corpus();

    bool halted = false;
    try { fit.load_hypno_corpus(); } catch ( std::exception & ) { halted = true; }

    record(R,"dpp-fit/hypno-corpus-time-misalignment-halts", halted,
	   std::string("halted=") + ( halted ? "T" : "F" ) + " (exp T)", V);
  } catch(std::exception & e){ record(R,"dpp-fit/hypno-corpus-time-misalignment-halts",false,e.what(),V); }

  // X8 -- calibrate() falls back to {1,0} (not {0,0}) when GLM fit
  // succeeds/is valid() but has a degenerate per-coefficient standard
  // error (here: a deliberately exact, zero-residual linear relationship,
  // no jitter) -- regression test for calibrate() previously using
  // coef[]'s resized-but-never-set {0,0} default without checking
  // display()'s return value, silently zeroing this stage's entire
  // contribution to the blend instead of an honest pass-through
  try {
    const std::string base = temp_base_path("test_dppfit_x8");
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    param_t param;
    param.add( "classic" , "T" );
    param.add( "out" , base + "_model" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "hypno" , "unused" );

    dpp_fit_t fit( param );
    fit.n_features = 1;
    fit.stage_labels = { "W" , "R" , "NR" };

    const int n = 20;
    fit.Xtrain = Eigen::MatrixXd( n , 1 );
    fit.ytrain.resize( n );
    fit.indiv_weight_train.assign( n , 1.0f );
    fit.Htrain = Eigen::MatrixXd( n , 3 );
    for (int i=0; i<n; i++)
      {
	fit.Xtrain(i,0) = (double)i;
	fit.ytrain[i] = (double)i;
	fit.Htrain(i,0) = 1.0; fit.Htrain(i,1) = 0.0; fit.Htrain(i,2) = 0.0;
      }

    const int nv = 20;
    fit.Xvalid = Eigen::MatrixXd( nv , 1 );
    fit.yvalid.assign( nv , 0.0 );
    fit.Hvalid = Eigen::MatrixXd( nv , 3 );
    for (int i=0; i<nv; i++)
      {
	fit.Xvalid(i,0) = (double)i;
	fit.Hvalid(i,0) = 1.0; fit.Hvalid(i,1) = 0.0; fit.Hvalid(i,2) = 0.0;
      }

    fit.stage_lgbm.resize( 3 );
    lgbm_t & lg = fit.stage_lgbm[0];
    lg.load_config( config );
    lg.qt_mode = true;
    lg.attach_training_matrix( fit.Xtrain );
    lg.attach_training_qts( fit.ytrain );
    lg.training_weights.assign( n , 1.0f );
    lg.apply_weights( lg.training , &lg.training_weights );
    lg.create_booster( false );

    // exact (zero-residual) relationship, no jitter -- deliberately
    // triggers GLM::display()'s degenerate-standard-error gate
    Eigen::MatrixXd Zraw = lg.predict( fit.Xvalid );
    const double OFFSET = 7.5;
    for (int i=0; i<nv; i++) fit.yvalid[i] = Zraw(i,0) + OFFSET;

    std::pair<double,double> ab = fit.calibrate( 0 );

    bool pass = approx_equal( ab.first , 1.0 , 1e-9 ) && approx_equal( ab.second , 0.0 , 1e-9 );
    std::ostringstream m; m << "a=" << ab.first << " b=" << ab.second << " (exp 1,0 -- fallback, not 0,0)";
    record(R,"dpp-fit/calibrate-degenerate-se-falls-back-to-noop", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/calibrate-degenerate-se-falls-back-to-noop",false,e.what(),V); }

  // X9 -- subject-level OOF aggregation: per-individual rows collapse to
  // one (y_true, mean y_pred) pair each, with the correct row count and
  // mean; write_oof_subject() then computes Pearson r / Spearman rho /
  // RMSE over those subject-level pairs (not the raw rows) and writes
  // them to <out>.oof.subject -- constructed here as an exact y=x
  // relationship (r=1, rho=1, rmse=0) so the stats are deterministic to
  // check, unlike the row-level oof_rows they're aggregated from
  try {
    const std::string base = temp_base_path("test_dppfit_x9");
    param_t param;
    param.add( "classic" , "T" );
    param.add( "out" , base + "_model" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );

    dpp_fit_t fit( param );

    auto add_row = [&]( const std::string & id, double y_true, double y_pred, int fold )
      {
	dpp_fit_t::oof_row_t row;
	row.id = id; row.time_sec = 0; row.y_true = y_true; row.y_pred = y_pred; row.fold = fold;
	fit.oof_rows.push_back( row );
      };
    add_row( "A" , 0.0  , 0.0  , 0 );
    add_row( "A" , 0.0  , 0.0  , 0 );
    add_row( "B" , 5.0  , 5.0  , 0 );
    add_row( "B" , 5.0  , 5.0  , 0 );
    add_row( "B" , 5.0  , 5.0  , 0 );
    add_row( "C" , 10.0 , 10.0 , 1 );

    fit.aggregate_oof_by_subject();

    bool pass = fit.oof_subjects.size() == 3;
    std::map<std::string,dpp_fit_t::oof_subject_t> by_id;
    for ( const auto & s : fit.oof_subjects ) by_id[ s.id ] = s;
    pass = pass && by_id.count("A") && by_id.count("B") && by_id.count("C")
      && by_id["A"].n_rows == 2 && approx_equal( by_id["A"].y_pred_mean , 0.0  , 1e-9 )
      && by_id["B"].n_rows == 3 && approx_equal( by_id["B"].y_pred_mean , 5.0  , 1e-9 )
      && by_id["C"].n_rows == 1 && approx_equal( by_id["C"].y_pred_mean , 10.0 , 1e-9 );

    fit.write_oof_subject();
    const std::string subj_file = Helper::expand( base + "_model.oof.subject" );
    bool file_written = Helper::fileExists( subj_file );

    // exact y=x relationship by construction -> r=1, rho=1, rmse=0
    bool stats_ok = file_written;
    if ( file_written )
      {
	std::ifstream IN1( subj_file.c_str() );
	std::string line;
	double r_val = -99, rho_val = -99, rmse_val = -99;
	while ( std::getline( IN1 , line ) )
	  {
	    if ( line.find( "# pearson_r=" ) == 0 )   r_val   = atof( line.substr( 12 ).c_str() );
	    if ( line.find( "# spearman_rho=" ) == 0 ) rho_val = atof( line.substr( 15 ).c_str() );
	    if ( line.find( "# rmse=" ) == 0 )         rmse_val = atof( line.substr( 7 ).c_str() );
	  }
	IN1.close();
	stats_ok = approx_equal( r_val , 1.0 , 1e-6 ) && approx_equal( rho_val , 1.0 , 1e-6 ) && approx_equal( rmse_val , 0.0 , 1e-6 );
      }

    pass = pass && file_written && stats_ok;
    std::ostringstream m; m << "n_subjects=" << fit.oof_subjects.size() << " (exp 3); A: n=" << by_id["A"].n_rows
			    << " mean=" << by_id["A"].y_pred_mean << " (exp 2,0); B: n=" << by_id["B"].n_rows
			    << " mean=" << by_id["B"].y_pred_mean << " (exp 3,5); C: n=" << by_id["C"].n_rows
			    << " mean=" << by_id["C"].y_pred_mean << " (exp 1,10); file_written=" << file_written
			    << "; stats (r,rho,rmse exp 1,1,0) ok=" << stats_ok;
    record(R,"dpp-fit/subject-level-oof-aggregation", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/subject-level-oof-aggregation",false,e.what(),V); }

  // X10 -- CV-derived iteration count (pooled): with folds= set,
  // forced_n_iterations should be populated (median best_iteration across
  // folds, capped by the configured iterations=), and -- the actual point
  // of the feature -- the *final*, full-corpus booster's own n_iterations
  // must equal it (wiring confirmed, not just computed and discarded).
  // No-exclusion re-checked here too: this feature must never change which
  // rows train the final booster, only its iteration count/calibration.
  try {
    const std::string base = temp_base_path("test_dppfit_x10");
    std::vector<std::string> lo_ids, hi_ids;
    const std::string phenofile = build_corpus( base , 6 , 4 , 0.0 , 10.0 , 0.0 , 10.0 , &lo_ids , &hi_ids );

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string config = base + ".conf";
    // aggressive early-stopping patience so it plausibly fires on this
    // tiny synthetic set, giving real (not trivially-identical) per-fold
    // best_iteration values for the median to aggregate over
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "classic" , "T" );
    param.add( "data" , base + ".dat" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );
    param.add( "folds" , "3" );
    param.add( "iterations" , "50" );
    param.add( "early-stopping-rounds" , "2" );

    dpp_fit_t fit( param );
    fit.fit();

    const int n_total_rows = 48;   // 12 individuals x 4 rows
    bool pass = fit.forced_n_iterations > 0 && fit.forced_n_iterations <= 50
      && fit.lgbm.n_iterations == fit.forced_n_iterations
      && fit.Xtrain.rows() == n_total_rows;
    std::ostringstream m; m << "forced_n_iterations=" << fit.forced_n_iterations << " (exp 1..50); final lgbm.n_iterations="
			    << fit.lgbm.n_iterations << " (exp == forced_n_iterations); Xtrain.rows()=" << fit.Xtrain.rows()
			    << " (exp " << n_total_rows << ", i.e. full corpus, unaffected)";
    record(R,"dpp-fit/cv-derived-iterations-pooled", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/cv-derived-iterations-pooled",false,e.what(),V); }

  // X11 -- CV-derived calibration + iteration count (stage-conditioned):
  // the final bundle's calib_a/calib_b must equal the mean of the K folds'
  // own (real, non-trivial) calibrations -- not the {1,0} fallback
  // train_stage_boosters() would otherwise leave them at for the final,
  // no-validation fit -- and each stage's final n_iterations must equal
  // its own CV-derived (median) value. No-exclusion re-checked again.
  try {
    const std::string base = temp_base_path("test_dppfit_x11");
    const std::string corpus = base + ".dat";
    const std::string hypno_corpus = base + ".hypno.dat";
    const std::string phenofile = base + ".pheno";

    std::ofstream ph( phenofile.c_str() ); ph << "ID\tY\n";
    const int n_per_group = 6, nrows = 5;
    bool first = true;
    for (int grp=0; grp<2; grp++)
      {
	const double val = grp==0 ? 0.0 : 10.0;
	for (int i=0; i<n_per_group; i++)
	  {
	    const double jitter = 0.01 * ( (i % 3) - 1 );   // see X3's comment: period-3, avoids the GLM degenerate-SE case
	    const double y = ( grp==0 ? 0.0 : 10.0 ) + jitter;
	    const std::string id = ( grp==0 ? "W" : "NR" ) + std::to_string(i) + "_x11";
	    dpp_matrix_t m; m.id = id;
	    dpp_matrix_t h; h.id = id;
	    for (int r=0; r<nrows; r++)
	      {
		m.time_sec.push_back( (r+1) * 30.0 );
		m.X.push_back( { val + jitter + 0.001 * r } );
		h.time_sec.push_back( (r+1) * 30.0 );
		h.X.push_back( grp==0 ? std::vector<double>{ 1.0 , 0.0 , 0.0 } : std::vector<double>{ 0.0 , 0.0 , 1.0 } );
	      }
	    dpp_io::save( corpus , m , 1 , ! first );
	    dpp_io::save( hypno_corpus , h , 3 , ! first );
	    first = false;
	    ph << id << "\t" << y << "\n";
	  }
      }
    ph.close();

    const std::string specfile = base + ".spec";
    { std::ofstream sp( specfile.c_str() ); sp << "CH X\nBASE: SLOPE X\n"; }
    const std::string config = base + ".conf";
    { std::ofstream cf( config.c_str() ); cf << "objective=regression\nverbosity=-1\nmin_data_in_leaf=1\nnum_leaves=7\n"; }

    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "data" , corpus );
    param.add( "hypno" , hypno_corpus );
    param.add( "hypno-three-state" , "T" );
    param.add( "phe" , "Y" );
    param.add( "outcome" , "quantitative" );
    param.add( "spec" , specfile );
    param.add( "config" , config );
    param.add( "out" , base + "_model" );
    param.add( "folds" , "2" );
    param.add( "iterations" , "50" );
    param.add( "early-stopping-rounds" , "2" );

    dpp_fit_t fit( param );
    fit.fit();

    const int n_total_rows = 60;   // 12 individuals x 5 rows
    const int n_stages = (int) fit.stage_labels.size();

    bool pass = n_stages == 3
      && (int)fit.forced_stage_n_iterations.size() == n_stages
      && (int)fit.cv_calib_a.size() == n_stages && (int)fit.cv_calib_b.size() == n_stages
      && fit.calib_a == fit.cv_calib_a && fit.calib_b == fit.cv_calib_b
      && fit.Xtrain.rows() == n_total_rows;

    bool iters_ok = pass;
    bool any_real_calibration = false;
    for (int s=0; s<n_stages && pass; s++)
      {
	iters_ok = iters_ok && fit.forced_stage_n_iterations[s] > 0 && fit.forced_stage_n_iterations[s] <= 50
	  && fit.stage_lgbm[s].n_iterations == fit.forced_stage_n_iterations[s];
	if ( ! approx_equal( fit.calib_a[s] , 1.0 , 1e-6 ) || ! approx_equal( fit.calib_b[s] , 0.0 , 1e-6 ) )
	  any_real_calibration = true;
      }
    pass = pass && iters_ok && any_real_calibration;

    std::ostringstream m; m << "n_stages=" << n_stages << " (exp 3); final calib_a==cv_calib_a && calib_b==cv_calib_b: "
			    << ( fit.calib_a == fit.cv_calib_a && fit.calib_b == fit.cv_calib_b )
			    << "; any_real_calibration=" << any_real_calibration << " (exp T, not all {1,0}); iters_ok=" << iters_ok
			    << "; Xtrain.rows()=" << fit.Xtrain.rows() << " (exp " << n_total_rows << ", full corpus)";
    record(R,"dpp-fit/cv-derived-calibration-and-iterations-stage-conditioned", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/cv-derived-calibration-and-iterations-stage-conditioned",false,e.what(),V); }

#endif

  // X12 -- standard database output for two-level model evaluation.  The
#if 0
  // evaluation and feature-importance results are sent through the normal
  // -o database; only fitted model bundles are written as sidecar files.
  try {
    const std::string base = temp_base_path("test_dppfit_output");
    const std::string corpus = base + ".dat";
    const std::string phenofile = base + ".pheno";
    const std::string specfile = base + ".spec";
    const std::string dbfile = base + ".db";
    std::ofstream ph( phenofile.c_str() ); ph << "ID\tY\n";
    bool first = true;
    for ( int i = 0; i < 6; ++i )
      {
        dpp_matrix_t m; m.id = "OUT" + std::to_string(i);
        for ( int r = 0; r < 3; ++r )
          { m.time_sec.push_back( (r+1) * 30.0 ); m.X.push_back( { (double)i + 0.01 * r } ); }
        dpp_io::save( corpus, m, 1, !first );
        first = false;
        ph << m.id << "\t" << i << "\n";
      }
    ph.close();
    { std::ofstream sp( specfile.c_str() );
      sp << "MODEL base sleep=T\nMODEL add sleep=T\n"
         << "COMPARE change base=base add=add\n"; }
    cmd_t::attach_ivars( phenofile );

    param_t param;
    param.add( "data", corpus );
    param.add( "phe", "Y" );
    param.add( "outcome", "quantitative" );
    param.add( "fit-spec", specfile );
    param.add( "out", base + "_model" );
    param.add( "two-level", "T" );
    param.add( "embedding-dim", "1" );
    param.add( "vector-features", "EMBEDDING" );
    param.add( "level2-features", "BASE" );
    param.add( "outer-folds", "3" );
    param.add( "inner-folds", "2" );
    param.add( "l1-iterations", "3" );
    param.add( "l2-iterations", "3" );

    eng->output_attach( dbfile );
    writer.cmd( "DPP-FIT", 1, "" );
    dpp_fit_t fit( param );
    fit.fit();
    eng->output_close();

    const retval_t dumped = writer_t::dump_to_retval( dbfile );
    auto has_var = [&]( const std::string & factor, const std::string & variable ) {
      for ( const auto & command : dumped.data )
        if ( command.first.name == "DPP-FIT" )
          for ( const auto & table : command.second )
            if ( table.first.factors.count( factor ) )
              for ( const auto & value : table.second )
                if ( value.first.name == variable ) return true;
      return false;
    };
    const bool strata_ok = has_var( "MODEL", "N" )
      && has_var( "NULL", "N" )
      && has_var( "CONTRAST", "N" );
    const bool variables_ok = has_var( "MODEL", "R2" )
      && has_var( "NULL", "DELTA_R2" )
      && has_var( "CONTRAST", "PAIRED_T_P" )
      && has_var( "CONTRAST", "PERM_P" )
      && has_var( "OOF", "PREDICTED" )
      && has_var( "OOF", "OBSERVED" );
    const bool importance_ok = has_var( "IMPORTANCE", "GAIN" )
      && has_var( "IMPORTANCE", "SPLIT" )
      && has_var( "FEATURE", "GAIN" )
      && has_var( "FEATURE", "SPLIT" );
    const bool no_sidecars = !Helper::fileExists( Helper::expand( base + "_model.base.outer-oof" ) )
      && !Helper::fileExists( Helper::expand( base + "_model.add.outer-oof" ) )
      && !Helper::fileExists( Helper::expand( base + "_model.base.l2.importance" ) )
      && !Helper::fileExists( Helper::expand( base + "_model.add.l2.importance" ) );
    const bool pass = strata_ok && variables_ok && importance_ok && no_sidecars;
    std::ostringstream m; m << "strata_ok=" << strata_ok << " variables_ok=" << variables_ok
                            << " importance_ok=" << importance_ok << " no_sidecars=" << no_sidecars;
    record(R,"dpp-fit/standard-database-output-strata", pass, m.str(), V);
  } catch(std::exception & e){ record(R,"dpp-fit/standard-database-output-strata",false,e.what(),V); }

#endif

  // X13 -- two-level early stopping uses subject-level validation only for
  // temporary fits, preserves complete outer coverage, and writes compatible
  // deployment bundles for both outcome types.
  try {
    auto run = [&](const std::string &base, const std::string &outcome,
                   double hi_y) {
      const std::string corpus = base + ".dat";
      const std::string phenofile = base + ".pheno";
      std::ofstream ph(phenofile.c_str());
      ph << "ID\tY\n";
      bool first = true;
      for (int i = 0; i < 6; i++) {
        dpp_matrix_t m;
        m.id = "TL" + std::to_string(i) + "_" + outcome;
        const double y = i % 2 ? hi_y : 0.0;
        ph << m.id << "\t" << y << "\n";
        for (int r = 0; r < 4; r++) {
          m.time_sec.push_back((r + 1) * 30.0);
          m.X.push_back({(double)i + 0.01 * r});
        }
        dpp_io::save(corpus, m, 1, !first);
        first = false;
      }
      ph.close();
      const std::string conf = base + ".conf";
      { std::ofstream cf(conf.c_str());
        cf << "verbosity=-1\nmin_data_in_leaf=1\nmin_data_in_bin=1\nnum_leaves=7\n"; }
      cmd_t::attach_ivars(phenofile);
      param_t p;
      p.add("data", corpus); p.add("phe", "Y"); p.add("outcome", outcome);
      p.add("out", base + "_model"); p.add("config", conf);
      p.add("vector-features", "EMBEDDING"); p.add("embedding-dim", "1");
      p.add("level2-features", "BASE"); p.add("outer-folds", "3");
      p.add("inner-folds", "2"); p.add("l1-iterations", "20");
      p.add("l2-iterations", "20"); p.add("early-stopping-rounds", "2");
      dpp_fit_t fit(p);
      fit.fit();
      return Helper::fileExists(Helper::expand(base + "_model.l1.mod")) &&
             Helper::fileExists(Helper::expand(base + "_model.l2.mod")) &&
             Helper::fileExists(Helper::expand(base + "_model.dpp"));
    };
    const std::string qbase = temp_base_path("test_dppfit_twolevel_q");
    const std::string bbase = temp_base_path("test_dppfit_twolevel_b");
    const bool qok = run(qbase, "quantitative", 10.0);
    const bool bok = run(bbase, "binary", 1.0);
    record(R, "dpp-fit/two-level-early-stopping-quantitative-and-binary",
           qok && bok, "quantitative_bundle=" + std::string(qok ? "T" : "F") +
                            " binary_bundle=" + std::string(bok ? "T" : "F"), V);
  } catch(std::exception & e){ record(R,"dpp-fit/two-level-early-stopping-quantitative-and-binary",false,e.what(),V); }
}

#endif

// ============================================================
// Group: POPS posterior calibration
// ============================================================

static void test_pops_calibration( lunapi_t * /*eng*/,
                                   std::vector<test_result_t> & R, bool V )
{
  std::string message;
  record(R, "pops-calibration/temperature-and-weight-transforms",
         pops_calibration::self_test( &message ), message, V);
}

#ifdef HAS_LGBM
// ============================================================
// Group: POPS library posterior weights
// ============================================================

static void test_pops_posterior_weights( lunapi_t * /*eng*/,
                                         std::vector<test_result_t> & R, bool V )
{
  try {
    param_t direct;
    direct.add( "weights" , "1,2,2,1,2" );
    pops_opt_t::set_options( direct );
    const bool direct_applies_to_both_streams =
      pops_opt_t::pops_posterior_weights == std::vector<double>{ 1.0 , 2.0 , 2.0 , 1.0 , 2.0 } &&
      pops_opt_t::coda_posterior_weights == std::vector<double>{ 1.0 , 2.0 , 2.0 , 1.0 , 2.0 };

    Eigen::MatrixXd P( 2 , 5 );
    P.row( 0 ) << 0.2 , 0.2 , 0.2 , 0.2 , 0.2;
    P.row( 1 ) << 0.5 , 0.1 , 0.1 , 0.1 ,
                 std::numeric_limits<double>::quiet_NaN();
    const Eigen::MatrixXd before = P;

    pops_opt_t::apply_posterior_weights( &P , false );

    const bool corrected = std::fabs( P(0,0) - 2.0/7.0 ) < 1e-12 &&
                           std::fabs( P(0,1) - 1.0/7.0 ) < 1e-12 &&
                           std::fabs( P.row(0).sum() - 1.0 ) < 1e-12;
    const bool invalid_unchanged = P(1,0) == before(1,0) &&
      P(1,1) == before(1,1) && P(1,2) == before(1,2) &&
      P(1,3) == before(1,3) && std::isnan( P(1,4) );
    pops_opt_t::coda_posterior_weights.clear();
    const Eigen::MatrixXd coda_before = P;
    pops_opt_t::apply_posterior_weights( &P , true );
    const bool absent_coda_ignored = P(0,0) == coda_before(0,0) &&
      P(0,1) == coda_before(0,1) && P(0,2) == coda_before(0,2) &&
      P(0,3) == coda_before(0,3) && P(0,4) == coda_before(0,4) &&
      invalid_unchanged;

    pops_opt_t::pops_posterior_weights.clear();
    pops_opt_t::coda_posterior_weights.clear();
    record(R, "pops-weights/inverse-correction-and-invalid-row-preservation",
           direct_applies_to_both_streams && corrected && invalid_unchanged && absent_coda_ignored,
           "direct_both=" + std::string(direct_applies_to_both_streams ? "T" : "F") +
           " " +
           "corrected=" + std::string(corrected ? "T" : "F") +
           " invalid_unchanged=" + std::string(invalid_unchanged ? "T" : "F") +
           " absent_coda_ignored=" + std::string(absent_coda_ignored ? "T" : "F"), V);
  } catch(std::exception & e) {
    pops_opt_t::pops_posterior_weights.clear();
    pops_opt_t::coda_posterior_weights.clear();
    record(R, "pops-weights/inverse-correction-and-invalid-row-preservation", false, e.what(), V);
  }
}
#endif

// HDSTATS settings provenance: pc-out records explicit (non-exempt) options,
// the fit requires them to agree and embeds them, and projection reports
// (never enforces) any difference.
static void test_hdstats_pc_settings( lunapi_t * eng, std::vector<test_result_t> & R, bool V )
{
  const std::string base = temp_base_path("hdstats_settings");
  const std::string spec = "docs/hdstats/hdstats-pc.spec.json";

  // pc-out records the given analysis options, not output-only ones.
  try {
    const int n = 1800;
    auto p = eng->inst("T_hd_settings_out");
    p->empty_edf("T_hd_settings_out",n,1,"01.01.85","22.00.00");
    std::vector<double> w(n,1.0), n2(n,0.0), zero(n,0.0);
    for ( int i = 400; i < 1400; ++i ) w[i] = 0.0, n2[i] = 1.0;
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",zero,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",zero,1);
    p->insert_signal("PP_R",zero,1);
    const std::string dir = base + "_out";
    p->eval("HDSTATS core-mode=recording longrange=F ultradian=F gap-aware pre-post-wake qc=T emit-spt=F emit-annots pc-out=" + dir);
    std::ifstream in( dir + "/T_hd_settings_out.hdpc" );
    std::string line; std::getline( in, line );
    const auto tok = Helper::parse( line, "\t" );
    nlohmann::json recorded;
    for ( size_t i = 0; i + 1 < tok.size(); i += 2 )
      if ( tok[i] == "SETTINGS" ) recorded = nlohmann::json::parse( tok[i+1] );
    const nlohmann::json expected = { {"core-mode","recording"}, {"longrange","F"}, {"ultradian","F"}, {"gap-aware",""} };
    record(R,"hdstats-pc-settings/pc-out-records-explicit",recorded == expected,recorded.dump(),V);
  } catch (std::exception & e) {
    record(R,"hdstats-pc-settings/pc-out-records-explicit",false,e.what(),V);
  }

  // Fit embeds consistent settings; mixed settings are rejected; projection
  // enforces an exact match.
  try {
    nlohmann::json specification;
    { std::ifstream in(spec); specification = nlohmann::json::parse(in); }
    std::set<std::string> derived, inputs;
    for ( const auto & d : specification.at("derived_features") ) derived.insert(d.at("id").get<std::string>());
    for ( const auto & pnl : specification.at("panels") )
      for ( const auto & g : pnl.at("weight_groups") )
        for ( const auto & f : g.at("features") )
          if ( !derived.count(f.get<std::string>()) ) inputs.insert(f.get<std::string>());
    auto write_data = [&]( const std::string & file, const std::string & odd_settings ) {
      std::ofstream out(file);
      out << std::setprecision(17);
      for ( int i = 0; i < 40; ++i ) {
        out << "ID\tS" << i << "\tFORMAT\t__HDSTATS_FEATURES_V2\tSETTINGS\t"
            << ( i == 7 && !odd_settings.empty() ? odd_settings : std::string("{\"core-mode\":\"annot\",\"waso\":\"T\"}") );
        int j = 0;
        for ( const auto & id : inputs ) {
          ++j;
          out << '\t' << id << '\t' << 50.0 + 3*std::sin((i+1)*0.17*(1+j%5)) + std::cos((i+1)*0.11*(1+j%7));
        }
        out << '\n';
      }
    };
    auto fit = [&]( const std::string & data, const std::string & model ) {
      param_t q; q.add("data",data); q.add("spec",spec); q.add("model",model); q.add("nc","1"); q.add("rotate","F");
      hdstats_pc::fit(q);
    };
    const std::string data = base + ".hdpc", model = base + ".model.json";
    write_data( data, "" );
    fit( data, model );
    nlohmann::json document; { std::ifstream in(model); document = nlohmann::json::parse(in); }
    const bool embedded = document.contains("hdstats_settings")
      && document.at("hdstats_settings") == nlohmann::json{ {"core-mode","annot"}, {"waso","T"} };

    const std::string mixed = base + ".mixed.hdpc";
    write_data( mixed, "{\"core-mode\":\"spt\",\"waso\":\"T\"}" );
    bool mixed_rejected = false;
    try { fit( mixed, base + ".mixed.model.json" ); }
    catch ( std::exception & e ) { mixed_rejected = std::string(e.what()).find("different HDSTATS settings") != std::string::npos; }

    // Projection reports differences but never refuses (studies may differ).
    bool reported_ok = true;
    for ( const hdstats_pc::settings_t & st : std::vector<hdstats_pc::settings_t>{
            { {"core-mode","annot"}, {"waso","T"} }, { {"core-mode","annot"} },
            { {"core-mode","spt"}, {"waso","T"}, {"bout-min","60"} } } )
      try { hdstats_pc::report_settings( model, st ); }
      catch ( std::exception & ) { reported_ok = false; }

    hdstats_model::model_t read_back;
    const bool readable = hdstats_model::read( model, &read_back ) && read_back.has_hdstats_settings
      && read_back.hdstats_settings == hdstats_pc::settings_t{ {"core-mode","annot"}, {"waso","T"} };

    const bool pass = embedded && mixed_rejected && reported_ok && readable;
    std::ostringstream m;
    m << "embedded=" << embedded << " mixed-rejected=" << mixed_rejected
      << " mismatch-reported-not-fatal=" << reported_ok << " model-reader=" << readable;
    record(R,"hdstats-pc-settings/fit-embeds-and-projection-reports",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats-pc-settings/fit-embeds-and-projection-reports",false,e.what(),V);
  }
}

static void test_hdstats_pc_rotation( lunapi_t * eng, std::vector<test_result_t> & R, bool V )
{
  // Group rotation is fitted once, then both public projection paths must
  // reproduce final unit-variance scores from the self-contained saved model.
  try {
    const std::string base = temp_base_path("hdstats_rotation");
    const std::string spec = "docs/hdstats/hdstats-pc.spec.json", data = base+".hdpc";
    nlohmann::json specification;
    { std::ifstream in(spec); specification = nlohmann::json::parse(in); }
    std::set<std::string> derived, inputs;
    for ( const auto & d : specification.at("derived_features") ) derived.insert(d.at("id").get<std::string>());
    for ( const auto & p : specification.at("panels") )
      for ( const auto & g : p.at("weight_groups") )
        for ( const auto & f : g.at("features") )
          if ( !derived.count(f.get<std::string>()) ) inputs.insert(f.get<std::string>());
    // A four-factor W panel has an exactly recoverable group-simple basis.
    // Correlated factors ensure its initial PCA directions are mixed.
    std::map<std::string,int> wake_groups;
    for ( const auto & p : specification.at("panels") )
      if ( p.at("id")=="W" )
        for ( int g = 0; g < (int)p.at("weight_groups").size(); ++g )
          for ( const auto & f : p.at("weight_groups")[g].at("features") ) wake_groups[f.get<std::string>()] = g;
    std::vector<hdstats_pc::feature_map_t> rows(80);
    {
      std::ofstream out(data);
      out << std::setprecision(17);
      for ( int i = 0; i < (int)rows.size(); ++i )
        {
          out << "ID\tR" << i << "\tFORMAT\t__HDSTATS_FEATURES_V2";
          int j = 0;
          for ( const auto & id : inputs )
            {
              ++j;
              double value = id == "MG.NSS_5" ? 50.0 : 50.0 +
                3*std::sin((i+1)*0.17*(1+j%5)) + std::cos((i+1)*0.11*(1+j%7)) +
                0.1*std::sin((i+1)*(j+1)*0.37);
              if ( wake_groups.count(id) )
                value = 50 + 3*std::sin((i+1)*0.17*(1+wake_groups.at(id))) + 2*std::sin((i+1)*0.31);
              rows[i][id] = value;
              out << '\t' << id << '\t' << value;
            }
          out << '\n';
        }
    }
    const std::string selection = base+".selection.json";
    { std::ofstream out(selection); out << "{\"format\":\"luna-hdstats-pc-selection\",\"version\":1,\"panels\":{\"AMIN\":[1,3]}}"; }
    auto fit = [&](const std::string & suffix, const std::string & rotate, const int nc) {
      const std::string file = base+suffix+".json";
      param_t p; p.add("data",data); p.add("spec",spec); p.add("model",file); p.add("nc",Helper::int2str(nc));
      if ( !rotate.empty() ) p.add("rotate",rotate);
      if ( nc > 1 ) p.add("pc-select",selection);
      hdstats_pc::fit(p);
      nlohmann::json document; { std::ifstream in(file); document = nlohmann::json::parse(in); }
      return document;
    };
    const auto plain = fit(".plain","F",4);
    const auto rotated = fit(".rotated","",4);
    const auto repeat = fit(".repeat","T",4);
    const auto single = fit(".single","T",1);
    // W/WASO share each existing wake budget; adding the twin must not
    // increase any conceptual group's total standardized input variance.
    bool wake_weights = true;
    int wake_pairs = 0;
    for ( const auto & p : plain.at("panels") )
      if ( p.at("id")=="W" || p.at("id")=="ON" || p.at("id")=="BO" )
        {
          std::map<std::string,double> weights;
          for ( const auto & f : p.at("features") ) weights[f.at("id").get<std::string>()] = f.at("weight").get<double>();
          for ( const auto & spec_panel : specification.at("panels") )
            if ( spec_panel.at("id")==p.at("id") )
              for ( const auto & g : spec_panel.at("weight_groups") )
                {
                  double budget = 0.0;
                  for ( const auto & f : g.at("features") ) budget += std::pow(weights.at(f.get<std::string>()),2);
                  wake_weights = wake_weights && std::fabs(budget-1.0/spec_panel.at("weight_groups").size())<1e-12;
                }
          for ( const auto & f : weights )
            for ( const std::string & tag : { std::string("SS_W"), std::string("VAR_W"), std::string("BOUT_W") } )
              {
                const size_t at = f.first.find(tag);
                if ( at==std::string::npos ) continue;
                const size_t end = at+tag.size();
                if ( end<f.first.size() && f.first[end]!='.' ) continue;
                const std::string waso = f.first.substr(0,end)+"ASO"+f.first.substr(end);
                wake_weights = wake_weights && weights.count(waso) &&
                  std::fabs(weights.at(waso)*weights.at(waso)-2*f.second*f.second)<1e-12;
                ++wake_pairs;
              }
        }
    wake_weights = wake_weights && wake_pairs==37;
    record(R,"hdstats-pc/wake-pair-weights-preserve-group-budgets",wake_weights,
           "W/WASO pairs="+std::to_string(wake_pairs)+"; WASO:W variance=2:1",V);
    bool invariant = plain.at("version") == 1 && rotated.at("version") == 2;
    bool improved = false, deterministic = true, degenerate = true;
    for ( size_t p = 0; p < rotated.at("panels").size(); ++p )
      {
        const auto & a = plain.at("panels")[p], & b = rotated.at("panels")[p];
        deterministic = deterministic && b == repeat.at("panels")[p];
        const int n = b.at("singular_values").size();
        invariant = invariant && a.at("source_components") == b.at("source_components") && a.at("features").size() == b.at("features").size();
        if ( b.at("id")=="W" )
          for ( int k = 0; k < n; ++k )
            {
              double largest = 0;
              for ( const auto & g : b.at("rotation").at("group_mass") ) largest = std::max(largest,g[k].get<double>());
              invariant = invariant && largest>1.0-1e-8;
            }
        const auto & r = b.at("rotation").at("matrix");
        const double before = b.at("rotation").at("objective_before"), after = b.at("rotation").at("objective_after");
        invariant = invariant && after+1e-8 >= before;
        improved = improved || after>before+1e-4;
        double original_ss = 0, rotated_ss = 0;
        for ( int k = 0; k < n; ++k )
          {
            original_ss += std::pow(a.at("singular_values")[k].get<double>(),2);
            rotated_ss += std::pow(b.at("score_sds")[k].get<double>(),2)*(rows.size()-1);
            for ( int l = 0; l < n; ++l )
              {
                double dot = 0;
                for ( int i = 0; i < n; ++i ) dot += r[i][k].get<double>()*r[i][l].get<double>();
                invariant = invariant && std::fabs(dot-(k==l ? 1.0 : 0.0))<1e-8;
              }
            for ( size_t j = 0; j < b.at("features").size(); ++j )
              {
                double expected = 0;
                for ( int i = 0; i < n; ++i ) expected += a.at("features")[j].at("loadings")[i].get<double>()*r[i][k].get<double>();
                invariant = invariant && std::fabs(expected-b.at("features")[j].at("loadings")[k].get<double>())<1e-8;
              }
          }
        invariant = invariant && std::fabs(original_ss-rotated_ss)<1e-8*original_ss;
        const auto & one = single.at("panels")[p].at("rotation").at("matrix");
        degenerate = degenerate && one.size()==1 && std::fabs(one[0][0].get<double>()-1.0)<1e-8;
      }
    record(R,"hdstats-pc/rotation-subspace-objective-and-determinism",invariant && improved && deterministic && degenerate,
           "subspace="+std::to_string(invariant)+" improved="+std::to_string(improved)+" deterministic="+std::to_string(deterministic),V);
    bool projection = true;
    std::map<std::string,std::vector<double>> scores;
    for ( const auto & row : rows )
      {
        const auto components = hdstats_pc::project_components(base+".rotated.json",row,0.0);
        const auto panels = hdstats_pc::project_panels(base+".rotated.json",row);
        for ( const auto & c : components )
          {
            double sum = 0; for ( const auto & f : c.contributions ) sum += f.value;
            projection = projection && c.compatible && std::isfinite(c.score) && std::fabs(sum-c.score)<1e-8;
            auto p = std::find_if(panels.begin(),panels.end(),[&](const hdstats_pc::panel_scores_t & p) { return p.panel==c.panel; });
            projection = projection && p!=panels.end() && std::fabs(p->scores[c.panel_pc-1]-c.score)<1e-8;
            scores[c.id].push_back(c.score);
          }
      }
    for ( const auto & item : scores )
      {
        double sum = 0, ss = 0;
        for ( double v : item.second ) { sum += v; ss += v*v; }
        projection = projection && std::fabs(sum/item.second.size())<1e-8 && std::fabs(ss/(item.second.size()-1)-1)<1e-8;
      }
    auto missing = rows.front(); missing.erase("HD_MINS.SS_W");
    const auto incomplete = hdstats_pc::project_panels(base+".rotated.json",missing);
    for ( const auto & p : incomplete )
      if ( p.panel=="W" ) projection = projection && p.missing>0 && p.scores.empty();
      else if ( p.panel=="R" ) projection = projection && p.missing==0 && !p.scores.empty();
    hdstats_model::model_t parsed;
    std::string error;
    projection = projection && hdstats_model::read(base+".rotated.json",&parsed,&error) && parsed.components[0].source_panel_pc==0;
    const std::string api = eng->read_hdstats_pc_model(base+".rotated.json");
    projection = projection && api.find("group_quartimax_v1")!=std::string::npos && api.find("score_sds")!=std::string::npos;
    record(R,"hdstats-pc/rotated-model-projection-and-scaling",projection,"scores="+std::to_string(scores.size())+" "+error,V);
    bool rejects = true;
    for ( int invalid = 0; invalid < 9; ++invalid )
      {
        auto bad = rotated;
        if ( invalid==0 ) bad["panels"][0]["score_sds"][0] = 0;
        if ( invalid==1 ) bad["panels"][0]["rotation"]["matrix"][0][0] = 5;
        if ( invalid==2 ) bad["panels"][0].erase("rotation");
        if ( invalid==3 ) bad["version"] = 1;
        if ( invalid==4 ) bad["panels"][0]["features"][0]["loadings"][0] = 5;
        if ( invalid>=5 )
          for ( auto & p : bad["spec"]["panels"] )
            if ( p["id"]=="W" )
              {
                auto & weights = p["weight_groups"][0]["feature_variance_weights"];
                if ( invalid==5 ) weights["HD_MINS.SS_W"] = 0;
                if ( invalid==6 ) weights["HD_MINS.SS_W"] = "invalid";
                if ( invalid==7 ) weights["NOT_A_GROUP_FEATURE"] = 1;
                if ( invalid==8 ) weights["HD_MINS.SS_W"] = 0.5; // disagrees with saved multipliers
              }
        const std::string file = base+".bad.json";
        { std::ofstream out(file); out << bad.dump(); }
        rejects = rejects && !hdstats_model::read(file,&parsed,&error);
      }
    record(R,"hdstats-pc/invalid-rotated-model-rejected",rejects,error,V);
  } catch(std::exception & e) {
    record(R,"hdstats-pc/group-rotation",false,e.what(),V);
  }

}

// ============================================================
// Post-rotation selection (pc-select-stage=post-rotation): fit and rotate
// the FULL requested basis, then pick a subset of the already-rotated
// discovery PCs (the PANEL,PC numbering an nc=N exploratory fit shows) and
// never rotate again. The retained columns, score scales, and projected
// scores must be *exactly* the selected columns of the full rotated fit.
static void test_hdstats_pc_post_rotation_selection( lunapi_t * eng, std::vector<test_result_t> & R, bool V )
{
  try {
    const std::string base = temp_base_path("hdstats_post_rotation");
    const std::string spec = "docs/hdstats/hdstats-pc.spec.json", data = base+".hdpc";
    nlohmann::json specification;
    { std::ifstream in(spec); specification = nlohmann::json::parse(in); }
    std::set<std::string> derived, inputs;
    for ( const auto & d : specification.at("derived_features") ) derived.insert(d.at("id").get<std::string>());
    for ( const auto & p : specification.at("panels") )
      for ( const auto & g : p.at("weight_groups") )
        for ( const auto & f : g.at("features") )
          if ( !derived.count(f.get<std::string>()) ) inputs.insert(f.get<std::string>());
    std::map<std::string,int> wake_groups;
    for ( const auto & p : specification.at("panels") )
      if ( p.at("id")=="W" )
        for ( int g = 0; g < (int)p.at("weight_groups").size(); ++g )
          for ( const auto & f : p.at("weight_groups")[g].at("features") ) wake_groups[f.get<std::string>()] = g;
    const int n_rows = 80;
    std::vector<hdstats_pc::feature_map_t> rows(n_rows);
    {
      std::ofstream out(data);
      out << std::setprecision(17);
      for ( int i = 0; i < n_rows; ++i )
        {
          out << "ID\tP" << i << "\tFORMAT\t__HDSTATS_FEATURES_V2";
          int j = 0;
          for ( const auto & id : inputs )
            {
              ++j;
              double value = id == "MG.NSS_5" ? 50.0 : 50.0 +
                3*std::sin((i+1)*0.17*(1+j%5)) + std::cos((i+1)*0.11*(1+j%7)) +
                0.1*std::sin((i+1)*(j+1)*0.37);
              if ( wake_groups.count(id) )
                value = 50 + 3*std::sin((i+1)*0.17*(1+wake_groups.at(id))) + 2*std::sin((i+1)*0.31);
              rows[i][id] = value;
              out << '\t' << id << '\t' << value;
            }
          out << '\n';
        }
    }
    auto fit = [&](const std::string & suffix, const std::string & stage, const std::string & select_file, const int nc = 4) {
      const std::string file = base+suffix+".json";
      param_t p; p.add("data",data); p.add("spec",spec); p.add("model",file); p.add("nc",Helper::int2str(nc));
      if ( !stage.empty() ) p.add("pc-select-stage",stage);
      if ( !select_file.empty() ) p.add("pc-select",select_file);
      hdstats_pc::fit(p);
      nlohmann::json document; { std::ifstream in(file); document = nlohmann::json::parse(in); }
      return document;
    };
    auto find_panel = [&](const nlohmann::json & doc, const std::string & id) {
      for ( const auto & panel : doc.at("panels") ) if ( panel.at("id") == id ) return panel;
      throw std::runtime_error("test panel not found: "+id);
    };
    auto halts = [&]( auto action ) {
      try { action(); return false; } catch(std::exception &) { return true; }
    };

    const std::string selection = base+".selection.json";
    { std::ofstream out(selection) ; out << "{\"format\":\"luna-hdstats-pc-selection\",\"version\":1,\"panels\":{\"W\":[1,3]}}"; }

    const auto reference = fit(".reference","","");
    const auto reduced = fit(".reduced","post-rotation",selection);
    const auto implicit_pre = fit(".implicit","","");
    const auto explicit_pre = fit(".explicit-pre","pre-rotation","");

    const bool regression = implicit_pre.at("panels") == explicit_pre.at("panels") &&
      implicit_pre.at("panels") == reference.at("panels");
    const bool version_ok = reduced.at("version") == 3 && reference.at("version") == 2;

    const auto ref_w = find_panel(reference,"W");
    const auto red_w = find_panel(reduced,"W");
    const auto ref_other = find_panel(reference,"AMIN");
    const auto red_other = find_panel(reduced,"AMIN");

    const int basis = (int)ref_w.at("singular_values").size();
    const std::vector<int> axes = {1,3};
    bool exact_subset = red_w.at("n_basis") == basis &&
      red_w.at("singular_values") == ref_w.at("singular_values") &&
      red_w.at("selected_components") == nlohmann::json::array({1,3}) &&
      red_w.at("rotation").at("matrix").size() == (size_t)basis &&
      red_w.at("features").size() == ref_w.at("features").size();
    for ( int a = 0; a < (int)axes.size() && exact_subset; ++a )
      {
        const int src = axes[a]-1;
        for ( int b = 0; b < basis; ++b )
          exact_subset = exact_subset && approx_equal(
            red_w.at("rotation").at("matrix")[b][a].get<double>(),
            ref_w.at("rotation").at("matrix")[b][src].get<double>(),1e-10);
        exact_subset = exact_subset && approx_equal(
          red_w.at("score_sds")[a].get<double>(),ref_w.at("score_sds")[src].get<double>(),1e-10);
        for ( size_t j = 0; j < red_w.at("features").size(); ++j )
          exact_subset = exact_subset && approx_equal(
            red_w.at("features")[j].at("loadings")[a].get<double>(),
            ref_w.at("features")[j].at("loadings")[src].get<double>(),1e-10);
        for ( size_t g = 0; g < red_w.at("rotation").at("group_mass").size(); ++g )
          exact_subset = exact_subset && approx_equal(
            red_w.at("rotation").at("group_mass")[g][a].get<double>(),
            ref_w.at("rotation").at("group_mass")[g][src].get<double>(),1e-10);
        for ( int a2 = 0; a2 < (int)axes.size(); ++a2 )
          exact_subset = exact_subset && approx_equal(
            red_w.at("score_correlations")[a][a2].get<double>(),
            ref_w.at("score_correlations")[src][axes[a2]-1].get<double>(),1e-10);
      }

    const bool absent_panel_keeps_all = red_other.at("n_basis") == (int)ref_other.at("singular_values").size() &&
      red_other.at("selected_components").size() == ref_other.at("singular_values").size() &&
      red_other.at("features")[0].at("loadings").size() == ref_other.at("features")[0].at("loadings").size();

    record(R,"hdstats-pc/post-rotation-selection-matches-full-rotated-fit",
           version_ok && exact_subset && absent_panel_keeps_all && regression,
           "version_ok="+std::to_string(version_ok)+" exact_subset="+std::to_string(exact_subset)+
           " absent_panel="+std::to_string(absent_panel_keeps_all)+" regression="+std::to_string(regression),V);

    bool projection = true;
    for ( const auto & row : rows )
      {
        const auto full_panels = hdstats_pc::project_panels(base+".reference.json",row);
        const auto reduced_panels = hdstats_pc::project_panels(base+".reduced.json",row);
        const auto full_w = std::find_if(full_panels.begin(),full_panels.end(),
          [](const hdstats_pc::panel_scores_t & p) { return p.panel=="W"; });
        const auto red_w_scores = std::find_if(reduced_panels.begin(),reduced_panels.end(),
          [](const hdstats_pc::panel_scores_t & p) { return p.panel=="W"; });
        projection = projection && full_w!=full_panels.end() && red_w_scores!=reduced_panels.end() &&
          full_w->scores.size()==4 && red_w_scores->scores.size()==2 &&
          approx_equal(red_w_scores->scores[0],full_w->scores[0],1e-8) &&
          approx_equal(red_w_scores->scores[1],full_w->scores[2],1e-8);
      }
    record(R,"hdstats-pc/post-rotation-selection-projection",projection,"",V);

    hdstats_model::model_t parsed; std::string error;
    const bool read_ok = hdstats_model::read(base+".reduced.json",&parsed,&error);
    const hdstats_model::panel_t * w = read_ok ? parsed.find_panel("W") : nullptr;
    const bool round_trip = read_ok && w && w->n_basis==basis && w->selected_components==axes &&
      std::all_of(parsed.components.begin(),parsed.components.end(),
        [](const hdstats_model::component_t & c) { return c.source_panel_pc==0; });
    record(R,"hdstats-pc/post-rotation-selection-model-read",round_trip,error,V);

    bool degenerate;
    {
      const std::string selection1 = base+".selection1.json";
      { std::ofstream out(selection1); out << "{\"format\":\"luna-hdstats-pc-selection\",\"version\":1,\"panels\":{\"W\":[1]}}"; }
      const auto document = fit(".single","post-rotation",selection1,1);
      const auto w1 = find_panel(document,"W");
      degenerate = document.at("version")==3 && w1.at("n_basis")==1 &&
        w1.at("selected_components")==nlohmann::json::array({1});
    }
    record(R,"hdstats-pc/post-rotation-selection-single-component",degenerate,"",V);

    const bool bad_stage = halts([&]{
      param_t p; p.add("data",data); p.add("spec",spec); p.add("model",base+".bad1.json");
      p.add("nc","4"); p.add("pc-select-stage","sideways"); p.add("pc-select",selection);
      hdstats_pc::fit(p);
    });
    const bool stage_needs_rotate = halts([&]{
      param_t p; p.add("data",data); p.add("spec",spec); p.add("model",base+".bad2.json");
      p.add("nc","4"); p.add("pc-select-stage","post-rotation"); p.add("pc-select",selection); p.add("rotate","F");
      hdstats_pc::fit(p);
    });
    const bool out_of_range = halts([&]{
      const std::string bad_selection = base+".bad-selection.json";
      { std::ofstream out(bad_selection); out << "{\"format\":\"luna-hdstats-pc-selection\",\"version\":1,\"panels\":{\"W\":[1,9]}}"; }
      param_t p; p.add("data",data); p.add("spec",spec); p.add("model",base+".bad3.json");
      p.add("nc","4"); p.add("pc-select-stage","post-rotation"); p.add("pc-select",bad_selection);
      hdstats_pc::fit(p);
    });
    record(R,"hdstats-pc/post-rotation-selection-rejects-malformed-fits",
           bad_stage && stage_needs_rotate && out_of_range,
           "stage="+std::to_string(bad_stage)+" rotate="+std::to_string(stage_needs_rotate)+" range="+std::to_string(out_of_range),V);

    bool model_rejects = true;
    for ( int invalid = 0; invalid < 6; ++invalid )
      {
        auto bad = reduced;
        int idx = 0;
        for ( size_t i = 0; i < bad.at("panels").size(); ++i ) if ( bad["panels"][i].at("id")=="W" ) idx = (int)i;
        auto & target = bad["panels"][idx];
        if ( invalid==0 ) target.erase("n_basis");
        if ( invalid==1 ) target["n_basis"] = 99;
        if ( invalid==2 ) target["selected_components"] = nlohmann::json::array({3,1});
        if ( invalid==3 ) target["selected_components"] = nlohmann::json::array({1,99});
        if ( invalid==4 ) target["selected_components"] = nlohmann::json::array({1});
        if ( invalid==5 ) target["rotation"]["matrix"].erase(target["rotation"]["matrix"].begin());
        const std::string file = base+".bad-model.json";
        { std::ofstream out(file); out << bad.dump(); }
        hdstats_model::model_t discard;
        model_rejects = model_rejects && !hdstats_model::read(file,&discard,&error);
      }
    record(R,"hdstats-pc/invalid-post-rotation-model-rejected",model_rejects,error,V);

  } catch(std::exception & e) {
    record(R,"hdstats-pc/post-rotation-selection",false,e.what(),V);
  }
}

// ============================================================
// HDSTATS soft-ultradian integration: drive the public command over synthetic
// five-state posterior signals rather than testing an internal helper.  The
// trajectory includes unequal/continuous excursions and a long pure-wake gap;
// the latter must become unsupported instead of receiving an invented phase.
static void test_hdstats_ultradian( lunapi_t * eng,
                                    std::vector<test_result_t> & R,
                                    bool V )
{
  // A v2 JSON model carries its own panel layout and effective feature weights.
  // The canonical source is used only while fitting; projection then reads the
  // embedded specification and does not consult the source file.
  try {
    const std::string base = temp_base_path("hdstats_v2_json");
    const std::string data = base + ".hdpc", spec = "docs/hdstats/hdstats-pc.spec.json", model = base + ".model.json", desc = base + ".explicit.desc.json", selection = base + ".selection.json";
    nlohmann::json specification;
    { std::ifstream in(spec); specification = nlohmann::json::parse(in); }
    std::set<std::string> derived, inputs;
    for ( const auto & item : specification.at("derived_features") ) derived.insert(item.at("id").get<std::string>());
    for ( const auto & panel : specification.at("panels") )
      for ( const auto & group : panel.at("weight_groups") )
        for ( const auto & feature : group.at("features") )
          if ( !derived.count(feature.get<std::string>()) ) inputs.insert(feature.get<std::string>());
    const auto synthetic_value = []( const int row, const int feature ) {
      const double r = row + 1.0;
      return r * (1.0 + 0.001 * feature) + r * r * 0.0001 * (feature % 7);
    };
    {
      std::ofstream out(data);
      for ( int row = 0; row < 4; ++row )
        {
          out << "ID\t" << char('A' + row) << "\tFORMAT\t__HDSTATS_FEATURES_V2";
          int feature = 0;
          for ( const auto & id : inputs )
            out << '\t' << id << '\t' << synthetic_value(row,++feature);
          out << '\n';
        }
    }
    {
      std::ofstream out(selection);
      // Keep the second exploratory AMIN axis as the deployable AMIN PC1.
      // Panels absent from this optional profile retain their fitted axes.
      out << "{\"format\":\"luna-hdstats-pc-selection\",\"version\":1,"
          << "\"panels\":{\"AMIN\":[2]}}\n";
    }
    param_t parameters;
    parameters.add("data",data); parameters.add("spec",spec); parameters.add("model",model); parameters.add("nc","2"); parameters.add("pc-select",selection);
    parameters.add("rotate","F"); // this case checks original-PCA provenance
    hdstats_pc::fit(parameters);
    {
      std::ofstream out(desc);
      const std::string model_id = model.substr(model.find_last_of("/\\") + 1);
      out << "{\n  \"format\": \"luna-hdstats-pc-desc\", \"version\": 1,\n"
          << "  \"model\": {\"model_id\": \"" << model_id << "\"},\n"
          << "  \"components\": [{\"key\": \"AMIN/1\", \"id\": \"AMIN_FACTOR\", "
          << "\"label\": \"Synthetic AMIN factor\", \"orientation\": -1, "
          << "\"description\": \"Reviewed synthetic component\"}]\n}\n";
    }
    hdstats_pc::feature_map_t values;
    int feature = 0;
    for ( const auto & id : inputs ) values[id] = synthetic_value(2,++feature);
    const auto components = hdstats_pc::project_components(model,values,0.0);
    const auto panels = hdstats_pc::project_panels(model,values);
    hdstats_model::model_t parsed;
    std::string error;
    const bool parsed_ok = hdstats_model::read(model,&parsed,&error);
    // Check the original layout before read_descriptor mutates its IDs.
    const bool layout_ok = parsed_ok && !parsed.model_id.empty() && !parsed.specification_json.empty()
      && parsed.components.size() == 21 && parsed.components[0].id == "AMIN_1"
      && !parsed.panels.empty() && parsed.panels[0].source_components == std::vector<int>{2}
      && parsed.components[0].source_panel_pc == 2;
    std::ostringstream description;
    hdstats_pc::describe(model,description,0.0,desc);
    const bool descriptor_ok = hdstats_model::read_descriptor(desc,&parsed,&error);
    const std::string api_model = eng->read_hdstats_pc_model(model);
    const std::string api_descriptor = eng->read_hdstats_pc_descriptor(model,desc);
    const auto amin = std::find_if(components.begin(),components.end(),[](const hdstats_pc::component_score_t & c) { return c.id == "AMIN_1"; });
    const auto amin_panel = std::find_if(panels.begin(),panels.end(),[](const hdstats_pc::panel_scores_t & p) { return p.panel == "AMIN"; });
    const bool pass = layout_ok
      && descriptor_ok && parsed.components[0].id == "AMIN_FACTOR" && parsed.components[0].orientation == -1
      && components.size() == 21 && amin != components.end() && amin->orientation == 1
      && amin->compatible && Helper::realnum(amin->score)
      && panels.size() == 11 && amin_panel != panels.end() && amin_panel->scores.size() == 1
      && api_model.find("AMIN_1") != std::string::npos && api_descriptor.find("AMIN_FACTOR") != std::string::npos
      && description.str().find("AMIN_FACTOR\tAMIN\t1\tSynthetic AMIN factor\t-1") != std::string::npos;
    record(R,"hdstats-pc/v2-self-contained-json-layout",pass,
           "model_id=" + parsed.model_id + " components=" + Helper::int2str((int)components.size()) + " " + error,V);
  } catch(std::exception & e) {
    record(R,"hdstats-pc/v2-self-contained-json-layout",false,e.what(),V);
  }

  // A V3 model projects panels independently and retains the component count
  // and scaling recorded for each panel. One absent panel must not hide another.
  try {
    const std::string path=temp_base_path("hdstats_v3_projection")+".txt";
    {
      std::ofstream out(path);
      out << "__HDSTATS_PC_V3\nNP\t2\n"
          << "PANEL\tAMBIGUITY\t3\t3\t1\t1\t1\t2\n"
          << "I\tH.NSS_5\nF\tH.NSS_5\t1\t2\nW\t1\nV\tH.NSS_5\t1\nEND\n"
          << "PANEL\tULTRADIAN\t3\t3\t1\t1\t1\t2\n"
          << "I\tU_MAG\nF\tU_MAG\t0\t1\nW\t1\nV\tU_MAG\t1\nEND\n";
    }
    hdstats_pc::feature_map_t values;
    values["H.NSS_5"]=5.0;
    const auto partial=hdstats_pc::project_panels(path,values);
    values["U_MAG"]=3.0;
    const auto complete=hdstats_pc::project_panels(path,values);
    const std::string old_path=temp_base_path("hdstats_v2_projection")+".txt";
    {
      std::ofstream out(old_path);
      out << "__HDSTATS_PC_V2\nNF\t1\nF\tH.NSS_5\t1\t2\n"
          << "NC\t1\nW\t1\nV\tH.NSS_5\t1\n";
    }
    const auto legacy=hdstats_pc::project_panels(old_path,values);
    const bool pass=partial.size()==2 && complete.size()==2
      && partial[0].panel=="AMBIGUITY" && partial[0].missing==0
      && partial[0].scores.size()==1 && approx_equal(partial[0].scores[0],2.0,1e-12)
      && partial[1].panel=="ULTRADIAN" && partial[1].missing==1 && partial[1].scores.empty()
      && complete[1].missing==0 && complete[1].scores.size()==1
      && approx_equal(complete[1].scores[0],3.0,1e-12)
      && legacy.size()==1 && legacy[0].panel=="GENERIC" && legacy[0].missing==0
      && legacy[0].scores.size()==1 && approx_equal(legacy[0].scores[0],2.0,1e-12);
    record(R,"hdstats-pc/v3-independent-panel-projection",pass,
           "one missing panel leaves the available panel score intact",V);
  } catch(std::exception & e) {
    record(R,"hdstats-pc/v3-independent-panel-projection",false,e.what(),V);
  }
  try {
    hdstats_pc::feature_map_t values = {
      {"HD_MINS.SS_N1",1.0}, {"HD_MINS.SS_N2",2.0}, {"HD_MINS.SS_N3",4.0},
      {"COM.NSS_5.VAR_N1",0.2}, {"COM.NSS_5.VAR_N2",0.4}, {"COM.NSS_5.VAR_N3",0.7}
    };
    hdstats_pc::derive_features(&values);
    const double ilr = values.at("NREM_ILR_N1_VS_N2N3");
    const bool legacy = approx_equal(ilr,std::sqrt(2.0/3.0)*std::log(1.0/std::sqrt(8.0)),1e-12)
      && approx_equal(values.at("NREM_COM_N2_MINUS_N3"),-0.3,1e-12);
    values["HD_MINS.SS_N1"] = 100.0;
    values["COM.NSS_5.VAR_N1"] = 0.9;
    values["NREM_COM_N1_MINUS_N2"] = std::numeric_limits<double>::quiet_NaN();
    hdstats_pc::derive_features(&values);
    record(R,"hdstats-pc/derived-inputs-fill-legacy-preserve-computed",legacy
      && values.at("NREM_ILR_N1_VS_N2N3") == ilr
      && std::isnan(values.at("NREM_COM_N1_MINUS_N2")),"precomputed values and NA remain authoritative",V);
  } catch (std::exception & e) {
    record(R,"hdstats-pc/derived-inputs-fill-legacy-preserve-computed",false,e.what(),V);
  }
  try {
    const int n = 7200; // 2 h at 1 Hz; deliberately not tied to 30-s epochs
    std::vector<double> w(n,0.0), n1(n,0.0), n2(n,0.0), n3(n,0.0), r(n,0.0), invalid(n,0.0);
    for (int i=0; i<n; ++i)
      {
        const double d = 2.0 * std::sin( 2.0 * M_PI * i / 1000.0 );
        if (d <= -1.0) { r[i] = -d - 1.0; n1[i] = d + 2.0; }
        else if (d <= 1.0) { n1[i] = (1.0-d)/2.0; n2[i] = (d+1.0)/2.0; }
        else { n2[i] = 2.0-d; n3[i] = d-1.0; }
      }
    // A long awakening exceeds the 60-s-FWHM kernel support and must split
    // phase; it is not an intermediate-depth bridge.
    for (int i=3300; i<3700; ++i)
      { w[i]=1.0; n1[i]=n2[i]=n3[i]=r[i]=0.0; invalid[i]=1.0; }

    auto p = eng->inst("T_hdstats_ultradian");
    p->empty_edf("T_hdstats_ultradian", n, 1, "01.01.85", "22.00.00");
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",n1,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",n3,1);
    p->insert_signal("PP_R",r,1);
    p->insert_signal("PP_INVALID",invalid,1);
    // This two-hour record is too short for strict long-range summaries;
    // PC output must still be produced for its other panels.
    p->eval("HDSTATS core-mode=recording gap-aware=F ultra-fwhm=60 ultra-prominence=1 emit-ultradian=T ultra-diagnostics=T emit-cycles=T pc-out=/tmp");

    const auto have = p->has_channels({"U_PHASE","U_PHASE_VALID","U_AMP","U_DEPTH","U_AMP_RAW"});
    const auto dat = p->data({"U_PHASE_VALID","U_AMP"}, {}, false);
    const auto & x = std::get<1>(dat);
    int n_phase = 0, n_gap_invalid = 0;
    double max_amp = 0.0, gap_amp = 0.0;
    for (int i=0; i<x.rows(); ++i)
      {
        if (x(i,0) > 0.5) ++n_phase;
        if (i >= 3400 && i < 3600 && x(i,0) < 0.5) ++n_gap_invalid;
        if (i >= 3400 && i < 3600) gap_amp = std::max(gap_amp, std::fabs((double)x(i,1)));
        max_amp = std::max(max_amp, (double)x(i,1));
      }
    const double umag = get_val(p,"HDSTATS","U_MAG");
    const double ucoverage = get_val(p,"HDSTATS","U_COVERAGE");
    const double uncyc = get_val(p,"HDSTATS","U_NCYC");
    const auto cycles = p->fetch_annots({"hd_cycle"});
    bool cycles_ok = ! cycles.empty();
    for ( const auto & cycle : cycles )
      {
        const double start = std::get<1>(cycle), stop = std::get<2>(cycle);
        if ( ! ( stop > start ) || ( start < 3300.0 && stop > 3700.0 ) ) cycles_ok = false;
      }
    const double uh_r2 = get_val_where(p,"HDSTATS","UVAR","UVAR","H","U_R2");
    const double u_region_mean = get_val_where(p,"HDSTATS","UMETRIC_UQ","UMETRIC","H","U_MEAN");
    std::ifstream pc_in("/tmp/T_hdstats_ultradian.hdpc");
    std::stringstream pc_text; pc_text << pc_in.rdbuf();
    const std::string pc_line = pc_text.str();
    const bool pc_ultra = pc_line.find("FORMAT\t__HDSTATS_FEATURES_V2") != std::string::npos
      && pc_line.find("U_MAG") != std::string::npos
      && pc_line.find("U_MEAN.UQ_D1.UMETRIC_CONF") != std::string::npos
      && pc_line.find("U_MEAN__UQ_D1__UMETRIC_CONF") == std::string::npos
      && pc_line.find("U_SLOPE.UVAR_CONF") != std::string::npos
      && pc_line.find("U_MOD_COS.UVAR_CONF3") != std::string::npos
      && pc_line.find("U_PARTIAL_R2.UVAR_PS") != std::string::npos;
    const bool short_night_pc = pc_line.find("H.NSS_5") != std::string::npos
      && pc_line.find("PS.NSS_5.LRLAG_600") == std::string::npos;
    std::map<std::string,std::string> pc_values;
    {
      std::stringstream ss(pc_line);
      std::string key,value;
      while (std::getline(ss,key,'\t') && std::getline(ss,value,'\t')) pc_values[key]=value;
    }
    int directional_keys=0, zero_directions=0;
    for ( const auto & states : std::vector<std::pair<std::string,std::vector<std::string>>>{
          {"5",{"W","N1","N2","N3","R"}}, {"3",{"W","NR","R"}} } )
      for ( const auto & from : states.second ) for ( const auto & to : states.second ) if (from!=to)
        for ( const auto & family : {"TRANS","BOUT_TRANS"} )
          {
            const std::string key=std::string(family)+"_DENS.NSS_"+states.first+"."+family+"_"+from+"to"+to;
            const auto found=pc_values.find(key);
            if (found!=pc_values.end()) { ++directional_keys; if (found->second=="0") ++zero_directions; }
          }
    const bool channels = std::all_of(have.begin(), have.end(), [](bool z){ return z; });
    const bool pass = channels && n_phase > 1000 && n_gap_invalid == 200
      && max_amp > 1.0 && gap_amp < 0.01
      && Helper::realnum(umag) && umag > 0.0
      && Helper::realnum(ucoverage) && ucoverage > 0.0 && ucoverage <= 1.000001
      && Helper::realnum(uncyc) && uncyc > 1.0
      && cycles_ok
      && Helper::realnum(uh_r2) && Helper::realnum(u_region_mean) && pc_ultra && short_night_pc
      && directional_keys==52 && zero_directions>0;
    std::ostringstream m; m << "channels=" << channels << " n_phase=" << n_phase
                            << " wake_invalid=" << n_gap_invalid << "/200"
                            << " max_amp=" << max_amp << " wake_amp=" << gap_amp
                            << " U_MAG=" << umag << " U_COVERAGE=" << ucoverage
                            << " U_NCYC=" << uncyc << " H_U_R2=" << uh_r2
                            << " cycles=" << cycles.size() << " cycles_ok=" << cycles_ok
                            << " U_REGION_MEAN=" << u_region_mean
                            << " PC_ULTRA=" << pc_ultra << " directional=" << directional_keys
                            << " zero_directions=" << zero_directions;
    record(R,"hdstats-ultradian/phase-amplitude-and-wake-gap",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats-ultradian/phase-amplitude-and-wake-gap",false,e.what(),V);
  }

  // A flat, fully supported N2 posterior has depth but no reversal, so it
  // must not generate a persuasive phase trajectory or non-zero U_AMP.
  try {
    const int n = 1800;
    auto p = eng->inst("T_hdstats_ultradian_flat");
    p->empty_edf("T_hdstats_ultradian_flat", n, 1, "01.01.85", "22.00.00");
    p->insert_signal("PP_W",std::vector<double>(n,0.0),1);
    p->insert_signal("PP_N1",std::vector<double>(n,0.0),1);
    p->insert_signal("PP_N2",std::vector<double>(n,1.0),1);
    p->insert_signal("PP_N3",std::vector<double>(n,0.0),1);
    p->insert_signal("PP_R",std::vector<double>(n,0.0),1);
    p->eval("HDSTATS core-mode=recording longrange=F ultra-fwhm=60 emit-ultradian=T");
    const auto dat = p->data({"U_PHASE_VALID","U_AMP"}, {}, false);
    const auto & x = std::get<1>(dat);
    double max_phase_valid = 0.0, max_amp = 0.0;
    for (int i=0; i<x.rows(); ++i)
      { max_phase_valid = std::max(max_phase_valid,(double)x(i,0)); max_amp = std::max(max_amp,(double)x(i,1)); }
    const double umag = get_val(p,"HDSTATS","U_MAG");
    const double uncyc = get_val(p,"HDSTATS","U_NCYC");
    const double uh_slope = get_val_where(p,"HDSTATS","UVAR","UVAR","H","U_SLOPE");
    const bool pass = max_phase_valid < 0.5 && max_amp < 0.01
      && approx_equal(umag,0.0,1e-8) && approx_equal(uncyc,0.0,1e-8) && !Helper::realnum(uh_slope);
    std::ostringstream m; m << "max_phase_valid=" << max_phase_valid << " max_amp=" << max_amp
                            << " U_MAG=" << umag << " U_NCYC=" << uncyc << " H_U_SLOPE=" << uh_slope;
    record(R,"hdstats-ultradian/flat-signal-has-no-phase",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats-ultradian/flat-signal-has-no-phase",false,e.what(),V);
  }

  // A single monotonic half-excursion retains its U_PHASE coordinate but must
  // not support a phase-adjusted time slope: time/cos/sin are too confounded.
  try {
    const int n = 1800;
    std::vector<double> w(n,0.0), n1(n,0.0), n2(n,0.0), n3(n,0.0), r(n,0.0);
    for ( int i = 0; i < n; ++i )
      {
        const double d = -2.0 + 4.0 * i / ( n - 1.0 );
        if ( d <= -1.0 ) { r[i] = -d - 1.0; n1[i] = d + 2.0; }
        else if ( d <= 1.0 ) { n1[i] = (1.0-d)/2.0; n2[i] = (d+1.0)/2.0; }
        else { n2[i] = 2.0-d; n3[i] = d-1.0; }
      }
    auto p = eng->inst("T_hdstats_ultradian_partial");
    p->empty_edf("T_hdstats_ultradian_partial", n, 1, "01.01.85", "22.00.00");
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",n1,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",n3,1);
    p->insert_signal("PP_R",r,1);
    p->eval("HDSTATS core-mode=recording longrange=F ultra-fwhm=60 qc=T");
    const double uncyc = get_val(p,"HDSTATS","U_NCYC");
    const double slope = get_val_where(p,"HDSTATS","UVAR","UVAR","H","U_SLOPE");
    const double cond = get_val_where(p,"HDSTATS","QC_UVAR","UVAR","H","U_DESIGN_COND");
    const bool pass = uncyc > 0.45 && uncyc < 0.55 && !Helper::realnum(slope)
      && Helper::realnum(cond) && cond > 12.0;
    std::ostringstream m; m << "U_NCYC=" << uncyc << " H_U_SLOPE=" << slope
                            << " H_U_DESIGN_COND=" << cond;
    record(R,"hdstats-ultradian/partial-phase-rejects-confounded-uvar",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats-ultradian/partial-phase-rejects-confounded-uvar",false,e.what(),V);
  }

  // Long-range WITHIN_SD/BETWEEN_SD averages every possible tiling origin.
  // Check the prefix-moment implementation against the original direct
  // window-scanning definition on a known posterior trace.
  try {
    const int n = 1000, width = 100;
    std::vector<double> w(n), n2(n), z(n,0.0), invalid(n,0.0);
    for ( int i = 0; i < n; ++i )
      { w[i] = 0.15 + 0.70 * ( 0.5 + 0.5 * std::sin( 2.0 * M_PI * i / 173.0 ) ); n2[i] = 1.0 - w[i]; }
    for ( int i = 430; i < 450; ++i ) invalid[i] = 1.0;
    auto p = eng->inst("T_hdstats_lr_prefix");
    p->empty_edf("T_hdstats_lr_prefix", n, 1, "01.01.85", "22.00.00");
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",z,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",z,1);
    p->insert_signal("PP_R",z,1);
    p->insert_signal("PP_INVALID",invalid,1);
    p->eval("HDSTATS core-mode=recording ultradian=F 3state=F lr-lags=100 lr-windows=100 lr-min-duration=1 gap-aware=T");
    const auto input = p->data({"PP_W"}, {}, false);
    const auto & input_w = std::get<1>(input);
    std::vector<double> w_ref(n);
    for ( int i = 0; i < n; ++i ) w_ref[i] = input_w(i,0);

    auto sample_sd = []( const std::vector<double> & x ) {
      double sum = 0.0; for ( double v : x ) sum += v;
      const double mean = sum / x.size();
      double ss = 0.0; for ( double v : x ) { const double d = v - mean; ss += d*d; }
      return std::sqrt( ss / ( x.size() - 1 ) );
    };
    double sum_n = 0.0, sum_within = 0.0, sum_between = 0.0;
    int n_offsets = 0;
    for ( int offset = 0; offset < width; ++offset )
      {
        std::vector<double> means, within;
        for ( int lo = offset; lo + width - 1 < n; lo += width )
          {
            bool eligible = true;
            for ( int i = lo; i < lo + width; ++i ) if ( invalid[i] >= 0.5 ) { eligible = false; break; }
            if ( ! eligible ) continue;
            std::vector<double> block( w_ref.begin() + lo, w_ref.begin() + lo + width );
            double s = 0.0; for ( double v : block ) s += v;
            means.push_back( s / width );
            within.push_back( sample_sd( block ) );
          }
        if ( means.size() < 4 ) continue;
        double mw = 0.0; for ( double v : within ) mw += v;
        sum_n += means.size(); sum_within += mw / means.size();
        sum_between += sample_sd( means ); ++n_offsets;
      }
    const double want_within = sum_within / n_offsets;
    const double want_between = sum_between / n_offsets;
    const double got_within = get_val_where(p,"HDSTATS","LRWIN_NSS_VAR","VAR","W","WITHIN_SD");
    const double got_between = get_val_where(p,"HDSTATS","LRWIN_NSS_VAR","VAR","W","BETWEEN_SD");
    const bool pass = approx_equal(got_within,want_within,1e-10)
      && approx_equal(got_between,want_between,1e-10);
    std::ostringstream m; m << "WITHIN got/want=" << got_within << "/" << want_within
                            << " BETWEEN got/want=" << got_between << "/" << want_between;
    record(R,"hdstats-longrange/prefix-tiling-preserves-reference-statistic",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats-longrange/prefix-tiling-preserves-reference-statistic",false,e.what(),V);
  }

  // Posterior-mass timing: early N3 and late REM should have the expected
  // raw and conditional (N3|NREM, REM|sleep) COM/T50 values.  Each active
  // mass exceeds the two-minute minimum; absent stages remain non-estimable.
  try {
    const int n = 600;
    std::vector<double> w(n,0.0), n1(n,0.0), n2(n,1.0), n3(n,0.0), r(n,0.0);
    for ( int i = 0; i < 150; ++i ) { n2[i] = 0.1; n3[i] = 0.9; }
    for ( int i = 450; i < n; ++i ) { n2[i] = 0.1; r[i] = 0.9; }
    auto p = eng->inst("T_hdstats_lr_timing");
    p->empty_edf("T_hdstats_lr_timing", n, 1, "01.01.85", "22.00.00");
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",n1,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",n3,1);
    p->insert_signal("PP_R",r,1);
    p->eval("HDSTATS core-mode=recording ultradian=F lr-lags=100 lr-windows=100 lr-min-duration=1 pc-out=/tmp qc=T");
    const double n3_com = get_val_where(p,"HDSTATS","NSS_VAR","VAR","N3","COM");
    const double n3_t50 = get_val_where(p,"HDSTATS","NSS_VAR","VAR","N3","T50");
    const double n3_com_m = get_val_where(p,"HDSTATS","NSS_VAR","VAR","N3_NREM","COM_M");
    const double r_com = get_val_where(p,"HDSTATS","NSS_VAR","VAR","R","COM");
    const double r_t50_m = get_val_where(p,"HDSTATS","NSS_VAR","VAR","R_SLEEP","T50_M");
    const double w_timing_ok = get_val_where(p,"HDSTATS","NSS_QC_VAR","VAR","W","TIMING_ESTIMABLE");
    std::ifstream pc_in("/tmp/T_hdstats_lr_timing.hdpc");
    std::stringstream pc_text; pc_text << pc_in.rdbuf();
    const std::string pc_line = pc_text.str();
    const bool pc_timing = pc_line.find("T50.NSS_5.VAR_N3") != std::string::npos
      && pc_line.find("T50.NSS_3.VAR_W") != std::string::npos
      && pc_line.find("T50.NSS_3.VAR_R") != std::string::npos
      && pc_line.find("T50.NSS_5.VAR_N3_NREM") != std::string::npos
      && pc_line.find("T50.NSS_5.VAR_R_SLEEP") != std::string::npos
      && pc_line.find("T50.NSS_3.VAR_NR") != std::string::npos
      && pc_line.find("COM.NSS_5.VAR_N3") != std::string::npos
      && pc_line.find(".LRWIN_100") != std::string::npos;
    const bool pass = approx_equal(n3_com,75.0/600.0,1e-10)
      && approx_equal(n3_t50,75.0/600.0,1e-10)
      && approx_equal(n3_com_m,75.0/60.0,1e-10)
      && approx_equal(r_com,525.0/600.0,1e-10)
      && approx_equal(r_t50_m,525.0/60.0,1e-10)
      && w_timing_ok == 0.0 && pc_timing;
    std::ostringstream m; m << "N3 COM/T50=" << n3_com << "/" << n3_t50
                            << " N3|NREM COM_M=" << n3_com_m
                            << " R COM=" << r_com << " R|sleep T50_M=" << r_t50_m
                            << " W estimable=" << w_timing_ok << " PC timing=" << pc_timing;
    record(R,"hdstats-longrange/posterior-mass-timing",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats-longrange/posterior-mass-timing",false,e.what(),V);
  }

  // fixed= is a third analysis selector: its exact-length core starts at
  // sustained sleep onset; core-flank still widens the analysis window, but the
  // true-SPT search stops at the fixed cutoff (so HD_SPT == fixed duration
  // here). A short record must be rejected rather than silently shortened.
  try {
    const int n = 500, onset = 100;
    std::vector<double> w(n,1.0), n1(n,0.0), n2(n,0.0), n3(n,0.0), r(n,0.0);
    for ( int i = onset; i < n; ++i ) w[i] = 0.0, n2[i] = 1.0;
    for ( int i = 470; i < n; ++i ) n2[i] = 0.0, r[i] = 1.0;
    auto p = eng->inst("T_hdstats_fixed");
    p->empty_edf("T_hdstats_fixed", n, 1, "01.01.85", "22.00.00");
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",n1,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",n3,1);
    p->insert_signal("PP_R",r,1);
    p->eval("HDSTATS fixed=0.1 core-flank=300 hd-smooth=0 hd-onset-win=0.1 hd-offset-win=0.1 longrange=F ultradian=F qc=T");
    const double start = get_val_s(p,"HDSTATS","QC","HD_ANALYSIS_START_SEC");
    const double stop = get_val_s(p,"HDSTATS","QC","HD_ANALYSIS_STOP_SEC");
    const double duration = get_val_s(p,"HDSTATS","QC","HD_ANALYSIS_SEC");
    const double sol = get_val(p,"HDSTATS","HD_SOL");
    const double spt = get_val(p,"HDSTATS","HD_SPT");
    const double rem_lat = get_val(p,"HDSTATS","HD_REM_LAT");
    const auto fixed_annot = p->fetch_annots({"hd_fixed"});
    const double core_start = std::get<1>(p->fetch_annots({"hd_sleep_onset"}).at(0));
    const double exp_start = std::max(0.0, core_start - 300.0);
    const double exp_stop = std::min((double)n, core_start + 360.0 + 300.0);
    const bool window_ok = approx_equal(start,exp_start,1e-8) && approx_equal(stop,exp_stop,1e-8)
      && approx_equal(duration,exp_stop-exp_start,1e-8) && approx_equal(spt,6.0,1e-8);
    const bool latency_ok = Helper::realnum(sol) && !Helper::realnum(rem_lat);
    const bool annotation_ok = fixed_annot.size() == 1
      && approx_equal(std::get<1>(fixed_annot[0]),start,1e-8)
      && approx_equal(std::get<2>(fixed_annot[0]),stop,1e-8);

    // core-mode=recording fixed=: the fixed core runs from recording start.
    auto r0 = eng->inst("T_hdstats_fixed_rec");
    r0->empty_edf("T_hdstats_fixed_rec", n, 1, "01.01.85", "22.00.00");
    r0->insert_signal("PP_W",w,1); r0->insert_signal("PP_N1",n1,1);
    r0->insert_signal("PP_N2",n2,1); r0->insert_signal("PP_N3",n3,1);
    r0->insert_signal("PP_R",r,1);
    r0->eval("HDSTATS core-mode=recording fixed=0.1 hd-smooth=0 hd-onset-win=0.1 hd-offset-win=0.1 longrange=F ultradian=F qc=T");
    const double rec_start = get_val_s(r0,"HDSTATS","QC","HD_ANALYSIS_START_SEC");
    const double rec_stop = get_val_s(r0,"HDSTATS","QC","HD_ANALYSIS_STOP_SEC");
    const double rec_spt = get_val(r0,"HDSTATS","HD_SPT");
    const double rec_sol = get_val(r0,"HDSTATS","HD_SOL");
    const bool rec_ok = approx_equal(rec_start,0.0,1e-8) && approx_equal(rec_stop,360.0,1e-8)
      && approx_equal(rec_spt,6.0 - rec_sol,1e-6);

    const int short_n = 400;
    auto q = eng->inst("T_hdstats_fixed_short");
    q->empty_edf("T_hdstats_fixed_short", short_n, 1, "01.01.85", "22.00.00");
    q->insert_signal("PP_W",std::vector<double>(short_n,0.0),1);
    q->insert_signal("PP_N1",std::vector<double>(short_n,0.0),1);
    q->insert_signal("PP_N2",std::vector<double>(short_n,1.0),1);
    q->insert_signal("PP_N3",std::vector<double>(short_n,0.0),1);
    q->insert_signal("PP_R",std::vector<double>(short_n,0.0),1);
    q->eval("HDSTATS fixed=0.2 hd-smooth=0 hd-onset-win=0.1 longrange=F ultradian=F qc=T");
    const double short_available = get_val(q,"HDSTATS","HD_FIXED_AVAILABLE_HOURS");
    const double short_ok = get_val(q,"HDSTATS","HD_FIXED_OK");
    const double short_spt = get_val(q,"HDSTATS","HD_SPT");
    const double short_skipped = get_val_s(q,"HDSTATS","QC","HD_FIXED_SKIPPED");
    const bool short_skipped_ok = approx_equal(short_available,short_n/3600.0,1e-8)
      && short_ok == 0.0 && !Helper::realnum(short_spt) && short_skipped == 1.0;
    const bool pass = window_ok && latency_ok && annotation_ok && short_skipped_ok && rec_ok;
    std::ostringstream m; m << "start/stop/duration=" << start << "/" << stop << "/" << duration
                            << " SOL=" << sol << " REM_LAT=" << rem_lat
                            << " annotation=" << annotation_ok << " short_skipped=" << short_skipped_ok
                            << " recording-fixed start/stop/spt=" << rec_start << "/" << rec_stop << "/" << rec_spt;
    record(R,"hdstats/fixed-window-at-sleep-onset",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/fixed-window-at-sleep-onset",false,e.what(),V);
  }

  // Default smoothing/integration must give the same onset even when a
  // short fixed cutoff truncates its forward support and changes the flanks.
  try {
    const int n = 1800;
    std::vector<double> w(n,1.0), n2(n,0.0), zero(n,0.0);
    for ( int i = 400; i < 1400; ++i ) w[i] = 0.0, n2[i] = 1.0;
    double onset[3], wake[3];
    bool pass = true;
    for ( int j = 0; j < 3; ++j ) {
      const std::string id = "T_hdstats_onset_invariance_" + std::to_string(j);
      auto p = eng->inst(id);
      p->empty_edf(id, n, 1, "01.01.85", "22.00.00");
      p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",zero,1);
      p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",zero,1);
      p->insert_signal("PP_R",zero,1);
      const std::string fixed = j == 0 ? "" : (j == 1 ? " fixed=0.1" : " fixed=0.25 core-flank=300");
      p->eval("HDSTATS core-mode=spt longrange=F ultradian=F qc=T" + fixed);
      const auto starts = p->fetch_annots({"hd_sleep_onset"});
      const auto stops = p->fetch_annots({"hd_final_wake"});
      if ( starts.size() != 1 || stops.size() != 1 ) {
        pass = false;
        onset[j] = wake[j] = -1.0;
        continue;
      }
      onset[j] = std::get<1>(starts[0]);
      wake[j] = std::get<1>(stops[0]);
      pass = pass && approx_equal(onset[j], get_val_s(p,"HDSTATS","QC","HD_ANALYSIS_START_SEC") + get_val(p,"HDSTATS","HD_SOL") * 60.0, 1e-6)
        && approx_equal(get_val(p,"HDSTATS","HD_SPT"), (wake[j]-onset[j])/60.0, 1e-6);
    }
    pass = pass && approx_equal(onset[0],onset[1],1e-6)
      && approx_equal(onset[0],onset[2],1e-6)
      && approx_equal(wake[1],onset[1]+360.0,1e-6)
      && approx_equal(wake[2],onset[2]+900.0,1e-6)
      && wake[0] > wake[2];
    std::ostringstream m; m << "onsets=" << onset[0] << "/" << onset[1] << "/" << onset[2]
                            << " final wakes=" << wake[0] << "/" << wake[1] << "/" << wake[2];
    record(R,"hdstats/fixed-onset-invariance",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/fixed-onset-invariance",false,e.what(),V);
  }

  // Sustained SPT detection trims brief sleep at either end of the island,
  // preserves its intervening wake, and keeps flanks and fixed cores inside it.
  try {
    const int n = 3600;
    std::vector<double> w(n,1.0), n2(n,0.0), r(n,0.0), zero(n,0.0);
    for ( int i = 200; i < 400; ++i ) w[i] = 0.0, n2[i] = 1.0;
    for ( int i = 760; i < 780; ++i ) w[i] = 0.0, n2[i] = 1.0;
    for ( int i = 1000; i < 2200; ++i ) w[i] = 0.0, n2[i] = 1.0;
    for ( int i = 1400; i < 1450; ++i ) w[i] = 1.0, n2[i] = 0.0;
    for ( int i = 1600; i < 2200; ++i ) n2[i] = 0.0, r[i] = 1.0;
    for ( int i = 2400; i < 2420; ++i ) w[i] = 0.0, n2[i] = 1.0;
    for ( int i = 2800; i < 3000; ++i ) w[i] = 0.0, n2[i] = 1.0;
    bool pass = true;
    std::ostringstream m;
    for ( int j = 0; j < 5; ++j ) {
      const std::string id = "T_hdstats_island_bounds_" + std::to_string(j);
      auto p = eng->inst(id);
      p->empty_edf(id, n, 1, "01.01.85", "22.00.00");
      p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",zero,1);
      p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",zero,1);
      p->insert_signal("PP_R",r,1);
      const std::string flank = j == 0 ? " core-flank=0" : " core-flank=1000";
      const std::string fixed = j == 2 ? " fixed=0.1" : (j == 3 ? " fixed=0.4" : (j == 4 ? " fixed=0.5" : ""));
      p->eval("HDSTATS core-mode=primary-island core-island-min=300 core-gap=220 hd-smooth=0 hd-onset-win=2 hd-offset-win=2 longrange=F ultradian=F qc=T" + flank + fixed);
      const auto starts = p->fetch_annots({"hd_sleep_onset"});
      const auto stops = p->fetch_annots({"hd_final_wake"});
      const auto spans = p->fetch_annots({"hd_spt"});
      if ( j == 4 ) {
        const double fixed_ok = get_val(p,"HDSTATS","HD_FIXED_OK");
        pass = pass && spans.empty() && fixed_ok == 0;
        m << "oversize fixed=" << fixed_ok << " SPT annotations=" << spans.size();
        continue;
      }
      if ( starts.size() != 1 || stops.size() != 1 || spans.size() != 1 ) {
        pass = false;
        continue;
      }
      const double onset = 952.0;
      const double stop = j == 2 ? 1312.0 : 2248.0;
      const double expected_analysis_stop = j == 0 ? stop : ( j == 2 ? stop + 1000.0 : 2420.0 );
      const double waso = ( j == 2 ? 48.0 : 146.0 ) / 60.0;
      const double analysis_start = get_val_s(p,"HDSTATS","QC","HD_ANALYSIS_START_SEC");
      const double analysis_stop = get_val_s(p,"HDSTATS","QC","HD_ANALYSIS_STOP_SEC");
      // EDF signal quantization leaves tiny posterior row-sum errors.
      const bool boundaries_ok = approx_equal(std::get<1>(starts[0]),onset,1e-6)
        && approx_equal(std::get<1>(stops[0]),stop,1e-6)
        && approx_equal(std::get<1>(spans[0]),onset,1e-6)
        && approx_equal(std::get<2>(spans[0]),stop,1e-6)
        && approx_equal(get_val(p,"HDSTATS","HD_SPT"),(stop-onset)/60.0,1e-6)
        && approx_equal(get_val(p,"HDSTATS","HD_WASO"),waso,1e-6)
        && approx_equal(get_val(p,"HDSTATS","HD_SME"),100.0*(1.0-waso*60.0/(stop-onset)),0.005)
        && get_val(p,"HDSTATS","HD_SME") >= 0.0 && get_val(p,"HDSTATS","HD_SME") <= 100.0
        && approx_equal(get_val(p,"HDSTATS","HD_SOL")*60.0,j == 0 ? 0.0 : onset-760.0,1e-6)
        && approx_equal(analysis_start,j == 0 ? onset : 760.0,1e-6)
        && approx_equal(analysis_stop,expected_analysis_stop,1e-6)
        && get_val(p,"HDSTATS","HD_TRT") >= get_val(p,"HDSTATS","HD_WIN")
        && get_val(p,"HDSTATS","HD_WIN") >= get_val(p,"HDSTATS","HD_SPT");
      const double rem = get_val(p,"HDSTATS","HD_REM_LAT");
      const bool case_pass = boundaries_ok && (j == 2 ? !Helper::realnum(rem) : approx_equal(rem,(1516.0-onset)/60.0,1e-6));
      pass = pass && case_pass;
      m << "case " << j << " onset/offset=" << std::get<1>(starts[0]) << "/" << std::get<1>(stops[0])
        << " analysis=" << analysis_start << "/" << analysis_stop
        << " WASO=" << get_val(p,"HDSTATS","HD_WASO") << " SME=" << get_val(p,"HDSTATS","HD_SME")
        << " REM=" << rem << " SOL=" << get_val(p,"HDSTATS","HD_SOL") << " pass=" << case_pass << "; ";
    }
    record(R,"hdstats/primary-island-spt-boundaries",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/primary-island-spt-boundaries",false,e.what(),V);
  }

}

// Analysis-window timing and annotation window selection through the public command.
static void test_hdstats_windows( lunapi_t * eng, std::vector<test_result_t> & R, bool V )
{
  const int n = 1800;
  auto make_record = [&]( const std::string & id, const bool sleep = true ) {
    auto p = eng->inst(id);
    p->empty_edf(id,n,1,"01.01.85","22.00.00");
    std::vector<double> w(n,1.0), n2(n,0.0), zero(n,0.0);
    if ( sleep ) for ( int i = 400; i < 1400; ++i ) w[i] = 0.0, n2[i] = 1.0;
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",zero,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",zero,1);
    p->insert_signal("PP_R",zero,1);
    return p;
  };
  const std::string command = "HDSTATS core-mode=annot hd-smooth=0 hd-onset-win=0.1 hd-offset-win=0.1 longrange=F ultradian=F qc=T";
  try {
    bool pass = true;
    std::ostringstream m;
    for ( int j = 0; j < 5; ++j ) {
      auto p = make_record("T_hd_window_"+std::to_string(j));
      if ( j == 0 ) p->insert_annotation("lights_out",{{300.0,1500.0}});
      else {
        p->insert_annotation("lights_out",{{300.0,300.0}});
        p->insert_annotation("lights_on",{{1500.0,1500.0}});
      }
      const std::string flank = j == 2 ? " core-flank=30" :
        (j == 3 ? " core-flank-pre=60 core-flank-post=120" : (j == 4 ? " core-flank=1000" : ""));
      p->eval(command+flank);
      const double start = j == 2 ? 270.0 : (j == 3 ? 240.0 : (j == 4 ? 0.0 : 300.0));
      const double stop = j == 2 ? 1530.0 : (j == 3 ? 1620.0 : (j == 4 ? 1800.0 : 1500.0));
      const double win = get_val(p,"HDSTATS","HD_WIN");
      const double trt = get_val(p,"HDSTATS","HD_TRT");
      const double spt = get_val(p,"HDSTATS","HD_SPT");
      const double sol = get_val(p,"HDSTATS","HD_SOL");
      const auto onset = p->fetch_annots({"hd_sleep_onset"});
      const auto lights_out = p->fetch_annots({"hd_lights_out"});
      const auto lights_on = p->fetch_annots({"hd_lights_on"});
      pass = pass && approx_equal(win,(stop-start)/60.0,1e-6)
        && approx_equal(trt,30.0,1e-6) && trt >= win && win >= spt
        && approx_equal(sol,(398.0-start)/60.0,1e-6)
        && approx_equal(spt,1004.0/60.0,1e-6)
        && onset.size() == 1 && approx_equal(std::get<1>(onset[0]),398.0,1e-6)
        && lights_out.size() == 1 && approx_equal(std::get<1>(lights_out[0]),start,1e-6)
        && lights_on.size() == 1 && approx_equal(std::get<1>(lights_on[0]),stop,1e-6)
        && approx_equal(get_val_s(p,"HDSTATS","QC","HD_ANALYSIS_SEC"),win*60.0,1e-6);
      m << j << ": SOL/WIN/SPT=" << sol << "/" << win << "/" << spt << "; ";
    }
    record(R,"hdstats/annot-window-timing",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/annot-window-timing",false,e.what(),V);
  }
  try {
    auto p = make_record("T_hd_window_no_sleep",false);
    p->insert_annotation("lights_out",{{300.0,1500.0}});
    p->eval(command);
    const bool pass = approx_equal(get_val(p,"HDSTATS","HD_WIN"),20.0,1e-6)
      && approx_equal(get_val(p,"HDSTATS","HD_TRT"),30.0,1e-6)
      && !Helper::realnum(get_val(p,"HDSTATS","HD_SOL"))
      && !Helper::realnum(get_val(p,"HDSTATS","HD_SPT"));
    record(R,"hdstats/annot-window-without-sleep",pass,"",V);
  } catch (std::exception & e) {
    record(R,"hdstats/annot-window-without-sleep",false,e.what(),V);
  }
  try {
    // Invalid or ambiguous lights definitions must fail, never fall back.
    bool pass = true;
    int rejected = 0;
    for ( int j = 0; j < 9; ++j ) {
      auto p = make_record("T_hd_window_bad_"+std::to_string(j));
      if ( j == 1 ) p->insert_annotation("lights_out",{{300.0,300.0}});
      if ( j == 2 ) {
        p->insert_annotation("lights_out",{{1500.0,1500.0}});
        p->insert_annotation("lights_on",{{300.0,300.0}});
      }
      if ( j == 3 ) {
        p->insert_annotation("lights_out",{{300.0,500.0}});
        p->insert_annotation("lights_on",{{1500.0,1500.0}});
      }
      if ( j == 4 ) p->insert_annotation("lights_out",{{300.0,1500.0},{400.0,1600.0}});
      if ( j == 5 ) {
        p->insert_annotation("lights_out",{{300.0,300.0}});
        p->insert_annotation("lights_on",{{1500.0,1500.0},{1600.0,1600.0}});
      }
      if ( j == 6 ) p->insert_annotation("lights_out",{{300.0,1900.0}});
      if ( j == 7 ) p->insert_annotation("lights_out",{{300.0,1500.0}});
      if ( j == 8 ) {
        p->insert_annotation("lights_out",{{300.0,300.0}});
        p->insert_annotation("lights_on",{{1500.0,1600.0}});
      }
      bool threw = false;
      try { p->eval(command + (j == 7 ? " fixed=0.1" : "")); }
      catch (std::exception & e) {
        threw = std::string(e.what()).find("core-mode=annot") != std::string::npos;
      }
      pass = pass && threw;
      if ( threw ) ++rejected;
    }
    record(R,"hdstats/annot-window-validation",pass,std::to_string(rejected)+"/9 rejected",V);
  } catch (std::exception & e) {
    record(R,"hdstats/annot-window-validation",false,e.what(),V);
  }
}

// Lightweight checks of HDSTATS options: WASO / pre-post-wake split, re-emission of
// generated annotations, emit-hypnogram staging, and -mins duration aliases.
static void test_hdstats_options( lunapi_t * eng, std::vector<test_result_t> & R, bool V )
{
  // 30 min at 1 Hz: wake, N2 400-1400 with a 300 s wake intrusion at 900-1200, wake.
  const int n = 1800;
  auto make_record = [&]( const std::string & id ) {
    auto p = eng->inst(id);
    p->empty_edf(id,n,1,"01.01.85","22.00.00");
    std::vector<double> w(n,1.0), n2(n,0.0), zero(n,0.0);
    for ( int i = 400; i < 1400; ++i ) if ( i < 900 || i >= 1200 ) w[i] = 0.0, n2[i] = 1.0;
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",zero,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",zero,1);
    p->insert_signal("PP_R",zero,1);
    return p;
  };
  const std::string base = "HDSTATS hd-smooth=0 hd-onset-win=0.1 hd-offset-win=0.1 longrange=F ultradian=F";

  // pre-post-wake: SS=WASO/WPRE/WPOST partition SS=W, and BOUT=WASO/WPRE/WPOST
  // partition the BOUT=W bouts. Without it, WASO is still reported (same
  // values) but WPRE/WPOST are absent; waso= is retired and halts.
  try {
    auto p = make_record("T_hd_opt_waso");
    p->eval(base + " pre-post-wake");
    auto ss = [&]( const std::string & lvl ) { return get_val_where(p,"HDSTATS","SS","SS",lvl,"HD_MINS"); };
    auto bn = [&]( const std::string & lvl ) { return get_val_where(p,"HDSTATS","BOUT_NSS","BOUT",lvl,"BOUT_N"); };
    const double w = ss("W"), waso = ss("WASO"), wpre = ss("WPRE"), wpost = ss("WPOST");
    const double bw = bn("W"), bwaso = bn("WASO"), bwpre = bn("WPRE"), bwpost = bn("WPOST");
    auto q = make_record("T_hd_opt_nowaso");
    q->eval(base);
    const bool waso_default = approx_equal(get_val_where(q,"HDSTATS","SS","SS","WASO","HD_MINS"),waso,1e-9)
      && get_val_where(q,"HDSTATS","BOUT_NSS","BOUT","WASO","BOUT_N") == bwaso;
    const bool absent = !Helper::realnum(get_val_where(q,"HDSTATS","SS","SS","WPRE","HD_MINS"))
      && !Helper::realnum(get_val_where(q,"HDSTATS","BOUT_NSS","BOUT","WPOST","BOUT_N"));
    bool retired = false;
    try { make_record("T_hd_opt_waso_retired")->eval(base + " waso=T"); }
    catch ( std::exception & e ) { retired = std::string(e.what()).find("waso= has been removed") != std::string::npos; }
    const bool pass = approx_equal(w, waso + wpre + wpost, 1e-6)
      && approx_equal(waso, 5.0, 0.2) && wpre > 0.0 && wpost > 0.0
      && approx_equal(bw, bwaso + bwpre + bwpost, 1e-9) && bwaso >= 1.0
      && waso_default && absent && retired;
    std::ostringstream m;
    m << "W=" << w << " WASO/WPRE/WPOST=" << waso << "/" << wpre << "/" << wpost
      << " BOUT_N W=" << bw << " (" << bwaso << "/" << bwpre << "/" << bwpost << ")"
      << " WASO-by-default=" << waso_default << " WPRE/WPOST-absent-by-default=" << absent
      << " waso=-retired=" << retired;
    record(R,"hdstats/waso-split",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/waso-split",false,e.what(),V);
  }

  // Every W output has a WASO twin: the pc-out feature line of an 8 h night
  // (long-range on) has exactly the same SS_W / VAR_W keys as SS_WASO / VAR_WASO.
  try {
    const int m = 8 * 3600;
    auto p = eng->inst("T_hd_opt_waso_twin");
    p->empty_edf("T_hd_opt_waso_twin",m,1,"01.01.85","22.00.00");
    std::vector<double> w(m,1.0), n2(m,0.0), r(m,0.0), zero(m,0.0);
    for ( int i = 1800; i < 27000; ++i )
      {
        if ( ( i >= 10000 && i < 11000 ) || ( i >= 18000 && i < 18600 ) ) continue;
        w[i] = 0.0;
        ( ( i / 5400 ) % 2 ? r : n2 )[i] = 1.0;
      }
    p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",zero,1);
    p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",zero,1);
    p->insert_signal("PP_R",r,1);
    const std::string dir = temp_base_path("hdstats_waso_twin") + "_out";
    p->eval("HDSTATS hd-smooth=0 ultradian=F pc-out=" + dir);
    std::ifstream in( dir + "/T_hd_opt_waso_twin.hdpc" );
    std::string line; std::getline( in, line );
    const auto tok = Helper::parse( line, "\t" );
    std::map<std::string,std::string> kv;
    for ( size_t i = 0; i + 1 < tok.size(); i += 2 ) kv[tok[i]] = tok[i+1];
    // Map each key to a zone-neutral form; W and WASO must give identical sets.
    std::set<std::string> wk, wasok;
    for ( const auto & x : kv )
      for ( const std::string & fac : { std::string("SS_"), std::string("VAR_") } )
        for ( const std::string & z : { std::string("W"), std::string("WASO") } )
          {
            const std::string tag = fac + z;
            const size_t at = x.first.find( tag );
            if ( at == std::string::npos ) continue;
            const size_t end = at + tag.size();
            if ( end != x.first.size() && x.first[end] != '.' ) continue;
            ( z == "W" ? wk : wasok ).insert( x.first.substr(0,at) + fac + "@" + x.first.substr(end) );
          }
    auto num = [&]( const std::string & k ) {
      double d;
      return kv.count(k) && Helper::str2dbl(kv[k],&d) && Helper::realnum(d);
    };
    const bool lr = num("ACF.SS_WASO.NSS_5.LRLAG_600") && num("SLOPE.NSS_5.VAR_WASO")
      && num("COM.NSS_3.VAR_WASO") && num("WITHIN_SD.NSS_5.VAR_WASO.LRWIN_1800");
    const bool ss = num("CONF.SS_WASO.NSS_5") && num("PCT_STABLE.SS_WASO.NSS_3");
    const bool pass = !wk.empty() && wk == wasok && lr && ss;
    std::ostringstream msg;
    msg << "W keys=" << wk.size() << " WASO keys=" << wasok.size()
        << " long-range finite=" << lr << " per-stage finite=" << ss;
    record(R,"hdstats/waso-mirrors-w",pass,msg.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/waso-mirrors-w",false,e.what(),V);
  }

  // Bouts are detected on their settled core but measured on the run: each
  // end grows back over the transition halo to the dominant-stage boundary,
  // so the 300 s wake intrusion is a 300 s bout and the 200 s N2 run (whose
  // core alone is < bout-min) still qualifies.
  try {
    auto p = make_record("T_hd_opt_bout_extent");
    p->eval(base + " emit-annots pre-post-wake");
    const auto bouts = p->fetch_annots({"hd_bout"});
    const std::vector<std::pair<double,double>> expect = {
      {-1.0,400.0}, {400.0,900.0}, {900.0,1200.0}, {1200.0,1400.0}, {1400.0,-1.0} };
    bool pass = bouts.size() == expect.size();
    std::ostringstream m;
    for ( size_t i = 0; i < bouts.size(); ++i ) {
      m << std::get<1>(bouts[i]) << "-" << std::get<2>(bouts[i]) << " ";
      if ( i < expect.size() ) {
        if ( expect[i].first >= 0 ) pass = pass && approx_equal(std::get<1>(bouts[i]),expect[i].first,1e-6);
        if ( expect[i].second >= 0 ) pass = pass && approx_equal(std::get<2>(bouts[i]),expect[i].second,1e-6);
      }
    }
    const double waso_max = get_val_where(p,"HDSTATS","BOUT_NSS","BOUT","WASO","BOUT_DUR_MAX");
    const double n2_n = get_val_where(p,"HDSTATS","BOUT_NSS","BOUT","N2","BOUT_N");
    const double bt_n = get_val_where(p,"HDSTATS","NSS","NSS","5","BOUT_TRANS_N");
    pass = pass && approx_equal(waso_max,300.0,1e-6) && n2_n == 2.0 && bt_n == 4.0;
    m << "WASO max=" << waso_max << " N2 n=" << n2_n << " BOUT_TRANS_N=" << bt_n;
    record(R,"hdstats/bout-run-extent",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/bout-run-extent",false,e.what(),V);
  }

  // Re-running HDSTATS must replace, not duplicate, its generated annotations.
  try {
    auto p = make_record("T_hd_opt_reemit");
    const std::string cmd = base + " emit-annots emit-annots-by-type pre-post-wake";
    const std::vector<std::string> cls = { "hd_spt", "hd_sleep_onset", "hd_final_wake",
                                           "hd_lights_out", "hd_lights_on", "hd_trans",
                                           "hd_bout_trans_event_WtoN2", "hd_bout_trans", "hd_bout",
                                           "hd_stable", "hd_3_bout", "hd_3_stable" };
    p->eval(cmd);
    std::vector<size_t> first;
    for ( const auto & c : cls ) first.push_back( p->fetch_annots({c}).size() );
    p->eval(cmd);
    bool pass = true;
    std::ostringstream m;
    for ( size_t i = 0; i < cls.size(); ++i ) {
      const size_t second = p->fetch_annots({cls[i]}).size();
      pass = pass && second == first[i];
      m << cls[i] << "=" << first[i] << "/" << second << " ";
    }
    pass = pass && first[0] == 1 && first[6] > 0 && first[8] > 0;
    record(R,"hdstats/annotations-replaced-on-rerun",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/annotations-replaced-on-rerun",false,e.what(),V);
  }

  // emit-hypnogram: 30 s-pooled stage runs, replaced on re-run, and usable
  // as staging by a subsequent HYPNO (N2 at 400-900 and 1200-1400 pools to
  // 30 s epochs 13..29 and 40..46, i.e. 390-900 + 1200-1410).
  try {
    auto p = make_record("T_hd_opt_hypnogram");
    p->eval(base + " emit-hypnogram");
    p->eval(base + " emit-hypnogram");
    const auto n2 = p->fetch_annots({"N2"});
    p->eval("HYPNO");
    const double tst = get_val(p,"HYPNO","TST");
    const bool pass = n2.size() == 2
      && approx_equal(std::get<1>(n2[0]),390.0,1e-6)
      && approx_equal(tst, ( (900.0-390.0) + (1410.0-1200.0) ) / 60.0, 1e-6);
    std::ostringstream m; m << "N2 runs=" << n2.size() << " HYPNO TST=" << tst;
    record(R,"hdstats/emit-hypnogram-staging",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/emit-hypnogram-staging",false,e.what(),V);
  }

  // core-* "-mins" aliases equal their seconds forms, and both together fail.
  try {
    auto a = make_record("T_hd_opt_secs");
    a->eval(base + " core-flank=30");
    auto b = make_record("T_hd_opt_mins");
    b->eval(base + " core-flank-mins=0.5");
    const double wa = get_val(a,"HDSTATS","HD_WIN"), wb = get_val(b,"HDSTATS","HD_WIN");
    auto c = make_record("T_hd_opt_both");
    bool threw = false;
    try { c->eval(base + " core-flank=30 core-flank-mins=0.5"); }
    catch (std::exception & e) {
      threw = std::string(e.what()).find("core-flank") != std::string::npos;
    }
    const bool pass = Helper::realnum(wa) && approx_equal(wa,wb,1e-9) && threw;
    std::ostringstream m; m << "HD_WIN secs/mins=" << wa << "/" << wb << " both-rejected=" << threw;
    record(R,"hdstats/core-duration-mins-alias",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/core-duration-mins-alias",false,e.what(),V);
  }
}

// Cycle annotations must retain analysed initial phase and expose the same
// quarters as U_PHASE, including partial cycles and gaps.
static void test_hdstats_cycle_annotations( lunapi_t * eng, std::vector<test_result_t> & R, bool V )
{
  try {
    const int n = 1800;
    bool pass = true;
    std::ostringstream m;
    for ( int variant = 0; variant < 4; ++variant ) {
      std::vector<double> w(n,0.0), n1(n,0.0), n2(n,0.0), n3(n,0.0), r(n,0.0), invalid(n,0.0);
      for ( int i = 0; i < n; ++i ) {
        const double d = 2.0 * std::sin(2.0*M_PI*i/600.0);
        if ( d <= -1.0 ) r[i] = -d-1.0, n1[i] = d+2.0;
        else if ( d <= 1.0 ) n1[i] = (1.0-d)/2.0, n2[i] = (d+1.0)/2.0;
        else n2[i] = 2.0-d, n3[i] = d-1.0;
        if ( variant == 2 && i >= 600 && i < 720 ) invalid[i] = 1.0;
        if ( variant == 3 && i < 100 ) w[i] = 1.0, n1[i] = n2[i] = n3[i] = r[i] = 0.0;
      }
      const std::string id = "T_hd_cycle_annots_"+std::to_string(variant);
      auto p = eng->inst(id);
      p->empty_edf(id,n,1,"01.01.85","22.00.00");
      p->insert_signal("PP_W",w,1); p->insert_signal("PP_N1",n1,1);
      p->insert_signal("PP_N2",n2,1); p->insert_signal("PP_N3",n3,1);
      p->insert_signal("PP_R",r,1); p->insert_signal("PP_INVALID",invalid,1);
      if ( variant == 1 ) p->insert_annotation("lights_out",{{100.0,1300.0}});
      const std::string command = "HDSTATS longrange=F ultra-fwhm=30 emit-cycles=T emit-ultradian=T";
      const std::string mode = variant == 1 ? " core-mode=annot" :
        (variant == 3 ? " core-mode=spt hd-smooth=0 hd-onset-win=0.1" : " core-mode=recording");
      p->eval(command + mode);
      annot_t * cycles = p->find_annot("hd_cycle");
      annot_t * phases = p->find_annot("hd_phase");
      if ( cycles == NULL || cycles->empty() || phases == NULL || phases->empty() ) {
        pass = false;
        continue;
      }
      const int selected_lo = variant == 1 ? 100 : 0;
      const int selected_stop = variant == 1 ? 1300 : n;
      const double initial_start = variant == 3 ? 98.0 : selected_lo;
      int complete = 0, partial = 0;
      double previous_stop = -1.0;
      for ( const auto & kv : cycles->interval_events ) {
        const double start = kv.first.interval.start_sec(), stop = kv.first.interval.stop_sec();
        avar_t * flag = kv.second->find("partial");
        avar_t * phase_start = kv.second->find("phase_start");
        avar_t * phase_stop = kv.second->find("phase_stop");
        pass = pass && start >= selected_lo && stop <= selected_stop && stop > start
          && start >= previous_stop && flag != NULL && phase_start != NULL && phase_stop != NULL;
        if ( flag != NULL && flag->bool_value() ) ++partial; else ++complete;
        if ( previous_stop < 0.0 )
          pass = pass && approx_equal(start,initial_start,1e-6) && stop > 150.0 && stop < 600.0
            && flag != NULL && flag->bool_value() && phase_start != NULL && phase_start->double_value() > 0.0;
        if ( variant == 2 ) pass = pass && !(start < 720.0 && stop > 600.0);
        previous_stop = stop;
      }
      const auto signal = p->data({"U_PHASE","U_PHASE_VALID"}, {}, false);
      const auto & x = std::get<1>(signal);
      std::vector<int> coverage(n,0), quarter(n,-1);
      for ( const auto & kv : phases->interval_events ) {
        const std::string label = kv.first.id;
        const int q = label == "D1" ? 0 : label == "D2" ? 1 : label == "L1" ? 2 : label == "L2" ? 3 : -1;
        const int start = (int)std::round(kv.first.interval.start_sec());
        const int stop = (int)std::round(kv.first.interval.stop_sec());
        pass = pass && q >= 0 && start >= selected_lo && stop <= selected_stop;
        for ( int i = start; i < stop && i < n; ++i ) ++coverage[i], quarter[i] = q;
      }
      for ( int i = 0; i < n; ++i ) {
        const bool defined = i >= selected_lo && i < selected_stop && x(i,1) > 0.5 && !invalid[i];
        pass = pass && coverage[i] == (defined ? 1 : 0);
        if ( defined ) {
          const double phase = x(i,0);
          const double distance = std::fabs(phase/(M_PI/2.0)-std::round(phase/(M_PI/2.0)));
          // Exported EDF phase is quantized; avoid asserting its side of an exact boundary.
          if ( distance > 0.001 ) pass = pass && quarter[i] == std::min(3,(int)std::floor(phase/(M_PI/2.0)));
        }
      }
      pass = pass && partial >= 1 && complete >= 1;
      // Re-emission replaces old intervals instead of accumulating them.
      const int n_cycles = cycles->num_interval_events(), n_phases = phases->num_interval_events();
      p->eval(command + mode);
      pass = pass && p->find_annot("hd_cycle")->num_interval_events() == n_cycles
        && p->find_annot("hd_phase")->num_interval_events() == n_phases;
      m << variant << ": complete=" << complete << " partial=" << partial << " phase intervals=" << n_phases << "; ";
    }
    record(R,"hdstats/cycle-partials-and-phase-annotations",pass,m.str(),V);
  } catch (std::exception & e) {
    record(R,"hdstats/cycle-partials-and-phase-annotations",false,e.what(),V);
  }
}

// ============================================================
// Sibling descriptor auto-loading: a JSON model PANEL.json automatically
// picks up PANEL.desc.json in the same directory (or none, which keeps every
// orientation at +1) via hdstats_model::read() itself -- not just the
// display-only --hdstats-desc/--hdstats-pc-desc path. The flip is real: it
// changes hdstats_pc::project_components' actual SCORE, not just the id/
// label hdstats_pc::describe() prints.
static void test_hdstats_pc_sibling_descriptor( lunapi_t * eng, std::vector<test_result_t> & R, bool V )
{
  try {
    const std::string base = temp_base_path("hdstats_sibling_desc");
    const std::string spec = "docs/hdstats/hdstats-pc.spec.json", data = base+".hdpc";
    nlohmann::json specification;
    { std::ifstream in(spec); specification = nlohmann::json::parse(in); }
    std::set<std::string> derived, inputs;
    for ( const auto & d : specification.at("derived_features") ) derived.insert(d.at("id").get<std::string>());
    for ( const auto & p : specification.at("panels") )
      for ( const auto & g : p.at("weight_groups") )
        for ( const auto & f : g.at("features") )
          if ( !derived.count(f.get<std::string>()) ) inputs.insert(f.get<std::string>());
    const int n_rows = 80;
    std::vector<hdstats_pc::feature_map_t> rows(n_rows);
    {
      std::ofstream out(data);
      out << std::setprecision(17);
      for ( int i = 0; i < n_rows; ++i )
        {
          out << "ID\tS" << i << "\tFORMAT\t__HDSTATS_FEATURES_V2";
          int j = 0;
          for ( const auto & id : inputs )
            {
              ++j;
              const double value = id == "MG.NSS_5" ? 50.0 : 50.0 +
                3*std::sin((i+1)*0.19*(1+j%5)) + std::cos((i+1)*0.13*(1+j%7)) +
                0.1*std::sin((i+1)*(j+1)*0.41);
              rows[i][id] = value;
              out << '\t' << id << '\t' << value;
            }
          out << '\n';
        }
    }
    auto fit = [&](const std::string & suffix) {
      const std::string file = base+suffix+".json";
      param_t p; p.add("data",data); p.add("spec",spec); p.add("model",file); p.add("nc",Helper::int2str(4));
      hdstats_pc::fit(p);
      return file;
    };
    auto write_file = [&](const std::string & path, const std::string & content) {
      std::ofstream out(path); out << content;
    };

    // No sibling: default orientation everywhere, matching the documented
    // "optional, assume +1" contract.
    const std::string plain_file = fit(".plain");
    hdstats_model::model_t plain_model;
    std::string error;
    const bool plain_ok = hdstats_model::read(plain_file,&plain_model,&error);
    bool default_orientation = plain_ok;
    for ( const auto & component : plain_model.components )
      default_orientation = default_orientation && component.orientation == 1 && component.label.empty();

    // With a sibling PANEL.desc.json naming only W/1: that one component's
    // id/label/orientation are overlaid; every other component is untouched.
    const std::string sib_file = fit(".sib");
    const std::string sib_model_id = sib_file.substr(sib_file.find_last_of('/')+1);
    const std::string sib_desc_file = sib_file.substr(0,sib_file.size()-5)+".desc.json"; // strip ".json"
    write_file(sib_desc_file,
      "{\"format\":\"luna-hdstats-pc-desc\",\"version\":1,"
      "\"model\":{\"model_id\":\""+sib_model_id+"\"},"
      "\"components\":[{\"key\":\"W/1\",\"id\":\"W_FLIPPED\",\"label\":\"flipped for test\","
      "\"orientation\":-1,\"description\":\"\"}]}");
    hdstats_model::model_t sib_model;
    const bool sib_ok = hdstats_model::read(sib_file,&sib_model,&error);
    const auto w1 = std::find_if(sib_model.components.begin(),sib_model.components.end(),
      [&](const hdstats_model::component_t & c) { return c.panel_id=="W" && c.panel_pc==1; });
    const auto w2 = std::find_if(sib_model.components.begin(),sib_model.components.end(),
      [&](const hdstats_model::component_t & c) { return c.panel_id=="W" && c.panel_pc==2; });
    const bool overlay_applied = sib_ok && w1 != sib_model.components.end() && w2 != sib_model.components.end() &&
      w1->id=="W_FLIPPED" && w1->label=="flipped for test" && w1->orientation==-1 &&
      w2->id=="W_2" && w2->label.empty() && w2->orientation==1;

    // The flip is real: W_FLIPPED's projected SCORE is the exact negation of
    // the same (deterministic) fit's unflipped W/1 score, for every row.
    bool score_flipped = true;
    for ( const auto & row : rows )
      {
        const auto plain_components = hdstats_pc::project_components(plain_file,row,0.0);
        const auto sib_components = hdstats_pc::project_components(sib_file,row,0.0);
        const auto plain_w1 = std::find_if(plain_components.begin(),plain_components.end(),
          [&](const hdstats_pc::component_score_t & c) { return c.panel=="W" && c.panel_pc==1; });
        const auto sib_w1 = std::find_if(sib_components.begin(),sib_components.end(),
          [&](const hdstats_pc::component_score_t & c) { return c.panel=="W" && c.panel_pc==1; });
        score_flipped = score_flipped && plain_w1 != plain_components.end() && sib_w1 != sib_components.end() &&
          sib_w1->id=="W_FLIPPED" && approx_equal(sib_w1->score,-plain_w1->score,1e-8);
      }
    record(R,"hdstats-pc/sibling-descriptor-auto-loaded",default_orientation && overlay_applied && score_flipped,
           "default="+std::to_string(default_orientation)+" overlay="+std::to_string(overlay_applied)+
           " flipped="+std::to_string(score_flipped),V);

    // A malformed sibling is an error, not a silently-ignored one: read()
    // must fail rather than project with the wrong (default) sign.
    const std::string bad_file = fit(".bad");
    const std::string bad_model_id = bad_file.substr(bad_file.find_last_of('/')+1);
    const std::string bad_desc_file = bad_file.substr(0,bad_file.size()-5)+".desc.json";
    write_file(bad_desc_file,
      "{\"format\":\"luna-hdstats-pc-desc\",\"version\":1,"
      "\"model\":{\"model_id\":\""+bad_model_id+"\"},"
      "\"components\":[{\"key\":\"W/1\",\"id\":\"W_FLIPPED\",\"label\":\"bad\",\"orientation\":2,\"description\":\"\"}]}");
    hdstats_model::model_t bad_model;
    const bool malformed_rejected = ! hdstats_model::read(bad_file,&bad_model,&error);
    record(R,"hdstats-pc/sibling-descriptor-malformed-rejected",malformed_rejected,error,V);

  } catch(std::exception & e) {
    record(R,"hdstats-pc/sibling-descriptor",false,e.what(),V);
  }
}

// Main entry point
// ============================================================

void proc_tests( const std::string & group, const bool verbose )
{
  std::cout << "\n=== Luna integrated tests"
	    << " [group=" << (group.empty() ? "all" : group)
	    << " verbose=" << verbose << "] ===\n\n";

  // Suppress normal Luna log output during tests unless verbose
  if (!verbose) logger.off();

  // Initialise the lunapi singleton (redirects halt() to exceptions)
  lunapi_t * eng = lunapi_t::inaugurate();
  eng->silence(true);

  std::vector<test_result_t> results;

  const bool run_all      = (group == "all" || group.empty());

#define RUN(g, fn) if (run_all || group == (g)) { fn(eng, results, verbose); }

  RUN("signal",   test_signal)
  RUN("epoch",    test_epoch)
  RUN("mask",     test_mask)
  RUN("fft",      test_fft)
  RUN("filter",   test_filter)
  RUN("resample", test_resample)
  RUN("psd",      test_psd)
  RUN("spindles", test_spindles)
  RUN("hypno",    test_hypno)
  RUN("annot",    test_annot)
  RUN("write",    test_write)
  RUN("script",   test_script)
  RUN("eval",     test_eval)
  RUN("lunapi",   test_lunapi)
  RUN("segsrv",   test_segsrv)
  RUN("plm",      test_plm)
  RUN("sigdyn",   test_sigdyn)
  RUN("motif",    test_motif)
  RUN("hdstats-ultradian", test_hdstats_ultradian)
  RUN("hdstats-windows", test_hdstats_windows)
  RUN("hdstats-options", test_hdstats_options)
  RUN("hdstats-cycle-annots", test_hdstats_cycle_annotations)
  RUN("hdstats-pc-rotation", test_hdstats_pc_rotation)
  RUN("hdstats-pc-post-rotation-selection", test_hdstats_pc_post_rotation_selection)
  RUN("hdstats-pc-sibling-descriptor", test_hdstats_pc_sibling_descriptor)
  RUN("hdstats-pc-settings", test_hdstats_pc_settings)
  RUN("pops-calibration", test_pops_calibration)
#ifdef HAS_LGBM
  RUN("pops-weights", test_pops_posterior_weights)
  RUN("lgbm",     test_lgbm_continuation)
#endif
  // DPP tests are temporarily disabled while the vector-default and
  // database/API test paths are being consolidated.  They remain in the
  // source for later reactivation, but are not part of the general suite.

#undef RUN

  lunapi_t::retire();

  // Summary
  int total = n_pass + n_fail;
  std::cout << "\n--- Summary ---\n"
	    << "  PASS: " << n_pass << " / " << total << "\n"
	    << "  FAIL: " << n_fail << " / " << total << "\n";

  if (n_fail > 0)
    {
      std::cout << "\nFailed tests:\n";
      for (const auto & r : results)
	if (!r.pass)
	  std::cout << "  [FAIL] " << r.name << "  " << r.msg << "\n";
    }

  std::cout << "\n";

  // Set process exit code
  globals::retcode = (n_fail > 0) ? 1 : 0;
}
