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

#ifndef __LUNA_HRV_DIAG_H__
#define __LUNA_HRV_DIAG_H__

// Development-only diagnostics for the HRV R-peak path (HRV emit-diag).
//
// Reads the beats the default detector produced and annotates places where it
// has probably gone wrong, for visual review. It changes nothing: neither the
// peaks nor any HRV output. Classes (annotation <prefix><CLASS>, channel = ECG):
//
//   RANGE    RR outside HRV's lwr/upr: HRV imputes it (gap, noise, etc)
//   EXTRA    two in-range intervals that sum to ~one local RR: middle beat spurious
//   TWAVE    an EXTRA (or short-interval) beat soon after a beat, with a QRS
//            slope well below its neighbours': most likely a T wave
//   ECTOPIC  premature beat + pause summing to ~two RRs, rhythm then resumes:
//            a real beat, but not sinus. RR-only, so a candidate: with large
//            abrupt sinus arrhythmia (children) review the waveform
//   MISSED   long interval (~2x local RR) with a QRS-like deflection inside it
//   LONG     long interval without one: real pause, or a beat lost in noise
//   SHORT    short interval not explained by the above
//
// Each annotation carries meta: r (RR / local median), and where relevant
// s (sum of the pair / local median), sl (slope / neighbours' slope), dt (s).

#include <vector>
#include <string>
#include <map>
#include <cstdint>

struct edf_t;
struct rpeaks_t;
struct rpeak_opt_t;

struct hrv_diag_opt_t
{
  hrv_diag_opt_t();

  std::string prefix;    // annotation class prefix

  double rr_lwr, rr_upr; // HRV's absolute RR range (s): outside = RANGE
  int    nbr;            // neighbouring intervals/beats each side for local medians

  double long_r;         // RR / local median above this: MISSED or LONG
  double short_r;        // RR / local median below this: SHORT (if unexplained)

  double extra_s_lwr, extra_s_upr;      // pair sum / median for EXTRA
  // ECTOPIC (short-long pair around beat i+1), relative to the interval before
  // it, as breathing-related swings can be large and abrupt (children):
  double ect_short;                     // r (vs local median) below
  double ect_pre;                       // rr[i] / rr[i-1] below (premature)
  double ect_comp;                      // rr[i+1] / rr[i-1] above (pause)
  double ect_back;                      // |rr[i+2] / rr[i-1] - 1| below (rhythm resumes)
  double ect_s_lwr, ect_s_upr;          // pair sum / local median within

  double t_max_dt;       // TWAVE: at most this long (s) after the previous beat
  double t_slope;        // ... and slope below this fraction of neighbours'
  double slope_win;      // half-window (s) around a beat for its max slope

  double sb_slope;       // MISSED: a deflection inside the interval with slope
                         // above this fraction of the neighbours'
  double sb_edge;        // ... searched away from either beat by this (s)
};

struct hrv_diag_t
{
  // ecg/tp: the slice the detector ran on (pk.R_i index into it)
  hrv_diag_t( edf_t & edf ,
	      const std::string & ch ,
	      const std::vector<double> & ecg ,
	      const std::vector<uint64_t> & tp ,
	      int sr ,
	      const rpeaks_t & pk ,
	      const rpeak_opt_t & ropt ,
	      const hrv_diag_opt_t & opt );

  std::map<std::string,int> counts;   // per class

  void report() const;                // to the log

private:

  void annotate( edf_t & edf , const std::string & ch , const std::string & cls ,
		 uint64_t start , uint64_t stop ,
		 const std::map<std::string,double> & meta );

  const hrv_diag_opt_t & opt;
};

#endif
