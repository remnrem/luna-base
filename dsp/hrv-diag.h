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
// Annotates RR and waveform patterns for visual review using the detected beats.
// Intervals crossing gaps in retained samples are skipped.
// Classes (annotation <prefix><CLASS>, channel = ECG):
//
//   RANGE            RR outside HRV's lwr/upr
//   SPLIT_RR         two short intervals that together span about one local RR
//   EARLY_LOW_SLOPE  early detection with a shallow band-passed deflection
//   ECTOPIC          premature beat and pause summing to about two local RRs
//   MISSED           long RR with a QRS-like deflection inside it
//   LONG             long RR without a QRS-like deflection
//   SHORT            short RR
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

  double split_s_lwr, split_s_upr;      // pair sum / median for SPLIT_RR
  // ECTOPIC (short-long pair around beat i+1), relative to the interval before
  // it, as breathing-related swings can be large and abrupt (children):
  double ect_short;                     // r (vs local median) below
  double ect_pre;                       // rr[i] / rr[i-1] below (premature)
  double ect_comp;                      // rr[i+1] / rr[i-1] above (pause)
  double ect_back;                      // |rr[i+2] / rr[i-1] - 1| below (rhythm resumes)
  double ect_s_lwr, ect_s_upr;          // pair sum / local median within

  double early_max_dt;   // EARLY_LOW_SLOPE: at most this long (s) after the previous beat
  double low_slope;      // ... and slope below this fraction of neighbours'
  double slope_win;      // half-window (s) around a beat for its max slope

  double sb_slope;       // MISSED: a deflection inside the interval with slope
                         // above this fraction of the neighbours'
  double sb_edge;        // ... searched away from either beat by this (s)
};

struct hrv_diag_t
{
  // bpf/tp: the detector's filtered signal and corresponding timepoints
  hrv_diag_t( edf_t & edf ,
	      const std::string & ch ,
	      const std::vector<double> & bpf ,
	      const std::vector<uint64_t> & tp ,
	      int sr ,
	      const rpeaks_t & pk ,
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
