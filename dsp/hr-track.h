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

#ifndef __LUNA_HR_TRACK_H__
#define __LUNA_HR_TRACK_H__

//
// Heart rate as a regularly sampled track on the recording clock (HRV add=).
//
// Instantaneous HR(t): a natural cubic spline through 60 / RR_i placed at each
// interval's midpoint (or, with step, 60 / RR_i held over [R_i, R_i+1), which
// attenuates fast modulation more: ~sinc^2 vs ~sinc of f x RR). RR intervals failing the range or local-median checks are not
// used; their stretches are bridged (linearly between the neighbouring valid
// values, so the track never drops to zero) and counted as uncovered.
//
// HR(t) is averaged exactly over short bins on a fine internal grid (fs_fine
// Hz, an integer multiple of the output rate), low-passed with a zero-phase
// Kaiser FIR (unit DC gain; cutoff from the median heart rate unless given,
// see lp_used) and read off at each
// output sample grid.centre(j) -- the same grid as PSD add band tracks with
// EPOCH inc=<inc>.
//
// Quality is judged separately from the filter: coverage is the
// fraction of a cov_win window (centred on each sample) with valid RR, and
// long uncovered stretches plus low-coverage samples form the 'bad'
// intervals -- so a single bridged beat is not flagged, a cluster of them is.
//

#include <vector>
#include <cstdint>

#include "dsp/track-grid.h"
#include "intervals/intervals.h"

enum { INTERP_STEP = 0 , INTERP_SPLINE = 1 };

struct hr_track_opt_t {
  int fs_fine;          // internal grid rate (Hz): integer, fs_fine * inc integer (see fine_rate())
  double lp;            // low-pass cutoff (Hz, -6 dB point); 0 = from the data (see lp_used)
  double tw;            // transition width (Hz): flat to lp - tw/2, stop-band from lp + tw/2; 0 = lp / 2
  double ripple;        // Kaiser ripple (0.01 = 40 dB stop-band)
  double rr_lwr;        // valid RR range (s)
  double rr_upr;
  double rel_lwr;       // RR / local median below this is invalid (extra beat)
  double rel_upr;       // RR / local median above this is invalid (missed beat)
  int rel_n;            // neighbours on each side for the local median
  double max_gap;       // longest uncovered stretch (s) not flagged bad
  double guard;         // RR intervals within this margin (s) of a long gap are also invalid
  double cov_win;       // window (s) for coverage: fraction of it with valid RR (QC only, not the HR values)
  double min_cov;       // samples with lower coverage are flagged bad
  int interp;           // HR(t) between beats: INTERP_SPLINE (natural cubic through 60/RR at
                        // RR midpoints; default) or INTERP_STEP (60/RR held over each interval)
};

struct hr_track_t {

  hr_track_t( const std::vector<uint64_t> & R_t ,
	      const track_grid_t & grid ,
	      const hr_track_opt_t & opt );

  std::vector<double> hr;          // grid.n samples (bpm)
  std::vector<double> cov;         // grid.n samples, fraction of the cov_win window covered by valid RR
  std::vector<interval_t> bad;     // merged bad intervals (time-points)

  // summaries (for the log)
  int n_beats;
  int n_extra;      // beats dropped as extra detections (merged into one interval)
  int n_rr;
  int n_rr_range;   // failing lwr/upr
  int n_rr_rel;     // in range, failing the local-median ratio check
  int n_rr_guard;   // otherwise valid, but within the guard margin of a long gap
  double bad_sec;
  double longest_gap_sec;
  int n_bad_samples;
  int n_taps;       // FIR length

  // low-pass actually used: by default -6 dB at half the median heart rate
  // (beats are the samples: faster modulation cannot be recovered) with tw =
  // lp/2, i.e. flat to 0.375 x HR and stop-band from 0.625 x HR, which also
  // blocks the beat-sampling images of everything in the pass-band; capped so
  // the stop-band starts at or below the track's Nyquist (0.5 / inc)
  double median_hr;   // bpm, from valid RR
  double lp_used , tw_used;
  bool capped;        // default cutoff lowered to the track's Nyquist

  // smallest integer rate >= max(4 Hz, 4 samples per output sample) on which
  // the output grid falls exactly (rate * inc integer); 0 if none
  static int fine_rate( double inc_sec );

};

#endif
