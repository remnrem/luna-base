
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

#ifndef __LUNA_ECG_SQI_H__
#define __LUNA_ECG_SQI_H__

// ECG signal-quality index (HRV sqi): per-beat and per-sample measures,
// computed on a channel and its detected R-peaks, summarised over any
// time window (whole retained trace, or each epoch).
//
//  per beat k:
//    snr    : QRS size / local noise
//             QRS size = median |band-passed (detector band) value| at R over
//             beats within +/- ref_win s; noise = RMS of the noise-band
//             (25-45 Hz) signal within +/- noise_win s of the beat, excluding
//             +/- qrs_half s around every detected beat
//    wander : SD of the 1-s moving average over +/- ref_win s / QRS size
//    noisy  : snr < snr_min
//  per sample:
//    clipped: in a run (>= max(3, 20 ms) samples) at a rail, i.e. within half
//             a digital unit of the header's physical min/max, or of the
//             observed min/max of the trace (amplifier saturation inside the
//             EDF range)
//  per RR interval: clean if both beats are not noisy, no sample between them
//             is clipped, the interval does not span a discontinuity, it is in
//             [rr_lwr, rr_upr] and within [rel_lwr, rel_upr] of the local
//             median RR (+/- rel_n intervals)
//
//  summary over [a, b): beats with R in [a, b); samples with tp in [a, b)
//    SNR / SNR10 (median / 10th percentile), WANDER (median), NOISY (fraction
//    of beats), CLIP (fraction of samples), CLEAN (fraction of retained time
//    in clean RR intervals; an interval counts toward the window holding its
//    first beat)

#include <vector>
#include <cstdint>
#include "intervals/intervals.h"

struct rpeaks_t;
struct rpeak_opt_t;

struct ecg_sqi_opt_t {
  ecg_sqi_opt_t()
  {
    noise_lwr = 25; noise_upr = 45;
    qrs_half = 0.06;
    noise_win = 1.0;
    ref_win = 5.0;
    base_win = 1.0;
    snr_min = 5;
    clip_pad = 0.25;
    rr_lwr = 0.3; rr_upr = 2.0;
    rel_lwr = 0.7; rel_upr = 1.3; rel_n = 5;
  }
  double noise_lwr, noise_upr, qrs_half, noise_win, ref_win, base_win, snr_min, clip_pad;
  double rr_lwr, rr_upr, rel_lwr, rel_upr;
  int rel_n;
};

struct ecg_sqi_sum_t {
  ecg_sqi_sum_t() : nbeats(0), dur(0), snr(-1), snr10(-1), wander(-1), noisy(-1), clip(0), clean(0) { }
  int nbeats;
  double dur;      // retained seconds in the window
  double snr, snr10, wander, noisy;  // -1 when there are no beats
  double clip, clean;
};

struct ecg_sqi_t {

  ecg_sqi_t( const std::vector<double> & x ,
	     const std::vector<uint64_t> & tp ,
	     int sr ,
	     const rpeaks_t & pk ,
	     const rpeak_opt_t & ropt ,
	     double pmin , double pmax , double unit ,   // header physical range; one digital unit
	     const ecg_sqi_opt_t & opt );

  bool has_snr;          // false if the sample rate is too low for the noise band

  ecg_sqi_sum_t summarize( uint64_t a , uint64_t b ) const;

  // noisy beats (from midway to the previous beat to midway to the next, at
  // most noise_win each side) and clipped runs (+/- clip_pad), merged; split
  // at discontinuities
  std::vector<interval_t> bad() const;

  // per beat
  std::vector<double> snr, wander;
  std::vector<bool> noisy;
  std::vector<bool> clean;   // per RR interval (beat k to k+1)
  std::vector<double> rr;    // seconds, per RR interval

 private:
  ecg_sqi_opt_t opt;
  int sr;
  const std::vector<uint64_t> & tp;
  std::vector<uint64_t> rt;  // beat times
  std::vector<int> ri;       // beat sample indices
  std::vector<char> clipped; // per sample
  int n;
  bool gap_between( int i , int j ) const;  // discontinuity between samples i < j
};

#endif
