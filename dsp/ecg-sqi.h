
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
//    flat   : in a contiguous run of at least one second whose range is
//             within half a digital unit
//  per RR interval: clean if both beats are not noisy, no sample between them
//             is clipped or flat, the interval does not span a discontinuity, it is in
//             [rr_lwr, rr_upr] and within [rel_lwr, rel_upr] of the local
//             median RR (+/- rel_n intervals)
//             the upper limit is wide (rel_upr) as gradual changes in rate, e.g.
//             respiratory sinus arrhythmia, can be large; but it is narrower
//             (rel_upr_early) if the interval before or after is short
//             (< rel_lwr), i.e. a pause next to an early beat
//    shape  : similarity of the beat to its neighbours: upper quartile of its
//             correlations (detector band, +/- shape_win s) with the shape_n
//             beats on either side. The upper quartile, not the median, so that
//             two alternating beat types (e.g. bigeminy) still score highly.
//             If the channel's median is low (< shape_min) the detected "beats"
//             have no common QRS: it is probably not an ECG
//
//  summary over [a, b): beats with R in [a, b); samples with tp in [a, b)
//    SNR / SNR10 (median / 10th percentile), WANDER (median), NOISY (fraction
//    of beats), CLIP and FLAT (fractions of samples), CLEAN (fraction of retained time
//    in clean RR intervals; an interval counts toward the window holding its
//    first beat)

//
//  why time is not clean: every sample has one status. Within an RR interval,
//  the first that applies of FLAT, CLIP, NOISE (either beat noisy), OTHER
//  (spans a discontinuity), RR (interval out of range, or differs from the
//  local median); else CLEAN. Samples outside any RR interval are FLAT, CLIP
//  or OTHER. lost[] = fraction of samples with each status, so (whole trace)
//  CLEAN + the lost fractions = 1. dx() names the largest, or OK. RR implies
//  an adequate signal: ectopy/arrhythmia, or missed/extra beats

#include <string>
#include <vector>
#include <cstdint>
#include "intervals/intervals.h"

struct rpeaks_t;

struct ecg_sqi_opt_t {
  ecg_sqi_opt_t()
  {
    noise_lwr = 25; noise_upr = 45;
    qrs_half = 0.06;
    noise_win = 1.0;
    ref_win = 5.0;
    base_win = 1.0;
    snr_min = 10;
    rr_lwr = 0.3; rr_upr = 2.0;
    rel_lwr = 0.7; rel_upr = 1.6; rel_upr_early = 1.3; rel_n = 5;
    shape_win = 0.2; shape_n = 10; shape_min = 0.7;
  }
  double noise_lwr, noise_upr, qrs_half, noise_win, ref_win, base_win, snr_min;
  double rr_lwr, rr_upr, rel_lwr, rel_upr, rel_upr_early;
  int rel_n;
  double shape_win, shape_min;
  int shape_n;
};

enum ecg_sqi_status_t { SQI_IS_CLEAN = 0 , SQI_IS_FLAT , SQI_IS_CLIP , SQI_IS_NOISE , SQI_IS_RR , SQI_IS_OTHER , SQI_N_STATUS };

struct ecg_sqi_sum_t {
  ecg_sqi_sum_t() : nbeats(0), dur(0), snr(-1), snr10(-1), wander(-1), noisy(-1), clip(0), flat(0), clean(0) { }
  int nbeats;
  double dur;      // retained seconds in the window
  double snr, snr10, wander, noisy;  // -1 when there are no beats
  double clip, flat, clean;
  double shape = -1;                    // median over beats; -1 if not available
  double lost[ SQI_N_STATUS ] = { 0 };  // fraction of samples, by ecg_sqi_status_t

  // OK if at least 'th' of samples are clean, else the main reason:
  // FLAT, CLIP, NOISE, IRREG or OTHER. If 'not_ecg' (a property of the
  // channel, see ecg_sqi_t::not_ecg()) then NOT_ECG, unless mainly FLAT or CLIP
  std::string dx( double th , bool not_ecg = false ) const;

  // fraction of time with bad signal: clean + bad() + lost[RR] + lost[OTHER] = 1
  double bad() const { return lost[ SQI_IS_FLAT ] + lost[ SQI_IS_CLIP ] + lost[ SQI_IS_NOISE ]; }
};

struct ecg_sqi_t {

  ecg_sqi_t( const std::vector<double> & x ,
	     const std::vector<uint64_t> & tp ,
	     int sr ,
	     const rpeaks_t & pk ,
	     const std::vector<double> & qrs_amplitudes , // detector band-pass magnitude per retained beat
	     double pmin , double pmax , double unit ,   // header physical range; one digital unit
	     const ecg_sqi_opt_t & opt ,
	     const std::vector<double> & beat_shape = {} ); // from beat_shapes(), per beat; empty if not available

  // per-beat shape similarity, from the detector's band-passed signal; -1 if not available
  static std::vector<double> beat_shapes( const std::vector<double> & filtered , const rpeaks_t & pk ,
					  int sr , const ecg_sqi_opt_t & opt );

  // given a whole-trace summary, do beats lack a consistent shape?
  bool not_ecg( const ecg_sqi_sum_t & whole ) const
  { return whole.nbeats >= 2 * opt.shape_n && whole.shape >= -0.5 && whole.shape < opt.shape_min; }

  bool has_snr;          // false if the sample rate is too low for the noise band

  ecg_sqi_sum_t summarize( uint64_t a , uint64_t b ) const;

  // bad signal: runs of samples with status FLAT, CLIP or NOISE, merged and
  // split at discontinuities
  std::vector<interval_t> bad() const;

  // runs of samples with this status, split at discontinuities
  std::vector<interval_t> intervals( ecg_sqi_status_t ) const;

  // all retained time, split at discontinuities
  std::vector<interval_t> segments() const { return runs( std::vector<char>( n , 1 ) , 1 ); }

  // per beat
  std::vector<double> snr, wander, shape;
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
  std::vector<char> flat;    // per sample
  std::vector<char> status;  // per sample: ecg_sqi_status_t
  std::vector<interval_t> runs( const std::vector<char> & b , char v ) const;
  int n;
  bool gap_between( int i , int j ) const;  // discontinuity between samples i < j
};

#endif
