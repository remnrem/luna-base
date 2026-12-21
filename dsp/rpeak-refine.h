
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

#ifndef __LUNA_RPEAK_REFINE_H__
#define __LUNA_RPEAK_REFINE_H__

// Optional post-detection checks on R-peaks (called at the end of
// dsptools::mpeakdetect2 when enabled in rpeak_opt_t; off by default).
//
//  narrow (rp-narrow=s): drop a peak whose half-amplitude width on the raw
//    ECG (around a local median baseline) is < s seconds (default 0.01) and
//    < 0.5 x the median width of its neighbouring peaks: single-sample
//    spikes, which the band-pass would otherwise turn into QRS-like wavelets
//    (normal R waves are ~15-35 ms wide at half amplitude, PVCs wider),
//    and only if it splits one local RR (as for T-waves, below)
//
//  T-wave (rp-twave=s): drop a peak that (i) follows the previous kept peak
//    by <= rp-twave-rr x the local median RR, (ii) splits one local RR (the
//    intervals before and after sum to 0.7-1.3 x the local median; a
//    premature beat with a compensatory pause sums to ~2 and is kept), and
//    (iii) has a maximum band-passed slope < s x the median slope of its
//    neighbours (Pan-Tompkins' T-wave criterion, with an RR-scaled window)

#include <vector>
#include <cstdint>

struct rpeaks_t;
struct rpeak_opt_t;

struct rpeak_refine_stats_t {
  rpeak_refine_stats_t() : n_narrow(0) , n_twave(0) { }
  int n_narrow , n_twave;
};

rpeak_refine_stats_t rpeak_refine( rpeaks_t & pk ,
				   const std::vector<double> & x ,
				   const std::vector<double> & bpf ,
				   int sr ,
				   const rpeak_opt_t & opt );

#endif
