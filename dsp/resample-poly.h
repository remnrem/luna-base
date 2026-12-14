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

#ifndef __RESAMPLE_POLY_H__
#define __RESAMPLE_POLY_H__

#include <vector>

// Polyphase evaluation of libsamplerate's sinc converters (fastest,
// medium, best).  It reproduces libsamplerate's arithmetic for a single
// src_simple() call: the same coefficient tables and 12-bit fixed-point
// filter positions, the same double-precision input-position accumulator,
// zero history before the first sample, zero padding after the last, and
// the same left/right summation order.  The interpolated taps for each
// distinct filter phase are computed once per call rather than per output
// sample, and four output samples are accumulated in parallel.
//
// Internal to dsptools::resample() (dsp/resample.cpp): call that instead.

namespace dsptools
{

  enum class poly_status { done , declined , short_output };

  // in      : input samples (float, as passed to libsamplerate)
  // n_in    : number of input frames libsamplerate would see (>= in.size();
  //           frames past in.size() are zeros)
  // ratio   : sr2 / sr1
  // n2      : number of output samples requested
  // out     : filled with n2 samples when the result is 'done'
  //
  // 'declined' : not handled here (non-sinc converter, extreme downsampling,
  //              too many distinct phases); use libsamplerate instead
  // 'short_output' : libsamplerate would stop before n2 samples

  poly_status resample_poly( const std::vector<float> & in , long n_in ,
			     double ratio , long n2 , int converter ,
			     std::vector<float> & out );

}

#endif
