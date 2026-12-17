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

#pragma once

#include <complex>
#include <cstddef>
#include <vector>

namespace luna_fft {

using complex = std::complex<double>;

// Borrowed, contiguous storage. All extents are in elements, including for
// complex buffers. A batch consists of consecutive, independent signals.
template<typename T>
struct buffer {
  T *data;
  std::size_t size;
  buffer(T *p, std::size_t n) : data(p), size(n) {}
  template<typename U> buffer(std::vector<U> &v) : buffer(v.data(), v.size()) {}
  template<typename U> buffer(const std::vector<U> &v) : buffer(v.data(), v.size()) {}
};

enum class direction { forward, backward };

const char *version();

// All transforms are unnormalized. Real transforms use n/2+1 complex
// coefficients per signal. Inputs are preserved except for exact C2C aliasing.
void r2c(int n, buffer<const double> in, buffer<complex> out, int count = 1);
void c2r(int n, buffer<const complex> in, buffer<double> out, int count = 1);
void c2c(int n, buffer<const complex> in, buffer<complex> out, direction dir, int count = 1);

// Smallest length >= n that transforms efficiently (only small prime
// factors); use to zero-pad when the exact length is not required.
int good_size(int n);

}
