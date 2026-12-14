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

#ifndef __NARROWBAND_GAUSSIAN_FILTER_H__
#define __NARROWBAND_GAUSSIAN_FILTER_H__

#include <vector>
#include "fftw/transform.h"
#include "stats/Eigen/Dense"

struct narrow_gaussian_t
{
  static Eigen::VectorXd filter( const Eigen::VectorXd & d , int sr, double f , double fwhm );
  static std::vector<double> filter( const std::vector<double> & , int sr, double f , double fwhm );
  static std::vector<double> filter( luna_fft::buffer<const double> , int sr , double f , double fwhm );
};

#endif
