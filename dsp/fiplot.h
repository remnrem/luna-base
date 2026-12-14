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

#ifndef __FIPLOT_H__
#define __FIPLOT_H__

#include <vector>
#include <stdint.h>

struct edf_t;
struct param_t;

void fiplot_wrapper( edf_t & edf, const param_t & param,
                     const std::vector<double> * raw = nullptr, const int * sr = nullptr );

struct fiplot_t
{
  // A null timestamp vector denotes regularly spaced samples.
  fiplot_t( const std::vector<double> & x, const std::vector<uint64_t> * tp, double fs,
            double threshold, bool normalize, bool log_power,
            double t_lwr, double t_upr, double t_inc, bool by_cycles,
            double f_lwr, double f_upr, double f_inc, int wavelet_cycles, bool logspace = true,
            bool verbose = false, bool pattern_spectrum = false );
};

#endif
