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

#ifndef __LUNA_DSP_IIR_H__
#define __LUNA_DSP_IIR_H__

#include <vector>

#include "fftw/transform.h"
#include "stats/Eigen/Dense"

struct edf_t;
struct param_t;

namespace dsptools { 
  
  void apply_iir( edf_t & edf , param_t & param );
  
  Eigen::MatrixXd butterworth( const Eigen::MatrixXd & X , int order , int fs, double f1, double f2 );

}


enum iir_type_t {
  BUTTERWORTH_LOWPASS ,
  BUTTERWORTH_HIGHPASS ,
  BUTTERWORTH_BANDPASS ,
  BUTTERWORTH_BANDSTOP , 
  CHEBYSHEV_LOWPASS ,
  CHEBYSHEV_HIGHPASS ,
  CHEBYSHEV_BANDPASS ,
  CHEBYSHEV_BANDSTOP
};

struct iir_t {

  // Order is the digital order. Band-pass and band-stop require an even order.
  // After order: fs, f1[, f2] for Butterworth;
  // epsilon, fs, f1[, f2] for Chebyshev type I.
  void init( iir_type_t type, int order, double p1, double p2, double p3 = 0, double p4 = 0 );

  // Successive calls continue filtering from the current state.
  std::vector<double> apply( const std::vector<double> & x );
  std::vector<double> apply( luna_fft::buffer<const double> x );
  Eigen::VectorXd apply( const Eigen::VectorXd & x );
  Eigen::VectorXf apply_bwlp_f( const Eigen::VectorXf & x );

private:
  struct section_t {
    double b0, b1, b2, a1, a2;
    double state1 = 0, state2 = 0;
  };
  std::vector<section_t> sections;

  void require_filter() const;
  double apply_sample( double x );
};


#endif

