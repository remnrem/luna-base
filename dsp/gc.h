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

#ifndef __GC_H__
#define __GC_H__

#include "stats/Eigen/Dense"
#include <map>
#include <vector>

struct edf_t;
struct param_t;
struct signal_list_t;

void gc_wrapper( edf_t & edf , param_t & param );
  
struct gc_t { 
  
  gc_t( const Eigen::MatrixXd & X ,
	const signal_list_t & signals ,
	double sr ,             // sample rate (Hz; may be below 1)
	int timewin ,           // window in samples; ignored if runs given, else must be > 0
	int order ,             // model order in lags
	const std::vector<double> * frqs = NULL , 
	int compute_bic = 0 ,
	const bool outputs = true, const std::vector<int> * runs = nullptr, bool ols = false,
	const std::vector<std::vector<bool>> * allowed = nullptr,  // [i][j], i<j: fit only these pairs (default all)
	bool spectral_only = false
	);
  
  // time-domain
  double y2x, x2y;
  
  // BIC-determined model order
  double bic = 0;
  int bic_order = 0;

  // frequency-stratified  
  std::map<double,double> tf_y2x, tf_x2y;

  struct scores_t {
    double x2y;
    double y2x;
    double net() const { return x2y - y2x; }
  };

  struct pair_t {
    scores_t scores{};
    scores_t ols_scores{};
    int df1 = 0, df2 = 0;
    std::map<double, scores_t> spectrum;
    double bic;
    int bic_order;
  };

  std::map<std::pair<int, int>, pair_t> pairs;

};



struct armorf_t {
  armorf_t() = default;
  armorf_t(const Eigen::MatrixXd &, const std::vector<int> &, int);

  armorf_t( const Eigen::MatrixXd & X , 
	    const int Nr , 
	    const int Nl , 
	    const int p ) ;
  
  Eigen::MatrixXd coeff;
  Eigen::MatrixXd E;
  Eigen::MatrixXd K;
  
};



#endif
