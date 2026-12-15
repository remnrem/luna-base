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

#include "suds.h"

#include "param.h"
#include <vector>
#include <map>
#include <set>
#include <iomanip>

#include "helper/helper.h"
#include "helper/logger.h"
#include "db/db.h"

#include "dirent.h"

#include "stats/eigen_ops.h"
#include "stats/lda.h"
#include "stats/statistics.h"
#include "miscmath/miscmath.h"
#include "miscmath/crandom.h"

#include "edf/edf.h"
#include "edf/slice.h"


extern logger_t logger;

extern writer_t writer;


//
// library version
//


//
// Signals
//

int suds_t::ns;

//
// Run modes
//

// 0, 1, 2, 3  = SUDS, SOAP, RESOAP, PLACE
int suds_t::soap_mode = 0; 

//
// LDA/QDA
//

bool suds_t::qda = false;

//
// Model specification
//

suds_model_t suds_t::model;
std::map<std::string,suds_feature_t> suds_model_t::lab2ftr;
std::map<suds_feature_t,std::string> suds_model_t::ftr2lab;

//
// training library bank
// optionally, a second weight-trainer library wbank
//


// number of SVD components to extract
int suds_t::nc = 0;

// numebr of features
int suds_t::nf = 0;

// fixed spectral slope parameters
std::vector<double> suds_t::slope_range{ 30.0 , 45.0 } ;
double suds_t::slope_th  = 3;

// SOAP-update threshold
// (of final prediction, of indiv trainer predictions)
double suds_t::soap_global_update_th = -1;
double suds_t::soap_update_th = -1;

// +5 : if stage has << 5 high confidence epochs, then leave as is
// -5 : if stage has << 5 high confidence epochs, set all to missing (i.e. drop that stage)
int suds_t::soap_update_min_epochs = 5;
int suds_t::soap_global_update_min_epochs = 5;


//
// PSD parameters (by default Welch)
//

bool suds_t::use_seg_median;
double suds_t::lwr;
double suds_t::upr;
double suds_t::spectral_resolution;

// ignore for now
bool suds_t::use_mtm; 
double suds_t::mt_tw = 15;
int suds_t::mt_nt = 2 * suds_t::mt_tw - 1 ; 

int suds_t::trim_wake_epochs = -1; 

//
// Hjorth 95% confidence intervals (per channel) from trainers
//

Eigen::ArrayXd suds_t::hjorth1_lwr95;
Eigen::ArrayXd suds_t::hjorth1_upr95;

Eigen::ArrayXd suds_t::hjorth2_lwr95;
Eigen::ArrayXd suds_t::hjorth2_upr95;

Eigen::ArrayXd suds_t::hjorth3_lwr95;
Eigen::ArrayXd suds_t::hjorth3_upr95;

double suds_t::hjorth_outlier_th = 5;


//
// Trainer weighting schemes
//

bool suds_t::use_kl_weights;
bool suds_t::use_soap_weights;
bool suds_t::use_maxpp_weights;
bool suds_t::use_repred_weights;
bool suds_t::use_median_repred_weights;
bool suds_t::use_mcc;
bool suds_t::use_5class_repred;
bool suds_t::use_rem_repred;
double suds_t::wgt_percentile;
int suds_t::wgt_exp;
bool suds_t::equal_wgt_in_selected;
bool suds_t::use_best_guess = true;
// misc
bool suds_t::wgt_mean_normalize;
double suds_t::wgt_mean_th;
bool suds_t::wgt_flip;
bool suds_t::cheat;

std::string suds_t::single_trainer = "";
std::string suds_t::single_wtrainer = "";
bool suds_t::ignore_target_priors = false;

//
// Normalization options
//
bool suds_t::standardize_X = true;
bool suds_t::standardize_U = false;
bool suds_t::robust_standardization = false;
double suds_t::winsor1 = 0;
double suds_t::winsor2 = 0;
std::vector<double> suds_t::outlier_ths;

//
// Trainer selection
//

int suds_t::required_epoch_n = 5;
int suds_t::max_epoch_n = -1;
int suds_t::equalize_stages = 0;
double suds_t::required_comp_p = 0.05;
double suds_t::betwithin_ratio = -1 ; 
bool suds_t::self_classification = false;
double suds_t::self_classification_prob = 99;
double suds_t::self_classification_kappa = 0;
bool suds_t::use_fixed_trainer_req;
std::vector<int> suds_t::fixed_trainer_req;

//
// Stage labels
//

// 5 -> N1, N2, N3, R, W
// 3 -> NR, R, W (3-stage)
int suds_t::n_stages = 5; 
std::vector<std::string> suds_t::labels;
std::vector<std::string> suds_t::labels3;
std::vector<std::string> suds_t::labels5;
std::vector<std::string> suds_t::labelsR;

// first classify NR/R/W then N1/N2/N3 if NR is most likely
//  i.e. to avoid R < NR being selected as R just reflecting fact that
//       there are more NR classes
bool suds_t::pick3then5;


//
// Trainer IDs
//

int suds_t::fake_ids = 1 ;
std::string suds_t::fake_id_root;

//
// Output options
//

bool suds_t::verbose = false;
bool suds_t::epoch_lvl_output = false;
bool suds_t::one_by_one = false;
std::string suds_t::eannot_file = "";
bool suds_t::eannot_ints = false;
std::string suds_t::eannot_prepend = "";
bool suds_t::mem_annot = true;
std::string suds_t::mat_dump_file = "";


//
// Elapsed sleep prior model
//

Eigen::MatrixXd suds_t::ES_probs;
std::vector<double> suds_t::ES_mins;

bool suds_t::flat_priors;
std::vector<double> suds_t::fixed_priors;


void suds_t::set_options( param_t & param )
{
  
  // LDA vs QDA (default)?
  if ( param.has( "lda" ) )
    qda = ! Helper::yesno( param.value( "lda" ) ) ; 
  else if ( param.has( "qda" ) )
    qda = Helper::yesno( param.value( "qda" ) ) ;
  
  if ( qda ) logger << "  using QDA for primary predictions\n";
  else logger << "  using LDA for primary predictions\n";

  // use SOAP to fix up predictions? of indiv trainers and/or globally (on final prediction set)?
  if ( param.has( "soap1" ) )
    {
      std::vector<double> p = param.dblvector( "soap1" );
      if ( p.size() != 2 ) Helper::halt( "requires soap1=th,n" );
      soap_update_th = p[0];
      soap_update_min_epochs = round( p[1] );
    }

  if ( param.has( "soap" ) )
    {
      std::vector<double> p = param.dblvector( "soap" );
      if ( p.size() != 2 ) Helper::halt( "requires soap=th,n" );
      soap_global_update_th = p[0];
      soap_global_update_min_epochs = round( p[1] );
    }

  // spectral resolution for Welch
  spectral_resolution = param.has( "segment-sec" ) ? 1 / param.requires_dbl( "segment-sec" ) : 0.25;
  
  // flat priors?
  flat_priors = param.has( "flat-priors" );
  
  // trim leading/trailing wake? -1 means no, otherwise keep N epochs before/after first/final sleep 
  if ( param.has( "trim" ) ) trim_wake_epochs = param.requires_int( "trim" );

  // apply final elapsed stage model; if passed '.', then ignore
  
  // fixed priors?
  fixed_priors.clear();
  if ( param.has( "fixed-priors" ) )
    fixed_priors = param.dblvector( "fixed-priors" ) ;
  
  // store target (for subsequent SOAP updates?)
  
  // require p<T for each component, in oneway ANOVA a/ stage ( default = 1 );
  required_comp_p = param.has( "pc" ) ? param.requires_dbl( "pc" ) : 0.01;
  if ( param.has( "all-c" ) ) required_comp_p = 99;
  
  // within/total variance ratio
  betwithin_ratio = param.has( "within" ) ? param.requires_dbl( "within" ) : -1 ;
  
  // // smoothing factor (multiple of SD)
  // denoise_fac = param.has( "lambda" ) ? param.requires_dbl( "lambda" ) : 2 ; 
  
  // epoch-level outlier removal for trainers
  if ( param.has( "th" ) ) outlier_ths = param.dblvector( "th" );
  
  // require posterior > threshold rather than most likely call
  self_classification_prob = param.has( "self-prob" ) ? param.requires_dbl( "self-prob" ) : 99;
  
  // require this individual level kappa for self-prediction to keep a trainer
  self_classification_kappa = param.has( "self-kappa" ) ? param.requires_dbl( "self-kappa" ) : 0;
  
  // self-classification threshold? only use trainer epochs where self-classification == observed score
  self_classification =  param.has( "self-kappa" ) || param.has( "self-prob" )  ; 

  // must be within X SD units of trainer distribution for target epoch to be included 
  hjorth_outlier_th = param.has( "th-hjorth" ) ? param.requires_dbl( "th-hjorth" ) : 5 ;
  
  standardize_X  = param.has( "norm-X" ) ? Helper::yesno( param.value( "norm-X" ) ) : true ;
  standardize_U  = param.has( "norm-U" ) ? Helper::yesno( param.value( "norm-U" ) ) : false ;
  
  // use a robust scaler
  robust_standardization = param.has( "robust" );
  // and winsorization (winsor quantiles, q and 1-q)
  if ( robust_standardization )
    {
      std::vector<double> ww = param.dblvector( "robust" );
      if ( ww.size() > 2 ) Helper::halt( "robust requires 1 or 2 numeric args, but found: " + Helper::int2str( (int)ww.size() ) + " values" ); 
      winsor1 = ww.size() == 0 ? 0 : ww[0];
      winsor2 = ww.size() == 2 ? ww[1] : 0 ;
      if ( winsor1 < 0 || winsor1 > 1 ) Helper::halt( "robust parameter(s) should be between 0 and (e.g.) 0.1" );
      if ( winsor1 > 0.5 ) winsor1 = 1 - winsor1;
      
      if ( winsor2 < 0 || winsor2 > 1 ) Helper::halt( "robust parameter(s) should be between 0 and (e.g.) 0.1" );
      if ( winsor2 > 0.5 ) winsor2 = 1 - winsor1;
      
    }
  
  // how to combine predictions across trainers?  by default, use weighted PP (rather than set max to 1 vs 0)
  use_best_guess = param.has( "best-guess" ) ? Helper::yesno( param.value( "best-guess" ) ) : false;
  
  // if target staging present, ignore ; e.g. if it is all 'UNKNOWN'
  ignore_target_priors = param.has( "ignore-prior" );
  
  //
  // Weights 
  //
  
  // weights: take top N % (if 0 use all) based on the weighting
  wgt_percentile = param.has( "wgt-pct" ) ? param.requires_dbl( "wgt-pct" ) : 0 ;
  if ( wgt_percentile < 0 || wgt_percentile > 100 ) Helper::halt( "wgt-pct should be between 0 and 100" );
  
  // among selected, (pct) weight equally
  equal_wgt_in_selected = param.has( "wgt-equal" );
  
  // instead of normalizing to 0..1 range, X / mean( X ) 
  wgt_mean_normalize = param.has( "wgt-mean" );    

  // threshold on the means (only take above average scorers, default = 1) 
  wgt_mean_th = ( param.has( "wgt-mean" ) && ! param.empty( "wgt-mean" ) ) ? param.requires_dbl( "wgt-mean" ) : 1 ;

  if ( wgt_mean_normalize && ( wgt_percentile > 0 || equal_wgt_in_selected  ) ) 
    Helper::halt( "cannot specify wgt-pct and/or wgt-equal and wgt-mean together" );
  
  // exponential on weight
  wgt_exp = param.has( "wgt-exp" ) ? param.requires_int( "wgt-exp" ) : 0 ;
  if ( wgt_exp < 0 ) Helper::halt( "wgt-exp must be a positive integer, but found: " + Helper::dbl2str( wgt_exp ) );
  
  if ( param.has( "wgt-exp" ) && ( wgt_mean_normalize || ( wgt_percentile > 0 || equal_wgt_in_selected  ) ) )
    Helper::halt( "cannot specify wgt-exp along with pct, or wgt-mean" );
  
  // wgt1: (do not) use backskip re-weighting
  use_repred_weights = param.has( "wgt-repred" ) ? Helper::yesno( param.value( "wgt-repred" ) ) : true ;
  
  // use median (not mean) repred weights for multiple w-trainers
  use_median_repred_weights = param.has( "wgt-repred-median" );
  
  // use MCC instead of kappa for weighting
  use_mcc = param.has( "wgt-mcc" );
    
  // repred uses 5 classes, not NRW
  use_5class_repred = param.has( "wgt-5" );
    
  // repred uses only REM vs non-REM
  use_rem_repred = param.has( "wgt-rem" ) ;

  // wgt2: use kl_weights
  use_kl_weights = param.has( "wgt-kl" ) ? Helper::yesno( param.value( "wgt-kl" ) ) : false ;

  // SOAP-weights? 
  use_soap_weights = param.has( "wgt-soap" ) ? Helper::yesno( param.value( "wgt-soap" ) ) : false ; 
  if ( use_soap_weights ) use_repred_weights = false;
  
  // MAXPP-weights? 
  use_maxpp_weights = param.has( "wgt-maxpp" ) ? Helper::yesno( param.value( "wgt-maxpp" ) ) : false ; 
  if ( use_maxpp_weights ) use_repred_weights = false;
  
  // turn off 3-then-5 classification
  pick3then5 = param.has( "pick-3-5" ) ? Helper::yesno( param.value( "pick-3-5" ) ) : true ;
    
  // allow cheating (trainer is target)
  cheat = param.has( "cheat" );
    
  // only pick 1 trainer of all db (i.e. for testing purposes w/ mat /verbose output    
  single_trainer = param.has( "single-trainer" ) ? param.value( "single-trainer" ) : "" ;
  single_wtrainer = param.has( "single-wtrainer" ) ? param.value( "single-wtrainer" ) : "" ;

  // debug code: flip weights
  wgt_flip = param.has( "wgt-flip" );
    
  // NR/R/W or N1/N2/N3/R/W classification?
  n_stages = param.has( "3-stage" ) ? 3 : 5;

  labels5 = { "N1" , "N2" , "N3" , "R" , "W" };
  labels3 = { "NR" , "R" , "W" };
  labelsR = { "R" , "NOT" }; // just for repred special case
  
  if ( n_stages == 3 )
    labels = labels3;
  else
    labels = labels5;
    
  // by default, requires at least 5 of each 5 epochs to include a trainer
  required_epoch_n = 10;
  if ( param.has( "req-epochs" ) ) required_epoch_n = param.requires_int( "req-epochs" );
  
  max_epoch_n = -1;
  if ( param.has( "max-epochs" ) ) max_epoch_n = param.requires_int( "max-epochs" );

  // enfore the same # of each epoch 
  // (i.e. drop to the min) 
  equalize_stages = param.has( "equalize-stages" ) ? param.requires_int( "equalize-stages" ) : 0 ; 
  
     
  // select /exactly/ N epochs (at random) from each stage/trainer
  // N1, N2, N3, REM, W (or 3 stages if with have '3-stage'
  use_fixed_trainer_req = param.has( "fixed-epochs" );
  if ( use_fixed_trainer_req )
    {
      fixed_trainer_req = param.intvector( "fixed-epochs" );
      if ( fixed_trainer_req.size() != n_stages )
	Helper::halt( "requiring fixed-epochs=N1,N2,N3,R,W, or NR/R/W epoch counts" );
    }
  
  // swap in fake IDs to SUDS db:  if ids=suds, then suds_0001, suds_0002, suds_0003 etc
  if ( ! param.has( "ids" ) )
    fake_ids = 0; // was set to 1 above (but we can't reset here, as is incremented when used)       
  else
    fake_id_root = fake_ids ? param.value( "ids" ) : "";
  
  verbose = param.has( "verbose" );
  
  // use MTM instead of Welch  : sets 'tw' , and # tapers = 2*tw-1 , e.g. mtm=15
  use_mtm = param.has( "mtm" );
  mt_tw = use_mtm ? param.requires_int( "mtm" ) : 0 ;
  mt_nt = 2 * mt_tw - 1 ; 
    
  // ultra verbose -- add each TRAINER one at a time and report kappa/MCC
  one_by_one = param.has( "1x1" );
  
  epoch_lvl_output = param.has( "epoch" );
  
    
  //
  // Welch param
  //
  
  use_seg_median = ! param.has( "seg-mean" );
  
  // default 'lwr' and 'upr' for SPEC (if not specified
  // otherwise in the model)
  
  lwr = param.has( "lwr" ) ? param.requires_dbl( "lwr" ) : 0.5;
  upr = param.has( "upr" ) ? param.requires_dbl( "upr" ) : 45;
  
  
  //
  // Annotation outputs
  //
  
  eannot_file = param.has( "eannot" ) ? param.value( "eannot" ) : "" ;

  // unless 'eannot' specified, always add predicted stages to in-memory annots
  mem_annot = ! param.has( "eannot" ) ;
  
  eannot_ints = param.has( "stage-numbers" );
  
  eannot_prepend = param.has( "prefix" ) ? ( param.value( "prefix" ) + "_" ) : "s" ;
  
  // sW, sN1, sN2, sN3, sR, s?
  
  // this only works in single-trainer mode
  // shows both predictions:    target | trainer
  //                            trainer | target
  mat_dump_file = param.has( "mat" ) ? param.value( "mat" ) : "" ;
  
  if ( mat_dump_file != "" && single_trainer == "" ) 
    Helper::halt( "can only specifiy verbose 'mat' output in single-trainer or soap mode" ); 
  
}



//
// Primary entry-point for MAKE-SUDS
//



//
// fit LDA, i.e. after reloading 
//

void suds_indiv_t::fit_qlda()
{

  if ( suds_t::qda )
    {
      qda_t qda( y , U );     
      qda_model = qda.fit( suds_t::flat_priors );
    }
  else
    {
      lda_t lda( y , U );
      lda.silent = true;
      lda_model = lda.fit( suds_t::flat_priors );
    }
  
}


//
// make predictions given a trainer's data & model
//

posteriors_t suds_indiv_t::predict( const suds_indiv_t & trainer , const bool use_qda , double * cancor_u , double * cancor_vw )
{
  
  //
  // Project target (this) into trainer space:   U_targ = X_targ * V_trainer * D_trainer^{-1} 
  // subsetting to # of columns
  //
  
  // std::cout << " this    : " <<         id << " nc = " <<         nc << " " <<         W.size() << "\n";
  // std::cout << " trainer : " << trainer.id << " nc = " << trainer.nc << " " << trainer.W.size() << "\n";

  Eigen::MatrixXd trainer_DW = Eigen::MatrixXd::Zero( trainer.nc , trainer.nc );  
  
  for (int i=0;i< trainer.nc; i++)
    trainer_DW(i,i) = 1.0 / trainer.W[i];
  
  // target's projected U matrix, given trainer V and W 

  Eigen::MatrixXd U_projected = X * trainer.V * trainer_DW;
  
  //
  // Canonical correlation of U or V between target and trainer ? 
  //

  if ( cancor_u != NULL || cancor_vw != NULL )
    {

      Eigen::IOFormat fmt1( Eigen::StreamPrecision, Eigen::DontAlignCols );

      Eigen::MatrixXd DW = Eigen::MatrixXd::Zero( nc , nc );

      for (int i=0;i< nc; i++)
	DW(i,i) = 1.0 / W[i];
      
      if ( cancor_u != NULL )
	{
	  Eigen::VectorXd CCAU = eigen_ops::canonical_correlation( U , U_projected );
	  *cancor_u = CCAU.mean();
	  //std::cout << "CCAU " << CCAU.sum() << "\t" << CCAU.transpose() << "\n";
	}

      if ( cancor_vw != NULL )
	{
	  Eigen::VectorXd CCA = eigen_ops::canonical_correlation( V * DW , trainer.V * trainer_DW );
	  *cancor_vw = CCA.mean();
	  //std::cout << "CCA " << CCA.sum() << "\t" << CCA.transpose() << "\n";
	}
    }
  
  
  //
  // Normalize PSC?
  //

  if ( suds_t::standardize_U ) 
    {
      if ( suds_t::robust_standardization )
	eigen_ops::robust_scale( U_projected , true , true , suds_t::winsor2 );
      else
	eigen_ops::scale( U_projected , true , true );
    }


  //
  // smooth U (projected) [ nope - this is now only done at feature level ] 
  //
  
  // if ( suds_t::denoise_fac > 0 ) 
  //   for (int j=0; j< trainer.nc; j++)
  //     {
  // 	double sd = suds_t::standardize_U ? 1 : eigen_ops::sdev( U_projected.col(j) );
  // 	double lambda = suds_t::denoise_fac * sd;
  // 	dsptools::TV1D_denoise( U_projected.col(j) , lambda );
  //     }  

  //
  // Verbose output?
  //
  
  if ( suds_t::mat_dump_file != "" ) 
    {
      
      // Target U
      std::string filename = Helper::expand( suds_t::mat_dump_file ) + ".target.U";
      logger << "  writing target's U matrix to " << filename << "\n";      
      std::ofstream OUT4 = LunaIO::open_ofstream( filename , std::ios::out );      
      OUT4 << U << "\n";
      OUT4.close();

      // Projected U
      filename = Helper::expand( suds_t::mat_dump_file ) + ".projected.U";
      logger << "  writing target's projected U matrix to " << filename << "\n";      
      std::ofstream OUT1 = LunaIO::open_ofstream( filename , std::ios::out );      
      OUT1 << U_projected << "\n";
      OUT1.close();
      
      // Target V
      filename = Helper::expand( suds_t::mat_dump_file ) + ".target.V";
      logger << "  writing target's V matrix to " << filename << "\n";      
      std::ofstream OUT2 = LunaIO::open_ofstream( filename , std::ios::out );      
      OUT2 << V << "\n";
      OUT2.close();

      // Trainer V
      filename = Helper::expand( suds_t::mat_dump_file ) + ".trainer.V";
      logger << "  writing trainer's V matrix to " << filename << "\n";      
      std::ofstream OUT3 = LunaIO::open_ofstream( filename , std::ios::out );      
      OUT3 << trainer.V << "\n";
      OUT3.close();

      // Trainer U
      filename = Helper::expand( suds_t::mat_dump_file ) + ".trainer.U";
      logger << "  writing trainer's U matrix to " << filename << "\n";      
      std::ofstream OUT5 = LunaIO::open_ofstream( filename , std::ios::out );      
      OUT5 << trainer.U << "\n";
      OUT5.close();

      // Trainer sleep stages
      filename = Helper::expand( suds_t::mat_dump_file ) + ".trainer.S";
      logger << "  writing trainer's sleep stages " << filename << "\n";
      std::ofstream OUT6 = LunaIO::open_ofstream( filename , std::ios::out );
      for (int i=0;i<trainer.obs_stage.size();i++)
	OUT6 << suds_t::str( trainer.obs_stage[i] ) << "\n"; 
      OUT6.close();
      
    }

  
  //
  // predict using trainer model
  //
  
  posteriors_t pp;
  
  if ( use_qda )
    pp = posteriors_t( qda_t::predict( trainer.qda_model , U_projected ) );
  else
    pp = posteriors_t( lda_t::predict( trainer.lda_model , U_projected ) );
  
  return pp;
}



//
// Primary scoring routine
//



Eigen::MatrixXd suds_t::add_time_track( const int nr , const int tt )
{

  if ( nr <= 0 || tt <= 0 ) Helper::halt( "internal error in add_time_track()" );

  Eigen::MatrixXd T = Eigen::MatrixXd::Zero( nr , tt );

  for (int r=0; r<nr; r++) 
    for ( int c=0; c<tt; c++)
      T(r,c) = pow( ( r / (double)nr ) - 0.5 , c+1 );   

  return T;

}


