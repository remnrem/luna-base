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

#include "dsp/gc.h"

#include "param.h"
#include "edf/slice.h"
#include "edf/edf.h"
#include <iostream>
#include <numeric>
#include <vector>
#include <set>

#include "stats/eigen_ops.h"
#include "db/db.h"
#include "helper/logger.h"

extern logger_t logger;
extern writer_t writer;

namespace {

void write_scores( gc_t::scores_t scores, const bool directional, const bool swapped )
{
  if ( swapped ) std::swap( scores.x2y, scores.y2x );
  if ( directional )
    {
      writer.value( "X2Y", scores.x2y );
      writer.value( "Y2X", scores.y2x );
      // GC is a log variance ratio, so 1 - exp(-GC) is the proportion of the
      // target's (time-domain: one-step prediction error; spectral: power at F)
      // variance attributable to the other signal's past
      writer.value( "X2Y_PV", -std::expm1( -scores.x2y ) );
      writer.value( "Y2X_PV", -std::expm1( -scores.y2x ) );
    }
  writer.value( "NET", scores.net() );
}

void write_pairs( const gc_t & fit, const signal_list_t & signals, const double sr,
                  const bool directional, const bool compute_bic, const bool double_entry,
                  const bool spectral_only )
{
  for ( const auto & [channels, pair] : fit.pairs )
    for ( int swapped = 0; swapped <= double_entry; ++swapped )
      {
        writer.level( signals.label( swapped ? channels.second : channels.first ), globals::signal1_strat );
        writer.level( signals.label( swapped ? channels.first : channels.second ), globals::signal2_strat );
        if ( ! spectral_only ) write_scores( pair.scores, directional, swapped );
        if ( pair.df2 > 0 )
          {
            writer.value("DF1", pair.df1);
            writer.value("DF2", pair.df2);
            for (bool xy : {true, false})
              {
                const double score = xy != swapped ? pair.ols_scores.x2y : pair.ols_scores.y2x;
                const double f = std::expm1(score) * pair.df2 / pair.df1;
                const std::string direction = xy ? "X2Y" : "Y2X";
                writer.value("OLS_" + direction, score);
                writer.value("F_" + direction, f);
                writer.value("P_" + direction, MiscMath::pF(f, pair.df1, pair.df2));
              }
          }
        if ( compute_bic && pair.bic_order )
          {
            writer.value( "BIC", pair.bic );
            writer.value( "BIC_ORDER", pair.bic_order );
            writer.value( "BIC_ORDER_MS", pair.bic_order * 1000.0 / sr );
          }
        for ( const auto & [frequency, scores] : pair.spectrum )
          {
            writer.level( frequency, globals::freq_strat );
            write_scores( scores, directional, swapped );
          }
        writer.unlevel( globals::freq_strat );
      }
  writer.unlevel( globals::signal2_strat );
  writer.unlevel( globals::signal1_strat );
}

struct gp_average_t {
  int count = 0;
  gc_t::scores_t sum{};
  std::map<double, gc_t::scores_t> spectrum;
  std::vector<double> orders;

  void add( const gc_t::pair_t & pair, const bool compute_bic )
  {
    ++count;
    sum.x2y += pair.scores.x2y;
    sum.y2x += pair.scores.y2x;
    for ( const auto & [frequency, scores] : pair.spectrum )
      {
        auto & total = spectrum[frequency];
        total.x2y += scores.x2y;
        total.y2x += scores.y2x;
      }
    if ( compute_bic && pair.bic_order ) orders.push_back( pair.bic_order );
  }

  void write( const int ne, const double sr, const bool directional, const bool swapped,
              const bool spectral_only ) const
  {
    if ( ! spectral_only )
      write_scores( { sum.x2y / ne, sum.y2x / ne }, directional, swapped );
    if ( ! orders.empty() )
      {
        const double mean = std::accumulate( orders.begin(), orders.end(), 0.0 ) / orders.size();
        const double median = MiscMath::median( orders, true );
        writer.value( "BIC_ORDER_MN", mean );
        writer.value( "BIC_ORDER_MD", median );
        writer.value( "BIC_ORDER_MS_MN", mean * 1000.0 / sr );
        writer.value( "BIC_ORDER_MS_MD", median * 1000.0 / sr );
      }
    for ( const auto & [frequency, scores] : spectrum )
      {
        writer.level( frequency, globals::freq_strat );
        write_scores( { scores.x2y / ne, scores.y2x / ne }, directional, swapped );
      }
    writer.unlevel( globals::freq_strat );
  }
};

} // namespace

void gc_wrapper( edf_t & edf , param_t & param )
{

  //
  // Get signals
  //

  const bool no_annotations = true;

  // sig : all pairs within one list
  // sig1 (or sig) + sig2 : only pairs with one signal from each list
  const bool bipartite = param.has( "sig2" );
  // (sig defaults to * when not given, so sig1, if present, takes precedence)
  if ( param.has( "sig1" ) && ! bipartite )
    Helper::halt( "GP: sig1 requires sig2; use sig for all pairwise combinations" );

  signal_list_t signals = edf.header.signal_list( param.has( "sig1" ) ? param.value( "sig1" ) : param.requires( "sig" ) , no_annotations );

  // allowed[i][j] (i<j) : which pairs to fit; empty means all pairs
  std::vector<std::vector<bool>> allowed;
  int n_pairs = signals.size() * ( signals.size() - 1 ) / 2;

  if ( bipartite )
    {
      const signal_list_t set2 = edf.header.signal_list( param.requires( "sig2" ) , no_annotations );
      std::set<std::string> in1, in2;
      std::vector<std::string> labels;
      for (int i=0; i<signals.size(); i++) { in1.insert( signals.label(i) ); labels.push_back( signals.label(i) ); }
      for (int i=0; i<set2.size(); i++)
	{
	  in2.insert( set2.label(i) );
	  if ( ! in1.count( set2.label(i) ) ) labels.push_back( set2.label(i) );
	}
      if ( in1.empty() || in2.empty() )
	{
	  logger << "  GP found " << in1.size() << " sig1 and " << in2.size() << " sig2 signals, skipping\n";
	  return;
	}
      // union of both lists: sig1 signals first, so CH1 is from sig1 where possible
      signals = edf.header.signal_list( Helper::stringize( labels , "," ) , no_annotations );
      const int nu = signals.size();
      allowed.assign( nu , std::vector<bool>( nu , false ) );
      n_pairs = 0;
      for (int i=0; i<nu; i++)
	for (int j=i+1; j<nu; j++)
	  {
	    const std::string & a = signals.label(i), & b = signals.label(j);
	    if ( ( in1.count(a) && in2.count(b) ) || ( in2.count(a) && in1.count(b) ) )
	      { allowed[i][j] = true; ++n_pairs; }
	  }
      logger << "  " << in1.size() << " sig1 x " << in2.size() << " sig2 signals: fitting " << n_pairs << " between-list pairs\n";
    }

  if ( signals.size() < 2 || n_pairs == 0 )
    {
      logger << "  GP requires at least one pair of signals; found " << signals.size() << " signal(s), " << n_pairs << " pair(s), skipping\n";
      return;
    }
  
  const int ns = signals.size();
  const auto * pair_mask = bipartite ? &allowed : nullptr;
  

  //
  // Check sample rates
  //

  std::vector<double> Fs = edf.header.sampling_freq( signals );

  const double sr = Fs[0];
  if ( ! ( sr > 0 ) )
    Helper::halt( "GP requires a positive sample rate: " + signals.label(0) + " is " + Helper::dbl2str( sr ) + " Hz" );
  for (int s=1;s<ns;s++)
    if ( std::fabs( Fs[s] - sr ) > 1e-6 * sr )
      Helper::halt( "all sampling rates must be the same for GC: " + signals.label(0) + " is " + Helper::dbl2str( Fs[0] ) + " Hz but " + signals.label(s) + " is " + Helper::dbl2str( Fs[s] ) + " Hz" );

  
  //
  // Analysis parameters: order (lags) or order-ms (milliseconds); w in milliseconds
  //

  // convert a duration (ms) to a whole number of samples, refusing silent rounding
  auto ms2lags = [&]( const std::string & label , const double ms ) -> int {
    const double exact = ms / 1000.0 * sr;
    const int lags = (int)std::lround( exact );
    if ( lags < 1 )
      Helper::halt( "GP " + label + "=" + Helper::dbl2str( ms ) + " is less than one sample at " + Helper::dbl2str( sr ) + " Hz" );
    if ( std::fabs( lags - exact ) > 0.01 * exact )
      Helper::halt( "GP " + label + "=" + Helper::dbl2str( ms ) + " is " + Helper::dbl2str( exact ) + " samples at " + Helper::dbl2str( sr )
		    + " Hz, not a whole number; use a multiple of " + Helper::dbl2str( 1000.0 / sr ) + " ms" );
    return lags;
  };

  if ( param.has( "order" ) == param.has( "order-ms" ) )
    Helper::halt( "GP requires exactly one of order (number of lags) or order-ms (milliseconds)" );
  const int order = param.has( "order" ) ? param.requires_int( "order" ) : ms2lags( "order-ms" , param.requires_dbl( "order-ms" ) );
  const int window = param.has( "w" ) ? ms2lags( "w" , param.requires_dbl( "w" ) ) : 0;
  if (order < 1 || (window && window <= order))
    Helper::halt("GP requires positive order and, when supplied, w > order");

  logger << "  given sample rate of " << sr << " Hz:\n";
  if ( window ) logger << "  window = " << window << " sample points (" << window / sr << " s)\n";
  logger << "  model order = " << order << " lags (" << order / sr << " s)\n";

  //
  // BIC for optimal model order
  //
  
  const bool epoch_mode = param.yesno("epoch", false);
  const bool ols = !param.yesno("morf", false);
  int compute_bic = param.has( "bic" ) ? param.requires_int( "bic" ) : 0 ;
  if ( param.has( "bic-ms" ) )
    {
      if ( param.has( "bic" ) ) Helper::halt( "specify either bic or bic-ms" );
      compute_bic = ms2lags( "bic-ms" , param.requires_dbl( "bic-ms" ) );
    }
  if ( compute_bic && window && compute_bic >= window )
    Helper::halt( "GP bic/bic-ms must be less than the analysis window w" );

  const bool reverse = param.has( "reverse" );
  const bool double_entry = param.has( "double-entry" ) && param.yesno( "double-entry" );
  logger << "  fitting " << (epoch_mode ? "epoch-wise " : "pooled ") << (ols ? "OLS" : "Morf") << " models\n";
  if ( reverse ) logger << "  fitting models to forward and time-reversed data (within each run)\n";

  //
  // Frequency
  //
  
  bool has_frqs = param.has( "f-log" ) || param.has( "f" );
  bool take_logs = param.has( "f-log" );
  const bool spectral_only = param.yesno( "spectral-only", false );
  if ( spectral_only && ! has_frqs ) Helper::halt( "GP spectral-only requires f or f-log" );
  if ( spectral_only ) logger << "  skipping time-domain GP and directional OLS tests\n";

  std::vector<double> frqs;
  if ( has_frqs ) 
    {
      frqs = take_logs ? param.dblvector( "f-log" ) : param.dblvector( "f" )  ;
      if ( frqs.size() != 3 ) Helper::halt( "expecting f=lwr,upr,n or f-log=lwr,upr,n (3 values), but found " + Helper::int2str( (int)frqs.size() ) );
      
      frqs = take_logs ? 
	MiscMath::logspace( frqs[0] , frqs[1] , frqs[2] ) :
	MiscMath::linspace( frqs[0] , frqs[1] , frqs[2] );

      for (double f : frqs)
	if ( f < 0 || f > sr / 2.0 + 1e-9 )
	  Helper::halt( "GP frequency " + Helper::dbl2str( f ) + " Hz is outside 0 to Nyquist (" + Helper::dbl2str( sr / 2.0 ) + " Hz) for "
			+ Helper::dbl2str( sr ) + " Hz signals" );
	}


  std::map<std::pair<int, int>, gp_average_t> forward, reversed;
  if (compute_bic < 0 || (window && compute_bic >= window))
    Helper::halt("invalid GP BIC order");
  std::vector<std::pair<int,interval_t>> groups;
  int e;
  if (!epoch_mode && !edf.timeline.epoched())
    groups.emplace_back(-1, edf.timeline.wholetrace());
  else edf.timeline.first_epoch();
  while (edf.timeline.epoched() && (e = edf.timeline.next_epoch()) != -1)
    {
      const auto iv = edf.timeline.epoch(e);
      if (!epoch_mode && !groups.empty() && iv.start <= groups.back().second.stop)
        groups.back().second.stop = std::max(groups.back().second.stop, iv.stop);
      else groups.emplace_back(e, iv);
    }
  // Epoch intervals select the data; timestamps within a slice detect physical EDF gaps.
  std::vector<Eigen::MatrixXd> segments;

  for (size_t g=0; g<groups.size(); ++g)
    {
      eigen_matslice_t slice(edf, signals, groups[g].second);
      const auto & data = slice.data_ref();
      const auto & times = *slice.ptimepoints();
      int start = 0;
      for (int i=1; i<=data.rows(); ++i)
        if (i == data.rows() || timeline_t::discontinuity_hz(times, sr, i-1, i) ||
            (window && i-start == window))
          {
            if (i-start > order)
              segments.emplace_back(data.middleRows(start, i-start));
            start = i;
          }
      if (!epoch_mode && g+1 < groups.size()) continue;
      if (segments.empty()) continue;
      std::vector<int> lengths;
      int rows = 0;
      for (const auto & block : segments) { lengths.push_back(block.rows()); rows += block.rows(); }
      Eigen::MatrixXd X(rows, ns);
      int pos = 0;
      for (const auto & block : segments) { X.middleRows(pos, block.rows()) = block; pos += block.rows(); }
      segments.clear();
      if (epoch_mode) writer.epoch(edf.timeline.display_epoch(groups[g].first));

      const auto * frequencies = has_frqs ? &frqs : nullptr;
      const gc_t fwd( X, signals, sr, window, order, frequencies, compute_bic, false, &lengths, ols, pair_mask, spectral_only );
      if (fwd.pairs.size() < static_cast<size_t>(n_pairs))
        logger << "  GP skipped pairs with insufficient samples, singular fits or nonfinite data\n";
      if ( reverse ) writer.level( "FWD", "DIR" );
      write_pairs( fwd, signals, sr, true, compute_bic, double_entry, spectral_only );

      if ( reverse )
        {
          writer.level( "REV", "DIR" );
          Eigen::MatrixXd Xr(X.rows(), ns);
          pos = 0;
          for (int n : lengths)
            {
              Xr.middleRows(pos,n) = X.middleRows(pos,n).colwise().reverse();
              pos += n;
            }
          const gc_t rev( Xr, signals, sr, window, order, frequencies, compute_bic, false, &lengths, ols, pair_mask, spectral_only );
          write_pairs( rev, signals, sr, true, compute_bic, double_entry, spectral_only );
          // Compare directions on the same valid epochs for each channel pair.
          for (const auto & [channels, pair] : fwd.pairs)
            {
              const auto other = rev.pairs.find(channels);
              if (other == rev.pairs.end()) continue;
              forward[channels].add(pair, compute_bic);
              reversed[channels].add(other->second, compute_bic);
            }
          writer.unlevel( "DIR" );
        }
      else if (epoch_mode)
        for (const auto & [channels, pair] : fwd.pairs)
          forward[channels].add(pair, compute_bic);
    }

  writer.unepoch();
  for ( const auto & [channels, fwd] : forward )
    for ( int swapped = 0; swapped <= double_entry; ++swapped )
      {
        writer.level( signals.label( swapped ? channels.second : channels.first ), globals::signal1_strat );
        writer.level( signals.label( swapped ? channels.first : channels.second ), globals::signal2_strat );
        if ( reverse ) writer.level( "FWD", "DIR" );
        if (epoch_mode) fwd.write( fwd.count, sr, true, swapped, spectral_only );
        if ( reverse )
          {
            const auto & rev = reversed.at( channels );
            writer.level( "REV", "DIR" );
            if (epoch_mode) rev.write( rev.count, sr, true, swapped, spectral_only );
            writer.unlevel( "DIR" );
            const double scale = swapped ? -1.0 : 1.0;
            if ( ! spectral_only )
              writer.value( "TRGC", ( fwd.sum.net()/fwd.count - rev.sum.net()/rev.count ) * scale );
            for ( const auto & [frequency, scores] : fwd.spectrum )
              {
                writer.level( frequency, globals::freq_strat );
                writer.value( "TRGC", ( scores.net()/fwd.count - rev.spectrum.at( frequency ).net()/rev.count ) * scale );
              }
            writer.unlevel( globals::freq_strat );
          }
      }
  writer.unlevel( globals::signal2_strat );
  writer.unlevel( globals::signal1_strat );
}



gc_t::gc_t( const Eigen::MatrixXd & X , 
	    const signal_list_t & signals , 
	    double sr , 
	    int timewin , 
	    int order ,
	    const std::vector<double> * frqs ,
	    int compute_bic ,
	    const bool outputs, const std::vector<int> * runs, bool ols,
	    const std::vector<std::vector<bool>> * allowed, bool spectral_only
	    ) 
{
  

  const int ns = signals.size(), np = X.rows();
  if ( ! runs && timewin < 1 )
    Helper::halt( "internal error: gc_t needs either run lengths or a positive window (in samples)" );
  const std::vector<int> lengths = runs ? *runs : std::vector<int>(np / timewin, timewin);
  Eigen::MatrixXd Z = X;
  if (!ols)
    {
      int pos = 0;
      for (int n : lengths)
        {
          eigen_ops::detrend( Z.middleRows(pos,n) );
          eigen_ops::scale( Z.middleRows(pos,n), true, true );
          pos += n;
        }
    }
  std::vector<double> uniE(ns);
  if (!ols && !spectral_only)
    for (int s=0; s<ns; ++s) uniE[s] = armorf_t(Z.col(s), lengths, order).E(0,0);

  //
  // Now consider all pairs 
  //
  
  Eigen::MatrixXd ZZ( np , 2 );  
  
  for (int s1=0; s1<ns; s1++)
    {

      ZZ.col(0) = Z.col(s1);
      
      for (int s2=s1+1; s2<ns; s2++)
	{

	  if ( allowed && ! (*allowed)[s1][s2] ) continue;

	  ZZ.col(1) = Z.col(s2);
	  
	  // fit AR models : two univariate autoregressive models, one bivariate autoregressive model
	  
	  // fit AR models (armorf_t is a straight C/C++ implementation 
	  // if armorf.m from the BSMART toolbox
	  	      	      
          if (!ZZ.allFinite()) continue;
          armorf_t arm12;
          if (!ols)
            {
              arm12 = armorf_t(ZZ, lengths, order);
              if (!spectral_only)
                {
                  y2x = log(uniE[s1] / arm12.E(0,0));
                  x2y = log(uniE[s2] / arm12.E(1,1));
                }
            }
          bic_order=0;
          gc_t::pair_t pair{};
          bool usable = true;
          // Use identical response rows for nested regressions and a common
          // intercept. For BIC compare candidate orders on common support.
          // Spectral-only Morf already has its bivariate fit. OLS here is
          // needed only for any explicitly requested BIC candidates.
          const int first_pass = !ols && spectral_only ? 1 : 0;
          for (int pass=first_pass; pass <= compute_bic; ++pass)
            {
              const int lag = pass ? pass : order;
              const int history = pass ? compute_bic : order;
              int nobs = 0;
              for (int n : lengths) nobs += std::max(0,n-history);
              const int k = 2*lag+1;
              if (nobs <= k) { if (!pass && ols) usable=false; continue; }
              Eigen::MatrixXd design(nobs,k), response(nobs,2);
              int row=0, pos=0;
              for (int n : lengths)
                {
                  for (int t=history; t<n; ++t, ++row)
                    {
                      design(row,0)=1;
                      for (int j=1;j<=lag;++j)
                        {
                          design(row,j)=X(pos+t-j,s1);
                          design(row,lag+j)=X(pos+t-j,s2);
                        }
                      response.row(row) << X(pos+t,s1), X(pos+t,s2);
                    }
                  pos += n;
                }
              Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(design);
              if (qr.rank()!=k) { if (!pass && ols) usable=false; continue; }
              const Eigen::MatrixXd beta=qr.solve(response);
              const Eigen::MatrixXd residual=response-design*beta;
              const Eigen::Matrix2d cov=residual.transpose()*residual/nobs;
              if (!(cov.determinant()>0)) { if (!pass && ols) usable=false; continue; }
              if (pass)
                {
                  double criterion=std::log(cov.determinant())+std::log(nobs)*k*2/nobs;
                  if (!bic_order || criterion<bic) { bic=criterion; bic_order=lag; }
                  continue;
                }
              if (!spectral_only)
                {
                  for (int target=0;target<2;++target)
                    {
                      Eigen::MatrixXd reduced(nobs,1+lag);
                      reduced.col(0).setOnes();
                      reduced.rightCols(lag)=design.middleCols(1+target*lag,lag);
                      const Eigen::VectorXd br=reduced.colPivHouseholderQr().solve(response.col(target));
                      const double restricted=(response.col(target)-reduced*br).squaredNorm();
                      const double score=std::max(0.0,std::log(restricted/(nobs*cov(target,target))));
                      (target ? pair.ols_scores.x2y : pair.ols_scores.y2x)=score;
                    }
                  pair.df1=lag;
                  pair.df2=nobs-k;
                  if (ols)
                    {
                      x2y=pair.ols_scores.x2y;
                      y2x=pair.ols_scores.y2x;
                    }
                }
              if (ols)
                {
                  arm12.E=cov;
                  arm12.coeff.resize(2,2*lag);
                  for (int j=0;j<lag;++j)
                    {
                      arm12.coeff.col(2*j)=beta.row(1+j).transpose();
                      arm12.coeff.col(2*j+1)=beta.row(1+lag+j).transpose();
                    }
                }
            }
          if (!usable || (!spectral_only && (!std::isfinite(x2y) || !std::isfinite(y2x)))) continue;
          // Frequency-dependent GC
	  //
	  
	  if ( frqs != NULL )
	    {
	      
	      // code below is adapted from bsmart toolbox function pwcausal.m
	      // corrected covariance
	      
	      double eyx = arm12.E(1,1) - arm12.E(0,1) * arm12.E(0,1) / arm12.E( 0,0 );
	      double exy = arm12.E(0,0) - arm12.E(1,0) * arm12.E(1,0) / arm12.E( 1,1 );

	      const int N = arm12.E.rows(); // i.e. 2 

	      Eigen::MatrixXcd Ec = arm12.E;

	      for (int fi=0; fi<frqs->size(); fi++)
		{
		  
		  double f = (*frqs)[fi];
		  	      
		  // AR polynomial A(f) = I - sum_m B_m exp(-i 2 pi f m / sr), inverted below
		  // to give the transfer matrix. armorf_t returns *predictor* coefficients
		  // B_m (x_t = sum_m B_m x_{t-m} + e_t), because it negates the Morf
		  // polynomial coefficients (as in the armorf.m distributed with Cohen's
		  // "Analyzing Neural Time Series"; the original BSMART armorf.m does not
		  // negate them, and its spectrum.m therefore adds them). Adding the
		  // predictor coefficients here (as in Cohen's chapter28.m) is a sign error.
		  Eigen::MatrixXcd H = Eigen::MatrixXd::Identity( N , N );
	      
		  for (int m=1; m<= order; m++)
		    H -= (arm12.coeff.block( 0 , (m-1)*N , N , N ).array() 
			  * exp( dcomp( 0 , -m * 2 * M_PI * f / (double)sr ) )).matrix();
		  
       		  Eigen::MatrixXcd Hi = H.inverse();
		  		  
		  Eigen::MatrixXcd S = H.lu().solve( Ec ) * Hi.adjoint() ;
		  S /= (double)sr;
		  
		  tf_x2y[f] = log( abs( S(1,1) ) / abs( S(1,1) - ( Hi(1,0) * exy * std::conj( Hi(1,0) ) ) / (double)sr ) );
		  tf_y2x[f] = log( abs( S(0,0) ) / abs( S(0,0) - ( Hi(0,1) * eyx * std::conj( Hi(0,1) ) ) / (double)sr ) );
		  
		  // next frequency 
		}
	      
	    }
	  

          if (!spectral_only) pair.scores = { x2y, y2x };
          pair.bic = bic;
          pair.bic_order = bic_order;
          for ( const auto & [frequency, value] : tf_x2y )
            pair.spectrum.emplace( frequency, scores_t{ value, tf_y2x.at( frequency ) } );
          pairs[{s1,s2}] = std::move(pair);
        }
    }

  if ( outputs ) write_pairs( *this, signals, sr, true, compute_bic, false, spectral_only );
}
