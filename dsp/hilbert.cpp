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

#include "hilbert.h"

#include "param.h"
#include "fftw/fftwrap.h"
#include "miscmath/crandom.h"
#include "miscmath/miscmath.h"
#include "dsp/fir.h"
#include "defs/defs.h"

#include <iostream>
#include <cmath>




bool hilbert_t::exact_length = false;

hilbert_t::hilbert_t( const std::vector<double> & d , const bool store ) : input(d)
{

  // this mode assumes we've already BPF the input

  store_real_imag = store;

   proc();
}


hilbert_t::hilbert_t( const std::vector<double> & d , const int sr , double lwr , double upr , double ripple , double tw , const bool store )
{

  std::vector<double> tw1(1), ripple1(1);
  tw1[0] = tw;
  ripple1[0] = ripple;

    // include band-pass filter
  input = dsptools::apply_fir( d , sr , fir_t::BAND_PASS ,
			       1 , // Kaiser window
			       ripple1 , tw1 ,
			       lwr , upr ,
			       0 ,  // order/ignored
			       fir_t::HAMMING , // ignored for KW
			       true // use FFT
			       );

  store_real_imag = store;
  
  proc();
}
      

hilbert_t::hilbert_t( const std::vector<double> & d , const int sr , const std::string & fir_file , const bool store )
{
  std::vector<double> dummy;
  // include band-pass filter
  input = dsptools::apply_fir( d , sr , fir_t::EXTERNAL , 
			       0 , // from file
			       dummy , dummy , // ripple , tw ,
			       0 , 0 , // lwr , upr ,
			       0 , fir_t::RECTANGULAR , // 
			       false , fir_file  // all ignored except fir_file 
			       );
  
  store_real_imag = store;

  proc();
}

hilbert_t::hilbert_t( const std::vector<double> & d , const int sr , double lwr , double upr , int order , fir_t::windowType window , const bool store )
{
  std::vector<double> dummy;
  // include band-pass filter
  input = dsptools::apply_fir( d , sr , fir_t::BAND_PASS ,
			       2 ,   // fixed order
			       dummy, dummy , // ripple , tw , ignored
			       lwr , upr ,
			       order , window );
  
  store_real_imag = store;

  proc();
}

void hilbert_t::proc()
{

  int n = input.size();

  // Analytic signal: leave DC and even Nyquist unscaled. Negative
  // frequencies in the zero-initialized full spectrum stay zero.
  //
  // FFT length m: n (exact_length: circular transform at the trace
  // length), or by default the next efficient length >= n with the input
  // zero-padded. These are identical when n is already efficient; else the
  // padded version differs at the level of the finite-record edge error
  // (and is as accurate vs. a known analytic signal), but avoids slow
  // large-prime FFT lengths.

  const int m = exact_length || n <= 1 ? n : luna_fft::good_size( n );

  std::vector<dcomp> ht(m);

  if ( m == n )
    luna_fft::r2c(m, input, ht);
  else
    {
      std::vector<double> padded( m , 0.0 );
      std::copy( input.begin() , input.end() , padded.begin() );
      luna_fft::r2c(m, padded, ht);
    }

  for (int i = 1; i <= (m-1)/2; ++i) ht[i] *= 2;
  luna_fft::c2c(m, ht, ht, luna_fft::direction::backward);
  for (auto &value : ht) value *= 1. / m;
  ht.resize( n );

  // 4) Store phase, magnitude

  ph.resize( n );
  mag.resize( n );

  if ( store_real_imag )
    {
      // real_part.resize( n );
      // imag_part.resize( n );
      conv_complex.resize( n );
    }      
  
  for(int i=0;i<n;i++)
    {
      double a = std::real( ht[i] ) ;
      double b = std::imag( ht[i] ) ;
      ph[i] = atan2( b , a );
      mag[i] = sqrt( a*a + b*b );     

      if ( store_real_imag )
	{
	  // real_part[i] = a;
	  // imag_part[i] = b;
	  conv_complex[i] = ht[i] ;
	}      
    }
}


// std::vector<double> hilbert_t::get_real() const
// {
//   return real_part;
// }

// std::vector<double> hilbert_t::get_imag() const
// {
//   return imag_part;
// }

std::vector<dcomp> hilbert_t::get_complex() const
{
  return conv_complex;
}

const std::vector<double> * hilbert_t::phase() const
{
  return & ph;
}

const std::vector<double> * hilbert_t::magnitude() const
{
  return & mag;
}

const std::vector<double> * hilbert_t::signal() const
{
  // band-pass filtered version
  return & input;
}

std::vector<double> hilbert_t::instantaneous_frequency( double Fs ) const
{
  std::vector<double> angles = ph; 
  unwrap( &angles );

  const int nm1 = angles.size() - 1;
  std::vector<double> f( nm1 );
  for (int i=0;i<nm1;i++)
    f[i] = Fs / ( 2.0 * M_PI ) * ( angles[i+1] - angles[i] ) ;
  return f;
        
}


int hilbert_t::phase_bin( double p , int bs , int nbins )
{
  const int a = floor( MiscMath::as_angle_0_pos2neg( p ) );
  const int b = a / bs;
  if ( b < 0 || b >= nbins )
    {
      std::cerr << "p, a,b " << p << " " << MiscMath::as_angle_0_pos2neg( p ) << " " << a << " " << b << " " << nbins << "\n";
      Helper::halt( "internal error in hilbert_t::bin() " );
    }
  return b;
}

void hilbert_t::bin( double p , int bs , std::vector<int> * acc ) const
{
  ++(*acc)[phase_bin( p , bs , acc->size() )];
}



itpc_t::itpc_t( const int ne , const int nbins )
{
  if ( 360 % nbins ) Helper::halt( "number of bins must imply integer number of degrees per bin" );    
  phase.resize( ne , 0 );
  event_included.resize( ne , false );
  phasebin.resize( nbins );
}

itpc_t hilbert_t::phase_events( const std::vector<int> & e , 
				const std::vector<bool> * mask , 
				const int nreps , 
				const int sr , 
				const double epoch_sec , 
				const bool by_phase ) const
{

  // given a set of 'events' (i.e. spindles) in 'e' defined by sample-point
  // calculate ITPC mangitude and angle, with an asymptotic test
  
  // if mask is non-null, also calculate the overlap between events and mask (i.e. individual SO)
  
  // if nreps > 0 then use permutation to get empirical distribution of key metrics
  
  // if epoch_sec > 0, then use **within-epoch** permutation for OVERLAP metrics
  
  // if mask set, permutation for MAG must only consider the unmasked
  // region (i.e. under the null, we want to control the extent of
  // overlap between spindles and SO).  We do this by permuting an
  // index only *within* individual SOs. This scheme is naturally
  // already a 'within' epoch scheme effectively, but will not
  // contribute towards any OVERLAP statistic.  Therefore, is mask is
  // specified, we need two separate permutations: 

  // 1.  over original space, potentially within-epoch, to evaluate
  // OVERLAP (within-epoch permutation)
  
  // 2.  within unmasked space only, not w.r.t. epochs, to evaluate
  // MAG (within-SO permutation)
    
  // if we are given a 'mask', then the OVERLAP metric will be meaningful. 
  // the MAG and ANGLE measures will only be based on the restricted, unmasked set however

  // this means that two different permutations are necessary (OVERLAP
  // vs MAG) as the latter needs to stay within unmasked regions only
  
  // return itpc_t, which contains the phase for each event, 
  //  - the ITPC statistic
  //  - counts of how many times 

  const int n = e.size();

  // 18 * 20-degree bins hard-wired for now
  const int nbins = 18; 
  const int binsize = 360 / nbins;
 
  itpc_t itpc( n , nbins );

  // the maximum expected sample-point (+1)
  const int mx = ph.size();
  
  if ( mask != NULL && mask->size() != mx ) 
    Helper::halt( "internal error in hilbert_t::phase_events()" );


  //
  // Within-SO permutation schem (defined if a mask is given)
  //

  
  // For all spindles that fall within a SO, find the length of that SO and just permute within that
  // Possible here to have multiple touching or over-lapping SOs... but that is fine... just treat as a single
  // 'event' there are permute within.  If multiple spindles fall within this event, they will be independently permuted
  // but again, that is fine
  
  // i.e. each spindle is permuted separately, within the space of that spanning SO only
  
  std::vector<int> so_size;
  std::vector<int> so_offset;

  if ( mask != NULL )
    {

      for (int i=0;i<n;i++) // for each spindle
	{	  
	  if ( ! (*mask)[ e[i] ] ) 
	    {
	      // this point will be ignored in any case
	      so_size.push_back( 0 );
	      so_offset.push_back( 0 );
	    }
	  else
	    {
	      // find start and end of the region containing this
	      int start = e[i];
	      int stop = e[i];
	      while ( 1 ) 
		{ 
		  if ( start == 0 ) break;
		  if ( ! (*mask)[ start - 1 ] ) break;
		  --start;
		}
	      while ( 1 ) 
		{ 
		  if ( stop == mx ) break;
		  if ( ! (*mask)[ stop + 1 ] ) break;
		  ++stop;
		}

	      // 2 3 4 5 6 7 8
	      //     4
	      // 0 1 2 3 4 5 6
	      // sz=7 , offset = 2, value = 4

	      //std::cerr << "found S " << start << " " << e[i] << " " << stop << "\n";
	      
	      so_size.push_back( stop - start + 1 );
	      so_offset.push_back( e[i] - start );

	    }
	  // next event
	}
    }

      
  //
  // Within-epoch permutation
  //
      
  // shuffle only /within/ epoch, if epochs are defined?  If so, for
  // each event, we need to find the start and stop sp for that epoch,
  // and shuffle only within those bounds (with wrapping)

  // nb - here, epochs do not necessarily align with actual defined epochs
  //      rather, we only use one epoch duration to define the maximum
  //      shuffle/wrap values;   that is, if 'true' epochs have an offset
  //      or are generic (variable sized, w/ gaps, etc) then here we ignore that.
  //      in other words, think of this as more of a locally-constrained shuffle
  //      rather than 'within-epoch' permutations per se.   

  int es = sr * epoch_sec;

  // from e[], also get eoffset[], which is the relative within-epoch position
  std::vector<int> eoffset( n ) ;

  if ( es ) 
    {
      for (int i=0; i<n; i++) 
	eoffset[i] = e[i] % es;
    }
  
  
  //
  // need to handle the case if the signal is not a multiple of the epoch:
  //  i.e. the final epoch is shorter than expected;  if we try permuting there,
  //       we will go off-grid...   so, just keep those points as is
  //
  
  int n_full_epochs = es ? mx / es : 0 ;
  int n_expected_points = es ? n_full_epochs * es : 0 ;

  // std::cout << " details = " << mx << " " << es << " "
  // 	    << n_expected_points << " " << n_full_epochs << " " << n_expected_points << "\n";

 
  const bool run_over = es && mx > n_expected_points;
  if ( run_over )
    {
      logger << "  fractional epochs: some shuffles may wrap over segment end/start (not a major issue)\n";
    }
  
  
  //
  // Observed events
  //
  
  int counted = 0;
  
  std::vector<int> pbacc( nbins , 0 ); // phase-bin accumulator 

  dcomp s(0,0);

  for (int i=0;i<n;i++)
    {      

      // check range
      if ( e[i] >= mx || e[i] < 0 ) 
	Helper::halt( "problem requesting value outside range in hilbert()" );

      // if hilbert transform to be included? 
      if ( mask == NULL || (*mask)[ e[i] ] ) 
	{
	  
	  // track phase and whether included for the observed data
	  itpc.phase[i] = ph[ e[i] ];      
  	  
	  itpc.event_included[i] = true; 

	  // phase bin
	  if ( by_phase ) 
	    bin( itpc.phase[i] , binsize , &pbacc );
	  
	  // accumulate ITPC
	  s += exp( dcomp(0,itpc.phase[i]) );

	  //  *************************
	  //	  std::cout << "  xx " << s <<" " << itpc.phase[i] << " " << exp( dcomp(0,itpc.phase[i]) ) << " " << counted << "\n";
	  
	  // and record that this event was included
	  ++counted;
	  	 	  
	}      

    }
  

  
  if ( counted == 0 ) 
    {
      // if no obs, set ITPC to 0, PV = 1 	  
      itpc.itpc.obs = 0 ;
      itpc.ninc.obs = 0;
      itpc.pv.obs = 1 ;
      itpc.sig.obs = 0; // this is not used in any case, only null distribution mean of use here

      if ( by_phase ) 
	for (int b=0; b < nbins; b++) itpc.phasebin[b].obs = 0;

      // angle to -9, will be set as NA in output
      itpc.angle.obs = -9;
            
    }
  else
    {
      // normalise ITPC and return
      s /= double(counted);
      
      // record ITPC etc
      itpc.itpc.obs = abs( s );
      
      //  *************************
      //      std::cout << " ITPC = " << itpc.itpc.obs << " p = " << exp( -counted * itpc.itpc.obs * itpc.itpc.obs ) << "\n";

      itpc.ninc.obs  = counted;
      itpc.pv.obs    = exp( -counted * itpc.itpc.obs * itpc.itpc.obs );   
      itpc.sig.obs   = itpc.pv.obs < 0.05;
      itpc.angle.obs = MiscMath::as_angle_0_pos2neg( arg( s ) );
      if ( by_phase ) 
	for (int b=0; b < nbins; b++) itpc.phasebin[b].obs = pbacc[b];
    }

  if ( nreps == 0 ) return itpc;



  //
  // Permutations
  //


  // max shuffle: either within epoch, or whole signal
  // (for within-SO permutation, each spindle will have its own shuffle boundaries)
  
  const int maxshuffle = es ? es : mx ;
   
  //
  // Each null replicate
  //

  for (int r = 0 ; r < nreps ; r++ ) 
    {

      // get permutation shift for unconstrained OR within-epoch permutation; this is applied similarly across
      // all spindles
      
      int pp = CRandom::rand( maxshuffle );
            
      // overlap stats (i.e. based on standard permutation)
      
      int overlap = 0;  // for overlap statistic

      std::vector<int> pbacc( nbins , 0 ); // phase-bin accumulator                                                                                        
      
      // magnitude stats (may be from within-SO permutation if mask defined

      dcomp s(0,0);

      int counted = 0;  // denom for within-SO permutation 
        

      for (int i=0;i<n;i++)
	{  

	  //
	  // basic permutation
	  //
	  
	  int pei = e[i] + pp ;

	  if ( es == 0 ) // whole-signal shuffle
	    {
	      
	      if ( pei >= maxshuffle ) 
		pei -= maxshuffle;		
	      
	    }
	  else // within-epoch shuffle
	    {	      

	      if ( eoffset[i] + pp >= maxshuffle ) 
		{
		  pei -= maxshuffle;		  
		  //std::cout << "  -- reset pei " << pei << "\n";				  
		}

	      // check edge case of unequal epochs, i.e. do not want to jump off the end...
	      // wrap around to the front...
	      if ( run_over && pei >= ph.size() )
		{
		  pei = ph.size() - pei ;
		  // v. odd case, if v. short/zero signal? just set to original
		  if ( pei >= ph.size() ) pei = e[i];
		}
	      
	    }
	  
	  //
	  // overlap?
	  //
	  
	  if ( mask != NULL ) 
	    { 
	      if ( (*mask)[ pei ] ) 
		{
		  ++overlap;
		  
		  // for SO-phase stratified, if a mask is set, use within-SO permutation (i.e. bin() is below)

		}
	    }
	  else
	    {
	      // everything 'overlaps' if no mask...
	      ++overlap;  

	      // SO-phase stratified overlap counts when no mask/SO given
	      //	      if ( by_phase )
	      //		bin( ph[ pei ] , binsize , &pbacc );
	    }
	  

	  //
	  // within-SO permutation, optionally modifies 'pei' for spindles that are originally in a SO (so_size>0)
	  //

	  if ( mask != NULL && so_size[i] != 0 ) 
	    {

	      // different random shift for each event, based on the spanning SO
	      int shift = CRandom::rand( so_size[ i ] );
	      
	      pei = e[i] + shift; 

	      // check for wrapping out of SO (will handle end-of-signal case also)
	      if ( so_offset[i] + shift >= so_size[i] ) pei -= so_size[i] ; 
	      
	      // check: this should never happen, i.e. as we are controlling for SO overlap in this case 
	      if ( mask != NULL && ! (*mask)[ pei ] ) Helper::halt( "internal error in phase_events() perm" );

	    }

	  
	  //
	  // now, pei should be correctly set, *either* based on default permutation (unconstrained or within-epoch) *or* 
	  // within SO, if a mask has been specified (in which case, the within-epoch option is ignored, as it implicitly holds anyway, 
	  // i.e. as within-SO is a subset of within-epoch...
	  //
	  
	  // to be included?   this should only be based on whether the **observed** event was included
	  // i.e. we do not want to include original events that were outside of a SO but were now permuted
	  // into one by chance...   so e[i] here, not pei in the line below;  these ARE counted in the above OVERLAP 
	  // calculation however, i.e. allowed to have SO overlap by chance, naturally, in null datasets
	  
	  if ( mask == NULL || (*mask)[ e[i] ] ) 
	    {
	      
	      // accumulate ITPC
	      s += exp( dcomp(0, ph[ pei ] ) );
	      
	      // and record that this event was included in the ITPC calculation
	      ++counted;
	      
	      // SO-phase stratified overlap counts using within-SO permutation
	      if ( by_phase )
		bin( ph[ pei ] , binsize , &pbacc );
	      
	    }
	  
	  //
	  // next spindle
	  //

	}

      
      //
      // record stats
      //
            

      // overlap statistics
      
      itpc.ninc.perm.push_back( overlap );
      
      if ( by_phase ) 
	for (int b=0; b < nbins; b++) 
	  itpc.phasebin[b].perm.push_back ( pbacc[b] );
      

      // this should not happen now, i.e. given within-SO permutation is employed is a SO-mask is set
      // and so we likely do not need to handle this as a special case
      
      if ( counted == 0 )
	{	  
	  // if no obs, set ITPC to 0, PV = 1 	  
	  itpc.itpc.perm.push_back( 0 );
	  itpc.pv.perm.push_back( 1 );
	  itpc.sig.perm.push_back( 0 );	  
	  // angle to -9 (this should never be looked at, in any case), i.e. null 
	  itpc.angle.perm.push_back( -9 );
	}
      else
	{
	  // normalise ITPC and return
	  s /= double(counted);
	  
          double itpc_perm =  abs( s );
          itpc.itpc.perm.push_back( itpc_perm );
	  //	  std::cout << "perm r , s, n = " << r << " "  << itpc_perm << " " << counted << " " << itpc.itpc.obs << "\n";
	  // asymptotic significance
	  double pv = exp( -counted * itpc_perm * itpc_perm ) ;
	  itpc.pv.perm.push_back( pv ); // nb. not used currently
	  itpc.sig.perm.push_back( pv < 0.05 ); // for mean under null

	  // angle (not used)
	  itpc.angle.perm.push_back( MiscMath::as_angle_0_pos2neg( arg( s ) ) );

	}

      //
      // Next null replicate
      //
    }

  // get empirical p-values
  itpc.itpc.calc_stats();
  itpc.ninc.calc_stats();
  
  //  std::cerr << "SD = " << itpc.itpc.sd << " " << itpc.ninc.sd << "\n";

  itpc.sig.calc_stats(); // only for the mean under the null

  if ( by_phase ) 
    for (int b=0; b < nbins; b++) itpc.phasebin[b].calc_stats();
  
  
  //
  // All done
  //
  
  return itpc;

}



void hilbert_t::unwrap( std::vector<double> * p )
{
  // http://homepages.cae.wisc.edu/~brodskye/mr/phaseunwrap/unwrap.c
  const int n = p->size();
  
  std::vector<double> dp( n );
  std::vector<double> dps( n );
  std::vector<double> dp_corr( n );
  std::vector<double> cumsum( n );

  double cutoff = M_PI;   
  
  // incremental phase variation 
  // MATLAB: dp = diff(p, 1, 1);
  for (int j = 0; j < n-1; j++)
    dp[j] = (*p)[j+1] - (*p)[j];  
  
  // equivalent phase variation in [-pi, pi]
  // MATLAB: dps = mod(dp+dp,2*pi) - pi;
  for (int j = 0; j < n-1; j++)
    dps[j] = (dp[j]+M_PI) - floor((dp[j]+M_PI) / (2*M_PI))*(2*M_PI) - M_PI;
  
  // preserve variation sign for +pi vs. -pi
  // MATLAB: dps(dps==pi & dp>0,:) = pi;
  for (int j = 0; j < n-1; j++)
    if ((dps[j] == -M_PI) && (dp[j] > 0))
      dps[j] = M_PI;
  
  // incremental phase correction
  // MATLAB: dp_corr = dps - dp;
  for (int j = 0; j < n-1; j++)
    dp_corr[j] = dps[j] - dp[j];
  
  // Ignore correction when incremental variation is smaller than cutoff
  // MATLAB: dp_corr(abs(dp)<cutoff,:) = 0;
  for (int j = 0; j < n-1; j++)
    if (fabs(dp[j]) < cutoff)
      dp_corr[j] = 0;
  
  // Find cumulative sum of deltas
  // MATLAB: cumsum = cumsum(dp_corr, 1);
  cumsum[0] = dp_corr[0];
  for (int j = 1; j < n-1; j++)
    cumsum[j] = cumsum[j-1] + dp_corr[j];

  // Integrate corrections and add to P to produce smoothed phase values
  // MATLAB: p(2:m,:) = p(2:m,:) + cumsum(dp_corr,1);
  for (int j = 1; j < n; j++)
    (*p)[j] += cumsum[j-1];
}

// --> classic unwrap - probably can replace the above fn()
// void unwrap(std::vector<double>& p) {
//   if (p.size() < 2) return;
//   double offset = 0.0;
//   for (size_t i = 1; i < p.size(); ++i) {
//     double dp = p[i] - p[i-1];
//     if (dp >  M_PI) offset -= 2*M_PI;
//     if (dp < -M_PI) offset += 2*M_PI;
//     p[i] += offset;
//   }
// }
