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

#include "interpolate.h"

#include "edf/edf.h"
#include "edf/slice.h"

#include "clocs/clocs.h"
#include "clocs/topo.h"
#include "stats/statistics.h"
#include "pwl_interp_2d_scattered.h"
#include "stats/eigen_ops.h"

#include "param.h"
#include "db/db.h"
#include "helper/helper.h"
#include "helper/logger.h"

#include <algorithm>
#include <cmath>

extern logger_t logger;

extern writer_t writer;

void dsptools::chep_based_interpolation( edf_t & edf , param_t & param )
{

  // requires some clocs
  if ( ! edf.clocs.attached() ) 
    edf.clocs.set_default();

  // check that data are epoched 
  if ( ! edf.timeline.epoched() ) 
    Helper::halt( "requires epoch'ed data" ) ;
  
  // we require that a chep-mask has been set (or else nothing to do)
  if ( ! edf.timeline.is_chep_mask_set() ) 
    {
      logger << "  leaving interpolate... either CHEP not set, or no bad channel/epoch pairs\n";
      return;
    }

  
  // get signals, dropping any non-data channels
  std::string signal_label = param.requires( "sig" );
  signal_list_t signals = edf.header.signal_list( signal_label );  
  edf.header.drop_annots_from_signal_list( &signals );
  const int ns = signals.size();

  // no valid signals? quit
  if ( ns == 0 ) 
    { 
      logger << "  no signals to interpolate, leaving\n"; 
      return; 
    } 

   
  // check that all signals have the same sample rate
  int sr = 0;
  for (int s=0;s<signals.size();s++)
    {
      if ( sr == 0 ) sr = edf.header.sampling_freq( signals(s) ) ;
      if ( edf.header.sampling_freq( signals(s) ) != sr ) 
	Helper::halt( "requires all signals to have similar sampling rate, see RESAMPLE" );      
    }


  //
  // other parameters
  //

  const int    m      = param.has( "m" ) ? param.requires_int( "m" ) : 4 ;
  const int    order  = param.has( "order" ) ? param.requires_int( "order" ) : 10;
  const double lambda = param.has( "lambda" ) ? param.requires_dbl( "lambda" ) : 1e-5;
  const double rms_ratio_limit = param.has( "check-rms-ratio" ) ? param.requires_dbl( "check-rms-ratio" ) : 10;
  if ( ! std::isfinite( rms_ratio_limit ) || ( rms_ratio_limit != 0 && rms_ratio_limit <= 1 ) )
    Helper::halt( "check-rms-ratio must be 0 (disabled) or greater than 1" );

  //
  // require this proportion of channels to be present (globally)
  //
  
  const double req_ch_cnt  = param.has( "req-chs" ) ? param.requires_int( "req-chs" ) : -1;
  const double req_ch_prop = param.has( "req-chs-prop" ) ? param.requires_dbl( "req-chs-prop" ) : -1;


  //
  // Get full inter-electrode distance matrix
  //

  Eigen::MatrixXd Dst = edf.clocs.interelectrode_distance_matrix( signals , signals );
  
  
  //
  // Step through each epoch/channel
  //

  
  int ne = edf.timeline.first_epoch();

  logger << "  now interpolating " << ne << " epochs: ";
  logger << "m = " << m << ", " 
	 << "order = " << order << ", "
	 << "lambda = " << lambda << "\n";
 
  int cnt = 0;

  // if no good signals, set epoch-level mask
  int cnt_masked = 0 , cnt_noaction = 0;
  int cnt_interpolated_epochs = 0 , cnt_interpolated_cheps = 0 ; 

  // track channels
  std::map<std::string,int> cnt_interpolated_chs;
  
  while ( 1 ) 
    {
      
      int epoch = edf.timeline.next_epoch();      

      if ( epoch == -1 ) break;
      
      logger << ".";
      if ( ++cnt % 50 == 0 ) logger << " " << cnt << " epochs\n";

      writer.epoch( edf.timeline.display_epoch( epoch ) );

      interval_t interval = edf.timeline.epoch( epoch );
      
      //
      // get signal data 
      //

      eigen_matslice_t mslice( edf , signals , interval );
           
      Eigen::MatrixXd & D = mslice.nonconst_data_ref();

      // D and Dst both use positions in the selected signal list.
      std::vector<int> good_rows;
      std::vector<int> bad_rows;
      for ( int s = 0; s < ns; ++s )
        {
          if ( edf.timeline.masked( epoch , signals.label(s) ) ) bad_rows.push_back( s );
          else good_rows.push_back( s );
        }
      
      
      // nothing to do
      if ( bad_rows.empty() )
	{
	  ++cnt_noaction;
	  continue;
	}

      // hopeless case: set epoch mask
      
      bool hopeless = good_rows.empty();

      if ( good_rows.size() < req_ch_cnt )
	hopeless = true;
      
      if ( good_rows.size() / (double)ns < req_ch_prop )
	hopeless = true;
	  
      if ( hopeless )
	{
	  int mc = edf.timeline.set_epoch_mask( epoch );
	  if ( mc == 1 ) ++cnt_masked;
	  continue;
	}

            
      //
      // Construct interpolation matrices
      //
      
      Eigen::MatrixXd invG;
      Eigen::MatrixXd Gi;
      
      edf.clocs.make_interpolation_matrices( good_rows , bad_rows ,
					     Dst, 
       					     &invG , &Gi , 
       					     m , order, lambda );
      
      
      //
      // interpolate
      //
      
      Eigen::MatrixXd I = edf.clocs.interpolate( D , good_rows , invG, Gi );

      double donor_rms = 0;
      if ( rms_ratio_limit > 0 )
        {
          std::vector<double> donor_scales;
          for ( int ch : good_rows )
            {
              const auto samples = D.col( ch );
              const double rms = ( samples.array() - samples.mean() ).matrix().stableNorm()
                / std::sqrt( samples.size() );
              if ( std::isfinite( rms ) ) donor_scales.push_back( rms );
            }
          if ( ! donor_scales.empty() ) donor_rms = MiscMath::median( donor_scales );
        }

      //
      // Update original signal
      //
      
      int a , b ; 
      
      if ( ! edf.timeline.epoch_records( epoch , &a , &b ) )
	Helper::halt( "internal error in interpolate()... are non-overlappnig epochs correctly set?" );
      
      //std::cerr << " epoch UPDTE = " << epoch << " --> " << a << " " << b << "\n";

      int repaired = 0;
      for ( int s = 0; s < I.cols(); ++s )
        {
          const int slot = signals( bad_rows[s] );
          const std::string label = signals.label( bad_rows[s] );
          const auto samples = I.col(s);
          const bool nonfinite = ! samples.allFinite();
          double rms = 0;
          bool scale_outlier = false;
          const bool compare_scale = rms_ratio_limit > 0 && donor_rms > 0;
          if ( ! nonfinite && compare_scale )
            {
              rms = ( samples.array() - samples.mean() ).matrix().stableNorm() / std::sqrt( samples.size() );
              scale_outlier = rms / rms_ratio_limit >= donor_rms || rms <= donor_rms / rms_ratio_limit;
            }

          if ( nonfinite || scale_outlier )
            {
              logger << "\n  warning: INTERPOLATE epoch " << edf.timeline.display_epoch( epoch )
                     << ", channel " << label;
              if ( nonfinite ) logger << ": non-finite reconstruction";
              if ( scale_outlier ) logger << ": centered RMS " << rms << ", median donor RMS " << donor_rms;
              logger << "; reconstruction skipped\n";

              writer.level( label , globals::signal_strat );
              writer.value( "NONFINITE" , int( nonfinite ) );
              writer.value( "SCALE_OUTLIER" , int( scale_outlier ) );
              if ( scale_outlier && std::isfinite( rms ) )
                {
                  writer.value( "RECON_RMS" , rms );
                  writer.value( "DONOR_RMS" , donor_rms );
                }
              writer.unlevel( globals::signal_strat );
              continue;
            }

          // update_records() clips to the current EDF limits. Re-encode the
          // entire channel if needed so existing samples keep their scale.
          // nb. EDF headers can have physical min > max
          const double lwr = std::min( edf.header.physical_min[slot] , edf.header.physical_max[slot] );
          const double upr = std::max( edf.header.physical_min[slot] , edf.header.physical_max[slot] );
          double pmin = std::min( lwr , samples.minCoeff() );
          double pmax = std::max( upr , samples.maxCoeff() );
          if ( pmin < lwr || pmax > upr )
            {
              const interval_t trace = edf.timeline.wholetrace( true );
              const std::vector<double> values = edf.fixedrate_signal( trace.start , trace.stop ,
                                                                      slot , 1 , nullptr , nullptr , nullptr , nullptr );
              int16_t dmin = edf.header.digital_min[slot];
              int16_t dmax = edf.header.digital_max[slot];
              edf.update_signal( slot , &values , &dmin , &dmax , &pmin , &pmax );
            }
          std::vector<double> p = eigen_ops::copy_vector( samples );
          edf.update_records( a , b , slot , &p );
          ++cnt_interpolated_chs[label];
          ++repaired;
          edf.timeline.unset_chep_mask( epoch , label );
        }

      if ( repaired > 0 ) ++cnt_interpolated_epochs;
      cnt_interpolated_cheps += repaired;

      //
      // Next epoch...
      //
    }

  
  writer.unepoch();
  
  logger << " all done\n";

  logger << " set mask for " << cnt_masked << " epochs without sufficient good channels\n";
  logger << " skipped " << cnt_noaction << " epochs without any bad channels\n";
  logger << " interpolated " << cnt_interpolated_epochs << " epochs, for " << cnt_interpolated_cheps << " ch/epoch pairs\n";

  writer.value( "NE_MASKED" , cnt_masked );
  writer.value( "NE_NONE" ,  cnt_noaction );
  writer.value( "NE_INTERPOLATED" , cnt_interpolated_epochs );
  writer.value( "NCHEP_INTERPOLATED" , cnt_interpolated_cheps );

  for (int s=0;s<signals.size();s++)
    {
      writer.level( signals.label(s) , globals::signal_strat );
      writer.value( "NE_INTERPOLATED" , cnt_interpolated_chs[ signals.label(s) ] );
      writer.value( "PCT_INTERPOLATED" , cnt_interpolated_chs[ signals.label(s) ] / (double)ne );
    }
  writer.unlevel( globals::signal_strat );
}



void dsptools::leave_one_out( edf_t & edf , param_t & param )
{

  // add m , order , lambda param
  
  // requires ome clocs to be attached
  if ( ! edf.clocs.attached() ) 
    edf.clocs.set_default();
  
  // signal list
  std::string signal_label = param.requires( "sig" );
  signal_list_t signals = edf.header.signal_list( signal_label );  

  // drop any non-data channels (modifies 'signals')
  edf.header.drop_annots_from_signal_list( &signals );

  const int ns = signals.size();
  if ( ns == 0 ) return;

  // that data are epoched 
  bool epoch = edf.timeline.epoched();
  if ( ! epoch ) Helper::halt( "requires epoch'ed data" ) ;
  
  // check all same SR
  int sr = 0;
  for (int s=0;s<signals.size();s++)
    {
      if ( sr == 0 ) sr = edf.header.sampling_freq( signals(s) ) ;
      if ( edf.header.sampling_freq( signals(s) ) != sr ) 
	Helper::halt( "requires all signals to have similar sampling rate" );      
    }


  //
  // for each channel, assume it is bad, and calculate G and Gi based on all other channels
  //
  
  std::vector<Eigen::MatrixXd> invG;
  std::vector<Eigen::MatrixXd> Gi;
  std::vector<std::vector<int> > good_channels;
  
  logger << " generating leave-one-out G matrices for " << signals.size() << " signals\n";

  //
  // Get full inter-electrode distance matrix
  //

  Eigen::MatrixXd Dst = edf.clocs.interelectrode_distance_matrix( signals , signals );
  
  for (int s=0;s<ns;s++)
    {

      std::vector<int> gc;
      for ( int s2 = 0; s2 < ns; ++s2 )
        if ( s != s2 ) gc.push_back( s2 );
      
      //
      // make matrices (edf.clocs.make_interpolation_matrices() allocates space to both G and invG)
      //
      
      Eigen::MatrixXd _invG;
      Eigen::MatrixXd _Gi;
      
      edf.clocs.make_interpolation_matrices( gc , { s } , Dst , &_invG , &_Gi );
      
      //
      // save all
      //

      invG.push_back( _invG );
      Gi.push_back( _Gi );
      good_channels.push_back( gc );      
      
    }
  

  //
  // Step through each epoch/channel
  //

  
  int ne = edf.timeline.first_epoch();

  logger << " now iterating through " << ne << " epochs\n";
	
  while ( 1 ) 
    {
      
      int epoch = edf.timeline.next_epoch();      
       
      if ( epoch == -1 ) break;
      
      writer.epoch( edf.timeline.display_epoch( epoch ) );

      interval_t interval = edf.timeline.epoch( epoch );
      
      eigen_matslice_t mslice( edf , signals , interval );
      
      const Eigen::MatrixXd & D = mslice.data_ref();
      
      //
      // interpole for each channel
      //
      
      for (int s=0;s<ns;s++)
	{
	  Eigen::MatrixXd & _invG = invG[s];
	  Eigen::MatrixXd & _Gi   = Gi[s];	  
	  std::vector<int> & _good_channels = good_channels[s];

	  // interpolate
	  Eigen::MatrixXd I = edf.clocs.interpolate( D , _good_channels , _invG, _Gi );
	  
	  // calculate error 
// 	  logger << "X " << s << "\t" 
// 		    << signals.label(s) << "\t" ;
	  
// 	  double error = 0;	  
// 	  const int nr = I.dim1();
// 	  for (int i=0;i<nr;i++)
// 	    {
// // 	      std::cout << s << "\t"
// // 			<< epoch << "\t"
// // 			<< I[i][0] << "\t"
// // 			<< D[i][s] << "\n";
// 	      error += ( I[i][0] - D[i][s] ) * ( I[i][0] - D[i][s] ) ;
// 	    }
	  // normalize
	  //	  error /= (double)nr;
	  
	  // correlation (FIXME.. use eigen ops instead...)
	  std::vector<double> x1 = eigen_ops::copy_vector( I.col(0) );
	  std::vector<double> x2 = eigen_ops::copy_vector( D.col(s) );
	  double r = Statistics::correlation( x1, x2 );

	    // *I.col_pointer(0)->data_pointer() , 
	    // *D.col_pointer(s)->data_pointer() );
	    
	  // write
	  writer.level( signals.label(s) , globals::signal_strat );
	  writer.value( "R" , r ); 
	  
	}
      writer.unlevel( globals::signal_strat );
            
    }
    writer.unepoch();

}









Eigen::MatrixXd dsptools::interpolate2D( const std::vector<double> & x , 
					 const std::vector<double> & y , 
					 const std::vector<double> & z , // values 
					 const double xmin , 
					 const double xmax ,
					 const int    nx , 
					 const double ymin , 
					 const double ymax ,
					 const int    ny ) 
{

  // 2D interpolation of scattered points to a uniform 2d grid, i.e. for topoplot()
  // see: pwl_interp_2d_scattered.cpp
  // which uses code from:
  // https://people.sc.fsu.edu/~jburkardt/cpp_src/pwl_interp_2d_scattered/pwl_interp_2d_scattered.html

  // number of nodes
  const int n = x.size();

  // input (x,y) coordinates, interleaved in a 2n vector
  std::vector<double> node_xy( 2 * n );
  int j=0;
  for (int i=0;i<2*n;i+=2) { 
    node_xy[i] = x[j]; 
    node_xy[i+1] = y[j]; 
    ++j; 
  } 

  //
  //  Set up the Delaunay triangulation
  //

  int num_triangles;
  std::vector<int> triangle_node( 2 * 3 * n );  // 3n is max size
  std::vector<int> neighbor( 2 * 3 * n );
    
  r8tris2 ( n , &(node_xy[0]), num_triangles, &(triangle_node[0]), &(neighbor[0]) );

  // r8tris2 ( int          number of nodes
  //           double *     node co-ordinates (2n) in (x,y) pairs
  // output
  //           int & t      number of triangles
  //           int * [3*t]  triangile nodes
  //           int * [3*t]  triangle neighbors
  
  for ( int j = 0; j < num_triangles; j++ )
    for ( int i = 0; i < 3; i++ )
      if ( 0 < neighbor[i+j*3] )
	neighbor[i+j*3] = neighbor[i+j*3] - 1;


  // print some output (SKIP)
   triangulation_order3_print ( n , num_triangles , &(node_xy[0]), &(triangle_node[0]), &(neighbor[0]) );

  //
  // Evaluate interpolants
  //
  
  const int nxy = nx * ny;
  std::vector<double> xyi( 2 * nxy ); 
 
  double xstep = ( xmax - xmin ) / (double)nx;
  double ystep = ( ymax - ymin ) / (double)ny;
  j = 0;
  for (int xi=0;xi<nx;xi++)
    {
      double xp = xmin + xi * xstep;	
      for (int yi=0;yi<ny;yi++)
 	{
 	  xyi[ j ] = xp;
 	  xyi[ j+1 ] = ymin + yi * ystep;	  
 	  j += 2;
 	}
    }
   
 
  // copy input to honor const status  
  std::vector<double> inp = z;
 
  // perform interpolation
  
  double * zi = pwl_interp_2d_scattered_value ( n,                    // number of points
						&(node_xy[0]),        // x,y co-oords
						&(inp[0]),            // &(z[0]) 
						num_triangles,       
						&(triangle_node[0]), 
						&(neighbor[0]), 
						nxy,                  // number of points to interpolate
						&(xyi[0]) );          // co-ords for interpolation points (2*ni)

  Eigen::MatrixXd Z = Eigen::MatrixXd::Zero( nx, ny );
  int k = 0;
  for ( int i = 0; i < nx; i++ )      
    for ( int j = 0; j < ny; j++ )
      Z(i,j) = zi[k++];

  delete [] zi ;
  
  return Z;
  
}




void dsptools::interpolate2D( topo_t * topo , const std::vector<double> & z )
{

  // alternate interface for above
  
  // input (x,y) coordinates, interleaved in a 2n vector, contain ed in topo->xy
  
  //
  //  Set up the Delaunay triangulation
  //

  int num_triangles;
  std::vector<int> triangle_node( 2 * 3 * topo->inp_n );  // 3n is max size
  std::vector<int> neighbor( 2 * 3 * topo->inp_n );

//   std::cout << "topo->inp_n = " << topo->inp_n << "\n";
//   std::cout << "topo->inp_xy " << topo->inp_xy.size() << "\n";
//   std::cout << "z = " << z.size() << "\n";

  r8tris2 ( topo->inp_n , 
 	    &(topo->inp_xy[0]), 
 	    num_triangles, 
 	    &(triangle_node[0]), 
 	    &(neighbor[0]) );
   
  for ( int j = 0; j < num_triangles; j++ )
    for ( int i = 0; i < 3; i++ )
      if ( 0 < neighbor[i+j*3] )
	neighbor[i+j*3] = neighbor[i+j*3] - 1;

//   triangulation_order3_print ( topo->inp_n , num_triangles , 
// 			       &(topo->inp_xy[0]), &(triangle_node[0]), &(neighbor[0]) );



  //
  // Evaluate interpolants
  //
  
  double * zi = pwl_interp_2d_scattered_value ( topo->inp_n, 
						&(topo->inp_xy[0]),  
						&(z[0]),          
						num_triangles,       
						&(triangle_node[0]), 
						&(neighbor[0]), 
						topo->out_n , 
						&(topo->out_xy[0]) ); 
  
   topo->out_z.resize( topo->out_n );
   for ( int k = 0; k < topo->out_n; k++ ) 
     {
       topo->out_z[k] = zi[k];
     }

  delete [] zi ;

  return;
}

