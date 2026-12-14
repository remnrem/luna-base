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

#include "fftwrap.h"

#include <algorithm>

#include "edf/edf.h"
#include "timeline/timeline.h"
#include "miscmath/miscmath.h"

#include "helper/helper.h"
#include "miscmath/dynam.h"

#include "defs/defs.h"

#include "db/db.h"

extern writer_t writer;


//
// Complex FFT
//

namespace {
void check_sizes(int samples, int length, double rate)
{
  if (samples <= 0 || length < samples || rate <= 0)
    Helper::halt("invalid FFT sample count, transform size or sampling rate");
}

std::vector<double> make_window(int n, window_function_t window)
{
  if (window == WINDOW_TUKEY50) return MiscMath::tukey_window(n, 0.5);
  if (window == WINDOW_HANN) return MiscMath::hann_window(n);
  if (window == WINDOW_HAMMING) return MiscMath::hamming_window(n);
  return {};
}

double power_scale(const std::vector<double> &weights, int samples, double rate)
{
  double energy = weights.empty() ? samples : 0;
  for (double weight : weights) energy += weight * weight;
  return 1. / (energy * rate);
}

template<typename Spectrum>
void init_bins(Spectrum &fft, int length, double rate)
{
  fft.cutoff = length / 2 + 1;
  fft.X.assign(fft.cutoff, 0);
  fft.mag.assign(fft.cutoff, 0);
  fft.frq.resize(fft.cutoff);
  const double duration = length / rate;
  for (int i = 0; i < fft.cutoff; ++i) fft.frq[i] = i / duration;
}

template<typename Spectrum>
void summarize(Spectrum &fft, const std::vector<luna_fft::complex> &out, double scale,
               int length, double rate)
{
  if (fft.cutoff != length / 2 + 1) init_bins(fft, length, rate);
  for (int i = 0; i < fft.cutoff; ++i)
    {
      const double power = std::norm(out[i]);
      fft.mag[i] = std::sqrt(power);
      fft.X[i] = power * scale;
      // Preserve Luna's existing one-sided convention, including odd lengths.
      if (i > 0 && i < fft.cutoff - 1) fft.X[i] *= 2;
    }
}

template<typename Spectrum>
void merge_bins(Spectrum &fft)
{
  // Keep DC, use the upper frequency for each pair, retain a trailing singleton.
  int dst = 1;
  for (int i = 1; i < fft.cutoff; i += 2)
    {
      const int last = std::min(i + 1, fft.cutoff - 1);
      fft.frq[dst] = fft.frq[last];
      fft.X[dst++] = (fft.X[i] + fft.X[last]) * 0.5;
    }
  fft.frq.resize(dst);
  fft.X.resize(dst);
  fft.cutoff = dst;
}
}

void FFT::reset() { *this = FFT(); }

void FFT::init(int samples, int length, int rate, fft_t kind, window_function_t taper)
{
  check_sizes(samples, length, rate);
  Ndata = samples;
  Nfft = length;
  Fs = rate;
  type = kind;
  w = make_window(samples, taper);
  normalisation_factor = power_scale(w, samples, rate);
  out.resize(length);
  init_bins(*this, length, rate);
}

bool FFT::apply(const std::vector<double> &x)
{
  return apply(x.data(), x.size());
}

bool FFT::apply(const double *x, int n)
{
  if (!x || n < Ndata) Helper::halt("short FFT input");
  in.resize(Nfft);
  for (int i = 0; i < Ndata; ++i) in[i] = w.empty() ? x[i] : x[i] * w[i];
  std::fill(in.begin() + Ndata, in.end(), 0.);
  return apply(in);
}

bool FFT::apply(const std::vector<luna_fft::complex> &x)
{
  if (x.size() < Ndata || x.size() > Nfft) Helper::halt("invalid complex FFT input");
  const auto *src = &x;
  if (Ndata < Nfft && &x != &in)
    {
      in.resize(Nfft);
      std::copy_n(x.begin(), Ndata, in.begin());
      std::fill(in.begin() + Ndata, in.end(), 0.);
      src = &in;
    }
  const auto dir = type == FFT_FORWARD ? luna_fft::direction::forward : luna_fft::direction::backward;
  luna_fft::c2c(Nfft, *src, out, dir);
  summarize(*this, out, normalisation_factor, Nfft, Fs);
  return true;
}

std::vector<luna_fft::complex> FFT::transform() const { return out; }

std::vector<luna_fft::complex> FFT::scaled_transform() const
{
  auto result = out;
  for (auto &value : result) value *= 1. / Nfft;
  return result;
}

std::vector<double> FFT::inverse() const
{
  auto result = unscaled_inverse();
  for (auto &value : result) value /= Nfft;
  return result;
}

std::vector<double> FFT::unscaled_inverse() const
{
  std::vector<double> result(Nfft);
  for (int i = 0; i < Nfft; ++i) result[i] = out[i].real();
  return result;
}

void FFT::average_adjacent() { merge_bins(*this); }

bool FFT::add( frequency_band_t band , double f )
{
  const double lwr = globals::freq_band[ band ].first;
  const double upr = globals::freq_band[ band ].second;
  return f > lwr && f <= upr; 
}


double FFT::width( frequency_band_t band )
{
  return globals::freq_band[ band ].second - globals::freq_band[ band ].first;
}



// --------------------------------------------------------------------------
//
// Real 1D DFT (real to complex) 
//
// --------------------------------------------------------------------------

void real_FFT::reset() { *this = real_FFT(); }

void real_FFT::init(int samples, int length, double rate, window_function_t taper)
{
  check_sizes(samples, length, rate);
  Ndata = samples;
  Nfft = length;
  Fs = rate;
  w = make_window(samples, taper);
  normalisation_factor = power_scale(w, samples, rate);
  init_bins(*this, length, rate);
  out.resize(cutoff);
}

bool real_FFT::apply(const std::vector<double> &x)
{
  return apply(x.data(), x.size());
}

void real_FFT::execute(const double *x, int n)
{
  if (!x || n < Ndata) Helper::halt("short real FFT input");
  if (w.empty() && Ndata == Nfft)
    {
      luna_fft::r2c(Nfft, {x, std::size_t(n)}, out);
      return;
    }
  in.resize(Nfft);
  for (int i = 0; i < Ndata; ++i) in[i] = w.empty() ? x[i] : x[i] * w[i];
  std::fill(in.begin() + Ndata, in.end(), 0.);
  luna_fft::r2c(Nfft, in, out);
}

int real_FFT::batch_size(int rows) const
{
  // Up to 4 MiB of real+complex scratch, or one transform if larger.
  if (Nfft <= 0) Helper::halt("uninitialized real FFT");
  return std::min(rows, std::min(32, std::max(1, 262144 / Nfft)));
}

void real_FFT::power_batch(const double *samples, int step, int rows, double *power,
                           const double *tapers)
{
  const int bins = Nfft/2 + 1;
  if (!samples || !power || rows <= 0 || step < 0 || rows > batch_size(rows))
    Helper::halt("invalid spectral batch");
  const auto size = std::size_t(rows) * Nfft;
  const double *src = samples;
  if (tapers || !w.empty() || Ndata != Nfft || (rows > 1 && step != Nfft))
    {
      in.resize(size);
      for (int r = 0; r < rows; ++r)
        {
          const auto *x = samples + std::size_t(r) * step;
          auto *dst = in.data() + std::size_t(r) * Nfft;
          const auto *weights = tapers ? tapers + std::size_t(r) * Ndata : w.data();
          if (tapers || !w.empty())
            for (int i = 0; i < Ndata; ++i) dst[i] = x[i] * weights[i];
          else std::copy_n(x, Ndata, dst);
          std::fill(dst + Ndata, dst + Nfft, 0.);
        }
      src = in.data();
    }
  out.resize(std::size_t(rows) * bins);
  luna_fft::r2c(Nfft, {src, size}, out, rows);
  for (int row = 0; row < rows; ++row)
    {
      const auto offset = std::size_t(row) * bins;
      for (int f = 0; f < bins; ++f)
        {
          const auto index = offset + f;
          power[index] = std::norm(out[index]) * normalisation_factor;
          if (f > 0 && f < bins-1) power[index] *= 2;
        }
    }
  out.resize(bins);
}

bool real_FFT::apply(const double *x, int n)
{
  execute(x, n);
  summarize(*this, out, normalisation_factor, Nfft, Fs);
  return true;
}

std::vector<luna_fft::complex> real_FFT::transform() const
{
  // Legacy callers expect N values. Only the nonnegative bins are stored.
  std::vector<luna_fft::complex> result(Nfft);
  std::copy(out.begin(), out.end(), result.begin());
  for (int i = out.size(); i < Nfft; ++i) result[i] = std::conj(out[Nfft-i]);
  return result;
}

std::vector<luna_fft::complex> real_FFT::scaled_transform() const
{
  auto result = transform();
  for (auto &value : result) value *= 1. / Nfft;
  return result;
}

std::vector<double> real_FFT::inverse() const
{
  std::vector<double> result(Nfft);
  for (int i = 0; i < Nfft; ++i) result[i] = out[std::min(i, Nfft-i)].real() / Nfft;
  return result;
}

void real_FFT::average_adjacent() { merge_bins(*this); }

bool real_FFT::add( frequency_band_t band , double f )
{
  const double lwr = globals::freq_band[ band ].first;
  const double upr = globals::freq_band[ band ].second;
  return f > lwr && f <= upr; 
}


double real_FFT::width( frequency_band_t band )
{
  return globals::freq_band[ band ].second - globals::freq_band[ band ].first;
}



// --------------------------------------------------------------------------
//
// Real 1D inverse DFT  (complex -> real)
//
// --------------------------------------------------------------------------

void real_iFFT::reset() { *this = real_iFFT(); }

void real_iFFT::init(int samples, int length, int rate, window_function_t)
{
  check_sizes(samples, length, rate);
  Ndata = samples;
  Nfft = length;
  out.resize(length);
  init_bins(*this, length, rate);
}

bool real_iFFT::apply(const std::vector<luna_fft::complex> &x)
{
  const int bins = Nfft / 2 + 1;
  const int needed = std::min(Ndata, bins);
  if (x.size() < needed || x.size() > Nfft) Helper::halt("invalid inverse FFT input");
  if (needed < bins)
    {
      std::vector<luna_fft::complex> padded(bins);
      std::copy_n(x.begin(), needed, padded.begin());
      luna_fft::c2r(Nfft, padded, out);
    }
  else luna_fft::c2r(Nfft, x, out);
  return true;
}

std::vector<double> real_iFFT::inverse() const
{
  auto result = out;
  for (auto &value : result) value /= Nfft;
  return result;
}

std::vector<double> real_iFFT::unscaled_inverse() const { return out; }

// Welch algorithm
//
// --------------------------------------------------------------------------

void PWELCH::process()
{

  //
  // note:  for 'PSD' we specify the segment overlap (note increment)
  //   from that, we get the implied number of segments;
  //   but here, we take only the implied number of segments, and recalculate
  //   the overlap/increment;  here, we stretch the increment out if needed -
  //   it will be good as long as we can have an integer number of points
  //    i.e. 128 Hz
  //      segement-sec=5 segment-overlap=2  w/ a 30-second epoch
  //      implies a 3-second increment ( = 3 * 128 = 384 samople points)

  //      0 - 5
  //      3 - 8
  //      6 - 11
  //      9 - 14
  //      12 - 17
  //      15 - 20
  //      18 - 23
  //      21 - 26
  //      24 - 29
  //
  //  so, this would be short, i.e. needs to go to 30;  however, '9' segments is passed to PWELCH, which
  //  then figures that a 3.125 second = 400 (integer) sample point increment makes this work;  so, changes
  //  the actual extent of overlap.

  //segment 1; p = 0 .. 640
  //segment 2; p = 400 .. 1040
  //segment 3; p = 800 .. 1440
  //segment 4; p = 1200 .. 1840
  //segment 5; p = 1600 .. 2240
  //segment 6; p = 2000 .. 2640
  //segment 7; p = 2400 .. 3040
  //segment 8; p = 2800 .. 3440
  //segment 9; p = 3200 .. 3840

  // i.e. given 9 segments, changes increment to 3.125 (400 points) rather than 3 seconds, which
  // evenly takes us to the end of the 30-sec window;
  
  // in contrast, if we asked for: segement-sec=5 segment-overlap=3  w/ a 30-second epoch
  //   implies a 2-second increment: however, here it is not possible to get an integer number
  //   of sample points to span the whole region...
  //   Luna will then complain.   Does this really matter?  Probably not, i.e. as edge segments
  //   get less weight in the Welch averages than the central segments in any case... but seems
  //   awkward to completely skip regions, and so to keep things simple we insist on a fixed, integer
  //   increment value.
  
  //
  // segment 1; p = 0 .. 640
  // segment 2; p = 266 .. 906
  // segment 3; p = 532 .. 1172
  // segment 4; p = 798 .. 1438
  // segment 5; p = 1064 .. 1704
  // segment 6; p = 1330 .. 1970
  // segment 7; p = 1596 .. 2236
  // segment 8; p = 1862 .. 2502
  // segment 9; p = 2128 .. 2768
  // segment 10; p = 2394 .. 3034
  // segment 11; p = 2660 .. 3300
  // segment 12; p = 2926 .. 3566
  // segment 13; p = 3192 .. 3832
  //specified Welch segment parameters:
  //   - segment size    = 640 sample points
  //   - segment overlap = 374 sample points
  //   - implied increment = 266 sample points
  //   - last covered point = 3832 (of 3840)
  // error : Welch segment size/increment does not span epoch fully
	      

  //
  // From MATLAB parameterizatopm:
  //  K = (M-NOVERLAP)/(L-NOVERLAP)
  //    M = total_points = epoch size (in data-points)
  //    L = segment_size_points = segment size (in data-points)
  //    K = noverlap_segments = desired number of (overlapping) segments of size 'L' within 'M'
  //    NOVERLAP = noverlap_points 
  //
  
  if ( Fs <= 0 ) Helper::halt( "sample rate must be > 0 in PWELCH::process()" );
  if ( M <= 0 ) Helper::halt( "segment size (M) must be > 0 in PWELCH::process()" );

  int segment_size_points      = std::lround( M * Fs );   // 'nfft' in Matlab

  // handle special case: if only one segment, which is shorter than the total,
  // then allow for one extra segment (e.g. 5-sec epoch but 4-second window) 

  if ( segment_size_points < total_points && noverlap_segments == 1 )
    ++noverlap_segments;  

  if ( segment_size_points < 2 )
    Helper::halt( "Welch segment size too small: need at least 2 sample points (adjust segment-sec or SR)" );
  if ( noverlap_segments < 1 )
    Helper::halt( "Welch requires at least one segment" );
  
  int noverlap_points          = noverlap_segments > 1 
    ? ceil( ( noverlap_segments*segment_size_points - total_points  ) / double( noverlap_segments - 1 ) )
    : 0 ;
  
  int segment_increment_points = segment_size_points - noverlap_points;
  if ( segment_increment_points <= 0 )
    Helper::halt( "Welch segment increment is zero/negative; ensure overlap is less than segment size" );
  
  if (!data || segment_size_points > total_points)
    Helper::halt("Welch requires at least one complete segment");
  const int segments = 1 + (total_points - segment_size_points) / segment_increment_points;
  const int length = use_nextpow2 ? MiscMath::nextpow2(segment_size_points) : segment_size_points;
  real_FFT fft(segment_size_points, length, Fs, window);
  if (!do_normalization) fft.norm_fac(1.0);
  const int bins = fft.cutoff;
  if (average_adj) fft.average_adjacent();
  N = fft.cutoff;
  freq = fft.frq;
  psd.assign(N, 0);

  // per-segment values for medians: one row of 'segments' values per bin
  const int n_median = use_median ? ( median_bins < 0 ? N : std::min( N , median_bins ) ) : 0 ;
  std::vector<double> tracker;
  std::vector<std::vector<double>> lntracker;
  if (use_median) tracker.resize(std::size_t(n_median) * segments);
  if (calc_seg_sd)
    {
      lntracker.assign(N, std::vector<double>(segments));
      psdsd.resize(N);
    }

  const int batch = fft.batch_size(segments);
  std::vector<double> powers(std::size_t(batch) * bins);
  for (int start = 0; start < segments; start += batch)
    {
      const int count = std::min(batch, segments - start);
      fft.power_batch(data + start * segment_increment_points, segment_increment_points,
                      count, powers.data());
      for (int row = 0; row < count; ++row)
        {
          const auto *p = powers.data() + std::size_t(row) * bins;
          for (int i = 0; i < N; ++i)
            {
              double value = p[i];
              if (average_adj && i)
                value = (p[2*i-1] + p[std::min(2*i, bins-1)]) * 0.5;
              psd[i] += value;
              if (i < n_median) tracker[std::size_t(i) * segments + start + row] = value;
              if (calc_seg_sd) lntracker[i][start+row] = std::log(value);
            }
        }
    }

  // take average (mean or median) over segments
  //

  for (int i=0;i<psd.size();i++)
    {
      const double mn = psd[i] / (double)segments;
      //      std::cout << " seg psd " << i << " " << mn << " " << 10*log10(mn) << "\n";
      if ( calc_seg_sd )
	{	  
	  // sd of natural log scaled
	  const double sd = MiscMath::sdev( lntracker[i] );
	  
	  // CV, using formula for log-normal data	  
	  psdsd[i] = sqrt( exp( sd * sd ) -1 );
	  // psdsd[i] = mn > 0 ? sd / mn : 0 ;
	}

      
      if ( i < n_median )
	{
	  // average of lower & upper medians for even lists, i.e. as
	  // MiscMath::median( x , true ), but selecting in place
	  double * x = tracker.data() + std::size_t(i) * segments;
	  if ( segments == 1 ) psd[i] = x[0];
	  else if ( segments % 2 )
	    {
	      std::nth_element( x , x + ( segments - 1 ) / 2 , x + segments );
	      psd[i] = x[ ( segments - 1 ) / 2 ];
	    }
	  else
	    {
	      std::nth_element( x , x + segments / 2 , x + segments );
	      const double upper = x[ segments / 2 ];
	      const double lower = *std::max_element( x , x + segments / 2 );
	      psd[i] = ( lower + upper ) / 2.0;
	    }
	}
      else	
	psd[i] = mn;
      
    }
  
}



void PWELCH::psdsum( std::map<freq_range_t,double> * f )
{  
  std::map<freq_range_t,double>::iterator ii = f->begin();
  while ( ii != f->end() )
    {
      ii->second = psdsum( ii->first.first , ii->first.second ) ;      
      ++ii;
    }
}

void PWELCH::psdmean( std::map<freq_range_t,double> * f )
{

  std::map<freq_range_t,double>::iterator ii = f->begin();
  while ( ii != f->end() )
    {
      
      const double & lwr = ii->first.first;
      const double & upr = ii->first.second; 
      //      std::cout << " searching " << lwr << " " << upr << "\n";
      
      // add is l <= x < y 
      double r = 0;
      int c = 0;
      for (int i=0;i<N;i++) 
	{
	  if ( freq[i] >= upr ) break;
	  if ( freq[i] >= lwr ) { ++c; r += psd[i]; }
	}
      
      if ( c != 0 ) 
	ii->second = r / (double) c;
      
      ++ii;
    }
}



std::map<double,double> fft_spectrum( const std::vector<double> * d , int Fs )
{

  // gives relative log-power spectrum (used in scope for quick plotting)

  std::map<double,double> results;

  // using Welch if a large number of datapoints
  const int     np = d->size();
  const double sec = np/(double)Fs;
  
  // standalone FFT 
  if ( sec <= 60 ) 
    {
      
      real_FFT fft( np , np , Fs , WINDOW_HANN );
      fft.apply( *d );
      int N = fft.cutoff;
      
      for (int f=0;f<N;f++)
	{
	  if ( fft.frq[f] > 0.5 && fft.frq[f] < 30 ) 
	    {
	      int freq = fft.frq[f];
	      double x = log( fft.X[f] );
	      results[freq] += x;
	    }
	}

      
      //
      // gives relative log power 
      //

      double mx = -99999;
      double mn = 99999;
      
      std::map<double,double>::iterator ii = results.begin();
      while ( ii != results.end() ) 
	{
	  //std::cout << "orig = " << ii->first << " " << ii->second << "\n";
	  double x = ii->second;
	  if ( x < mn ) mn = x;
	  if ( x > mx ) mx = x;
	  ++ii;
	}
      
      ii = results.begin();
      while ( ii != results.end() ) 
	{
	  ii->second = ( ii->second - mn ) / ( mx - mn ) ;
	  ++ii;
	}
            
    }
  return results;
}


int bin_t::bin( const std::vector<double> & f , 
		const std::vector<double> & y ) 
{

  
  if ( f.size() != y.size() ) Helper::halt( "bin_t internal error" );
  
  bfa.clear();
  bfb.clear();  
  bspec.clear();
  nominal.clear();

  if ( f.size() < 2 ) return 0;

  
  //
  // no binning?
  //
  
  if ( fac == 1 )
    {
      for (int i=0;i<f.size();i++)
        {
	  if ( f[i] < mn_f ) continue;
          if ( f[i] > mx_f ) break;
          bfa.push_back( f[i] );
          bfb.push_back( f[i] );
          bspec.push_back( y[i] );
	  //nominal.push_back( Helper::dbl2str( f[i] ) );
	  nominal.push_back( "" );
        }
      return bspec.size();
    }

  //
  // integer binning, using lower value as the nominal seed
  //

  int i = 0;
  for (i=0;i<f.size();i++)
    if ( f[i] >= mn_f ) break;

  // put DC always as a separate value

  if ( mn_f == 0 ) 
    {
      bspec.push_back( y[0] );
      bfa.push_back( 0 );
      bfb.push_back( 0 );
      nominal.push_back( "0" );
      ++i;
    }

  // make bins

  for ( ;i<f.size(); i+=fac )
    {
      if ( ( i + fac - 1 ) < f.size() )
	{
	  if ( f[i+fac-1] > mx_f ) break;
	  
	  double sum = 0;
	  for (int j=i;j<i+fac;j++)
	    sum += y[i];
	  bspec.push_back( sum / (double)fac );
	  
	  bfa.push_back( f[i] );
	  bfb.push_back( f[i + fac - 1] );
	  // midpoint as nominal label
	  nominal.push_back( Helper::dbl2str( f[i] ) + "-" + Helper::dbl2str( f[i + fac - 1] ) );
	  //nominal.push_back( ( f[i + fac - 1]  + f[i] ) / 2.0  ); // use mean as nominal label
	}
    }
  
  return bspec.size();
  
  //
  // Old version below... ignore
  //

  
  // assume always from 0, DC component  
  // if ( f[0] == 0 ) 
  //   {
  //     bspec.push_back( y[0] );
  //     bfa.push_back( 0 );
  //     bfb.push_back( 0 );
  //     nominal.push_back( 0 );
  //   }

  //for (int ii=0;ii<f.size();ii++) std::cout << "Frq " << f[ii] << "\n";
  


  // double nyquist = 0.5 * Fs;
    
  // int num_freqs = f.size();
  
  // double df = f[1] - f[0];    

  // if ( w/df  < 1.0 ) Helper::halt( "bin resolution too small: min " + Helper::dbl2str( df ) );

  // int freqwin = (int) ( w / df ) ;      
  
  // if ( mx_f > nyquist ) mx_f = nyquist; 

  // double lower_f = 0;

  // for (int i = 0; i < num_freqs ; i += freqwin)
  //     {
	
  // 	double tem = 0.0;
	
  // 	int k = 0;
	
  // 	for (int j = i ; j < i + freqwin ; j++) 
  // 	  {
	    
  // 	    if (j > 0 && j < num_freqs - 1) // skip DC and Nyquist
  // 	      {	      	      
  // 		if ( f[j] >= mn_f && f[j] <= mx_f )
  // 		  {
  // 		    //std::cout << "adding " << f[j] << "\n";
  // 		    tem += y[j];
  // 		    k++;
  // 		  }
  // 	      }
  // 	  }
	
  // 	std::cout << "scanning " << f[i] << " to " << f[ i + freqwin -1 ] <<  " " << k << "\n";	
	
  // 	if ( k > 0 ) 
  // 	  {	  
  // 	    bspec.push_back( tem/(double)k );
  // 	    bfa.push_back( f[i-1] ); // less than 
  // 	    bfb.push_back( f[i+k-1] ); // greater than or equal to
  // 	    nominal.push_back( lower_f + w * 0.5 ); // intended midpoint 
  // 	    std::cout << "ADDING: k=" << k << " points in " <<  f[i-1]  << " < F <= " << f[i+k-1] << "\n";
  // 	  }

  // 	lower_f += w;
	
  //     }
  
  //   return bspec.size();

}




void psd_shape_metrics( const std::vector<double> & f , // frq
			const std::vector<double> & x , // log(power)
			const int w , 
			double * m1 ,
			double * m2 ,
			std::vector<double> * detrended ,
			std::vector<double> * smoothed , 
			std::vector<double> * difference )
{

  const int n = f.size();
  if ( x.size() != n )
    {
      std::cerr << f.size() << "\t" << x.size() << "\n";
      Helper::halt( "f and x of different sizes" );
    }

  // assume p = log power
  
  // put on 0..1 scale

  double xmin, xmax;
  MiscMath::minmax( x , &xmin, &xmax );

  std::vector<double> p(n);
  for (int i=0; i<n; i++)
    p[i] = ( x[i] - xmin ) / ( xmax - xmin );

  // overall linear detrend (nb. lin/log scale)
  // and Z-normalize

  double pa, pb;
  p = MiscMath::edge_detrend( p , &pa, &pb ) ;

  // get smoothed: ss = smoothed, pp = p - ss 
  std::vector<double> ss; 
  std::vector<double> pp = MiscMath::remove_median_filter( p , w , &ss );  
    
  double ppmin, ppmax;
  MiscMath::minmax( pp , &ppmin, &ppmax );
  
  // sum( abs(diff(pp)) ) 
  // m1 --> SPK

  *m1 = 0; 
  for (int i=1; i<n; i++)
    *m1 += abs( pp[i] - pp[i-1] ) ; 
  
  // peak-to-peak of difference
  if ( 0 ) 
    {
      *m1 = ( ppmax - ppmin ) ; 
    }  

  // kurtosis of delta (i.e. assume mean = 0 )
  // m2 --> KURT
  double numer = 0 , denom = 0;
  for (int i=0; i<n; i++)
    {
      numer += pow( pp[i] , 4 );
      denom += pow( pp[i] , 2 );
    }

  numer /= (double)n;
  denom /= (double)n;
  denom *= denom;
  *m2 = numer / denom - 3.0;
    
  // verbose reports?
  if ( detrended != NULL ) *detrended = p;
  if ( smoothed != NULL ) *smoothed = ss;
  if ( difference != NULL ) *difference = pp;
   
}



bool modal_freq_helper( const std::vector<double> & p ,
			const std::vector<double> & f ,
			double * peak_freq ,
			double * peak_ampl ,
			const double * flwr ,
			const double * fupr ,		 
			const bool norm , 
			const bool tolog )
{

  const int n = p.size();

  if ( n < 3 ) return false;
  
  double sum = 0;
  if ( norm )
    {
      for (int i=0; i<n; i++) sum += p[i];
      if ( sum == 0 ) return false;
    }
  
  // use log values for p (or normed p)
  // use norm or no
  std::vector<double> y( n );
  if ( tolog ) 
    for (int i=0; i<n; i++)
      y[i] = log( norm ? p[i] / norm : p[i] );
  else
    for (int i=0; i<n; i++)
      y[i] = norm ? p[i] / norm : p[i] ;
  
  // simple smoother
  std::vector<double> ypad(n+2);
  ypad[0] = y[1];
  ypad[n+1] = y[n-1];
  for (int i=0; i<n; i++)
    ypad[i+1] = y[i];

  // for (int i=0; i<ypad.size(); i++)
  //   std::cout << "ypad[" << i << "] = " << ypad[i] << "\n";

  //    0 1 2 3 4 5
  //  0 1 2 3 4 5 6 7

  for (int i=0; i<n; i++)
    {
      const int pi = i+1;
      y[i] = ( ypad[pi] + 0.5 * ( ypad[pi-1] + ypad[pi+1] ) ) * 0.5;
      //      std::cout << " f === " << f[i] << " " << y[i] << "\n";
    }

  
  // get max
  int mxi = -1;
  double mx = y[0];

  for (int i=0; i<n; i++)
    {
      if ( flwr != NULL && f[i] < *flwr ) continue;
      if ( fupr != NULL && f[i] > *fupr ) continue;
      if ( y[i] >= mx )
	{
	  mx = y[i];
	  mxi = i;
	}
    }
  
  if ( mxi == -1 ) return false;
  
  *peak_freq = f[mxi] ;
  *peak_ampl = y[mxi] ;

  // std::cout << " f , a = " << *peak_freq << " " << *peak_ampl << "\n";

  return true;
      
}


bool spectral_slope_helper( const std::vector<double> & psd , 
			    const std::vector<double> & freq , 
			    const std::vector<double> & fr , 
			    const double outlier , 
			    const bool display , 
			    double * b , double * bn , double * bi , double * rsq )
{
  
  std::vector<double> slope_y, slope_x;

  for (int f=0; f<psd.size(); f++)
    {      
      if ( freq[f] < fr[0]  ) continue;
      if ( freq[f] > fr[1] ) break;

      slope_x.push_back( log( freq[f] ) );
      
      if ( psd[f] <= 0 ) Helper::halt( "negative/zero PSD in spectral slope estimation" );
      slope_y.push_back( log( psd[f] ) );
      
    }
  
  const int n = slope_y.size();

  // 
  // remove outliers (in log-PSD space after fitting initial regression line)?
  //

  if ( outlier > 0 ) 
    {
      // first detrend, i.e. fit initial slope
      // n.b. assumes uniform spacing in frequencies
      
      std::vector<double> dt_y = MiscMath::detrend( slope_y );

      double mean_y = MiscMath::mean( dt_y );
      double sd_y = MiscMath::sdev( dt_y , mean_y );
      double lwr = mean_y - outlier * sd_y;
      double upr = mean_y + outlier * sd_y;

      std::vector<bool> exc( n );

      bool remove = false;

      for (int i=0; i<n; i++)
	{
	  exc[i] = dt_y[i] < lwr || dt_y[i] > upr  ;
	  if ( exc[i] ) remove = true; 	  
	}
      
      if ( remove )
	{
	  std::vector<double> cp_y = slope_y;
	  std::vector<double> cp_x = slope_x;
	  slope_x.clear(); 
	  slope_y.clear();
	  
	  for (int i=0; i<n; i++)
	    {
	      if ( ! exc[i] ) 
		{
		  slope_y.push_back( cp_y[i] );
		  slope_x.push_back( cp_x[i] );		  
		}
	    }	  
	  
	}
    }

  // not enough data?
  if ( slope_y.size() < 3 ) return false ;
  
  dynam_t spec_slope( slope_y , slope_x );
  double beta_spec_slope, beta_rsq, intercept;
  spec_slope.linear_trend( &beta_spec_slope , &beta_rsq , &intercept );

  if ( display ) 
    {
      writer.value( "SPEC_SLOPE" , beta_spec_slope );
      writer.value( "SPEC_INTERCEPT" , intercept );
      writer.value( "SPEC_RSQ" , beta_rsq );
      writer.value( "SPEC_SLOPE_N" , (int)slope_y.size() );
    }
  
  if ( b != NULL ) *b = beta_spec_slope;
  if ( bn != NULL ) *bn = (int)slope_y.size();
  if ( bi != NULL ) *bi = intercept;
  if ( rsq != NULL ) *rsq = beta_rsq;
  return true;
}





 void peakedness( const std::vector<double> & p , 
		  const std::vector<double> & f0 , 
		  const int peak_median_filter_n , 
		  const std::vector<double> & peak_range , 
		  const bool verbose )
 {
   
   double m1, m2;
   
   // detrended / smoothed / difference
   std::vector<double> shape1, shape2, shape3;
   
   const int n = p.size();
   
   std::vector<double> frq;
   std::vector<double> logged;
   
   for (int i=0; i<n; i++)
     {
       if ( f0[i] >= peak_range[0] && f0[i] <= peak_range[1] ) 
	 {
	   frq.push_back( f0[i] );
	   logged.push_back( 10*log10( p[i] ) );
	   
	 }
     }

   // not a wide enough region for median smoothing even?
   if ( frq.size() < peak_median_filter_n * 1.5 ) return;

   psd_shape_metrics( frq ,
		      logged , 
		      peak_median_filter_n , 
		      &m1, &m2 ,
		      &shape1, &shape2, &shape3);
   
   writer.value( "SPK" , m1 );
   writer.value( "KURT" , m2 );
   
   if ( verbose ) 
     {
       const int n2 = frq.size();
       for (int i=0; i<n2; i++)
	 {
	   writer.level( frq[i] , globals::freq_strat );
	   writer.value( "DT" , shape1[i] );
	   writer.value( "SM" , shape2[i] );
	   writer.value( "DF" , shape3[i] );		      
	 }
       writer.unlevel( globals::freq_strat );		  
       
     }
 }


