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

#include "fftw/cohfft.h"
#include "fftw/fftwrap.h"

#include "edf/edf.h"
#include "timeline/timeline.h"
#include "miscmath/miscmath.h"

#include "defs/defs.h"





void precoh_t::prepare( coherence_t * coh ,
			const int s ,
			const std::vector<double> & x )
  
{ 
  
  //
  // Cache complex coefficients for every pair involving this channel.
  // Adjacent-bin averaging is not implemented for cross-spectra: merging
  // would have to act on the products, not the stored coefficients.
  if (coh->average_adj) Helper::halt("COH does not support adjacent-bin averaging");
  real_FFT fftx(coh->segment_points, coh->segment_points, coh->Fs, coh->window);
  cutoff = fftx.cutoff;
  normalisation_factor = 2 * fftx.scale();
  if (frq.empty())
    {
      coh->N = cutoff;
      coh->res.resize(cutoff);
      frq = fftx.frq;
    }
  auto &psd_x = psd[s];
  psd_x.assign(cutoff, {});
  if (coh->segment_increment_points <= 0 || x.size() < coh->total_points)
    Helper::halt("invalid coherence window or channel length");
  const int count = 1 + (coh->total_points - coh->segment_points) / coh->segment_increment_points;
  if (count > 0)
    for (auto &bin : psd_x) bin.reserve(count);
  std::vector<double> scratch;
  for (int p = 0; p <= coh->total_points - coh->segment_points; p += coh->segment_increment_points)
    {
      const double *input = x.data() + p;
      if (coh->detrend || coh->zerocenter)
        {
          scratch.assign(input, input + coh->segment_points);
          if (coh->detrend) MiscMath::detrend(&scratch);
          else MiscMath::centre(&scratch);
          input = scratch.data();
        }
      fftx.execute(input, coh->segment_points);
      for (int i = 0; i < cutoff; ++i)
        psd_x[i].push_back(fftx.coefficients()[i]);
    }
}

void coherence_t::process( const int s1 , const int s2 )
{

  const auto &x = precoh.psd.at(s1);
  const auto &y = precoh.psd.at(s2);
  const double scale = precoh.normalisation_factor;
  for (int f = 0; f < precoh.cutoff; ++f)
    {
      const auto count = x[f].size();
      if (!count || count != y[f].size()) Helper::halt("inconsistent COH segment counts");
      double xx = 0, yy = 0;
      std::complex<double> xy(0, 0);
      for (std::size_t j = 0; j < count; ++j)
        {
          xx += scale * std::norm(x[f][j]);
          yy += scale * std::norm(y[f][j]);
          xy += scale * (x[f][j] * std::conj(y[f][j]));
        }
      res.sxx[f] = xx / count;
      res.syy[f] = yy / count;
      res.sxy[f] = xy / double(count);
      res.bad[f] = res.sxx[f] < 1e-10 || res.syy[f] < 1e-10;
    }
}
