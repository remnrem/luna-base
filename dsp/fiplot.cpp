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

#include "fiplot.h"

#include "annot/annotate.h"
#include "cwt/cwt.h"
#include "db/db.h"
#include "dsp/emd.h"
#include "edf/edf.h"
#include "edf/slice.h"
#include "fftw/transform.h"
#include "helper/logger.h"
#include "param.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>

extern writer_t writer;
extern logger_t logger;

namespace {

struct bins_t
{
  double lower, upper, step;
  int count;

  bins_t( double lower, double upper, double step )
    : lower(lower), upper(upper), step(step)
  {
    const double width = (upper - lower) / step;
    if ( !std::isfinite(lower) || lower < 0 || !std::isfinite(step) || step <= 0
         || !std::isfinite(width) || upper <= lower || width >= std::numeric_limits<int>::max() )
      Helper::halt( "invalid FIP duration bounds or increment" );
    const double nearest = std::round(width);
    const double tolerance = 8 * std::numeric_limits<double>::epsilon() * std::max(1.0, width);
    count = std::abs(width - nearest) <= tolerance && nearest >= 1 ? nearest : std::ceil(width);
  }

  double midpoint( int bin ) const
  {
    const double start = lower + bin * step;
    return start + 0.5 * std::min(step, upper - start);
  }

  int index_of( double duration ) const
  {
    if ( duration < lower || duration >= upper ) return -1;
    const double index = (duration - lower) / step;
    const double tolerance = 8 * std::numeric_limits<double>::epsilon() * std::max(1.0, index);
    return std::min(count - 1, static_cast<int>(index + tolerance));
  }
};

struct row_t
{
  std::vector<double> weights;
  std::size_t samples = 0;
};

struct sample_span_t
{
  int start, stop;
};

struct annotation_samples_t
{
  struct boundary_t
  {
    int start, stop, preceding_samples;
  };

  std::vector<sample_span_t> instances;
  std::vector<boundary_t> coverage;
  std::vector<int> furthest_stop;

  annotation_samples_t( const std::vector<interval_t> & intervals,
                        const std::vector<uint64_t> & timestamps )
  {
    for (const auto & interval : intervals)
      {
        const auto first = std::lower_bound(timestamps.begin(), timestamps.end(), interval.start);
        const auto last = std::lower_bound(first, timestamps.end(), interval.stop);
        if ( first != last )
          instances.push_back({static_cast<int>(first - timestamps.begin()),
                               static_cast<int>(last - timestamps.begin())});
      }
    std::sort(instances.begin(), instances.end(), [](const auto & a, const auto & b)
              { return a.start < b.start; });

    for (const auto & span : instances)
      {
        furthest_stop.push_back(furthest_stop.empty() ? span.stop :
                                std::max(furthest_stop.back(), span.stop));
        if ( coverage.empty() )
          coverage.push_back({span.start, span.stop, 0});
        else if ( span.start <= coverage.back().stop )
          coverage.back().stop = std::max(coverage.back().stop, span.stop);
        else
          {
            const auto & previous = coverage.back();
            coverage.push_back({span.start, span.stop,
                                previous.preceding_samples + previous.stop - previous.start});
          }
      }
  }

  int before( int sample ) const
  {
    auto iter = std::upper_bound(coverage.begin(), coverage.end(), sample,
                                 [](int i, const auto & span) { return i < span.start; });
    if ( iter == coverage.begin() ) return 0;
    --iter;
    return iter->preceding_samples + std::min(sample, iter->stop) - iter->start;
  }

  int overlap( int start, int stop ) const
  {
    return before(stop) - before(start);
  }

  bool contains( int start, int stop ) const
  {
    const auto iter = std::upper_bound(instances.begin(), instances.end(), start,
                                       [](int i, const auto & span) { return i < span.start; });
    return iter != instances.begin() && furthest_stop[iter - instances.begin() - 1] >= stop;
  }

  int count_eligible( const std::vector<sample_span_t> & eligible ) const
  {
    int count = 0;
    auto segment = eligible.begin();
    for (const auto & span : instances)
      {
        while ( segment != eligible.end() && segment->stop <= span.start ) ++segment;
        if ( segment == eligible.end() ) break;
        if ( segment->start < span.stop ) ++count;
      }
    return count;
  }
};

using annotation_intervals_t = std::map<std::string, std::vector<interval_t>>;

void scale_to_unit( std::vector<double> & x )
{
  const auto extrema = std::minmax_element(x.begin(), x.end());
  const double low = *extrema.first;
  const double range = *extrema.second - low;
  if ( range == 0 )
    std::fill(x.begin(), x.end(), 0.0);
  else
    for (double & value : x) value = (value - low) / range;
}

template<typename Add>
void intervalize( std::vector<double> & x, double threshold, bool normalize,
                  bool log_power, Add add )
{
  const int n = x.size();
  if ( log_power )
    for (double & value : x) value = std::copysign(std::log1p(std::abs(value)), value);
  if ( normalize ) scale_to_unit(x);
  const double cutoff = threshold == 0 ? 0 :
    std::max(0.0, threshold * (std::accumulate(x.begin(), x.end(), 0.0) / n));

  // Find the end of each half-open excursion. Ties belong to the rightmost
  // minimum so a plateau contributes only once.
  std::vector<int> end(n);
  std::vector<int> stack;
  for (int i = n - 1; i >= 0; --i)
    {
      while ( !stack.empty() && x[stack.back()] > x[i] )
        stack.pop_back();
      end[i] = stack.empty() ? n : stack.back();
      stack.push_back(i);
    }

  stack.clear();
  for (int i = 0; i < n; ++i)
    {
      while ( !stack.empty() && x[stack.back()] >= x[i] ) stack.pop_back();
      const int left = stack.empty() ? -1 : stack.back();
      stack.push_back(i);
      if ( left == -1 || end[i] == n || x[i] <= cutoff ) continue;
      // The higher boundary sets the level where this excursion joins
      // its parent in the one-dimensional max-tree.
      const double parent = std::max({cutoff, x[left], x[end[i]]});
      add(left + 1, end[i], x[i] - parent);
    }
}

std::vector<double> frequencies( double lower, double upper, double increment,
                                 bool logarithmic, double fs )
{
  if ( !std::isfinite(lower) || !std::isfinite(upper) || lower <= 0 || upper < lower
       || upper > fs / 2 || !std::isfinite(increment) || increment <= 0
       || increment >= std::numeric_limits<int>::max() )
    Helper::halt( "invalid FIP frequency grid (require 0 < f-lwr <= f-upr <= Nyquist and a positive increment)" );
  if ( logarithmic )
    {
      if ( increment < 2 || std::floor(increment) != increment || lower == upper )
        Helper::halt( "FIP f-log requires an integer count >= 2 and distinct frequency bounds" );
      return MiscMath::logspace(lower, upper, increment);
    }

  if ( (upper - lower) / increment >= std::numeric_limits<int>::max()
       || (lower != upper && lower + increment == lower) )
    Helper::halt( "FIP frequency increment is too small" );
  const double tolerance = 8 * std::numeric_limits<double>::epsilon() * upper;
  std::vector<double> result;
  for (int i = 0; ; ++i)
    {
      const double f = lower + i * increment;
      if ( f > upper && f - upper > tolerance ) break;
      result.push_back(std::min(f, upper));
      if ( f >= upper || upper - f <= tolerance ) break;
    }
  return result;
}

struct surrogate_options_t
{
  int count = 0;
  int seed = 1;
  bool quiet = false;
  bool restrict_blocks = false;
  std::vector<interval_t> blocks;
};

struct phase_block_t
{
  sample_span_t span;
  std::vector<luna_fft::complex> spectrum;
};

void analyze_fip( const std::vector<double> & x, const std::vector<uint64_t> * tp, double fs,
                    double threshold, bool normalize, bool log_power,
                    double t_lwr, double t_upr, double t_inc, bool by_cycles,
                    double f_lwr, double f_upr, double f_inc, int wavelet_cycles,
                    bool logspace, bool verbose,
                    const annotation_intervals_t & annotations, bool contained,
                    const surrogate_options_t & surrogates )
{
  const bins_t bins(t_lwr, t_upr, t_inc);
  if ( !std::isfinite(fs) || fs <= 0 || !std::isfinite(threshold) || threshold < 0
       || x.size() > std::numeric_limits<int>::max() || (tp && tp->size() != x.size()) )
    Helper::halt( "invalid FIP sampling rate, threshold or sample timestamps" );
  const bool envelope = wavelet_cycles == 0;
  if ( envelope && by_cycles ) Helper::halt( "FIP envelope mode requires time bins" );
  const auto freqs = envelope ? std::vector<double>{-1, 1, 0} :
    frequencies(f_lwr, f_upr, f_inc, logspace, fs);

  CWT cwt;
  if ( !envelope )
    {
      cwt.set_sampling_rate(fs);
      double support = 10;
      const double cycle_width = std::sqrt(2 * std::log(2.0)) * wavelet_cycles / M_PI;
      if ( wavelet_cycles > 0 ) support = std::max(support, 8 * cycle_width / freqs.front());
      const double wavelet_samples = std::ceil(support * fs);
      // CWT pads to a power of two stored as a signed int.
      constexpr int max_fft_size = std::numeric_limits<int>::max() / 2 + 1;
      if ( !std::isfinite(wavelet_samples) || wavelet_samples < 2
           || wavelet_samples + x.size() > max_fft_size )
        Helper::halt( "FIP wavelet and signal exceed supported convolution size" );
      for (double f : freqs)
        cwt.alt_add_wavelet(f, wavelet_cycles > 0 ? cycle_width / f : CWT::pick_fwhm(f), support);
    }

  std::vector<annotation_samples_t> groups;
  if ( !annotations.empty() )
    {
      if ( !tp || !std::is_sorted(tp->begin(), tp->end()) )
        Helper::halt("FIP annot requires ordered sample timestamps");
      for (const auto & annotation : annotations) groups.emplace_back(annotation.second, *tp);
    }
  const auto group_count = groups.empty() ? 1 : groups.size();
  const auto empty_rows = [&]()
  {
    return std::vector<std::vector<row_t>>(freqs.size(),
      std::vector<row_t>(group_count, row_t{std::vector<double>(bins.count), 0}));
  };
  std::vector<std::vector<sample_span_t>> eligible(freqs.size());
  std::vector<sample_span_t> segments;
  const long double gap = 1.5L * globals::tp_1sec / fs;
  const double shortest_scale = by_cycles ? freqs.back() / fs : 1 / fs;
  for (std::size_t start = 0; start < x.size(); )
    {
      if ( !std::isfinite(x[start]) )
        {
          ++start;
          continue;
        }
      std::size_t stop = start + 1;
      while ( stop < x.size() && std::isfinite(x[stop]) &&
              (!tp || ((*tp)[stop] > (*tp)[stop - 1] && (*tp)[stop] - (*tp)[stop - 1] <= gap)) )
        ++stop;

      if ( stop - start >= 3 && (stop - start) * shortest_scale >= 2 * bins.upper )
        segments.push_back({static_cast<int>(start), static_cast<int>(stop)});
      start = stop;
    }

  const auto calculate = [&](const std::vector<double> & signal, bool observed)
  {
    auto rows = empty_rows();
    for (const auto & span : segments)
      {
        const int start = span.start;
        const int stop = span.stop;
        std::vector<double> segment;
        const bool copy = envelope || start != 0 || static_cast<std::size_t>(stop) != signal.size();
        if ( copy ) segment.assign(signal.begin() + start, signal.begin() + stop);
        const auto consume = [&](int fi, std::vector<double> & power)
        {
          if ( verbose && observed )
            logger << "  FIP " << freqs[fi] << " over samples " << start << " to " << stop - 1 << "\n";
          const double scale = (by_cycles ? freqs[fi] : 1) / fs;
          if ( power.empty() || power.size() * scale < 2 * bins.upper ) return;

          auto & frequency = rows[fi];
          if ( groups.empty() )
            frequency.front().samples += power.size();
          else
            {
              if ( observed ) eligible[fi].push_back(span);
              for (std::size_t g = 0; g < groups.size(); ++g)
                frequency[g].samples += groups[g].overlap(start, stop);
            }

          intervalize(power, threshold, normalize, log_power,
                      [&](int first, int last, double height)
          {
            const int length = last - first;
            const int bin = bins.index_of(length * scale);
            if ( height <= 0 || bin < 0 ) return;
            if ( groups.empty() )
              {
                frequency.front().weights[bin] += length * height;
                return;
              }

            const int begin = start + first;
            const int end = start + last;
            for (std::size_t g = 0; g < groups.size(); ++g)
              {
                const int samples = contained
                  ? (groups[g].contains(begin, end) ? length : 0)
                  : groups[g].overlap(begin, end);
                frequency[g].weights[bin] += samples * height;
              }
          });
        };

        if ( envelope )
          {
            std::vector<double> low, high;
            emd_t::envelope_mean(segment, false, &low, &high);
            consume(0, low);
            consume(1, high);
            scale_to_unit(segment);
            consume(2, segment);
          }
        else
          {
            cwt.load(copy ? &segment : &signal);
            cwt.for_each_power(consume);
          }
      }
    return rows;
  };

  const auto rows = calculate(x, true);
  std::vector<std::vector<row_t>> null_sum;
  if ( surrogates.count )
    {
      std::vector<sample_span_t> requested;
      if ( surrogates.restrict_blocks )
        {
          if ( !tp || !std::is_sorted(tp->begin(), tp->end()) )
            Helper::halt("FIP surrogate-blocks requires ordered sample timestamps");
          for (const auto & block : surrogates.blocks)
            {
              const auto first = std::lower_bound(tp->begin(), tp->end(), block.start);
              const auto last = std::lower_bound(first, tp->end(), block.stop);
              if ( first != last )
                requested.push_back({static_cast<int>(first - tp->begin()),
                                     static_cast<int>(last - tp->begin())});
            }
        }
      else
        requested = segments;

      // Intersect explicit blocks with usable segments. Cache each observed
      // spectrum once and leave all other samples untouched in each draw.
      std::vector<phase_block_t> blocks;
      auto first_block = requested.begin();
      for (const auto & segment : segments)
        {
          while ( first_block != requested.end() && first_block->stop <= segment.start )
            ++first_block;
          for (auto block = first_block; block != requested.end() && block->start < segment.stop; ++block)
            {
              const int start = std::max(segment.start, block->start);
              const int stop = std::min(segment.stop, block->stop);
              const int length = stop - start;
              if ( length < 3 ) continue;
              phase_block_t spectrum{{start, stop}, std::vector<luna_fft::complex>(length / 2 + 1)};
              luna_fft::r2c(length, {x.data() + start, static_cast<std::size_t>(length)}, spectrum.spectrum);
              blocks.push_back(std::move(spectrum));
            }
        }

      null_sum = empty_rows();
      if ( !blocks.empty() )
        {
          std::mt19937_64 rng(surrogates.seed);
          std::uniform_real_distribution<double> angle(0, 2 * M_PI);
          std::vector<double> randomized = x;
          std::vector<luna_fft::complex> spectrum;
          if ( !surrogates.quiet ) logger << "  ";
          for (int draw = 0; draw < surrogates.count; ++draw)
            {
              for (const auto & block : blocks)
                {
                  const int length = block.span.stop - block.span.start;
                  spectrum = block.spectrum;
                  // Keep DC and, for even lengths, the real Nyquist coefficient.
                  const int limit = length / 2 + length % 2;
                  for (int k = 1; k < limit; ++k)
                    spectrum[k] = std::polar(std::abs(spectrum[k]), angle(rng));
                  double * out = randomized.data() + block.span.start;
                  luna_fft::c2r(length, spectrum, {out, static_cast<std::size_t>(length)});
                  for (int k = 0; k < length; ++k) out[k] /= length;
                }

              const auto result = calculate(randomized, false);
              for (std::size_t fi = 0; fi < freqs.size(); ++fi)
                for (std::size_t g = 0; g < group_count; ++g)
                  {
                    const auto & row = result[fi][g];
                    if ( !row.samples ) continue;
                    auto & sum = null_sum[fi][g];
                    ++sum.samples;
                    for (int b = 0; b < bins.count; ++b)
                      sum.weights[b] += row.weights[b] / row.samples;
                  }

              if ( surrogates.quiet ) continue;
              const int completed = draw + 1;
              logger << ".";
              if ( completed % 50 == 0 || completed == surrogates.count )
                {
                  logger << " " << completed << " of " << surrogates.count << " replicates done\n";
                  if ( completed < surrogates.count ) logger << "  ";
                }
              else if ( completed % 10 == 0 )
                logger << " ";
            }
        }
    }

  for (std::size_t fi = 0; fi < freqs.size(); ++fi)
    {
      writer.level(freqs[fi], globals::freq_strat);
      auto annotation = annotations.begin();
      for (std::size_t g = 0; g < group_count; ++g)
        {
          const auto & row = rows[fi][g];
          if ( !groups.empty() )
            {
              writer.level(annotation->first, globals::annot_strat);
              ++annotation;
              writer.value("SEC", row.samples / fs);
              writer.value("N", groups[g].count_eligible(eligible[fi]));
            }
          const double total = std::accumulate(row.weights.begin(), row.weights.end(), 0.0);
          for (int b = 0; b < bins.count; ++b)
            {
              writer.level(bins.midpoint(b), "TBIN");
              if ( row.samples ) writer.value("FIP", row.weights[b] / row.samples);
              else writer.missing_value("FIP");
              if ( total > 0 ) writer.value("ZIP", row.weights[b] / total);
              else writer.missing_value("ZIP");
              if ( surrogates.count )
                {
                  const auto & sum = null_sum[fi][g];
                  if ( sum.samples )
                    writer.value("FIP_NULL", sum.weights[b] / sum.samples);
                  else
                    writer.missing_value("FIP_NULL");
                  if ( sum.samples && row.samples )
                    writer.value("FIP_DIFF", row.weights[b] / row.samples - sum.weights[b] / sum.samples);
                  else
                    writer.missing_value("FIP_DIFF");
                }
            }
          writer.unlevel("TBIN");
        }
      if ( !groups.empty() ) writer.unlevel(globals::annot_strat);
    }
  writer.unlevel(globals::freq_strat);
}

} // namespace

void fiplot_wrapper( edf_t & edf, const param_t & param,
                     const std::vector<double> * raw, const int * sr )
{
  const bool cycle_bounds = param.has("c-lwr") || param.has("c-upr") || param.has("c-inc");
  const bool by_cycles = param.yesno("by-cycles") || cycle_bounds;
  const bool time_bounds = param.has("t-lwr") || param.has("t-upr") || param.has("t-inc");
  if ( cycle_bounds && time_bounds ) Helper::halt( "FIP cannot mix t-* and c-* bounds" );
  if ( param.has("f-log") && param.has("f-inc") ) Helper::halt( "FIP cannot combine f-log and f-inc" );

  const auto bound = [&](const char * time_key, const char * cycle_key, double seconds, double cycles)
  {
    if ( param.has(cycle_key) ) return param.requires_dbl(cycle_key);
    if ( param.has(time_key) ) return param.requires_dbl(time_key);
    return by_cycles ? cycles : seconds;
  };
  const double lower = bound("t-lwr", "c-lwr", 0.1, 1);
  const double upper = bound("t-upr", "c-upr", 4, 7);
  const double step = bound("t-inc", "c-inc", 0.1, 1);
  const bool logspace = param.has("f-log");
  const double f_lower = param.has("f-lwr") ? param.requires_dbl("f-lwr") : 1;
  const double f_upper = param.has("f-upr") ? param.requires_dbl("f-upr") : 20;
  const double f_step = logspace ? param.requires_int("f-log") :
    (param.has("f-inc") ? param.requires_dbl("f-inc") : 1);

  const bool envelope = param.yesno("envelope");
  const int cycles = param.has("cycles") ? param.requires_int("cycles") : -1;
  if ( param.has("cycles") && cycles < 0 ) Helper::halt( "FIP cycles must be nonnegative" );
  if ( (envelope || cycles == 0) &&
       (by_cycles || param.has("f-lwr") || param.has("f-upr") || param.has("f-inc") || logspace) )
    Helper::halt( "FIP envelope mode requires time bins and has no frequency grid" );
  if ( envelope && cycles > 0 ) Helper::halt( "FIP envelope mode cannot specify wavelet cycles" );

  const double threshold = param.has("th") ? param.requires_dbl("th") : 0;
  const bool contained = param.yesno("annot-contained");
  if ( contained && !param.has("annot") ) Helper::halt("FIP annot-contained requires annot");
  annotation_intervals_t annotations;
  if ( param.has("annot") )
    {
      if ( raw ) Helper::halt("FIP annot requires an EDF timeline");
      for (const auto & label : param.strvector("annot"))
        {
          auto & intervals = annotations[label];
          const annot_t * annot = edf.annotations->find(label);
          if ( !annot ) continue;
          for (const auto & event : annot->interval_events)
            if ( event.first.interval.start < event.first.interval.stop )
              intervals.push_back(event.first.interval);
        }
      if ( annotations.empty() ) Helper::halt("FIP annot requires one or more annotation labels");
    }

  surrogate_options_t surrogates;
  surrogates.quiet = param.yesno("surrogate-quiet");
  if ( param.has("surrogates") )
    {
      surrogates.count = param.requires_int("surrogates");
      if ( surrogates.count < 1 ) Helper::halt("FIP surrogates requires a positive replicate count");
    }
  surrogates.restrict_blocks = param.has("surrogate-blocks");
  if ( (surrogates.restrict_blocks || param.has("surrogate-seed")) && !surrogates.count )
    Helper::halt("FIP surrogate-blocks and surrogate-seed require surrogates");
  if ( param.has("surrogate-seed") )
    {
      surrogates.seed = param.requires_int("surrogate-seed");
      if ( surrogates.seed < 0 ) Helper::halt("FIP surrogate-seed must be nonnegative");
    }
  if ( surrogates.restrict_blocks )
    {
      if ( raw ) Helper::halt("FIP surrogate-blocks requires an EDF timeline");
      std::set<interval_t> blocks;
      const auto labels = param.strvector("surrogate-blocks");
      if ( labels.empty() ) Helper::halt("FIP surrogate-blocks requires annotation labels");
      for (const auto & label : labels)
        {
          const auto * annot = edf.annotations->find(label);
          if ( !annot ) continue;
          for (const auto & event : annot->interval_events)
            if ( event.first.interval.start < event.first.interval.stop )
              blocks.insert(event.first.interval);
        }
      for (const auto & block : blocks)
        {
          if ( !surrogates.blocks.empty() && block.start < surrogates.blocks.back().stop )
            Helper::halt("FIP surrogate-blocks contains overlapping intervals");
          surrogates.blocks.push_back(block);
        }
    }

  const auto analyze = [&](const std::vector<double> & x, const std::vector<uint64_t> * tp, double fs)
  {
    analyze_fip(x, tp, fs, threshold, param.yesno("norm"), param.yesno("log"),
                lower, upper, step, by_cycles, f_lower, f_upper, f_step,
                envelope ? 0 : cycles, logspace, param.yesno("verbose"),
                annotations, contained, surrogates);
  };

  if ( raw )
    {
      if ( !sr || *sr <= 0 || raw->size() <= 2 ) Helper::halt( "FIP requires raw samples and a positive sample rate" );
      writer.level("RAW", globals::signal_strat);
      analyze(*raw, nullptr, *sr);
      writer.unlevel(globals::signal_strat);
      return;
    }

  const signal_list_t signals = edf.header.signal_list(param.requires("sig"));
  const auto rates = edf.header.sampling_freq(signals);
  const interval_t interval = edf.timeline.wholetrace();
  const bool masked = edf.timeline.is_epoch_mask_set();
  std::set<interval_t> retained;
  if ( masked )
    {
      for (int e = 0; e < edf.timeline.num_total_epochs(); ++e)
        if ( !edf.timeline.masked(e) ) retained.insert(edf.timeline.epoch(e));
      retained = annotate_t::flatten(retained);
    }
  for (int s = 0; s < signals.size(); ++s)
    {
      if ( edf.header.is_annotation_channel(signals(s)) ) continue;
      slice_t slice(edf, signals(s), interval);
      if ( slice.pdata()->size() <= 2 ) continue;
      writer.level(signals.label(s), globals::signal_strat);
      if ( masked )
        {
          auto data = *slice.pdata();
          const auto & times = *slice.ptimepoints();
          auto keep = retained.begin();
          for (std::size_t i = 0; i < times.size(); ++i)
            {
              while ( keep != retained.end() && keep->stop <= times[i] ) ++keep;
              if ( keep == retained.end() || times[i] < keep->start )
                data[i] = std::numeric_limits<double>::quiet_NaN();
            }
          analyze(data, &times, rates[s]);
        }
      else
        analyze(*slice.pdata(), slice.ptimepoints(), rates[s]);
      writer.unlevel(globals::signal_strat);
    }
}

fiplot_t::fiplot_t( const std::vector<double> & x, const std::vector<uint64_t> * tp, double fs,
                    double threshold, bool normalize, bool log_power,
                    double t_lwr, double t_upr, double t_inc, bool by_cycles,
                    double f_lwr, double f_upr, double f_inc, int wavelet_cycles,
                    bool logspace, bool verbose )
{
  analyze_fip(x, tp, fs, threshold, normalize, log_power, t_lwr, t_upr, t_inc,
              by_cycles, f_lwr, f_upr, f_inc, wavelet_cycles, logspace, verbose,
              {}, false, {});
}
