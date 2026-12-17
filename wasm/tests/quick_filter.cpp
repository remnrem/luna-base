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

// Native unit test for wasm/quick_filter.h (display-only viewer filters).
// From the source root:
//   c++ -std=c++17 -O2 -I. wasm/tests/quick_filter.cpp -o /tmp/qf && /tmp/qf

#include "wasm/quick_filter.h"
#include <cassert>
#include <cstdio>
#include <random>

using namespace quick_filter;

static int failures = 0;
#define CHECK(cond, ...) do { if (!(cond)) { ++failures; std::printf("FAIL %s:%d ", __FILE__, __LINE__); \
  std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

static std::vector<double> tone(double f, double rate, double seconds, double amp = 1, double phase = 0) {
  std::vector<double> x(static_cast<size_t>(seconds * rate));
  for (size_t i = 0; i < x.size(); ++i) x[i] = amp * std::sin(2 * M_PI * f * i / rate + phase);
  return x;
}

static void run(const preset_t &p, double rate, std::vector<double> &x) {
  filter(p, rate, x, [&](size_t i) { return i / rate; });
}

// Sine amplitude (RMS x sqrt 2) over the middle half, away from edges.
static double middle_peak(const std::vector<double> &x) {
  double ss = 0;
  const size_t a = x.size() / 4, b = 3 * x.size() / 4;
  for (size_t i = a; i < b; ++i) ss += x[i] * x[i];
  return std::sqrt(2 * ss / (b - a));
}

static double gain(const char *id, double f, double rate) {
  auto x = tone(f, rate, 60);
  run(*find(id), rate, x);
  return middle_peak(x);
}

int main() {
  // Availability is a rate rule only: highest frequency < 0.45 fs.
  CHECK(!available(*find("emg"), 200), "EMG at 200 Hz");
  CHECK(available(*find("emg"), 256), "EMG at 256 Hz");
  CHECK(available(*find("notch60"), 125), "60 Hz notch at 125 Hz");
  CHECK(!available(*find("notch60"), 120), "60 Hz notch at 120 Hz");
  CHECK(!available(*find("ecg"), 125), "ECG band at 125 Hz");
  CHECK(available(*find("notch50"), 128), "50 Hz notch at 128 Hz");
  CHECK(available(*find("ecg"), 160), "ECG at 160 Hz");
  CHECK(!available(*find("none"), 256), "None is never a filter");
  CHECK(!find("bogus"), "unknown ID");

  // Passband preserved, stopband attenuated (forward-backward 2nd order).
  CHECK(gain("eeg", 10, 256) > 0.97, "EEG keeps 10 Hz: %g", gain("eeg", 10, 256));
  CHECK(gain("eeg", 80, 256) < 0.05, "EEG cuts 80 Hz: %g", gain("eeg", 80, 256));
  CHECK(gain("eeg", 0.03, 256) < 0.02, "EEG cuts 0.03 Hz: %g", gain("eeg", 0.03, 256));
  CHECK(std::abs(gain("eeg", 35, 256) - 0.5) < 0.05, "about -6 dB at cutoff: %g", gain("eeg", 35, 256));
  CHECK(gain("sigma", 13.5, 256) > 0.85, "sigma keeps 13.5 Hz: %g", gain("sigma", 13.5, 256));
  CHECK(gain("sigma", 2, 256) < 0.03, "sigma cuts 2 Hz: %g", gain("sigma", 2, 256));
  CHECK(gain("delta", 2, 128) > 0.85, "delta keeps 2 Hz: %g", gain("delta", 2, 128));
  CHECK(gain("delta", 12, 128) < 0.05, "delta cuts 12 Hz: %g", gain("delta", 12, 128));
  CHECK(gain("resp", 0.3, 32.1 * 2) > 0.85, "resp keeps 0.3 Hz: %g", gain("resp", 0.3, 64.2));

  // Notches reject mains and leave neighbors alone.
  CHECK(gain("notch50", 50, 256) < 0.02, "50 Hz rejected: %g", gain("notch50", 50, 256));
  CHECK(gain("notch50", 40, 256) > 0.98, "40 Hz kept: %g", gain("notch50", 40, 256));
  CHECK(gain("notch60", 60, 500) < 0.02, "60 Hz rejected: %g", gain("notch60", 60, 500));
  CHECK(gain("notch60", 50, 500) > 0.95, "50 Hz kept by 60 Hz notch: %g", gain("notch60", 50, 500));
  // Near Nyquist the notch keeps its width and settling time.
  CHECK(gain("notch60", 60, 125) < 0.02, "60 Hz rejected at 125 Hz: %g", gain("notch60", 60, 125));
  // At 96% of Nyquist the bilinear warp widens the skirts a little.
  for (double f : {10.0, 40.0, 62.0})
    CHECK(gain("notch60", f, 125) > 0.95, "%g Hz kept by 60 Hz notch at 125 Hz: %g", f, gain("notch60", f, 125));
  CHECK(gain("notch60", 55, 125) > 0.85, "55 Hz kept by 60 Hz notch at 125 Hz: %g", gain("notch60", 55, 125));
  CHECK(std::abs(gain("notch60", 61, 125) - 0.5) < 0.1, "about -6 dB at 61 Hz: %g", gain("notch60", 61, 125));
  for (double rate : {125.0, 128.0, 256.0, 1000.0})
    CHECK(context_sec(*find("notch60"), rate) < 2, "notch context at %g Hz: %g s", rate, context_sec(*find("notch60"), rate));

  // Zero phase: a passband tone keeps its sample alignment.
  {
    const double rate = 256;
    auto clean = tone(10, rate, 20), x = clean;
    auto hum = tone(60, rate, 20, 0.5);
    for (size_t i = 0; i < x.size(); ++i) x[i] += hum[i];
    run(*find("notch60"), rate, x);
    double err = 0;
    for (size_t i = x.size() / 4; i < 3 * x.size() / 4; ++i) err = std::max(err, std::abs(x[i] - clean[i]));
    CHECK(err < 0.03, "mixed tone restores 10 Hz in place: %g", err);
  }

  // Overlapping windows, each read with its own real context, agree away
  // from their edges.
  for (const char *id : {"eeg", "notch50", "resp"}) {
    const auto &p = *find(id);
    const double rate = 256;
    std::mt19937 rng(7);
    std::normal_distribution<double> noise;
    std::vector<double> full(static_cast<size_t>(400 * rate));
    for (auto &v : full) v = noise(rng) + 50;  // with a DC offset
    const size_t ctx = static_cast<size_t>(std::ceil(context_sec(p, rate) * rate));
    auto window = [&](double a, double b) {
      const size_t lo = static_cast<size_t>(a * rate) - ctx, hi = static_cast<size_t>(b * rate) + ctx;
      std::vector<double> x(full.begin() + lo, full.begin() + hi);
      run(p, rate, x);
      return std::vector<double>(x.begin() + ctx, x.end() - ctx);
    };
    const auto a = window(150, 180), b = window(160, 190);
    double worst = 0;
    for (size_t i = 0; i < static_cast<size_t>(20 * rate); ++i)
      worst = std::max(worst, std::abs(a[i + static_cast<size_t>(10 * rate)] - b[i]));
    CHECK(worst < 0.05, "%s overlapping windows agree: %g", id, worst);
  }

  // Samples on one side of a gap never affect the other side.
  {
    const double rate = 128;
    const auto &p = *find("eeg");
    auto base = tone(3, rate, 40);
    std::vector<double> times(base.size());
    for (size_t i = 0; i < times.size(); ++i) times[i] = i / rate + (i >= times.size() / 2 ? 100 : 0);
    auto changed = base;
    for (size_t i = changed.size() / 2; i < changed.size(); ++i) changed[i] += 1000;
    filter(p, rate, base, [&](size_t i) { return times[i]; });
    filter(p, rate, changed, [&](size_t i) { return times[i]; });
    bool same = true;
    for (size_t i = 0; i < base.size() / 2; ++i) same = same && base[i] == changed[i];
    CHECK(same, "gap isolates runs");
  }

  // A recording edge with a DC offset gives no large startup jump.
  {
    const double rate = 256;
    auto x = tone(10, rate, 30);
    for (auto &v : x) v += 200;
    run(*find("eeg"), rate, x);
    double edge = 0;
    for (size_t i = 0; i < static_cast<size_t>(rate); ++i) edge = std::max(edge, std::abs(x[i]));
    double tail = 0;
    for (size_t i = x.size() - static_cast<size_t>(rate); i < x.size(); ++i) tail = std::max(tail, std::abs(x[i]));
    CHECK(edge < 1.5 && tail < 1.5, "edges stay near the signal: %g %g", edge, tail);
  }

  // Runs shorter than three samples pass through.
  {
    std::vector<double> x = {5, 7};
    run(*find("eeg"), 256, x);
    CHECK(x[0] == 5 && x[1] == 7, "short run passes through");
  }

  std::printf(failures ? "%d failure(s)\n" : "quick_filter: all checks passed\n", failures);
  return failures ? 1 : 0;
}
