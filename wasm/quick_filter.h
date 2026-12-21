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

// Display-only quick filters for the lunaOnline waveform viewer.
//
// These filters shape what the browser draws. They never touch the working
// recording, so commands and exports see unfiltered data. The design favors
// stable, predictable display over exact frequency responses: a 2nd-order
// Butterworth bandpass (two biquads, bilinear transform prewarped at both
// edges) or a fixed-width notch, run forward and backward for zero phase,
// with steady-state initialization and odd-reflected padding at run edges.
//
// Header-only and self-contained so it can be unit tested natively and is
// compiled only into the WASM session.

#ifndef LUNA_WASM_QUICK_FILTER_H
#define LUNA_WASM_QUICK_FILTER_H

#include <algorithm>
#include <cmath>
#include <complex>
#include <string>
#include <vector>

namespace quick_filter {

struct preset_t {
  const char *id;
  const char *label;
  bool notch;
  double low;   // band lower cutoff, or notch center
  double high;  // band upper cutoff, or notch center
};

// The order here is the order the viewer lists them.
inline const std::vector<preset_t> &presets() {
  static const std::vector<preset_t> list = {
    {"none", "None", false, 0, 0},
    {"eeg", "EEG / EOG 0.3–35 Hz", false, 0.3, 35},
    {"delta", "Slow / delta 0.5–4 Hz", false, 0.5, 4},
    {"sigma", "Sigma 11–15 Hz", false, 11, 15},
    {"notch50", "50 Hz notch", true, 50, 50},
    {"notch60", "60 Hz notch", true, 60, 60},
    {"emg", "EMG 10–100 Hz", false, 10, 100},
    {"ecg", "ECG 0.3–70 Hz", false, 0.3, 70},
    {"resp", "Respiratory effort / thermal airflow 0.1–15 Hz", false, 0.1, 15},
  };
  return list;
}

inline const preset_t *find(const std::string &id) {
  for (const auto &p : presets())
    if (id == p.id) return &p;
  return nullptr;
}

// Bands: highest cutoff must be below this fraction of the sample rate, since
// band edges distort close to Nyquist.
constexpr double nyquist_margin = 0.45;
// Notches: fixed -3 dB width in Hz at any sample rate (Q = 30 at 60 Hz). A
// notch is available when its center plus this width fits below Nyquist.
constexpr double notch_width_hz = 2;
// Context is this many time constants of the slowest pole: e^-10 of any
// edge transient remains, which is invisible at display resolution.
constexpr double settle_time_constants = 10;

inline bool is_none(const preset_t &p) { return p.high <= 0; }

inline bool available(const preset_t &p, double rate) {
  if (is_none(p) || !(rate > 0)) return false;
  if (p.notch) return p.low + notch_width_hz < rate / 2;
  return p.high < nyquist_margin * rate;
}

// Transposed direct form II biquad, normalized so a0 = 1.
struct biquad_t {
  double b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0;
  double s1 = 0, s2 = 0;

  double step(double x) {
    const double y = b0 * x + s1;
    s1 = b1 * x - a1 * y + s2;
    s2 = b2 * x - a2 * y;
    return y;
  }
  // Set the state to the steady state for a constant input x; returns the
  // constant output, which feeds the next section.
  double settle(double x) {
    const double gain = (b0 + b1 + b2) / (1 + a1 + a2);
    const double y = gain * x;
    s2 = b2 * x - a2 * y;
    s1 = b1 * x - a1 * y + s2;
    return y;
  }
};

using complex_t = std::complex<double>;

// Notch with a fixed width in Hz: the analog notch (s^2 + W0^2) /
// (s^2 + B s + W0^2), with the center and both -3 dB edges prewarped, mapped
// by the bilinear transform. Unlike a constant-Q cookbook notch, it does not
// narrow (and settle ever more slowly) as the center approaches Nyquist.
// Gain is exactly 1 at DC and Nyquist and 0 at the center.
inline biquad_t notch(double freq, double rate, double width) {
  const double k = 2 * rate;
  const auto warp = [&](double f) { return k * std::tan(M_PI * f / rate); };
  const double w0sq = warp(freq) * warp(freq);
  const double bw = warp(freq + width / 2) - warp(freq - width / 2);
  const double a0 = k * k + bw * k + w0sq;
  biquad_t s;
  s.b0 = (k * k + w0sq) / a0; s.b1 = 2 * (w0sq - k * k) / a0; s.b2 = s.b0;
  s.a1 = s.b1; s.a2 = (k * k - bw * k + w0sq) / a0;
  return s;
}

// |H| of one section at digital frequency w (radians per sample).
inline double magnitude(const biquad_t &s, double w) {
  const complex_t z1 = std::polar(1.0, -w), z2 = z1 * z1;
  return std::abs((s.b0 + s.b1 * z1 + s.b2 * z2) / (1.0 + s.a1 * z1 + s.a2 * z2));
}

// 2nd-order Butterworth bandpass: the analog low-pass prototype poles,
// moved by s -> (s^2 + W0^2) / (B s) with prewarped edges, then mapped by the
// bilinear transform. Each pole pair becomes a biquad with zeros at DC and
// Nyquist, scaled to unit gain at the center frequency.
inline std::vector<biquad_t> bandpass(double low, double high, double rate) {
  const double k = 2 * rate;
  const double w1 = k * std::tan(M_PI * low / rate), w2 = k * std::tan(M_PI * high / rate);
  const double bw = w2 - w1, w0sq = w1 * w2;
  const complex_t prototype = std::polar(1.0, 3 * M_PI / 4);
  const complex_t root = std::sqrt(prototype * prototype * bw * bw - 4 * w0sq);
  const double center = 2 * std::atan(std::sqrt(w0sq) / k);
  std::vector<biquad_t> out;
  for (const complex_t pole : {(prototype * bw + root) / 2.0, (prototype * bw - root) / 2.0}) {
    const complex_t z = (k + pole) / (k - pole);
    biquad_t s;
    s.a1 = -2 * z.real();
    s.a2 = std::norm(z);
    s.b0 = 1; s.b1 = 0; s.b2 = -1;
    const double g = 1 / magnitude(s, center);
    s.b0 = g; s.b2 = -g;
    out.push_back(s);
  }
  return out;
}

inline std::vector<biquad_t> sections(const preset_t &p, double rate) {
  if (p.notch) return {notch(p.low, rate, notch_width_hz)};
  return bandpass(p.low, p.high, rate);
}

// Seconds of real signal to read on each side of the viewport, from the
// decay rate of the slowest pole.
inline double context_sec(const preset_t &p, double rate) {
  if (is_none(p)) return 0;
  double slowest = 0;
  for (const auto &s : sections(p, rate)) slowest = std::max(slowest, std::sqrt(std::max(s.a2, 0.0)));
  if (!(slowest > 0 && slowest < 1)) return 0;
  return settle_time_constants / (-std::log(slowest) * rate);
}

// One pass over x in place, starting from the steady state for x[0].
inline void pass(std::vector<biquad_t> &chain, std::vector<double> &x) {
  if (x.empty()) return;
  double level = x.front();
  for (auto &s : chain) level = s.settle(level);
  for (auto &v : x) {
    double y = v;
    for (auto &s : chain) y = s.step(y);
    v = y;
  }
}

// Zero-phase filter of one contiguous run, in place. pad is the number of
// odd-reflected samples added at each end.
inline void filter_run(const preset_t &p, double rate, double *x, size_t n, size_t pad) {
  if (n < 3) return;
  pad = std::min(pad, n - 1);
  std::vector<double> ext(n + 2 * pad);
  for (size_t k = 0; k < pad; ++k) {
    ext[k] = 2 * x[0] - x[pad - k];
    ext[pad + n + k] = 2 * x[n - 1] - x[n - 2 - k];
  }
  std::copy(x, x + n, ext.begin() + pad);
  auto chain = sections(p, rate);
  pass(chain, ext);
  std::reverse(ext.begin(), ext.end());
  pass(chain, ext);
  std::reverse(ext.begin(), ext.end());
  std::copy(ext.begin() + pad, ext.begin() + pad + n, x);
}

// Filter samples in place, splitting into contiguous runs wherever adjacent
// timestamps (in seconds) are more than 1.5 sample periods apart, so samples
// on one side of a gap never affect the other.
template <typename time_at_t>
void filter(const preset_t &p, double rate, std::vector<double> &samples, time_at_t time_at) {
  const size_t n = samples.size();
  const double max_gap = 1.5 / rate;
  const size_t pad = static_cast<size_t>(std::ceil(context_sec(p, rate) * rate));
  for (size_t begin = 0; begin < n;) {
    size_t end = begin + 1;
    while (end < n && time_at(end) - time_at(end - 1) <= max_gap) ++end;
    filter_run(p, rate, samples.data() + begin, end - begin, pad);
    begin = end;
  }
}

}  // namespace quick_filter

#endif
