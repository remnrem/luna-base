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

#include "transform.h"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>

#ifdef LUNA_USE_FFTW
#include <fftw3.h>
#include <mutex>
#else
#include <cstdlib>
#ifdef __EMSCRIPTEN__
#define POCKETFFT_NO_MULTITHREADING
#endif
#ifndef POCKETFFT_CACHE_SIZE
#define POCKETFFT_CACHE_SIZE 8
#endif
#include "pocketfft_hdronly.h"
#endif

namespace luna_fft {
namespace {

template<typename T>
std::size_t bytes(buffer<T> storage, int length, int count)
{
  if (!storage.data || length <= 0 || count <= 0 ||
      storage.size / count < static_cast<std::size_t>(length) ||
      std::numeric_limits<std::ptrdiff_t>::max() / sizeof(T) / count < static_cast<std::size_t>(length))
    throw std::invalid_argument("Invalid FFT dimensions or short buffer");
  return sizeof(T) * length * count;
}

template<typename Input, typename Output>
void check(buffer<Input> in, int ni, buffer<Output> out, int no, int count, bool inplace = false)
{
  const auto input_bytes = bytes(in, ni, count);
  const auto output_bytes = bytes(out, no, count);
  const auto a = reinterpret_cast<std::uintptr_t>(in.data);
  const auto b = reinterpret_cast<std::uintptr_t>(out.data);
  if (inplace && a == b) return;
  if (a <= b ? b - a < input_bytes : a - b < output_bytes)
    throw std::invalid_argument("Overlapping FFT buffers");
}

#ifdef LUNA_USE_FFTW
// Plans are reused with new-array execution. Borrowed subviews can have
// different alignments. ESTIMATE avoids planning on the contents of the input.
constexpr unsigned flags = FFTW_ESTIMATE | FFTW_UNALIGNED | FFTW_PRESERVE_INPUT;
std::mutex planner_mutex;

struct plan_cache {
  fftw_plan plan = nullptr;
  int length = 0;
  int batch = 0;

  ~plan_cache()
  {
    std::lock_guard<std::mutex> lock(planner_mutex);
    if (plan) fftw_destroy_plan(plan);
  }

  template<typename Create>
  fftw_plan get(int n, int count, Create create)
  {
    if (plan && length == n && batch == count) return plan;
    std::lock_guard<std::mutex> lock(planner_mutex);
    auto next = create();
    if (!next) throw std::runtime_error("FFTW plan creation failed");
    if (plan) fftw_destroy_plan(plan);
    length = n;
    batch = count;
    plan = next;
    return plan;
  }
};

fftw_complex *native(const complex *p)
{
  return reinterpret_cast<fftw_complex *>(const_cast<complex *>(p));
}
#else
std::size_t threads(int count)
{
#ifdef POCKETFFT_NO_MULTITHREADING
  return 1;
#else
  if (count == 1) return 1;
  static const long limit = [] {
    const char *value = std::getenv("LUNA_FFT_THREADS");
    if (!value) return 1L;
    char *end = nullptr;
    long n = std::strtol(value, &end, 10);
    return *end == 0 && n > 0 ? n : 1L;
  }();
  return std::min<long>(count, limit);
#endif
}

template<typename T>
pocketfft::stride_t strides(int length)
{
  return {std::ptrdiff_t(sizeof(T)) * length, sizeof(T)};
}
#endif
}

const char *version()
{
#ifdef LUNA_USE_FFTW
  return fftw_version;
#else
  return "PocketFFT ea778e3";
#endif
}

int good_size(int n)
{
  if (n <= 1) return n;
#ifdef LUNA_USE_FFTW
  // FFTW is efficient for 2^a 3^b 5^c 7^d
  long best = 0;
  for (long a = 1; a < 2L * n; a *= 2)
    for (long b = a; b < 2L * n; b *= 3)
      for (long c = b; c < 2L * n; c *= 5)
        for (long d = c; d < 2L * n; d *= 7)
          if (d >= n && (best == 0 || d < best)) best = d;
  if (best > std::numeric_limits<int>::max()) throw std::invalid_argument("FFT length too large");
  return static_cast<int>(best);
#else
  const std::size_t m = pocketfft::detail::util::good_size_real(std::size_t(n));
  if (m > std::size_t(std::numeric_limits<int>::max())) throw std::invalid_argument("FFT length too large");
  return static_cast<int>(m);
#endif
}

void r2c(int n, buffer<const double> in, buffer<complex> out, int count)
{
  const int bins = n / 2 + 1;
  check(in, n, out, bins, count);
#ifdef LUNA_USE_FFTW
  static thread_local plan_cache cache;
  auto src = const_cast<double *>(in.data);
  auto dst = native(out.data);
  auto plan = cache.get(n, count, [&] {
    return fftw_plan_many_dft_r2c(1, &n, count, src, nullptr, 1, n, dst, nullptr, 1, bins, flags);
  });
  fftw_execute_dft_r2c(plan, src, dst);
#else
  pocketfft::r2c<double>({std::size_t(count), std::size_t(n)}, strides<double>(n),
                         strides<complex>(bins), 1, true, in.data, out.data, 1., threads(count));
#endif
}

void c2r(int n, buffer<const complex> in, buffer<double> out, int count)
{
  const int bins = n / 2 + 1;
  check(in, bins, out, n, count);
#ifdef LUNA_USE_FFTW
  static thread_local plan_cache cache;
  auto src = native(in.data);
  auto plan = cache.get(n, count, [&] {
    return fftw_plan_many_dft_c2r(1, &n, count, src, nullptr, 1, bins, out.data, nullptr, 1, n, flags);
  });
  fftw_execute_dft_c2r(plan, src, out.data);
#else
  pocketfft::c2r<double>({std::size_t(count), std::size_t(n)}, strides<complex>(bins),
                         strides<double>(n), 1, false, in.data, out.data, 1., threads(count));
#endif
}

void c2c(int n, buffer<const complex> in, buffer<complex> out, direction dir, int count)
{
  check(in, n, out, n, count, true);
  const bool forward = dir == direction::forward;
#ifdef LUNA_USE_FFTW
  static thread_local plan_cache caches[2][2];
  auto &cache = caches[forward][in.data == out.data];
  auto src = native(in.data);
  auto dst = native(out.data);
  auto plan = cache.get(n, count, [&] {
    return fftw_plan_many_dft(1, &n, count, src, nullptr, 1, n, dst, nullptr, 1, n,
                              forward ? FFTW_FORWARD : FFTW_BACKWARD, flags);
  });
  fftw_execute_dft(plan, src, dst);
#else
  const auto stride = strides<complex>(n);
  pocketfft::c2c<double>({std::size_t(count), std::size_t(n)}, stride, stride, {1},
                         forward, in.data, out.data, 1., threads(count));
#endif
}
}
