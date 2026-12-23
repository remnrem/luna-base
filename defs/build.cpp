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

#include "defs/defs.h"
#include "fftw/transform.h"
#include "stats/Eigen/Core"

#ifdef HAS_ORT
#include <onnxruntime/core/session/onnxruntime_c_api.h>
#endif

// Details of this build. The Makefile recompiles this file whenever any other
// Luna object, main.cpp or the git commit changes, so they are always current.

std::string globals::build_date()
{
  return __DATE__ " " __TIME__;
}

std::string globals::git_commit()
{
#ifdef LUNA_GIT_COMMIT
  return LUNA_GIT_COMMIT;
#else
  return "";
#endif
}

std::string globals::build_platform()
{
#if defined(__EMSCRIPTEN__)
  return "WebAssembly";
#else
#if defined(_WIN32)
  std::string os = "Windows";
#elif defined(__APPLE__)
  std::string os = "macOS";
#elif defined(__linux__)
  std::string os = "Linux";
#else
  std::string os = "unknown OS";
#endif
#if defined(__aarch64__) || defined(_M_ARM64)
  return os + " arm64";
#elif defined(__x86_64__) || defined(_M_X64)
  return os + " x86_64";
#else
  return os;
#endif
#endif
}

std::string globals::build_libraries()
{
  std::string s = "Eigen " + std::to_string( EIGEN_WORLD_VERSION ) + "."
    + std::to_string( EIGEN_MAJOR_VERSION ) + "." + std::to_string( EIGEN_MINOR_VERSION );
  s += std::string( ", " ) + luna_fft::version();
#ifdef HAS_LGBM
#ifdef LUNA_LGBM_VERSION
  s += ", LightGBM " LUNA_LGBM_VERSION;
#else
  s += ", LightGBM (version unavailable)";
#endif
#endif
#ifdef HAS_ORT
  s += std::string( ", ONNX Runtime " ) + OrtGetApiBase()->GetVersionString();
#endif
  return s;
}
