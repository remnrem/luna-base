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

#pragma once

// Shortest text that reads back as exactly the same double: the output of
// std::to_chars(first, last, double). Apple's libc++ provides that overload
// only from macOS 13.3, so builds that target older macOS releases (release
// binaries and lunapi wheels support macOS 10.15/11) use an equivalent made
// from snprintf/strtod. It gives the same text: the fewest significant digits
// that round-trip, written as %f or %e style, whichever is shorter (%f on a
// tie). tests/shortest_real_test.cc checks the two agree.

#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

#if defined(__APPLE__) && defined(__ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__) \
  && __ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__ < 130300
#define LUNA_SHORTEST_REAL_FALLBACK 1
#endif

namespace luna_duck {

inline std::string shortest_real_portable( double d )
{
  if ( std::isnan( d ) ) return std::signbit( d ) ? "-nan" : "nan";
  if ( std::isinf( d ) ) return d < 0 ? "-inf" : "inf";
  char sci[64], fix[400];
  int p = 1;
  for ( ; p <= 17; ++p )
    {
      std::snprintf( sci, sizeof sci, "%.*e", p - 1, d );
      if ( std::strtod( sci, nullptr ) == d ) break;
    }
  if ( p > 17 ) { p = 17; std::snprintf( sci, sizeof sci, "%.16e", d ); }
  // %e prints "1.5e+05" / "1e-07"; to_chars drops nothing further
  const char * e = std::strchr( sci, 'e' );
  const int exp10 = e ? std::atoi( e + 1 ) : 0;
  const int decimals = p - 1 - exp10 > 0 ? p - 1 - exp10 : 0;
  std::snprintf( fix, sizeof fix, "%.*f", decimals, d );
  return std::strlen( fix ) <= std::strlen( sci ) ? std::string( fix ) : std::string( sci );
}

inline std::string shortest_real( double d )
{
#ifdef LUNA_SHORTEST_REAL_FALLBACK
  return shortest_real_portable( d );
#else
  char buf[64];
  const auto r = std::to_chars( buf, buf + sizeof buf, d );
  return std::string( buf, r.ptr );
#endif
}

} // namespace luna_duck
