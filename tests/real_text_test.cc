// Checks luna_reader::sqlite_real_text against sqlite3_mprintf("%!.15g").
//
//   c++ -O2 -std=c++17 -I. tests/real_text_test.cc db/sqlite3.o -o real_text_test && ./real_text_test [N]

#include "duckdb/real_text.h"
#include "db/sqlite3.h"

#include <cfloat>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <vector>

static long failures = 0;

static void check( double v )
{
  char mine[64];
  const int n = luna_reader::sqlite_real_text( v, mine );
  char * theirs = sqlite3_mprintf( "%!.15g", v );
  if ( std::strlen( theirs ) != size_t( n ) || std::memcmp( theirs, mine, n ) != 0 )
    {
      if ( failures < 20 )
        std::printf( "MISMATCH %.17g: sqlite '%s' port '%.*s'\n", v, theirs, n, mine );
      ++failures;
    }
  sqlite3_free( theirs );
}

int main( int argc, char ** argv )
{
  const long n = argc > 1 ? std::atol( argv[1] ) : 10000000;
  std::vector<double> special = { 0.0, -0.0, 1.0, -1.0, 0.1, 0.5, 1.0 / 3, 2.0 / 3, 1e-5, 1e-4, 9.99999999999999e-5,
    0.0001, 0.00099999999999999, 1e14, 1e15, 1e16, 99999999999999.9, 999999999999999.0, 123456789012345.6,
    1e20, -1e20, 1e100, 1e300, 1e308, DBL_MAX, -DBL_MAX, DBL_MIN, 5e-324, 1e-300, 25.181704196646,
    20.1357618909979, std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
    std::numeric_limits<double>::quiet_NaN(), 0.30000000000000004, 9.5, 99.5, 0.05, 0.15, 0.25, 0.35 };
  for ( double v : special ) check( v );
  std::mt19937_64 g( 12345 );
  std::uniform_real_distribution<double> u( -1000, 1000 );
  std::uniform_int_distribution<int> ex( -30, 30 );
  std::uniform_int_distribution<uint64_t> bits;
  for ( long i = 0; i < n; ++i )
    {
      switch ( i % 5 ) {
      case 0: check( u( g ) ); break;                                         // typical values
      case 1: check( u( g ) * std::pow( 10.0, ex( g ) ) ); break;             // all magnitudes
      case 2: { uint64_t b = bits( g ); double v; std::memcpy( &v, &b, 8 ); check( v ); break; }  // any double
      case 3: check( std::round( u( g ) * 1e6 ) / 1e6 ); break;               // few decimals
      case 4: check( std::nextafter( std::round( u( g ) * 100 ) / 100, ( i & 8 ) ? 1e9 : -1e9 ) ); break;  // near ties
      }
    }
  std::printf( "%ld values checked, %ld mismatches\n", n + long( special.size() ), failures );
  return failures ? 1 : 0;
}
