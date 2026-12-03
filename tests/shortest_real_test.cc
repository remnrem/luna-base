// Checks luna_duck::shortest_real_portable against std::to_chars(double).
// Build where to_chars(double) is available, e.g.
//   c++ -std=c++17 -O2 -I. tests/shortest_real_test.cc -o /tmp/shortest_real_test
#include "duckdb/shortest_real.h"
#include <cfloat>
#include <cstdint>
#include <random>
#include <vector>

static long checked = 0, bad = 0;
static void check( double d )
{
  char buf[64];
  const std::string want( buf, std::to_chars( buf, buf + sizeof buf, d ).ptr );
  const std::string got = luna_duck::shortest_real_portable( d );
  ++checked;
  if ( got != want && bad++ < 20 )
    std::printf( "MISMATCH %a: to_chars=%s portable=%s\n", d, want.c_str(), got.c_str() );
}

int main( int argc, char ** argv )
{
  const long n = argc > 1 ? std::atol( argv[1] ) : 5000000;
  std::vector<double> fixed = { 0.0, -0.0, 1.0, -1.0, 0.1, 0.2, 0.3, 1.0 / 3, 2.0 / 3, 100000.0, 1e5, 1e6, 1e15, 1e16,
    1e21, 1e22, 1e23, 1e-5, 1e-6, 1e-7, 123456789012345680.0, 9007199254740993.0, 5e-324, DBL_MIN, DBL_MAX, -DBL_MAX,
    DBL_EPSILON, 0.5, 1.5, 9.5, 99.5, 1234.5678, 4.35, 2.675, 1e300, 1e-300, 123e18, 1.7976931348623157e308 };
  for ( double d : fixed ) check( d );
  std::mt19937_64 rng( 12345 );
  for ( long i = 0; i < n; i++ ) {                       // arbitrary bit patterns
    uint64_t u = rng(); double d; std::memcpy( &d, &u, 8 );
    if ( std::isfinite( d ) ) check( d );
  }
  std::uniform_int_distribution<long long> mant( -99999999, 99999999 );
  std::uniform_int_distribution<int> ex( -30, 30 );
  for ( long i = 0; i < n; i++ ) check( double( mant( rng ) ) * std::pow( 10.0, ex( rng ) ) ); // short decimals
  for ( long i = 0; i < n; i++ ) check( double( mant( rng ) ) / 1000.0 );                       // typical results
  for ( long i = -400000; i <= 400000; i++ ) check( double( i ) );                              // integers
  for ( int e = -320; e <= 308; e++ ) { check( std::pow( 10.0, e ) ); check( 1.5 * std::pow( 10.0, e ) ); }
  std::printf( "%ld values checked, %ld mismatches\n", checked, bad );
  return bad != 0;
}
