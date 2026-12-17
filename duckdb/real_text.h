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

// sqlite3_mprintf("%!.15g", v) without the printf machinery or an allocation.
//
// destrat prints reals as the SQLite reader always has (luna_reader::cell_text),
// so the text must match SQLite's own conversion digit for digit. SQLite 3.41
// does not round correctly: it scales and extracts digits in LONGDOUBLE_TYPE
// (long double) arithmetic, so a standard shortest/correctly rounded formatter
// can differ in the last digit. This is a line-for-line port of that path of
// sqlite3_str_vappendf (etGENERIC, precision 15, the '!' alternate-form-2 flag,
// no width or other flags), with the same types, so it reproduces SQLite's
// output on the same platform. It is checked against sqlite3_mprintf by
// tests/real_text_test.cc.

#include <cmath>
#include <cstring>

namespace luna_reader {

// Writes the text to out (at least 40 bytes) and returns its length.
inline int sqlite_real_text( double v, char * out )
{
  typedef long double LONGDOUBLE_TYPE;
  LONGDOUBLE_TYPE realvalue = v;
  char prefix = 0;
  if ( realvalue < 0.0 ) { realvalue = -realvalue; prefix = '-'; }
  int precision = 15 - 1;                     // etGENERIC with precision > 0
  double rounder = 5.0e-05;                   // arRound[14 % 10]
  rounder *= 1.0e-10;                         // idx 14 >= 10
  int exp = 0;
  if ( std::isnan( (double)realvalue ) ) { std::memcpy( out, "NaN", 3 ); return 3; }
  if ( realvalue > 0.0 )
    {
      LONGDOUBLE_TYPE scale = 1.0;
      while ( realvalue >= 1e100 * scale && exp <= 350 ) { scale *= 1e100; exp += 100; }
      while ( realvalue >= 1e10 * scale && exp <= 350 ) { scale *= 1e10; exp += 10; }
      while ( realvalue >= 10.0 * scale && exp <= 350 ) { scale *= 10.0; exp++; }
      realvalue /= scale;
      while ( realvalue < 1e-8 ) { realvalue *= 1e8; exp -= 8; }
      while ( realvalue < 1.0 ) { realvalue *= 10.0; exp--; }
      if ( exp > 350 )
        {
          int n = 0;
          if ( prefix ) out[n++] = prefix;
          std::memcpy( out + n, "Inf", 3 );
          return n + 3;
        }
    }
  realvalue += rounder;
  if ( realvalue >= 10.0 ) { realvalue *= 0.1; exp++; }
  bool exp_form;
  if ( exp < -4 || exp > precision ) exp_form = true;
  else { precision = precision - exp; exp_form = false; }
  int e2 = exp_form ? 0 : exp;
  int nsd = 16 + 10;                          // '!' flag
  auto getdigit = [&]() -> char {
    if ( nsd <= 0 ) return '0';
    nsd--;
    int digit = (int)realvalue;
    LONGDOUBLE_TYPE d = digit;
    realvalue = ( realvalue - d ) * 10.0;
    return (char)( digit + '0' );
  };
  char * bufpt = out;
  if ( prefix ) *( bufpt++ ) = prefix;
  if ( e2 < 0 ) *( bufpt++ ) = '0';
  else for ( ; e2 >= 0; e2-- ) *( bufpt++ ) = getdigit();
  *( bufpt++ ) = '.';                         // flag_dp ('!' flag)
  for ( e2++; e2 < 0; precision--, e2++ ) *( bufpt++ ) = '0';
  while ( ( precision-- ) > 0 ) *( bufpt++ ) = getdigit();
  while ( bufpt[-1] == '0' ) --bufpt;         // flag_rtz
  if ( bufpt[-1] == '.' ) *( bufpt++ ) = '0';
  if ( exp_form )
    {
      *( bufpt++ ) = 'e';
      if ( exp < 0 ) { *( bufpt++ ) = '-'; exp = -exp; }
      else *( bufpt++ ) = '+';
      if ( exp >= 100 ) { *( bufpt++ ) = (char)( ( exp / 100 ) + '0' ); exp %= 100; }
      *( bufpt++ ) = (char)( exp / 10 + '0' );
      *( bufpt++ ) = (char)( exp % 10 + '0' );
    }
  return int( bufpt - out );
}

} // namespace luna_reader
