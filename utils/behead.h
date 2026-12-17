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

#ifndef LUNA_BEHEAD_H
#define LUNA_BEHEAD_H

#include <iomanip>
#include <ostream>
#include <string>
#include <string_view>
#include <vector>

namespace luna_reader {

class behead_formatter
{
public:
  void line( std::string_view text, std::ostream & out, std::ostream & errors,
             bool print_nums = false, bool tab_sep = false )
  {
    if ( ! have_header )
      {
        for ( auto field : split( text ) ) headers.emplace_back( field );
        have_header = true;
        return;
      }

    const auto fields = split( text );
    if ( fields.size() != headers.size() )
      {
        if ( ! fields.empty() ) errors << "read bad line...\n";
        return;
      }

    ++row;
    for ( size_t i = 0; i < fields.size(); ++i )
      {
        if ( print_nums )
          {
            if ( tab_sep )
              out << row << '\t' << i + 1 << '\t';
            else
              out << std::setw(6) << row << std::setw(6) << i + 1;
          }
        if ( tab_sep )
          out << headers[i] << '\t' << fields[i] << '\n';
        else
          out << std::right << std::setw(25) << headers[i] << "   "
              << std::left << std::setw(20) << fields[i] << '\n';
      }
    out << '\n';
  }

private:
  static std::vector<std::string_view> split( std::string_view text )
  {
    std::vector<std::string_view> fields;
    if ( text.empty() ) return fields;
    for ( ;; )
      {
        const auto tab = text.find( '\t' );
        const auto field = text.substr( 0, tab );
        fields.push_back( field.empty() ? "." : field );
        if ( tab == std::string_view::npos ) return fields;
        text.remove_prefix( tab + 1 );
      }
  }

  bool have_header = false;
  size_t row = 0;
  std::vector<std::string> headers;
};

} // namespace luna_reader

#endif
