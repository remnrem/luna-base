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

#include <iostream>
#include <cstdlib>
#include <cstring>

#include "behead.h"

int main(int argc , char ** argv )
{
  
  bool print_nums = false;
  bool tab_sep = false;
  
  for (int i=1;i<argc;i++)
    {
      
      if      ( strcmp( argv[i] , "-n" ) == 0 ) print_nums = true;
      else if ( strcmp( argv[i] , "-t" ) == 0 ) tab_sep = true;
      else if ( strcmp( argv[i] , "-nt" ) == 0 ) { tab_sep = true; print_nums = true;}
      else if ( strcmp( argv[i] , "-tn" ) == 0 ) { tab_sep = true; print_nums = true;}
      else { std::cerr << "did not recognize option " << argv[i] << "\n"; std::exit(1); } 
    }      


  luna_reader::behead_formatter formatter;
  std::string line;
  while ( std::getline( std::cin , line ) )
    formatter.line( line, std::cout, std::cerr, print_nums, tab_sep );
  return 0;
}
