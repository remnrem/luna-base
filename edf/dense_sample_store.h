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

#ifndef LUNA_DENSE_SAMPLE_STORE_H
#define LUNA_DENSE_SAMPLE_STORE_H

#include <cstddef>
#include <memory>
#include <vector>

struct edf_t;

// Private to edf_t. Timeline record IDs remain stable across RE, while a
// buffer's layout describes which of those IDs are physically present.
class dense_sample_store_t
{
public:
  explicit dense_sample_store_t( edf_t & edf );
  void refresh_layout();
  void pack( const std::vector<int> & signals );
  const double * slice( int signal , int first_record , int first_sample , int last_record , int last_sample ,
                       std::vector<double> & scratch , size_t & count );
  void append( std::vector<double> values );
  void drop( int signal );
  void replace( int signal , std::vector<double> values );
  void overwrite_records( int signal , int first , int last , const std::vector<double> & values );

private:
  using layout_t = std::shared_ptr<const std::vector<int>>;
  struct buffer_t
  {
    layout_t layout;
    std::vector<double> values;
  };
  struct channel_t
  {
    size_t file_offset = 0;
    buffer_t packed;
    buffer_t partial;
  };
  struct read_target_t
  {
    int signal;
    double * destination;
  };

  edf_t & edf;
  layout_t retained;
  std::vector<channel_t> channels;
  std::vector<unsigned char> bytes;

  void decode( const std::vector<int> & records ,
               const std::vector<read_target_t> & targets );
};

#endif
