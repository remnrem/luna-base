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

#include "dense_sample_store.h"

#include "edf.h"
#include "helper/helper.h"

#include <algorithm>
#include <cstring>

dense_sample_store_t::dense_sample_store_t( edf_t & edf ) : edf( edf )
{
  size_t offset = 0;
  for ( int s = 0; s < edf.header.ns_all; ++s )
    {
      if ( edf.inp_signals_n.count( s ) )
        {
          channel_t channel;
          channel.file_offset = offset;
          channels.push_back( std::move( channel ) );
        }
      offset += 2 * size_t( edf.header.n_samples_all[s] );
    }
  if ( channels.size() != edf.header.ns )
    Helper::halt( "dense sample store: input channel layout has changed" );
  refresh_layout();
}

void dense_sample_store_t::refresh_layout()
{
  auto records = std::make_shared<std::vector<int>>();
  records->reserve( edf.header.nr );
  for ( int r = edf.timeline.first_record(); r != -1; r = edf.timeline.next_record( r ) )
    records->push_back( r );
  // A partial buffer is always clean and can be reloaded against the new layout.
  for ( auto & channel : channels )
    channel.partial = buffer_t();
  retained = records;
}

void dense_sample_store_t::decode( const std::vector<int> & records ,
                                   const std::vector<read_target_t> & targets )
{
  if ( targets.empty() || records.empty() ) return;
  if ( ! edf.file ) Helper::halt( "dense sample store: channel data is unavailable" );

  const size_t record_bytes = edf.record_size;
  const size_t batch_records = std::max( size_t(1), size_t(4 * 1024 * 1024) / record_bytes );
  for ( size_t first = 0; first < records.size(); )
    {
      size_t end = first + 1;
      while ( end < records.size() && end - first < batch_records &&
              records[end] == records[end - 1] + 1 )
        ++end;

      const uint64_t offset = edf.header_size + uint64_t( records[first] ) * record_bytes;
      bytes.resize( ( end - first ) * record_bytes );
#ifdef _WIN32
      const int seek_error = _fseeki64( edf.file , offset , SEEK_SET );
#else
      const int seek_error = fseeko( edf.file , offset , SEEK_SET );
#endif
      if ( seek_error || fread( bytes.data() , 1 , bytes.size() , edf.file ) != bytes.size() )
        Helper::halt( "dense sample store: could not read EDF record " + Helper::int2str( records[first] ) );

      for ( const auto & target : targets )
        {
          const int s = target.signal;
          const size_t samples = edf.header.n_samples[s];
          const double scale = edf.header.bitvalue[s];
          const double bias = edf.header.offset[s];
          double * out = target.destination + first * samples;
          for ( size_t r = first; r < end; ++r )
            {
              const unsigned char * in = bytes.data() + ( r - first ) * record_bytes
                + channels[s].file_offset;
              for ( size_t j = 0; j < samples; ++j, in += 2 )
                {
                  const int code = int( in[0] ) + 256 * int( in[1] );
                  const int digital = code >= 32768 ? code - 65536 : code;
                  *out++ = scale * ( bias + digital );
                }
            }
        }
      first = end;
    }
}

void dense_sample_store_t::pack( const std::vector<int> & signals )
{
  std::vector<read_target_t> targets;
  for ( int s : signals )
    {
      auto & channel = channels[s];
      auto & packed = channel.packed;
      if ( packed.layout == retained ) continue;

      const size_t samples = edf.header.n_samples[s];
      if ( ! samples ) continue;
      if ( retained->size() > packed.values.max_size() / samples )
        Helper::halt( "dense sample store: channel exceeds the addressable sample count" );
      if ( packed.layout )
        {
          // The retained layout is a subset of the old layout. Moving forward
          // lets us compact in place, including when the ranges overlap.
          const auto & old = *packed.layout;
          size_t src = 0;
          for ( size_t dst = 0; dst < retained->size(); )
            {
              while ( src < old.size() && old[src] < (*retained)[dst] ) ++src;
              if ( src == old.size() || old[src] != (*retained)[dst] )
                Helper::halt( "dense sample store: retained record missing from packed channel" );
              size_t run = 1;
              while ( dst + run < retained->size() && src + run < old.size() &&
                      old[src + run] == (*retained)[dst + run] )
                ++run;
              if ( src != dst )
                std::memmove( packed.values.data() + dst * samples ,
                              packed.values.data() + src * samples ,
                              run * samples * sizeof(double) );
              dst += run;
              src += run;
            }
          packed.values.resize( retained->size() * samples );
          packed.layout = retained;
        }
      else
        {
          packed.values.resize( retained->size() * samples );
          targets.push_back( { s , packed.values.data() } );
        }
      channel.partial = buffer_t();
    }

  decode( *retained , targets );
  for ( const auto & target : targets )
    channels[target.signal].packed.layout = retained;
}

const double * dense_sample_store_t::slice( int s , int first_record , int first_sample ,
                                           int last_record , int last_sample ,
                                           std::vector<double> & scratch , size_t & count )
{
  count = 0;
  const size_t samples = edf.header.n_samples[s];
  if ( ! samples || retained->empty() ) return nullptr;

  const auto lo = std::lower_bound( retained->begin(), retained->end(), first_record );
  const auto hi = std::upper_bound( lo, retained->end(), last_record );
  if ( lo == hi ) return nullptr;

  auto & channel = channels[s];
  if ( lo == retained->begin() && hi == retained->end() &&
       first_sample == 0 && size_t(last_sample) + 1 == samples )
    pack( { s } );

  if ( ! channel.packed.layout )
    {
      auto & partial = channel.partial;
      if ( ! partial.layout || *lo < partial.layout->front() || *( hi - 1 ) > partial.layout->back() )
        {
          auto records = std::make_shared<std::vector<int>>( lo , hi );
          partial.layout.reset();
          partial.values.resize( records->size() * samples );
          decode( *records , { { s , partial.values.data() } } );
          partial.layout = records;
        }
    }

  const auto & buffer = channel.packed.layout ? channel.packed : channel.partial;
  const auto & layout = *buffer.layout;
  auto src = std::lower_bound( layout.begin(), layout.end(), *lo );

  count = size_t(hi - lo - 1) * samples + size_t(last_sample) + 1 - size_t(first_sample);
  if ( buffer.layout == retained ||
       ( layout.end() - src >= hi - lo && std::equal( lo, hi, src ) ) )
    return buffer.values.data() + ( src - layout.begin() ) * samples + first_sample;

  // The packed channel predates RE and this slice spans excluded records.
  scratch.resize( count );
  size_t out = 0;
  for ( auto r = lo; r != hi; ++r )
    {
      src = std::lower_bound( src, layout.end(), *r );
      if ( src == layout.end() || *src != *r )
        Helper::halt( "dense sample store: retained record missing from slice" );
      const size_t begin = r == lo ? first_sample : 0;
      const size_t end = r + 1 == hi ? size_t(last_sample) + 1 : samples;
      std::copy_n( buffer.values.data() + ( src - layout.begin() ) * samples + begin ,
                   end - begin , scratch.data() + out );
      out += end - begin;
    }
  return scratch.data();
}

void dense_sample_store_t::append( std::vector<double> values )
{
  channels.emplace_back();
  replace( channels.size() - 1 , std::move( values ) );
}

void dense_sample_store_t::replace( int signal , std::vector<double> values )
{
  auto & channel = channels[signal];
  channel.packed.layout = retained;
  channel.packed.values = std::move( values );
  channel.partial = buffer_t();
}

void dense_sample_store_t::overwrite_records( int signal , int first , int last ,
                                              const std::vector<double> & values )
{
  const auto begin = std::lower_bound( retained->begin(), retained->end(), first );
  const auto end = std::upper_bound( begin, retained->end(), last );
  if ( end - begin != last - first + 1 )
    Helper::halt( "cannot update records that are absent from the dense sample store" );
  pack( { signal } );
  auto & channel = channels[signal].packed.values;
  const size_t offset = ( begin - retained->begin() ) * size_t(edf.header.n_samples[signal]);
  std::copy( values.begin(), values.end(), channel.begin() + offset );
}

void dense_sample_store_t::drop( int signal )
{
  channels.erase( channels.begin() + signal );
}
