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

#ifndef LUNA_FILTER_SIGNAL_H
#define LUNA_FILTER_SIGNAL_H

#include <chrono>
#include <iomanip>
#include <sstream>
#include <utility>

#include "edf/edf.h"
#include "helper/logger.h"

extern logger_t logger;

namespace dsptools {

inline void report_filter_channels( const signal_list_t & signals )
{
  logger << "  filtering channel(s):";
  for ( int s = 0; s < signals.size(); ++s ) logger << " " << signals.label(s);
  logger << "\n";
}

template <typename Filter>
void filter_signal( edf_t & edf , int signal , const bool timing , Filter filter )
{
  using clock = std::chrono::steady_clock;
  const auto start = timing ? clock::now() : clock::time_point();
  const interval_t interval = edf.timeline.wholetrace();
  std::vector<double> scratch;
  std::size_t count = 0;
  const double * samples = edf.sample_view( signal , interval , scratch , count );
  if ( count == 0 ) return;
  const auto extracted = timing ? clock::now() : clock::time_point();

  std::vector<double> filtered = filter( { samples , count } );
  const auto applied = timing ? clock::now() : clock::time_point();

  edf.update_signal( signal , std::move( filtered ) );
  if ( timing )
    {
      const auto updated = clock::now();
      std::ostringstream msg;
      msg << std::fixed << std::setprecision(6)
          << "\n  FILTER timing " << edf.header.label[signal]
          << ": extract=" << std::chrono::duration<double>( extracted - start ).count()
          << " s, filter=" << std::chrono::duration<double>( applied - extracted ).count()
          << " s, update=" << std::chrono::duration<double>( updated - applied ).count()
          << " s\n";
      logger << msg.str();
    }
}

}

#endif
