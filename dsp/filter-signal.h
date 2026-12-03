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

#include "edf/edf.h"
#include "edf/slice.h"
#include "helper/logger.h"

extern logger_t logger;

namespace dsptools {

template <typename Filter>
void filter_signal( edf_t & edf , int signal , const bool timing , Filter filter )
{
  using clock = std::chrono::steady_clock;
  const auto start = timing ? clock::now() : clock::time_point();
  const interval_t interval = edf.timeline.wholetrace();
  slice_t slice( edf , signal , interval );
  const auto extracted = timing ? clock::now() : clock::time_point();

  const std::vector<double> filtered = filter( *slice.pdata() );
  const auto applied = timing ? clock::now() : clock::time_point();

  edf.update_signal( signal , &filtered );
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
