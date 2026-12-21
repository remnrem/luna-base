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

#ifndef __LUNA_TRACK_GRID_H__
#define __LUNA_TRACK_GRID_H__

//
// The sample grid shared by derived "add=" tracks (PSD add, HRV add, ...).
//
// A derived track has one sample per step of 'inc': sample j sits at
//   origin + j * inc   (EDF clock; origin = first time-point of the recording)
// and the track has nr * spr samples, spr = record duration / inc.
// Derived values for sample j must describe a window centred on that time.
// Keeping one definition here means tracks from different commands share
// exactly the same time stamps.
//

#include <cstdint>
#include <string>

struct edf_t;

struct track_grid_t {

  uint64_t origin;    // time-point of sample 0
  uint64_t inc_tp;    // step between samples (time-points)
  int spr;            // samples per EDF record (pass -spr as Fs to add_signal)
  int n;              // total samples in a track ( nr * spr )

  // Validates the recording (continuous; record duration a whole multiple of
  // inc) and halts with a message naming 'cmd' and how inc was set ('inc_desc',
  // e.g. "epoch step" or "add-inc") otherwise.
  static track_grid_t make( const edf_t & edf ,
			    uint64_t inc_tp ,
			    const std::string & cmd ,
			    const std::string & inc_desc );

  uint64_t centre( int j ) const { return origin + (uint64_t)j * inc_tp; }

  double rate_hz() const;

};

#endif
