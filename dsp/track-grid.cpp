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

#include "dsp/track-grid.h"

#include "edf/edf.h"
#include "helper/helper.h"
#include "helper/logger.h"
#include "defs/defs.h"

track_grid_t track_grid_t::make( const edf_t & edf ,
				 uint64_t inc_tp ,
				 const std::string & cmd ,
				 const std::string & inc_desc )
{

  if ( ! edf.header.continuous )
    Helper::halt( "currently, can only specify 'add' with continuous recordings" );

  const uint64_t rec_tp = edf.header.record_duration_tp;
  const double inc_sec = inc_tp / (double)globals::tp_1sec;

  if ( inc_tp == 0 || rec_tp % inc_tp != 0 )
    Helper::halt( cmd + " add emits one sample per " + inc_desc + " (inc=" + Helper::dbl2str( inc_sec )
		  + "s), so the EDF record duration (" + Helper::dbl2str( edf.header.record_duration )
		  + "s) must be a whole multiple of it: use RECORD-SIZE dur=" + Helper::dbl2str( inc_sec )
		  + " (or a multiple) before " + cmd + ", or change the " + inc_desc );

  track_grid_t g;
  g.origin = edf.timeline.timepoint( 0 );
  g.inc_tp = inc_tp;
  g.spr = rec_tp / inc_tp;
  g.n = edf.header.nr * g.spr;
  return g;
}

double track_grid_t::rate_hz() const
{
  return globals::tp_1sec / (double)inc_tp;
}
