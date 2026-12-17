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

#include "cli_workers.h"

#include <stdexcept>

namespace luna_cli {

interrupt_handler::interrupt_handler() = default;
interrupt_handler::~interrupt_handler() = default;

bool interrupted() { return false; }
void set_worker_progress(const char *) {}
void report_worker_record() {}

int run_workers(const std::vector<worker_job> &, const std::string *, bool)
{
  throw std::runtime_error("Luna subprocess workers are unavailable in this browser build");
}

}
