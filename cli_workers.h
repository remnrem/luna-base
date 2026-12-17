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

#ifndef LUNA_CLI_WORKERS_H
#define LUNA_CLI_WORKERS_H

#include <filesystem>
#include <cstddef>
#include <string>
#include <vector>

namespace luna_cli {

struct worker_job {
  std::vector<std::string> arguments;
  std::filesystem::path log;
  std::filesystem::path output;
  std::size_t records;
};

// Index of the reserved progress endpoint in the private worker arguments.
inline constexpr std::size_t worker_progress_arg = 2;

class interrupt_handler {
public:
  interrupt_handler();
  ~interrupt_handler();
  interrupt_handler(const interrupt_handler &) = delete;
  interrupt_handler &operator=(const interrupt_handler &) = delete;
};

bool interrupted();
void set_worker_progress(const char *endpoint);
void report_worker_record();
int run_workers(const std::vector<worker_job> &jobs, const std::string *script,
                bool show_progress);

}

#endif
