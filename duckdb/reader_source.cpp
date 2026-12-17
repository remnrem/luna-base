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

#include "reader_source.h"
#include "real_text.h"
#include "format.h"
#include "db/sqlite3.h"

#include <cmath>
#include <stdexcept>

namespace luna_reader {

std::string cell_text(const cell_t &c)
{
  switch (c.kind) {
  case cell_t::null: return "";
  case cell_t::integer: return std::to_string(c.i);
  case cell_t::boolean: return c.i ? "1" : "0";
  case cell_t::text: return c.s;
  case cell_t::real: {
    // SQLite's NUMERIC affinity stores whole-number reals as integers.
    if (std::isfinite(c.d) && c.d == std::floor(c.d) && c.d > -9.2233720368547e18 && c.d < 9.2233720368547e18)
      return std::to_string(int64_t(c.d));
    // sqlite3_mprintf("%!.15g"), without its allocation (see real_text.h)
    char buf[64];
    return std::string(buf, sqlite_real_text(c.d, buf));
  }
  }
  return "";
}

std::unique_ptr<source_t> open_source(const std::string &path, bool sqlite_index)
{
  switch (luna_duck::detect_format(path)) {
  case luna_duck::file_format::sqlite: return make_sqlite_source(path, sqlite_index);
  case luna_duck::file_format::duckdb: return make_typed_source(path);
  case luna_duck::file_format::absent: throw std::runtime_error("could not find stout file " + path);
  default: throw std::runtime_error(path + " is neither an SQLite nor a DuckDB Luna results database");
  }
}

} // namespace luna_reader
