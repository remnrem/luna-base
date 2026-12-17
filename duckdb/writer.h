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

#pragma once
#include "db/db.h"
#include "schema.h"

// Typed DuckDB output store (see duckdb/schema.h). With append = true the
// file must already hold a Luna typed results database (or be an empty
// DuckDB database); otherwise a new catalog is created.
std::unique_ptr<output_store_t> make_duckdb_output(bool append);

// Per-output schema additions for API-injected tables, never global cmddefs.
struct duckdb_output_schema {
  using key_t = std::pair<std::string,std::set<std::string>>;
  std::map<key_t,std::map<std::string,luna_duck::ltype>> variables;
  std::map<std::string,luna_duck::ltype> factors;
};
std::unique_ptr<output_store_t> make_duckdb_output(bool append, const duckdb_output_schema &schema);
