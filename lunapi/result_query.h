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

// Structured, read-only queries over Luna result databases (SQLite or typed
// DuckDB) for API consumers such as the Python destrat reader.
//
// This bridge reuses the luna_reader source adapters (duckdb/reader_source.h)
// and destrat's strata model, without the reader CLI's globals or entry point.
// Requests are validated structures, never shell strings or SQL. Reader state
// is independent of lunapi_t's computation writer and result cache.

#include "lunapi/rtables.h"

#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <vector>

#ifdef HAS_DUCKDB
namespace luna_duck { class connection; }
#endif

namespace luna_results {

// A destrat-style selection. Factor names are logical names (for example CH,
// B, F, E, T); the command is given without any leading '+' or '#'.
struct query_t {
  std::vector<std::string> paths;               // one or more databases, merged in order
  std::string command;                          // empty: baseline (root stratum) values
  std::vector<std::string> row_factors;         // output order; may include E and T
  std::vector<std::string> col_factors;         // pivoted into VAR.F_L column labels
  std::map<std::string, std::set<std::string>> levels;  // level restrictions (E: epoch, T: start_stop)
  bool all_variables = true;
  std::vector<std::string> variables;           // output order when given
  bool all_ids = true;
  std::set<std::string> ids;
};

// Typed wide result: column names, logical column types ("VARCHAR", "BIGINT",
// "DOUBLE" or "BOOLEAN", inferred from the extracted values, and VARCHAR when
// a column has none) and column-major values. Missing cells are monostate.
struct table_t {
  std::vector<std::string> columns;
  std::vector<std::string> types;
  rtable_data_t data;
  std::vector<std::string> matched_files;       // inputs that held the requested strata
};

struct table_info_t {
  std::string command;                          // "" for baseline values
  std::vector<std::string> factors;             // logical factors, sorted by name
  std::vector<std::string> variables;           // sorted names with values in these strata
  int levels = 0;                               // number of distinct strata
  bool timepoints = false;                      // factors include E or T
};

struct variable_info_t {
  std::string command, variable, label;
};

struct file_info_t {
  std::string path;
  std::string format;                           // "sqlite" or "duckdb"
  std::vector<std::string> ids;
  std::vector<std::string> commands;
  std::vector<table_info_t> tables;
  std::vector<variable_info_t> variables;
};

// "sqlite", "duckdb", "absent" or "unknown", from the file header.
std::string detect_format(const std::string &path);

// Reader support for each format in this build.
bool can_read(const std::string &format);

// Logical metadata for one database. With tables=false only identifiers,
// commands and the variable dictionary are loaded (no value scans).
file_info_t inspect(const std::string &path, bool tables = true);

table_t query(const query_t &request);

// Writes the same logical table as query() to Parquet with typed columns.
// Requires DuckDB support; the output must differ from every input.
void export_parquet(const query_t &request, const std::string &output);

// ---------------------------------------------------------------------------
// Stored tables: the import_db() table model, read one table at a time.
//
// A stored table is what lunapi_t::import_db() would place in the result
// cache under (command, strata): strata is the native key (sorted factor
// names, intervals as T1_T2, "BL" for none). These functions let an API
// list stored tables with their sizes cheaply, and materialize one of them
// as typed columns, without importing the whole database.

struct stored_table_t {
  std::string command;
  std::string strata;                           // native key, e.g. "CH_F", "CH_E", "ANNOT_T1_T2", "BL"
  std::vector<std::string> factors;             // factor columns, in key order
  std::vector<std::string> variables;           // variables holding values, sorted
  int64_t rows = 0;      // DuckDB: stored rows with a value; SQLite: largest per-variable count
  int64_t values = 0;    // non-missing values
};

struct stored_catalog_t {
  std::string format;                           // "sqlite" or "duckdb"
  std::vector<std::string> ids;                 // selected individuals present in the file, sorted
  std::vector<stored_table_t> tables;           // sorted by (command, strata)
};

// DuckDB: catalog metadata plus one aggregate per table. SQLite: one pass over
// the values (there are no per-table row counts to read). all_ids=false with
// an empty set selects nobody.
stored_catalog_t stored_tables(const std::string &path, bool all_ids, const std::set<std::string> &ids);

// One typed column. Missing values: NaN (real), code -1 (text), missing[]=1
// (integer/boolean; missing is empty when none are missing). Text is
// dictionary-encoded. A column whose values mix kinds that cannot be unified
// (for example text and numbers) is "mixed" and keeps the native cells.
struct column_t {
  enum kind_t : char { integer = 'i', real = 'f', boolean = 'b', text = 's', mixed = 'o' };
  std::string name;
  kind_t kind = mixed;
  std::vector<int64_t> ints;
  std::vector<double> reals;
  std::vector<uint8_t> bools;
  std::vector<int32_t> codes;
  std::vector<std::string> levels;
  std::vector<rtable_elem_t> cells;
  std::vector<uint8_t> missing;
};

struct columns_t {
  size_t rows = 0;
  std::vector<column_t> columns;
};

// One stored table as typed columns: ID, factors (key order), variables with
// values (sorted). The same table as import_db() + the result cache, up to
// row order. Row order: with sort, by ID, then the factor columns (numeric
// factors numerically); otherwise as stored (typed DuckDB: individuals in
// the order they were written, then write order) or, for other inputs, the
// result cache's order. Typed DuckDB tables are read with their declared
// types; other inputs go through the import reader, restricted to this
// table. An unknown command/strata yields no columns.
columns_t read_table(const std::string &path, const std::string &command, const std::string &strata,
                     bool all_ids, const std::set<std::string> &ids, bool sort = false);

#ifdef HAS_DUCKDB
// SQL over a typed table aliased t, without joining luna_individuals: a hash
// join (or a long IN list, which DuckDB rewrites into one) does not keep
// stored row order, while a scan, a filter and a projection do. id is the
// individual's ID from t._indiv; keep is a filter on the selected individuals
// ("" when all are). Both are constant-list lookups.
struct indiv_sql_t { std::string id, keep; };
indiv_sql_t indiv_sql(luna_duck::connection &db, bool all_ids, const std::set<std::string> &ids);
#endif

// Native result-cache table (columns + column-major cells) as typed columns,
// with the result cache's value-to-type rules; rows are kept in order. The
// data is consumed.
columns_t to_columns(const std::vector<std::string> &names, rtable_data_t &&data);

// The import_db() reader: all tables, or one command and/or one exact strata
// key. Individuals that were selected and exist are appended to observed.
rtables_t read_tables(const std::string &path, const std::set<std::string> &ids,
                      std::vector<std::string> *observed, const std::string &command = "",
                      const std::set<std::string> &variables = {}, const std::string &strata = "");

} // namespace luna_results
