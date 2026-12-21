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

#include "lunapi/lunapi.h"
#include "edf/slice.h"
#include "wasm/quick_filter.h"
#include "eval.h"
#include <emscripten/emscripten.h>
#include <emscripten/heap.h>
#include <malloc.h>
#include <algorithm>
#include <cmath>
#include <deque>
#include <fstream>
#include <map>
#include <utility>

extern logger_t logger;

using json = nlohmann::json;

struct luna_web_session_t {
  struct run_t {
    int id;
    rtables_t tables;
  };

  lunapi_inst_ptr recording;
  std::deque<run_t> runs;
  int next_run = 0;
  std::vector<std::vector<double>> buffers;

  static json cell(const rtable_elem_t &value) {
    return std::visit([](const auto &v) -> json {
      using value_t = std::decay_t<decltype(v)>;
      if constexpr (std::is_same_v<value_t, std::monostate>) return nullptr;
      else if constexpr (std::is_same_v<value_t, int64_t>) {
        if (v > 9007199254740991LL || v < -9007199254740991LL) return std::to_string(v);
        return v;
      } else return v;
    }, value);
  }

  json info() {
    auto &edf = recording->edf;
    json channels = json::array(), epochs = json::array(), events = json::array(), segments = json::array();
    for (int s = 0; s < edf.header.ns; ++s) {
      if (edf.header.is_annotation_channel(s)) continue;
      const double rate = edf.header.sampling_freq(s);
      // Quick filters this channel's rate supports; the viewer disables the rest.
      json filters = json::array();
      for (const auto &p : quick_filter::presets())
        if (quick_filter::available(p, rate)) filters.push_back(p.id);
      channels.push_back({{"label", edf.header.label[s]}, {"rate", rate},
                          {"unit", edf.header.phys_dimension[s]}, {"filters", filters}});
    }
    const auto &timeline = edf.timeline;
    if (!edf.header.continuous) {
      uint64_t first = 0, stop = 0;
      const auto append = [&] {
        if (stop > first) segments.push_back({first / double(globals::tp_1sec), stop / double(globals::tp_1sec)});
      };
      for (int r = timeline.first_record(); r != -1; r = timeline.next_record(r)) {
        const uint64_t start = timeline.timepoint(r);
        if (!stop || start > stop + 10000) {
          append();
          first = start;
        }
        stop = start + edf.header.record_duration_tp;
      }
      append();
    }
    if (timeline.epoched()) {
      for (int e = 0; e < timeline.num_total_epochs(); ++e) {
        const auto interval = timeline.epoch(e);
        epochs.push_back({timeline.display_epoch(e), interval.start * globals::tp_duration,
                          interval.stop * globals::tp_duration, timeline.masked(e)});
      }
    }
    for (const auto &[name, id, channel, meta, start, stop] :
         recording->fetch_full_annots(recording->annots(), true)) {
      const auto stage = globals::stage(name);
      const int lane = stage == WAKE ? 0 : stage == REM ? 1 : stage == NREM1 ? 2 :
                       stage == NREM2 ? 3 : stage == NREM3 || stage == NREM4 ? 4 :
                       stage == LIGHTS_ON ? 5 : stage == UNSCORED ||
                       name == globals::sleep_stage_prefix + "?" ? 6 : -1;
      events.push_back({name, start, stop, id, channel, meta, lane});
    }
    return {{"id", recording->get_id()}, {"duration", recording->last_sec()},
            {"startDate", edf.header.startdate}, {"startTime", edf.header.starttime},
            {"continuous", edf.header.continuous}, {"recordDuration", edf.header.record_duration},
            {"channels", channels}, {"segments", segments},
            {"sampleDuration", timeline.total_duration_tp * globals::tp_duration},
            {"epochs", epochs}, {"events", events}, {"quickFilters", quick_filters()}};
  }

  // Display-only waveform filters offered by the viewer; see quick_filter.h.
  static json quick_filters() {
    json list = json::array();
    for (const auto &p : quick_filter::presets())
      list.push_back({{"id", p.id}, {"label", p.label}});
    return list;
  }

  json signal(const json &request) {
    auto &edf = recording->edf;
    const double start = request.at("start"), stop = request.at("stop");
    if (!std::isfinite(start) || !std::isfinite(stop) || start < 0 || stop <= start ||
        stop > recording->last_sec() + 1e-6 || stop - start > 600.001)
      throw std::runtime_error("Signal window must be within the recording and at most ten minutes.");
    const interval_t interval(std::llround(start * globals::tp_1sec),
                              std::llround(stop * globals::tp_1sec));
    const int pixels = std::clamp(request.value("pixels", 1000), 100, 2000);
    // Optional display filters: channel label -> preset ID. Validate every
    // entry up front so an unknown ID fails the request before any reads.
    std::map<std::string, const quick_filter::preset_t *> filters;
    if (request.contains("filters") && !request.at("filters").is_null()) {
      const auto &map = request.at("filters");
      if (!map.is_object()) throw std::runtime_error("Quick filters must map channel labels to presets.");
      for (const auto &[label, id] : map.items()) {
        const auto *preset = id.is_string() ? quick_filter::find(id.get<std::string>()) : nullptr;
        if (!preset) throw std::runtime_error("Unknown quick filter for " + label + ".");
        if (!quick_filter::is_none(*preset)) filters[label] = preset;
      }
    }
    json result = json::array();
    for (const auto &name : request.at("channels")) {
      const int slot = edf.header.signal(name.get<std::string>());
      if (slot < 0 || edf.header.is_annotation_channel(slot))
        throw std::runtime_error("Signal is absent from the working recording.");
      const double rate = edf.header.sampling_freq(slot);
      if (!(rate > 0)) throw std::runtime_error("This channel has an invalid sampling rate.");
      // The native slice API aligns intervals for fixed sample counts. Pad
      // for display, then keep only timestamps in the requested half-open window.
      uint64_t padding = 2 * std::ceil(globals::tp_1sec / rate);
      // A quick filter reads real context on each side, clamped to the
      // recording, so the filter settles before the visible window.
      const auto found = filters.find(name.get<std::string>());
      const quick_filter::preset_t *preset =
          found != filters.end() && quick_filter::available(*found->second, rate) ? found->second : nullptr;
      if (preset) padding += std::ceil(quick_filter::context_sec(*preset, rate) * globals::tp_1sec);
      uint64_t padded_stop = interval.stop + padding;
      if (preset) padded_stop = std::min(padded_stop, edf.timeline.last_time_point_tp + 1);
      const interval_t padded(interval.start > padding ? interval.start - padding : 0, padded_stop);
      const slice_t slice(edf, slot, padded);
      const auto &ticks = *slice.ptimepoints();
      // Filter a temporary copy; the working recording is never modified.
      std::vector<double> filtered;
      if (preset) {
        filtered = *slice.pdata();
        quick_filter::filter(*preset, rate, filtered,
                             [&](size_t i) { return ticks[i] * globals::tp_duration; });
      }
      const auto &samples = preset ? filtered : *slice.pdata();
      size_t begin = std::lower_bound(ticks.begin(), ticks.end(), interval.start) - ticks.begin();
      size_t end = std::lower_bound(ticks.begin(), ticks.end(), interval.stop) - ticks.begin();
      // A short viewport can fall between posterior samples. Include one
      // neighbor on either side so the viewer can draw through its edges.
      if (rate < 1 && name.get_ref<const std::string &>().rfind("PP_", 0) == 0) {
        if (begin > 0) --begin;
        if (end < ticks.size()) ++end;
      }
      // Keep 30 seconds at 512 Hz connected even on narrow plots.
      constexpr size_t raw_sample_limit = 30 * 512;
      const bool envelope = end - begin > raw_sample_limit;
      auto &out = buffers.emplace_back();
      if (!envelope) {
        out.reserve((end - begin) * 2);
        for (size_t i = begin; i < end; ++i) {
          out.push_back(ticks[i] * globals::tp_duration);
          out.push_back(samples[i]);
        }
      } else {
        const double width = (stop - start) / pixels;
        const double max_gap = 1.5 / rate;
        for (size_t i = begin; i < end;) {
          const double first = ticks[i] * globals::tp_duration;
          const auto bin = std::floor((first - start) / width);
          double lo = samples[i], hi = samples[i], last = first;
          ++i;
          for (; i < end; ++i) {
            const double time = ticks[i] * globals::tp_duration;
            if (std::floor((time - start) / width) != bin || time - last > max_gap) break;
            lo = std::min(lo, samples[i]);
            hi = std::max(hi, samples[i]);
            last = time;
          }
          const double values[] = {first, last, lo, hi};
          out.insert(out.end(), std::begin(values), std::end(values));
        }
      }
      result.push_back({{"label", name}, {"rate", rate}, {"envelope", envelope},
                        {"pointer", reinterpret_cast<uintptr_t>(out.data())}, {"length", out.size()}});
    }
    return result;
  }

  json run(const json &request) {
    const auto script = request.at("script").get<std::string>();
    if (script.find_first_not_of(" \n\r\t") == std::string::npos)
      throw std::runtime_error("Enter a Luna command.");
    lunapi_t::inaugurate()->reset();
    auto &timeline = recording->edf.timeline;
    // Only the Spectra control requests a scoped mask. The editor runs the
    // visible command string normally, including any masks the user adds.
    const bool scoped = request.value("scoped", false);
    if (scoped) {
      const cmd_t commands(script + "\n", true);
      const int n = commands.num_cmds();
      if (n < 2 || !commands.is(n - 1, "PSD"))
        throw std::runtime_error("A temporary selection must end with PSD.");
      for (int i = 0; i < n - 1; ++i)
        if (!commands.is(i, "MASK")) throw std::runtime_error("A temporary selection can only use MASK before PSD.");
    }
    const bool had_epochs = timeline.epoched();
    const bool had_mask = timeline.is_epoch_mask_set();
    const int mode = timeline.epoch_mask_mode();
    std::vector<bool> before;
    if (scoped && had_mask && had_epochs) {
      for (int i = 0; i < timeline.num_total_epochs(); ++i) before.push_back(timeline.masked(i));
    }
    const auto restore = [&] {
      if (!scoped) return;
      if (!had_epochs) timeline.unepoch();
      else {
        timeline.clear_epoch_mask(had_mask);
        if (had_mask) {
          timeline.set_epoch_mask_mode(2);
          for (size_t i = 0; i < before.size(); ++i) timeline.set_epoch_mask(i, before[i]);
        }
      }
      timeline.set_epoch_mask_mode(mode);
      logger.flush_cache();
    };

    std::string log;
    try { log = recording->eval(script + "\n"); }
    catch (const std::exception &error) {
      log = logger.print_buffer();
      restore();
      lunapi_t::inaugurate()->reset();
      return {{"error", error.what()}, {"log", log}, {"info", info()}};
    }
    restore();
    recording->refresh_channel_vars();
    const int id = ++next_run;
    runs.push_back({id, std::move(recording->rtables)});
    if (runs.size() > 10) runs.pop_front();
    json tables = json::array();
    for (const auto &[command, strata] : runs.back().tables.tables)
      for (const auto &[key, table] : strata)
        tables.push_back({{"command", command}, {"strata", key},
                          {"columns", table.cols}, {"rowCount", std::max(0, table.nrows)}});
    return {{"id", id}, {"tables", tables}, {"log", log}, {"info", info()}};
  }

  json table(const json &request) {
    const int id = request.at("id");
    const auto run = std::find_if(runs.begin(), runs.end(), [id](const auto &r) { return r.id == id; });
    if (run == runs.end()) throw std::runtime_error("This run's results are no longer in memory.");
    const auto &table = run->tables.tables.at(request.at("command")).at(request.at("strata"));
    const int offset = std::clamp(request.value("offset", 0), 0, std::max(0, table.nrows));
    const int count = std::clamp(request.value("limit", 100), 1, 4096);
    json rows = json::array();
    for (int i = offset; i < std::min(table.nrows, offset + count); ++i) {
      json row = json::array();
      for (const auto &column : table.data) row.push_back(cell(column.at(i)));
      rows.push_back(std::move(row));
    }
    return rows;
  }

  // Sample list: Luna's own folder scan (as lunapi/lunascope build()), plus an
  // optional meta.tsv attached through Luna's vars= reader (cmd_t::attach_ivars).
  static json build(const json &request) {
    auto *api = lunapi_t::inaugurate();
    if (!api->build_sample_list({request.at("root").get<std::string>()}))
      throw std::runtime_error("No EDFs were found in this folder.");
    json rows = json::array();
    for (const auto &[id, edf, annots] : api->sample_list())
      rows.push_back({{"id", id}, {"edf", edf}, {"annotations", annots}});
    json columns = json::array(), values = json::object();
    if (request.contains("meta") && request.at("meta").is_string()) {
      const std::string path = request.at("meta");
      // attach_ivars needs a header with an ID column; check it first and keep
      // the header's column order (cmd_t::ivars is keyed alphabetically).
      std::ifstream in(path);
      std::string line;
      Helper::safe_getline(in, line);
      const auto header = Helper::parse(line, "\t");
      if (std::count(header.begin(), header.end(), "ID") != 1)
        throw std::runtime_error("meta.tsv needs a tab-delimited header with one ID column.");
      api->var("vars", path);
      for (const auto &name : header) if (name != "ID") columns.push_back(name);
      for (const auto &row : rows) {
        const auto found = cmd_t::ivars.find(row.at("id").get<std::string>());
        if (found == cmd_t::ivars.end()) continue;
        json cells = json::array();
        for (const auto &name : columns) {
          const auto cell = found->second.find(name.get<std::string>());
          cells.push_back(cell == found->second.end() ? json(nullptr) : json(cell->second));
        }
        values[row.at("id").get<std::string>()] = std::move(cells);
      }
    }
    logger.flush_cache();
    return {{"rows", rows}, {"columns", columns}, {"values", values}};
  }

  json dispatch(const json &request) {
    const std::string op = request.at("op");
    if (op == "build") return build(request);
    if (op == "open") {
      auto *api = lunapi_t::inaugurate();
      const auto variables = request.value("variables", json::object());
      for (const auto &[key, value] : variables.items()) api->var(key, value.get<std::string>());
      auto next = api->inst(request.at("id").get<std::string>());
      if (!next->attach_edf(request.at("path"))) throw std::runtime_error("Luna could not open this EDF.");
      if (!globals::skip_nonedf_annots)
        for (const auto &path : request.at("annotations")) next->attach_annot(path);
      recording = std::move(next);
      logger.flush_cache();
      return info();
    }
    if (!recording) throw std::runtime_error("Open a recording first.");
    if (op == "signal") return signal(request);
    if (op == "run") return run(request);
    if (op == "table") return table(request);
    throw std::runtime_error("Unknown recording request.");
  }
};

extern "C" EMSCRIPTEN_KEEPALIVE const char *luna_session_request(const char *input) {
  static luna_web_session_t session;
  static std::string response;
  session.buffers.clear();
  try {
    response = json{{"value", session.dispatch(json::parse(input))}}.dump(-1, ' ', false, json::error_handler_t::replace);
  } catch (const std::exception &error) {
    response = json{{"error", error.what()}}.dump(-1, ' ', false, json::error_handler_t::replace);
  }
  return response.c_str();
}

extern "C" EMSCRIPTEN_KEEPALIVE const uint32_t *luna_session_heap_stats() {
  const auto heap = mallinfo();
  static uint32_t stats[3];
  stats[0] = heap.uordblks;
  stats[1] = heap.fordblks;
  stats[2] = emscripten_get_heap_max();
  return stats;
}
