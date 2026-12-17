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

#include "online/senddata.h"

#include <iostream>
#include <stdexcept>
#include <string>

#ifdef HAS_LSL
#include "luna.h"

#include <lsl_cpp.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <numeric>
#include <set>
#include <sstream>
#include <thread>
#include <vector>
#endif

namespace luna_online {

bool has_lsl()
{
#ifdef HAS_LSL
  return true;
#else
  return false;
#endif
}

#ifdef HAS_LSL
namespace {

struct replay_options {
  std::string file;
  std::string signal;
  std::string name = "LunaReplay";
  std::string source_id = "luna-replay";
  std::string type = "EEG";
  double wait_seconds = -1;
};

struct inlet_options {
  std::string select;
  std::string method = "mean";
  std::size_t window = 10;
  double timeout = 2;
};

inlet_options parse_inlet_options(int argc, char **argv, bool require_select)
{
  inlet_options options;
  std::set<std::string> keys;
  for (int i = 0; i < argc; ++i)
    {
      const std::string argument = argv[i];
      const auto split = argument.find('=');
      if (split == std::string::npos || split == 0 || split + 1 == argument.size())
        throw std::runtime_error("expected key=value, got " + argument);
      const std::string key = argument.substr(0, split);
      const std::string value = argument.substr(split + 1);
      if (!keys.insert(key).second)
        throw std::runtime_error("duplicate inlet option " + key);
      if (key == "name" || key == "source-id" || key == "type")
        {
          if (!options.select.empty()) options.select += " and ";
          const std::string property = key == "source-id" ? "source_id" : key;
          options.select += property + "='" + value + "'";
        }
      else if (key == "method")
        options.method = value;
      else if (key == "window")
        {
          std::istringstream input(value);
          if (!(input >> options.window) || !(input >> std::ws).eof() || !options.window)
            throw std::runtime_error("window must be a positive integer");
        }
      else if (key == "timeout")
        {
          std::istringstream input(value);
          if (!(input >> options.timeout) || !(input >> std::ws).eof()
              || !std::isfinite(options.timeout) || options.timeout < 0)
            throw std::runtime_error("timeout must be a finite, nonnegative number");
        }
      else
        throw std::runtime_error("unknown inlet option " + key);
    }
  if (require_select && options.select.empty())
    throw std::runtime_error("select a stream with name=, source-id=, or type=");
  if (options.method != "mean")
    throw std::runtime_error("unknown online method " + options.method + ", available method: mean");
  return options;
}

replay_options parse_options(int argc, char **argv)
{
  replay_options options;
  options.file = Helper::expand(argv[0]);
  std::set<std::string> keys;
  for (int i = 1; i < argc; ++i)
    {
      const std::string argument = argv[i];
      const auto split = argument.find('=');
      if (split == std::string::npos || split == 0 || split + 1 == argument.size())
        throw std::runtime_error("expected key=value, got " + argument);
      const std::string key = argument.substr(0, split);
      const std::string value = argument.substr(split + 1);
      if (!keys.insert(key).second)
        throw std::runtime_error("duplicate --senddata option " + key);

      if (key == "sig") options.signal = value;
      else if (key == "name") options.name = value;
      else if (key == "source-id") options.source_id = value;
      else if (key == "type") options.type = value;
      else if (key == "wait")
        {
          std::istringstream input(value);
          if (!(input >> options.wait_seconds) || !(input >> std::ws).eof()
              || !std::isfinite(options.wait_seconds)
              || options.wait_seconds < -1)
            throw std::runtime_error("wait must be -1 or a finite, nonnegative number of seconds");
        }
      else
        throw std::runtime_error("unknown --senddata option " + key);
    }
  if (options.signal.empty())
    throw std::runtime_error("--senddata requires sig=CHANNEL[,CHANNEL...]");
  return options;
}

void replay(edf_t &edf, const signal_list_t &signals, double rate, const replay_options &options)
{
  using clock = std::chrono::steady_clock;
  int record = edf.timeline.first_record();
  if (record == -1)
    throw std::runtime_error("EDF has no data records");

  const int channel_count = signals.size();
  lsl::stream_info info(options.name, options.type, channel_count, rate, lsl::cf_double64,
                        options.source_id);
  auto channels = info.desc().append_child("channels");
  for (int c = 0; c < channel_count; ++c)
    {
      const int signal = signals(c);
      auto channel = channels.append_child("channel");
      channel.append_child_value("label", edf.header.label[signal].c_str());
      channel.append_child_value("unit", edf.header.phys_dimension[signal].c_str());
      channel.append_child_value("type", options.type.c_str());
    }
  lsl::stream_outlet outlet(info);

  std::cerr << "LSL outlet " << options.name << " (source ID " << options.source_id
            << "), " << channel_count << " channel(s) at " << rate << " Hz\n";
  if (options.wait_seconds != 0)
    {
      if (options.wait_seconds < 0)
        std::cerr << "Waiting for an LSL inlet\n";
      else
        std::cerr << "Waiting up to " << options.wait_seconds << " seconds for an LSL inlet\n";
      bool connected = false;
      if (options.wait_seconds < 0)
        {
          while (!(connected = outlet.have_consumers()))
            std::this_thread::sleep_for(std::chrono::milliseconds(100));
        }
      else
        connected = outlet.wait_for_consumers(options.wait_seconds);
      if (!connected)
        throw std::runtime_error("no LSL inlet connected before the replay timeout");
    }

  const auto start_timepoint = edf.timeline.record2interval(record).start;
  const auto start = clock::now();
  const double lsl_start = lsl::local_clock();
  const auto chunk_duration = globals::tp_1sec / 50; // 20 ms
  const std::size_t samples_per_record = edf.header.n_samples[signals(0)];
  std::vector<uint64_t> timepoints;
  std::vector<double> timestamps;
  std::vector<double> multiplexed(samples_per_record * channel_count);
  std::size_t sent = 0;

  for (; record != -1; record = edf.timeline.next_record(record))
    {
      const auto interval = edf.timeline.record2interval(record);
      // The record timeline stores an inclusive end. Signal slices take an exclusive end.
      for (int c = 0; c < channel_count; ++c)
        {
          const int signal = signals(c);
          const auto samples = edf.fixedrate_signal(interval.start, interval.stop + 1, signal, 1,
                                                    c == 0 ? &timepoints : nullptr,
                                                    nullptr, nullptr, nullptr);
          if (samples.size() != samples_per_record)
            throw std::runtime_error("could not read a complete EDF data record for "
                                     + edf.header.label[signal]);
          for (std::size_t i = 0; i < samples_per_record; ++i)
            multiplexed[i * channel_count + c] = samples[i];
        }
      edf.records.erase(record);

      for (std::size_t first = 0; first < samples_per_record;)
        {
          std::size_t end = first + 1;
          while (end < samples_per_record && timepoints[end] - timepoints[first] < chunk_duration)
            ++end;
          timestamps.clear();
          for (std::size_t i = first; i < end; ++i)
            timestamps.push_back(lsl_start + (timepoints[i] - start_timepoint) * globals::tp_duration);
          const std::chrono::duration<double> elapsed(
            (timepoints[end - 1] - start_timepoint) * globals::tp_duration);
          std::this_thread::sleep_until(start + std::chrono::duration_cast<clock::duration>(elapsed));
          outlet.push_chunk_multiplexed(multiplexed.data() + first * channel_count,
                                        timestamps.data(), (end - first) * channel_count);
          sent += end - first;
          first = end;
        }
    }
  std::cerr << "Published " << sent << " samples\n";
}

}
#endif

int senddata(int argc, char **argv)
{
  if (argc == 0 || (argc == 1 && std::string(argv[0]) == "--help"))
    {
      std::cerr << "Usage: luna --senddata recording.edf sig=CHANNEL[,CHANNEL...]\n"
                << "       [name=LunaReplay] [source-id=luna-replay] [type=EEG] [wait=-1]\n"
                << "Replay EDF channels that share a sampling rate. wait=-1 waits for an inlet, wait=0 starts immediately.\n"
                << "Requires Luna built with LSL=/path/to/liblsl-sdk.\n";
      return argc == 0 ? 1 : 0;
    }

#ifdef HAS_LSL
  const auto options = parse_options(argc, argv);
  annotation_set_t annotations;
  edf_t edf(&annotations);
  if (!edf.attach(options.file, options.name, nullptr, true))
    throw std::runtime_error("could not read EDF " + options.file);
  const auto selected = edf.header.signal_list(options.signal, true);
  if (selected.size() == 0)
    throw std::runtime_error("sig did not select any data channels, got " + options.signal);
  const double rate = edf.header.sampling_freq(selected(0));
  if (!std::isfinite(rate) || rate <= 0)
    throw std::runtime_error("selected channels must have a positive sampling rate");
  for (int c = 1; c < selected.size(); ++c)
    if (edf.header.n_samples[selected(c)] != edf.header.n_samples[selected(0)])
      throw std::runtime_error("channels in one LSL outlet must share a sampling rate");
  replay(edf, selected, rate, options);
  return 0;
#else
  throw std::runtime_error("--senddata requires Luna built with LSL=/path/to/liblsl-sdk");
#endif
}

int scan_inlets(int argc, char **argv)
{
  if (argc == 1 && std::string(argv[0]) == "--help")
    {
      std::cout << "Usage: luna --scan-inlets [timeout=SECONDS]\n";
      return 0;
    }
#ifdef HAS_LSL
  const auto options = parse_inlet_options(argc, argv, false);
  std::vector<lsl::stream_info> streams;
  if (options.select.empty())
    streams = lsl::resolve_streams(options.timeout);
  else
    streams = lsl::resolve_stream(options.select, 1, options.timeout);
  std::cout << "name\ttype\tsource_id\tchannels\trate\tchannel_labels\n";
  for (auto &info : streams)
    {
      std::cout << info.name() << '\t' << info.type() << '\t' << info.source_id()
                << '\t' << info.channel_count() << '\t' << info.nominal_srate() << '\t';
      auto channel = info.desc().child("channels").child("channel");
      bool first = true;
      while (!channel.empty())
        {
          if (!first) std::cout << ',';
          std::cout << channel.child_value("label");
          first = false;
          channel = channel.next_sibling("channel");
        }
      std::cout << '\n';
    }
  return 0;
#else
  throw std::runtime_error("--scan-inlets requires Luna built with LSL=/path/to/liblsl-sdk");
#endif
}

int read_inlet(int argc, char **argv)
{
  if (argc == 1 && std::string(argv[0]) == "--help")
    {
      std::cout << "Usage: luna --read-inlet (name=NAME|source-id=ID|type=TYPE)\n"
                << "       [method=mean] [window=10] [timeout=SECONDS]\n";
      return 0;
    }
#ifdef HAS_LSL
  const auto options = parse_inlet_options(argc, argv, true);
  const auto matches = lsl::resolve_stream(options.select, 1, options.timeout);
  if (matches.empty())
    throw std::runtime_error("no LSL stream matched the requested selector");
  if (matches.size() > 1)
    throw std::runtime_error("selector matched multiple LSL streams; use source-id= to choose one");
  lsl::stream_inlet inlet(matches.front());
  inlet.open_stream(5);
  auto info = inlet.info(1);
  const int channel_count = info.channel_count();
  std::vector<double> sums(channel_count, 0);
  std::vector<double> recent_values;
  std::vector<double> chunk(channel_count * 4096);
  std::vector<double> chunk_timestamps(4096);
  std::size_t count = 0;
  std::uint64_t sample_index = 0;
  std::cout << std::setprecision(12) << "index\ttimestamp\tchannel\tsample\tmean_" << options.window << '\n';
  std::cerr << "Reading " << info.name() << " (" << channel_count << " channels) with running mean window "
            << options.window << '\n';

  while (true)
    {
      const auto pulled = inlet.pull_chunk_multiplexed(chunk.data(), chunk_timestamps.data(),
                                                        chunk.size(), chunk_timestamps.size(), 1.0);
      if (!pulled) continue;
      const std::size_t samples = pulled / channel_count;
      for (std::size_t i = 0; i < samples; ++i, ++sample_index)
        {
          const auto offset = i * channel_count;
          for (int c = 0; c < channel_count; ++c)
            {
              const double value = chunk[offset + c];
              sums[c] += value;
              if (count >= options.window)
                sums[c] -= recent_values[c];
              recent_values.push_back(value);
              const double mean = sums[c] / std::min(count + 1, options.window);
              auto description = info.desc();
              auto channel = description.child("channels").child("channel");
              for (int j = 0; j < c; ++j) channel = channel.next_sibling("channel");
              std::cout << sample_index << '\t' << chunk_timestamps[i] << '\t'
                        << channel.child_value("label") << '\t' << value << '\t' << mean << '\n';
            }
          if (count < options.window) ++count;
          if (recent_values.size() > options.window * channel_count)
            recent_values.erase(recent_values.begin(), recent_values.begin() + channel_count);
        }
      std::cout.flush();
    }
  return 0;
#else
  throw std::runtime_error("--read-inlet requires Luna built with LSL=/path/to/liblsl-sdk");
#endif
}

}
