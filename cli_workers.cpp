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

#include "helper/luna_io.h"

#include <algorithm>
#include <cstdint>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <system_error>
#include <thread>

#ifndef _WIN32
#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef __APPLE__
#include <crt_externs.h>
#else
extern char **environ;
#endif
#endif

namespace luna_cli {
namespace {

namespace fs = std::filesystem;
using namespace std::chrono_literals;

// Cumulative counts let the parent skip superseded updates.
std::uint32_t records_reported = 0;

#ifdef _WIN32

HANDLE progress_destination = nullptr;

volatile LONG stop_requested = 0;

BOOL WINAPI on_interrupt(DWORD event)
{
  if (event != CTRL_C_EVENT && event != CTRL_BREAK_EVENT) return FALSE;
  InterlockedExchange(&stop_requested, 1);
  return TRUE;
}

[[noreturn]] void windows_error(const char *operation)
{
  throw std::system_error(GetLastError(), std::system_category(), operation);
}

[[noreturn]] void windows_path_error(DWORD error, const char *operation, const fs::path &path)
{
  throw std::system_error(error, std::system_category(),
                          std::string(operation) + " '" + path.u8string() + "'");
}

class handle {
public:
  HANDLE value = nullptr;
  handle() = default;
  explicit handle(HANDLE v) : value(v) {}
  handle(const handle &) = delete;
  handle &operator=(const handle &) = delete;
  ~handle() { if (value && value != INVALID_HANDLE_VALUE) CloseHandle(value); }
};

std::wstring windows_argument(const std::string &argument)
{
  // main() uses the narrow Windows CRT argv, which uses the ANSI code page.
  const int length = MultiByteToWideChar(CP_ACP, 0, argument.c_str(), -1, nullptr, 0);
  if (!length) windows_error("converting worker argument");
  std::wstring wide(length, L'\0');
  if (!MultiByteToWideChar(CP_ACP, 0, argument.c_str(), -1, wide.data(), length))
    windows_error("converting worker argument");
  wide.pop_back();

  // Quote for the Windows CRT, including backslashes before a quote or at
  // the end of an argument.
  std::wstring quoted = L"\"";
  size_t slashes = 0;
  for (wchar_t c : wide) {
    if (c == L'\\') {
      ++slashes;
      continue;
    }
    quoted.append(c == L'"' ? 2 * slashes + 1 : slashes, L'\\');
    quoted += c;
    slashes = 0;
  }
  quoted.append(2 * slashes, L'\\');
  return quoted + L'"';
}

struct worker_process {
  handle process;
  handle progress;
  std::uint32_t finished = 0;
  DWORD id = 0;
  bool active = false;
};

class worker_pool {
  handle job{CreateJobObjectW(nullptr, nullptr)};
  std::wstring executable;
public:
  explicit worker_pool(size_t count) : children(count)
  {
    if (!job.value) windows_error("creating worker job");
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
    if (!SetInformationJobObject(job.value, JobObjectExtendedLimitInformation,
                                 &limits, sizeof(limits)))
      windows_error("setting worker job limits");

    executable.resize(32768);
    const DWORD length = GetModuleFileNameW(nullptr, executable.data(),
                                            static_cast<DWORD>(executable.size()));
    if (!length || length == executable.size()) windows_error("locating Luna executable");
    executable.resize(length);

    if (!SetEnvironmentVariableW(L"OMP_NUM_THREADS", L"1") ||
        !SetEnvironmentVariableW(L"OMP_THREAD_LIMIT", L"1"))
      windows_error("setting worker OpenMP limits");
  }

  void start(size_t index, const worker_job &spec, const fs::path &input, bool track_progress)
  {
    SECURITY_ATTRIBUTES attributes{sizeof(attributes), nullptr, TRUE};
    handle in{CreateFileW(input.c_str(), GENERIC_READ, FILE_SHARE_READ,
                          &attributes, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr)};
    if (in.value == INVALID_HANDLE_VALUE)
      windows_path_error(GetLastError(), "opening worker input", input);
    handle out{CreateFileW(spec.log.c_str(), GENERIC_WRITE, FILE_SHARE_READ,
                           &attributes, CREATE_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr)};
    if (out.value == INVALID_HANDLE_VALUE)
      windows_path_error(GetLastError(), "opening worker log", spec.log);

    auto &child = children[index];
    handle progress_write;
    if (track_progress) {
      if (!CreatePipe(&child.progress.value, &progress_write.value, &attributes, 0))
        windows_error("creating worker progress pipe");
      if (!SetHandleInformation(child.progress.value, HANDLE_FLAG_INHERIT, 0))
        windows_error("configuring worker progress pipe");
    }
    const auto endpoint = std::to_string(reinterpret_cast<std::uintptr_t>(progress_write.value));
    std::wstring command = L"\"" + executable + L"\"";
    for (size_t i = 1; i < spec.arguments.size(); ++i)
      command += L" " + windows_argument(i == worker_progress_arg ? endpoint : spec.arguments[i]);

    STARTUPINFOW startup{};
    startup.cb = sizeof(startup);
    startup.dwFlags = STARTF_USESTDHANDLES;
    startup.hStdInput = in.value;
    startup.hStdOutput = out.value;
    startup.hStdError = out.value;
    PROCESS_INFORMATION process{};
    if (!CreateProcessW(executable.c_str(), command.data(), nullptr, nullptr, TRUE,
                        CREATE_SUSPENDED | CREATE_NEW_PROCESS_GROUP, nullptr, nullptr,
                        &startup, &process)) {
      const DWORD error = GetLastError();
      windows_path_error(error, "launching Luna executable", executable);
    }

    handle thread{process.hThread};
    child.process.value = process.hProcess;
    child.id = process.dwProcessId;
    if (!AssignProcessToJobObject(job.value, process.hProcess) ||
        ResumeThread(thread.value) == static_cast<DWORD>(-1)) {
      const DWORD error = GetLastError();
      TerminateProcess(process.hProcess, 1);
      WaitForSingleObject(process.hProcess, INFINITE);
      windows_path_error(error, "starting Luna worker in its job", executable);
    }
    child.active = true;
  }

  void cancel(bool force)
  {
    if (force) {
      TerminateJobObject(job.value, 130);
      return;
    }
    for (auto &child : children)
      if (child.active) GenerateConsoleCtrlEvent(CTRL_BREAK_EVENT, child.id);
  }

  void read_progress(worker_process &child)
  {
    if (!child.progress.value) return;
    DWORD available = 0;
    std::uint32_t count = 0;
    while (PeekNamedPipe(child.progress.value, nullptr, 0, nullptr, &available, nullptr)
           && available >= sizeof(count)) {
      DWORD received = 0;
      if (!ReadFile(child.progress.value, &count, sizeof(count), &received, nullptr)
          || received != sizeof(count)) break;
      child.finished = count;
    }
  }

  bool poll(worker_process &child, unsigned int &status)
  {
    const DWORD ready = WaitForSingleObject(child.process.value, 0);
    if (ready == WAIT_TIMEOUT) return false;
    if (ready != WAIT_OBJECT_0) windows_error("waiting for Luna worker");
    DWORD code = 0;
    if (!GetExitCodeProcess(child.process.value, &code)) windows_error("reading worker exit code");
    child.active = false;
    status = code;
    return true;
  }

  ~worker_pool()
  {
    cancel(true);
    for (auto &child : children)
      if (child.active) WaitForSingleObject(child.process.value, INFINITE);
  }

  std::vector<worker_process> children;
};

#else

constexpr int worker_progress_fd = STDERR_FILENO + 1;
int progress_destination = -1;
volatile std::sig_atomic_t stop_requested = 0;
struct sigaction previous_int{}, previous_term{};

void on_interrupt(int)
{
  stop_requested = 1;
}

void check_posix(int error, const std::string &operation)
{
  if (error) throw std::system_error(error, std::generic_category(), operation);
}

class worker_fd {
public:
  const std::string description;
  int value;

  worker_fd(const fs::path &path, const char *operation, int flags)
    : description(std::string(operation) + " '" + path.u8string() + "'"),
      value(open(path.c_str(), flags | O_CLOEXEC, 0666))
  {
    if (value < 0) check_posix(errno, description);
    if (value > STDERR_FILENO) return;

    // Keep the source descriptor distinct from all redirection destinations.
    const int descriptor = fcntl(value, F_DUPFD_CLOEXEC, STDERR_FILENO + 1);
    const int error = descriptor < 0 ? errno : 0;
    close(value);
    check_posix(error, "reserving a descriptor for " + description);
    value = descriptor;
  }

  worker_fd(const worker_fd &) = delete;
  worker_fd &operator=(const worker_fd &) = delete;
  ~worker_fd() { close(value); }
};

struct spawn_settings {
  posix_spawn_file_actions_t files;
  posix_spawnattr_t attributes;

  spawn_settings()
  {
    check_posix(posix_spawn_file_actions_init(&files), "initializing worker file actions");
    const int status = posix_spawnattr_init(&attributes);
    if (status) {
      posix_spawn_file_actions_destroy(&files);
      check_posix(status, "initializing worker process attributes");
    }
  }

  ~spawn_settings()
  {
    posix_spawnattr_destroy(&attributes);
    posix_spawn_file_actions_destroy(&files);
  }
};

struct progress_pipe {
  int ends[2] = {-1, -1};
  ~progress_pipe()
  {
    for (int fd : ends)
      if (fd >= 0) close(fd);
  }
};

struct worker_process {
  pid_t id = 0;
  int progress = -1;
  std::uint32_t finished = 0;
  bool active = false;
  bool cancelling = false;
  ~worker_process() { if (progress >= 0) close(progress); }
};

class worker_pool {
public:
  explicit worker_pool(size_t count) : children(count)
  {
    if (setenv("OMP_NUM_THREADS", "1", 1) || setenv("OMP_THREAD_LIMIT", "1", 1))
      check_posix(errno, "setting worker OpenMP limits");
  }

  void start(size_t index, const worker_job &spec, const fs::path &input, bool track_progress)
  {
    spawn_settings settings;
    check_posix(posix_spawnattr_setflags(&settings.attributes, POSIX_SPAWN_SETPGROUP),
                "setting worker process group");
    check_posix(posix_spawnattr_setpgroup(&settings.attributes, 0),
                "setting worker process group");
    // Open the input and log once in the parent. PATH search may apply spawn
    // file actions more than once, and launch errors should name the executable.
    const worker_fd in(input, "opening worker input", O_RDONLY);
    const worker_fd log(spec.log, "opening worker log", O_WRONLY | O_CREAT | O_TRUNC);
    check_posix(posix_spawn_file_actions_adddup2(&settings.files, in.value, STDIN_FILENO),
                "redirecting worker input from '" + input.u8string() + "'");
    check_posix(posix_spawn_file_actions_adddup2(&settings.files, log.value, STDOUT_FILENO),
                "redirecting worker output to '" + spec.log.u8string() + "'");
    check_posix(posix_spawn_file_actions_adddup2(&settings.files, log.value, STDERR_FILENO),
                "redirecting worker diagnostics to '" + spec.log.u8string() + "'");

    progress_pipe progress;
    const std::string endpoint = track_progress ? std::to_string(worker_progress_fd) : "0";
    if (track_progress) {
      if (pipe(progress.ends) < 0) check_posix(errno, "creating worker progress pipe");
      for (int fd : progress.ends) {
        if (fcntl(fd, F_SETFD, FD_CLOEXEC) < 0 || fcntl(fd, F_SETFL, O_NONBLOCK) < 0)
          check_posix(errno, "configuring worker progress pipe");
      }
      // Redirect after the standard descriptors because one source may be fd 3.
      check_posix(posix_spawn_file_actions_adddup2(&settings.files, progress.ends[1],
                                                  worker_progress_fd),
                  "passing worker progress pipe");
    }

    std::vector<char *> argv;
    for (size_t i = 0; i < spec.arguments.size(); ++i)
      argv.push_back(const_cast<char *>((i == worker_progress_arg ? endpoint : spec.arguments[i]).c_str()));
    argv.push_back(nullptr);
#ifdef __APPLE__
    char **environment = *_NSGetEnviron();
#else
    char **environment = environ;
#endif
    auto &child = children[index];
    const int status = posix_spawnp(&child.id, argv[0], &settings.files, &settings.attributes,
                                    argv.data(), environment);
    if (status) {
      const auto &executable = spec.arguments.front();
      check_posix(status, "launching Luna executable '" + executable
                  + (executable.find('/') == std::string::npos ? "' via PATH" : "'"));
    }
    child.progress = progress.ends[0];
    progress.ends[0] = -1;
    child.active = true;
  }

  void cancel(bool force)
  {
    for (auto &child : children) {
      if (!child.active && !child.cancelling) continue;
      kill(-child.id, force ? SIGKILL : SIGTERM);
      child.cancelling = !force;
    }
  }

  void read_progress(worker_process &child)
  {
    if (child.progress < 0) return;
    std::uint32_t count = 0;
    while (read(child.progress, &count, sizeof(count)) == sizeof(count))
      child.finished = count;
  }

  bool poll(worker_process &child, unsigned int &status)
  {
    int code = 0;
    const pid_t result = waitpid(child.id, &code, WNOHANG);
    if (result == 0 || (result < 0 && errno == EINTR)) return false;
    if (result < 0) check_posix(errno, "waiting for Luna worker");
    child.active = false;
    status = WIFEXITED(code) ? WEXITSTATUS(code) : 128 + WTERMSIG(code);
    return true;
  }

  ~worker_pool()
  {
    for (auto &child : children) {
      if (!child.active) continue;
      kill(-child.id, SIGKILL);
      while (waitpid(child.id, nullptr, 0) < 0 && errno == EINTR) {}
    }
  }

  std::vector<worker_process> children;
};

#endif

// Each worker opens its own reader, so it can consume the entire script.
class worker_input {
  bool temporary;

  static fs::path create()
  {
    const auto folder = fs::temp_directory_path();
#ifdef _WIN32
    wchar_t name[MAX_PATH];
    if (!GetTempFileNameW(folder.c_str(), L"lun", 0, name))
      windows_path_error(GetLastError(), "creating temporary worker input in", folder);
    return name;
#else
    auto name = (folder / "luna-worker-input-XXXXXX").string();
    const int fd = mkstemp(name.data());
    if (fd < 0) check_posix(errno, "creating temporary worker input in '" + folder.string() + "'");
    close(fd);
    return name;
#endif
  }

  void cleanup() const
  {
    if (temporary) {
      std::error_code ignored;
      fs::remove(path, ignored);
    }
  }

public:
  const fs::path path;

  explicit worker_input(const std::string *script)
    : temporary(script != nullptr),
#ifdef _WIN32
      path(temporary ? create() : fs::path(L"NUL"))
#else
      path(temporary ? create() : fs::path("/dev/null"))
#endif
  {
    if (!temporary) return;
    std::ofstream output(path, std::ios::binary);
    output.write(script->data(), script->size());
    output.close();
    if (!output) {
      cleanup();
      throw std::runtime_error("could not save worker command input: " + path.u8string());
    }
  }

  worker_input(const worker_input &) = delete;
  worker_input &operator=(const worker_input &) = delete;
  ~worker_input() { cleanup(); }
};

}

interrupt_handler::interrupt_handler()
{
#ifdef _WIN32
  if (!SetConsoleCtrlHandler(on_interrupt, TRUE)) windows_error("installing worker interrupt handler");
#else
  struct sigaction action{};
  action.sa_handler = on_interrupt;
  sigemptyset(&action.sa_mask);
  if (sigaction(SIGINT, &action, &previous_int)) check_posix(errno, "handling SIGINT");
  if (sigaction(SIGTERM, &action, &previous_term)) {
    const int error = errno;
    sigaction(SIGINT, &previous_int, nullptr);
    check_posix(error, "handling SIGTERM");
  }
#endif
}

interrupt_handler::~interrupt_handler()
{
#ifdef _WIN32
  SetConsoleCtrlHandler(on_interrupt, FALSE);
#else
  sigaction(SIGINT, &previous_int, nullptr);
  sigaction(SIGTERM, &previous_term, nullptr);
#endif
}

bool interrupted()
{
#ifdef _WIN32
  return InterlockedCompareExchange(&stop_requested, 0, 0) != 0;
#else
  return stop_requested != 0;
#endif
}

void set_worker_progress(const char *endpoint)
{
  const auto value = std::strtoull(endpoint, nullptr, 10);
  if (!value) return;
#ifdef _WIN32
  progress_destination = reinterpret_cast<HANDLE>(static_cast<std::uintptr_t>(value));
  SetHandleInformation(progress_destination, HANDLE_FLAG_INHERIT, 0);
#else
  progress_destination = static_cast<int>(value);
  fcntl(progress_destination, F_SETFD, FD_CLOEXEC);
  std::signal(SIGPIPE, SIG_IGN);
#endif
}

void report_worker_record()
{
#ifdef _WIN32
  if (!progress_destination) return;
  ++records_reported;
  DWORD written = 0;
  if (!WriteFile(progress_destination, &records_reported, sizeof(records_reported), &written, nullptr))
    progress_destination = nullptr;
#else
  if (progress_destination < 0) return;
  ++records_reported;
  // A full pipe can drop an update. The next count includes those records.
  if (write(progress_destination, &records_reported, sizeof(records_reported)) < 0
      && errno == EPIPE) progress_destination = -1;
#endif
}

int run_workers(const std::vector<worker_job> &jobs, const std::string *script, bool show_progress)
{
  const worker_input input(script);
  worker_pool pool(jobs.size());
  size_t remaining = 0;
  bool launch_failed = false;
  size_t total_records = 0;
  for (const auto &spec : jobs) total_records += spec.records;
  for (size_t index = 0; index < jobs.size() && !interrupted(); ++index) {
    try {
      pool.start(index, jobs[index], input.path, show_progress);
      ++remaining;
    } catch (const std::system_error &error) {
      std::cerr << "luna: could not start worker " << index + 1 << ": " << error.what() << '\n';
      launch_failed = true;
      break;
    }
  }

  bool failed = launch_failed;
  bool cancelling = false;
  auto deadline = std::chrono::steady_clock::time_point::max();
  auto next_progress = std::chrono::steady_clock::now() + 1s;
  size_t last_reported = 0;
  while (remaining) {
    if ((interrupted() || launch_failed) && !cancelling) {
      std::cerr << "luna: interrupting workers\n";
      pool.cancel(false);
      deadline = std::chrono::steady_clock::now() + 2s;
      cancelling = true;
    }
    if (std::chrono::steady_clock::now() >= deadline) {
      pool.cancel(true);
      deadline = std::chrono::steady_clock::time_point::max();
    }
    size_t finished = 0;
    for (size_t index = 0; index < jobs.size(); ++index) {
      auto &child = pool.children[index];
      const auto &spec = jobs[index];
      if (child.active && show_progress) pool.read_progress(child);
      unsigned int status = 0;
      if (!child.active || !pool.poll(child, status)) {
        finished += std::min<size_t>(child.finished, spec.records);
        continue;
      }
      --remaining;
      if (show_progress) {
        pool.read_progress(child);
        if (status == 0) child.finished = static_cast<std::uint32_t>(spec.records);
        finished += std::min<size_t>(child.finished, spec.records);
      }

      if (status == 0) {
        std::cerr << "luna: worker " << index + 1 << " completed: " << spec.output.u8string();
      } else {
        failed = true;
        std::cerr << "luna: worker " << index + 1
                  << (cancelling ? " interrupted" : " failed")
                  << " (exit " << status << "), output may be incomplete: "
                  << spec.output.u8string();
      }
      std::cerr << ", log: " << spec.log.u8string() << '\n';
    }
    const auto now = std::chrono::steady_clock::now();
    if (show_progress && (finished != last_reported || !remaining)
        && (now >= next_progress || !remaining)) {
      std::cerr << "luna: progress " << finished << '/' << total_records
                << " records (" << static_cast<unsigned int>(100.0 * finished / total_records)
                << "%)\n";
      last_reported = finished;
      next_progress = now + 1s;
    }
    if (remaining) std::this_thread::sleep_for(25ms);
  }
  if (cancelling) pool.cancel(true); // reap any subprocesses left in a worker group
  if (interrupted() || failed)
    std::cerr << "luna: worker run " << (interrupted() ? "interrupted" : "failed")
              << ". Check the worker logs before using the output files.\n";
  if (interrupted()) return 130;
  return failed ? 1 : 0;
}

}
