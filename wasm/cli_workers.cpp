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
