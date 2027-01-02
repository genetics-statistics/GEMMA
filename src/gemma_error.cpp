/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2027, Xiang Zhou

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program. If not, see <http://www.gnu.org/licenses/>.
*/

#include "gemma_error.h"

#include <csignal>
#include "gemma_log.h"

#include "debug.h"

namespace gemma {

static std::atomic<bool> print_errors_{true};
static std::atomic<bool> error_printed_{false};

void set_print_errors(bool on) { print_errors_ = on; }
bool print_errors() { return print_errors_; }
void reset_error_state() { error_printed_ = false; }

static thread_local int defer_print_ = 0;
DeferErrorPrint::DeferErrorPrint() { ++defer_print_; }
DeferErrorPrint::~DeferErrorPrint() { --defer_print_; }
bool error_print_deferred() { return defer_print_ > 0; }

void print_error_once(const std::string &text) {
  if (print_errors_ && !error_printed_.exchange(true)) {
    gemma::err() << text;
    gemma::err().flush();
  }
}

void stop(const std::string &text, int exit_code, bool debug_signal) {
  const bool debug_stop = debug_signal && is_debug_mode();
  // In a ParallelErrors worker the text is printed by rethrow() (the error of the
  // lowest failing index), except with -debug, which stops here for gdb.
  if (!error_print_deferred() || debug_stop)
    print_error_once(text);
  if (debug_stop)
    std::raise(SIGINT); // keep the stack trace for gdb
  throw Error(text, exit_code);
}

} // namespace gemma
