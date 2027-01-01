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

// Errors of the library layer (1.1). Code reachable from the computations never calls
// exit() or abort(): a fatal error throws gemma::Error, whose what() is the complete
// text GEMMA prints for it (one or more lines, each ending in '\n'). The command line
// prints that text to stderr at the point of the error, as before, and main() turns
// the exception into the exit status; a library caller (the R package) switches the
// printing off and reports what() itself.

#ifndef __GEMMA_ERROR_H__
#define __GEMMA_ERROR_H__

#include <atomic>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <string>

namespace gemma {

class Error : public std::runtime_error {
public:
  explicit Error(const std::string &text, int exit_code = 1)
      : std::runtime_error(text), exit_code_(exit_code) {}
  int exit_code() const { return exit_code_; }

private:
  int exit_code_;
};

// Print the text of a fatal error to stderr when it occurs (default: on, as the
// command line always did). Library callers turn it off.
void set_print_errors(bool on);
bool print_errors();
// Forget that an error was already printed (start of a library call).
void reset_error_state();

// Stop with an error: print `text` (the complete message, lines ending in '\n') to
// stderr if printing is on and no error was printed before in this run (so that
// several threads failing at once print one message), then throw gemma::Error.
// debug_signal: with -debug, raise SIGINT after printing (keeps the stack for gdb), as
// the ERROR: and GSL error paths always did.
[[noreturn]] void stop(const std::string &text, int exit_code = 1,
                       bool debug_signal = false);

// Exceptions must not leave an OpenMP parallel region (the program would terminate).
// Each worker runs its part through run(i, f); the first exception (lowest index i)
// is kept, later iterations are skipped, and rethrow() raises it after the region.
class ParallelErrors {
public:
  template <class F> void run(long i, F &&f) {
    if (failed_.load(std::memory_order_relaxed))
      return;
    try {
      f();
    } catch (...) {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!error_ || i < index_) {
        error_ = std::current_exception();
        index_ = i;
      }
      failed_.store(true, std::memory_order_relaxed);
    }
  }
  bool failed() const { return failed_.load(std::memory_order_relaxed); }
  void rethrow() {
    if (error_)
      std::rethrow_exception(error_);
  }

private:
  std::atomic<bool> failed_{false};
  std::mutex mutex_;
  std::exception_ptr error_;
  long index_ = 0;
};

} // namespace gemma

#endif
