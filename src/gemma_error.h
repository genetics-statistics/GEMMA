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
#include <limits>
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

// Print the text of a fatal error now, unless printing is off or an error was already
// printed in this run (used by ParallelErrors::rethrow).
void print_error_once(const std::string &text);

// Inside ParallelErrors::run, gemma::stop does not print (the error is printed by
// rethrow(), so the text printed is the one thrown). Per thread.
struct DeferErrorPrint {
  DeferErrorPrint();
  ~DeferErrorPrint();
};
bool error_print_deferred();

// Exceptions must not leave an OpenMP parallel region (the program would terminate).
// Each worker runs its part through run(i, f). The result does not depend on thread
// timing: after a failure at index k, only iterations with an index above the smallest
// failing index so far are skipped; iterations below it still run, so the smallest
// failing index always runs. rethrow() prints (as gemma::stop would have) and raises the
// error of the smallest failing index, i.e. the error a serial run reports. Index -1
// can be used for per-thread set-up: its failure skips every iteration.
class ParallelErrors {
public:
  template <class F> void run(long i, F &&f) {
    if (i > first_.load(std::memory_order_acquire))
      return;
    try {
      DeferErrorPrint defer;
      f();
    } catch (...) {
      std::lock_guard<std::mutex> lock(mutex_);
      if (!error_ || i < index_) {
        error_ = std::current_exception();
        index_ = i;
      }
      long cur = first_.load(std::memory_order_relaxed);
      while (i < cur && !first_.compare_exchange_weak(cur, i, std::memory_order_acq_rel))
        ;
    }
  }
  bool failed() const {
    return first_.load(std::memory_order_acquire) != std::numeric_limits<long>::max();
  }
  void rethrow() {
    if (!error_)
      return;
    try {
      std::rethrow_exception(error_);
    } catch (const Error &e) {
      print_error_once(e.what());
      throw;
    }
  }

private:
  std::atomic<long> first_{std::numeric_limits<long>::max()}; // smallest failing index
  std::mutex mutex_;
  std::exception_ptr error_;
  long index_ = 0;
};

} // namespace gemma

#endif
