// Unit tests of the library-layer errors (1.1, src/gemma_error.h): enforce failures and
// GEMMA's fatal errors throw gemma::Error with the text the command line prints, and
// an exception in an OpenMP worker is rethrown after the parallel region.
#include <catch2/catch.hpp>

#include <chrono>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "debug.h"
#include "gemma_error.h"

namespace {
struct QuietErrors { // no printing during these tests; restored afterwards
  QuietErrors() { gemma::set_print_errors(false); }
  ~QuietErrors() {
    gemma::set_print_errors(true);
    gemma::reset_error_state();
  }
};
} // namespace

TEST_CASE("enforce failures throw gemma::Error with the printed text", "[error]") {
  QuietErrors q;
  try {
    enforce_msg(1 + 1 == 3, "arithmetic is broken");
    FAIL("no exception");
  } catch (const gemma::Error &e) {
    const std::string t = e.what();
    CHECK(e.exit_code() == 1);
    CHECK(t.find("ERROR: arithmetic is broken\n") == 0);
    CHECK(t.find("(GEMMA source ") != std::string::npos);
    CHECK(t.back() == '\n');
  }
}

TEST_CASE("fail_msg throws gemma::Error without a source line", "[error]") {
  QuietErrors q;
  REQUIRE_THROWS_AS(fail_msg("bad input"), gemma::Error);
  try {
    fail_msg(std::string("bad input"));
  } catch (const gemma::Error &e) {
    CHECK(std::string(e.what()) == "ERROR: bad input\n");
  }
}

TEST_CASE("gemma::stop keeps the exit status", "[error]") {
  QuietErrors q;
  try {
    gemma::stop("**** FAILED: x\n", 3);
  } catch (const gemma::Error &e) {
    CHECK(e.exit_code() == 3);
    CHECK(std::string(e.what()) == "**** FAILED: x\n");
  }
}

// ParallelErrors (1.1): the reported error must not depend on thread timing. A serial
// run stops at the first failing index, so a threaded run must report that same error
// (thrown and printed), and every iteration below it must still run.
namespace {
// Runs n iterations with `threads` OpenMP threads, schedule(static, 1); iterations in
// `fail` throw "ERROR: snp <i>". Returns the text of the rethrown error ("" if none).
std::string run_loop(gemma::ParallelErrors &perr, long n, int threads,
                     const std::vector<long> &fail, std::vector<int> &done) {
  done.assign(n, 0);
#pragma omp parallel for num_threads(threads) schedule(static, 1)
  for (long i = 0; i < n; i++)
    perr.run(i, [&] {
      for (long f : fail)
        if (i == f)
          fail_msg("snp " + std::to_string(i));
      done[i] = 1;
    });
  try {
    perr.rethrow();
  } catch (const gemma::Error &e) {
    return e.what();
  }
  return "";
}

// Iteration 0 waits (up to 5 s) until another thread has recorded a failure, so the
// failure of a higher index is known before the lower iterations of thread 0 start.
bool wait_for_failure(const gemma::ParallelErrors &perr) {
  const auto t0 = std::chrono::steady_clock::now();
  while (!perr.failed()) {
    if (std::chrono::steady_clock::now() - t0 > std::chrono::seconds(5))
      return false;
    std::this_thread::yield();
  }
  return true;
}
} // namespace

TEST_CASE("ParallelErrors reports the lowest failing index, repeated", "[error]") {
  QuietErrors q;
  for (int threads : {1, 4, 16})
    for (int rep = 0; rep < 200; rep++) {
      gemma::ParallelErrors perr;
      std::vector<int> done;
      const std::string t = run_loop(perr, 1000, threads, {7, 900}, done);
      INFO("threads " << threads << ", repetition " << rep);
      REQUIRE(perr.failed());
      REQUIRE(t == "ERROR: snp 7\n");
      for (long i = 0; i < 7; i++)
        REQUIRE(done[i] == 1);
      REQUIRE(done[7] == 0);
    }
}

TEST_CASE("ParallelErrors runs lower iterations after a higher index failed", "[error]") {
  // 2 threads, schedule(static, 1): thread 0 runs 0, 2, 4; thread 1 runs 1, 3, 5.
  // Thread 1 fails at 3 while thread 0 waits in iteration 0; thread 0 then runs 2,
  // which fails too: 2 is the error a serial run reports, thrown and printed.
  gemma::set_print_errors(true);
  gemma::reset_error_state();
  std::ostringstream err;
  std::streambuf *old = std::cerr.rdbuf(err.rdbuf());
  gemma::ParallelErrors perr;
  std::vector<int> done(6, 0);
  bool waited = true;
#pragma omp parallel for num_threads(2) schedule(static, 1)
  for (long i = 0; i < 6; i++)
    perr.run(i, [&] {
      if (i == 0)
        waited = wait_for_failure(perr);
      if (i == 2 || i == 3)
        fail_msg("snp " + std::to_string(i));
      done[i] = 1;
    });
  std::string thrown;
  try {
    perr.rethrow();
  } catch (const gemma::Error &e) {
    thrown = e.what();
  }
  std::cerr.rdbuf(old);
  gemma::set_print_errors(true);
  gemma::reset_error_state();
  INFO("iteration 0 saw the failure of index 3 first: " << waited);
  CHECK(thrown == "ERROR: snp 2\n");
  CHECK(err.str() == "ERROR: snp 2\n"); // printed once, the same error
  CHECK(done[0] == 1);
  CHECK(done[1] == 1);
  CHECK(done[2] == 0);
  CHECK(done[3] == 0);
  CHECK(done[5] == 0); // above the failing index: skipped
}

TEST_CASE("ParallelErrors: a failure in per-thread set-up (index -1) skips every iteration", "[error]") {
  QuietErrors q;
  gemma::ParallelErrors perr;
  std::vector<int> done(100, 0);
#pragma omp parallel num_threads(4)
  {
    perr.run(-1, [&] { fail_msg("setup"); });
#pragma omp for schedule(static, 1)
    for (long i = 0; i < 100; i++)
      perr.run(i, [&] { done[i] = 1; });
  }
  REQUIRE_THROWS_WITH(perr.rethrow(), "ERROR: setup\n");
  for (long i = 0; i < 100; i++)
    REQUIRE(done[i] == 0);
}
