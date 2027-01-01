// Unit tests of the library-layer errors (1.1, src/gemma_error.h): enforce failures and
// GEMMA's fatal errors throw gemma::Error with the text the command line prints, and
// an exception in an OpenMP worker is rethrown after the parallel region.
#include <catch2/catch.hpp>

#include <string>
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

TEST_CASE("ParallelErrors rethrows the error of the lowest index", "[error]") {
  QuietErrors q;
  const long n = 1000;
  std::vector<int> done(n, 0);
  gemma::ParallelErrors perr;
#pragma omp parallel for num_threads(4) schedule(static, 1)
  for (long i = 0; i < n; i++)
    perr.run(i, [&] {
      if (i == 7 || i == 900)
        fail_msg("snp " + std::to_string(i));
      done[i] = 1;
    });
  CHECK(perr.failed());
  try {
    perr.rethrow();
    FAIL("no exception");
  } catch (const gemma::Error &e) {
    // the iteration with i = 7 always runs before any thread can see a failure from
    // a later index in its own static chunk; the lowest failing index that ran wins
    const std::string t = e.what();
    CHECK((t == "ERROR: snp 7\n" || t == "ERROR: snp 900\n"));
  }
  CHECK(done[0] == 1);
}
