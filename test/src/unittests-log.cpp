// Unit tests of the logging sink (1.1, src/gemma_log.h): the command line writes to
// std::cout / std::cerr; a library caller receives the text through callbacks.
#include <catch2/catch.hpp>

#include <iostream>
#include <string>

#include "debug.h"
#include "gemma_log.h"

using std::endl; // the warning macros of debug.h use unqualified endl

namespace {
struct Captured {
  std::string out, err;
};
void cap_out(const char *t, size_t n, void *c) { static_cast<Captured *>(c)->out.append(t, n); }
void cap_err(const char *t, size_t n, void *c) { static_cast<Captured *>(c)->err.append(t, n); }
} // namespace

TEST_CASE("without callbacks the sinks are std::cout and std::cerr", "[log]") {
  CHECK(&gemma::out() == &std::cout);
  CHECK(&gemma::err() == &std::cerr);
}

TEST_CASE("callbacks receive stdout and stderr text", "[log]") {
  Captured c;
  gemma::set_log_callbacks(cap_out, cap_err, &c);
  gemma::out() << "Reading Files ... " << std::endl;
  gemma::out() << "## n = " << 3; // not flushed yet
  CHECK(c.out == "Reading Files ... \n");
  gemma::out().flush();
  CHECK(c.out == "Reading Files ... \n## n = 3");
  warning_msg("a warning " << 7);
  CHECK(c.err.find("**** WARNING: a warning 7") == 0);
  gemma::set_log_callbacks(nullptr, nullptr, nullptr);
  CHECK(&gemma::out() == &std::cout);
}
