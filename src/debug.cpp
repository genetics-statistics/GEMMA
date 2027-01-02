/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2017, Xiang Zhou
    Copyright © 2017, Peter Carbonetto
    Copyright © 2017, Pjotr Prins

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

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string>
#include <sys/stat.h>
#include <vector>
#include <mutex>
#include <fenv.h>

#include "gsl/gsl_blas.h"
#include "gsl/gsl_cdf.h"
#include "gsl/gsl_eigen.h"
#include "gsl/gsl_errno.h"
#include "gsl/gsl_linalg.h"
#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"

#include "debug.h"
#include "gemma_error.h"
#include "mathfunc.h"

static bool debug_mode      = false;
static bool debug_data_mode = false;
static string debug_dump_path;
static bool debug_dump_mode = false; // Dump all the pieces of data to files
static bool debug_check     = false; // check data/algorithms
static bool debug_fpe_check = true;  // check floating point errors (intel hardware)
static bool debug_strict    = false; // fail on error, more rigorous checks
static bool debug_quiet     = false;
static unsigned int debug_issue     = 0;     // track github issues
static bool debug_legacy    = false; // legacy mode

// distinct warnings in the order first seen, with their counts
static std::vector<std::pair<std::string, size_t>> &warnings_seen() {
  static std::vector<std::pair<std::string, size_t>> w;
  return w;
}

static std::mutex warnings_mutex; // warnings may come from -threads workers (v05)

void record_warning(const std::string &msg) {
  std::lock_guard<std::mutex> lock(warnings_mutex);
  for (auto &w : warnings_seen())
    if (w.first == msg) {
      w.second++;
      return;
    }
  warnings_seen().push_back(std::make_pair(msg, (size_t)1));
}

size_t warning_count() {
  size_t n = 0;
  for (const auto &w : warnings_seen())
    n += w.second;
  return n;
}

std::vector<std::string> warning_messages() {
  std::lock_guard<std::mutex> lock(warnings_mutex);
  std::vector<std::string> v;
  for (const auto &w : warnings_seen())
    v.push_back(w.first + " (" + std::to_string(w.second) +
                (w.second == 1 ? " time)" : " times)"));
  return v;
}

// End-of-run summary. Log lines have no "=", so log readers that parse
// "key = value" skip them.
void write_warning_summary(std::ostream &out, bool log_format) {
  if (warnings_seen().empty())
    return;
  if (!log_format)
    out << "**** " << warning_count() << " warning(s) during this run:" << std::endl;
  for (const auto &w : warnings_seen()) {
    std::string times = std::to_string(w.second) + (w.second == 1 ? " time" : " times");
    if (log_format)
      out << "## WARNING (" << times << "): " << w.first << std::endl;
    else
      out << "****   " << w.first << " (" << times << ")" << std::endl;
  }
}

static thread_local const char *stage_what = nullptr;
static thread_local const char *stage_hint = nullptr;
ErrorStage::ErrorStage(const char *what, const char *hint)
    : prev_what(stage_what), prev_hint(stage_hint) {
  stage_what = what;
  stage_hint = hint;
}
ErrorStage::~ErrorStage() {
  stage_what = prev_what;
  stage_hint = prev_hint;
}
const char *error_stage_what() { return stage_what; }
const char *error_stage_hint() { return stage_hint; }

// Library layer (1.1): the text is printed as before (gemma::stop) and the error is
// thrown as gemma::Error; main() exits with status 1.
void gemma_fatal(const std::string &msg, const char *__file, int __line,
                 const char *__function) {
  gemma::out().flush();
  std::ostringstream text;
  text << "ERROR: " << msg << "\n";
  if (__file) {
    text << "       (GEMMA source " << __file << " line " << __line;
    if (__function)
      text << ", " << __function;
    text << ")\n";
  }
  if (stage_what) {
    text << "       The error occurred in " << stage_what << ".";
    if (stage_hint)
      text << " " << stage_hint;
    text << "\n";
  }
  gemma::stop(text.str(), EXIT_FAILURE, true);
}

static std::string parse_file;
static size_t parse_line = 0, parse_field = 0;

void parse_position(const char *file, size_t line) {
  parse_file = file ? file : "";
  parse_line = line;
  parse_field = 0;
}

void parse_position_clear() {
  parse_file.clear();
  parse_line = 0;
  parse_field = 0;
}

std::string parse_where() {
  if (parse_file.empty())
    return "";
  return parse_file + ", line " + std::to_string(parse_line);
}

void debug_set_debug_mode(bool setting) { debug_mode = setting; }
void debug_set_debug_data_mode(bool setting) { debug_data_mode = setting; }
void debug_set_debug_dump_mode(bool setting, char *path) { debug_dump_mode = setting; debug_dump_path = path;}
void debug_set_check_mode(bool setting) {debug_check = setting; }
void debug_set_no_check_mode(bool setting) {debug_check = !setting; }
void debug_set_no_fpe_check_mode(bool setting) {debug_fpe_check = !setting; }
void debug_set_strict_mode(bool setting) { debug_strict = setting; }
void debug_set_quiet_mode(bool setting) { debug_quiet = setting; }
void debug_set_issue(unsigned int issue) { debug_issue = issue; }
void debug_set_legacy_mode(bool setting) { debug_legacy = setting; }

bool is_debug_mode() { return debug_mode; };
bool is_debug_data_mode() { return debug_data_mode; };
bool is_debug_dump_mode() { return debug_dump_mode; };
bool is_no_check_mode() { return !debug_check; };
bool is_check_mode() { return debug_check; };

// Per-SNP GSL error counting (#275). The scope depth and the errors of the SNP being
// tested are per thread (-threads, v05); they are merged into the run totals when the
// outermost scope ends, or explicitly in SNP order by the parallel loops
// (gsl_snp_take / gsl_snp_merge), so the totals and the first error do not depend on
// the number of threads.
static thread_local int gsl_snp_depth = 0;
static thread_local size_t gsl_snp_local_errors = 0;
static thread_local std::string gsl_snp_local_first;
static size_t gsl_snp_errors = 0;
static std::string gsl_snp_first;
static size_t failed_snps = 0;
static std::mutex gsl_snp_mutex;

void gsl_snp_merge(size_t n, const std::string &first) {
  if (n == 0)
    return;
  std::lock_guard<std::mutex> lock(gsl_snp_mutex);
  if (gsl_snp_errors == 0)
    gsl_snp_first = first;
  gsl_snp_errors += n;
}
void gsl_snp_take(size_t &n, std::string &first) {
  n = gsl_snp_local_errors;
  first = gsl_snp_local_first;
  gsl_snp_local_errors = 0;
  gsl_snp_local_first.clear();
}
void gsl_snp_scope_begin() { gsl_snp_depth++; }
void gsl_snp_scope_end() {
  if (--gsl_snp_depth == 0 && gsl_snp_local_errors > 0) {
    size_t n;
    std::string first;
    gsl_snp_take(n, first);
    gsl_snp_merge(n, first);
  }
}
bool in_gsl_snp_scope() { return gsl_snp_depth > 0; }
void gsl_snp_record_error(const char *reason, const char *file, int line) {
  if (gsl_snp_local_errors++ == 0)
    gsl_snp_local_first = std::string(reason) + " (" + file + ", line " + std::to_string(line) + ")";
}
size_t gsl_snp_error_count() { return gsl_snp_errors; }
std::string gsl_snp_first_error() { return gsl_snp_first; }
void count_failed_snp() {
  std::lock_guard<std::mutex> lock(gsl_snp_mutex);
  failed_snps++;
}
size_t failed_snp_count() { return failed_snps; }
bool is_fpe_check_mode() { return debug_fpe_check; };
bool is_strict_mode() { return debug_strict; };
bool is_quiet_mode() { return debug_quiet; };
bool is_issue(unsigned int issue) { return issue == debug_issue; };
bool is_legacy_mode() { return debug_legacy; };

static std::string covariate_rank_note_str;
void set_covariate_rank_note(const std::string &note) { covariate_rank_note_str = note; }

// Library layer (1.1): the state of one run, back to its start values, so that the
// next run in the same process starts as a fresh command line run.
void debug_reset_run_state() {
  debug_mode = false;
  debug_data_mode = false;
  debug_dump_path.clear();
  debug_dump_mode = false;
  debug_check = false;
  debug_fpe_check = true;
  debug_strict = false;
  debug_quiet = false;
  debug_issue = 0;
  debug_legacy = false;
  {
    std::lock_guard<std::mutex> lock(warnings_mutex);
    warnings_seen().clear();
  }
  parse_position_clear();
  {
    std::lock_guard<std::mutex> lock(gsl_snp_mutex);
    gsl_snp_errors = 0;
    gsl_snp_first.clear();
    failed_snps = 0;
  }
  covariate_rank_note_str.clear();
}
const std::string &covariate_rank_note() { return covariate_rank_note_str; }

#include <stdio.h>
#include <sys/types.h>
#include <unistd.h>
#include <signal.h>

void sighandler(int signum)
{
  gemma::out() << R"(
FATAL ERROR: GEMMA caused a floating point error which suggests machine boundaries were reached.

You can disable floating point tests with the -no-check switch (use at your own risk!)
)" << endl;
  signal(signum, SIG_DFL);
#ifdef _WIN32
  raise(signum); // no kill() on Windows
#else
  kill(getpid(), signum); // should force a core dump
#endif
}

/*
   Force the floating point processor to throw an exception when the result of
   a double/float computation is overflow, underflow, NaN or inf. In principle
   this is an Intel hardware feature that does not slow down computations.
*/

#if defined(__APPLE__) && defined(__MACH__) && defined(__x86_64__)

// Public domain polyfill for feenableexcept on OS X
// http://www-personal.umich.edu/~williams/archive/computation/fe-handling-example.c

inline int feenableexcept(unsigned int excepts)
{
    static fenv_t fenv;
    unsigned int new_excepts = excepts & FE_ALL_EXCEPT;
    // previous masks
    unsigned int old_excepts;

    if (fegetenv(&fenv)) {
        return -1;
    }
    old_excepts = fenv.__control & FE_ALL_EXCEPT;

    // unmask
    fenv.__control &= ~new_excepts;
    fenv.__mxcsr   &= ~(new_excepts << 7);

    return fesetenv(&fenv) ? -1 : old_excepts;
}

inline int fedisableexcept(unsigned int excepts)
{
    static fenv_t fenv;
    unsigned int new_excepts = excepts & FE_ALL_EXCEPT;
    // all previous masks
    unsigned int old_excepts;

    if (fegetenv(&fenv)) {
        return -1;
    }
    old_excepts = fenv.__control & FE_ALL_EXCEPT;

    // mask
    fenv.__control |= new_excepts;
    fenv.__mxcsr   |= new_excepts << 7;

    return fesetenv(&fenv) ? -1 : old_excepts;
}

#endif

/*
void enable_segfpe() {
  if (!is_fpe_check_mode() || is_legacy_mode()) return;
  #ifdef __GNUC__
    #if defined(__x86_64__)
  // debug_msg("enable segfpe hardware floating point error detection");
       signal(SIGFPE, sighandler);
       feenableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW | FE_UNDERFLOW);
    #endif
  #endif
}

void disable_segfpe() {
  if (!is_fpe_check_mode() || is_legacy_mode()) return;
  #ifdef __GNUC__
    #if defined(__x86_64__)
  // debug_msg("disable segfpe");
      fedisableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW | FE_UNDERFLOW);
    #endif
  #endif
}
*/

void write(const char *s, const char *msg) {
  if (!is_debug_data_mode() && !is_debug_dump_mode()) return;
  ofstream out(debug_dump_path + "debug-dump-" + msg + ".txt");
  (is_debug_dump_mode() ? out : gemma::out())
          << s << ": " << msg << endl;
}

void write(const double d, const char *msg) {
  if (!is_debug_data_mode() && !is_debug_dump_mode()) return;
  ofstream out(debug_dump_path + "debug-dump-" + msg + ".txt");
  (is_debug_dump_mode() ? out : gemma::out())
          << std::setprecision(6) << d << ": " << msg << endl;
}

void write(const gsl_vector *v, const char *msg) {
  if (!is_debug_data_mode() && !is_debug_dump_mode()) return;
  ofstream out(debug_dump_path + "debug-dump-" + msg + ".txt");
  if (is_debug_data_mode()) {
          if (msg)
                  gemma::out() << "// " << msg << endl;
          gemma::out() << "// vector size: " << v->size << endl;
          gemma::out() << "double " << msg << "[] = {";
  }
  for (size_t i=0; i < v->size; i++) {
          (is_debug_dump_mode() ? out : gemma::out())
                  << gsl_vector_get(v,i)
                  << (is_debug_dump_mode() ? "\t" : ",");
  }
  if (is_debug_dump_mode())
          out << endl;
  else
          gemma::out() << "}" << endl;
}

void write(const gsl_matrix *m, const char *msg) {
  if (!is_debug_data_mode() && !is_debug_dump_mode()) return;
  if (msg && is_debug_data_mode())
          gemma::out() << "// " << msg << endl;
  // Matrices are stored in row-major order, meaning that each row of
  // elements forms a contiguous block in memory. This is the standard
  // “C-language ordering” of two-dimensional arrays. The number of
  // rows is size1.
  auto rows = m->size1; // see https://www.gnu.org/software/gsl/manual/html_node/Matrices.html#Matrices
  auto cols = m->size2;
  auto tda = m->tda;
  ofstream out(debug_dump_path + "debug-dump-" + msg + ".txt");

  if (is_debug_data_mode()) {
          gemma::out() << "// matrix size: " << cols << " cols, " << rows << " rows," << tda << " tda" << endl;
          gemma::out() << "double " << msg << "[] = {";
  }
  for (size_t row = 0; row < rows; row++) {
          for (size_t col = 0; col < cols; col++) {
                  // cout << "(" << i << "," << j << ")";
                  (is_debug_dump_mode() ? out : gemma::out())
                          << gsl_matrix_safe_get(m, row, col);
                  if (is_debug_dump_mode())
                          out << "\t";
                  else
                          gemma::out() << ",";
          }
          if (is_debug_dump_mode())
                  out << endl;
          else
                  gemma::out() << "// row " << row << endl;
  }
  if (is_debug_data_mode())
          gemma::out() << "}" << endl;
}

/*
  Helper function to make sure gsl allocations do their job because
  gsl_matrix_alloc does not initiatize values (behaviour that changed
  in GSL2) we introduced a 'strict mode' by initializing the buffer
  with NaNs. This happens when NO-CHECKS is not set (default) and with
  DEBUG (i.e. -debug option).
*/
gsl_matrix *gsl_matrix_safe_alloc(size_t rows,size_t cols) {
  gsl_matrix *m = gsl_matrix_alloc(rows,cols);
  enforce_msg(m,"Not enough memory"); // just to be sure when there is no error handler set
  if (is_check_mode() && is_debug_mode()) {
    gsl_matrix_set_all(m, nan(""));
  }
  return m;
}

int gsl_matrix_safe_memcpy (gsl_matrix *dest, const gsl_matrix *src) {
  enforce(dest->size1 == src->size1);
  enforce(dest->size2 == src->size2);
  return gsl_matrix_memcpy(dest,src);
}

void do_gsl_matrix_safe_free (gsl_matrix *m, const char *__pretty_function, const char *__file, int __line, bool warn_only) {
  enforce(m);
  if (is_strict_mode() && is_check_mode() && is_debug_mode()) {
    bool has_NaN = has_nan(m);
    bool has_Inf = has_inf(m);
    if (has_NaN || has_Inf) {
      write(m);
      std::string msg = "Matrix (size ";
      msg += std::to_string(m->size1);
      msg += "x";
      msg += std::to_string(m->size2);
      msg += ")";
      if (warn_only) {
        if (has_Inf)
          warning_at_msg(__file,__line,(msg+" contains Infinite on free!").c_str());
        if (has_NaN)
          warning_at_msg(__file,__line,(msg+" contains NaN on free!").c_str());
      }
      else {
        if (has_Inf)
          warnfail_at_msg(is_strict_mode(),__pretty_function,__file,__line,(msg+" contains Infinite on free!").c_str());
        if (has_NaN)
          warnfail_at_msg(is_strict_mode(),__pretty_function,__file,__line,(msg+" contains NaN on free!").c_str());
      }
    }
  }
  return gsl_matrix_free(m);
}

int gsl_vector_safe_memcpy (gsl_vector *dest, const gsl_vector *src) {
  enforce(dest->size == src->size);
  return gsl_vector_memcpy(dest,src);
}

void do_gsl_vector_safe_free (gsl_vector *v, const char *__pretty_function, const char *__file, int __line) {
  enforce(v);
  if (is_strict_mode() && is_check_mode() && is_debug_mode()) {
    bool has_NaN = has_nan(v);
    bool has_Inf = has_inf(v);
    if (has_NaN || has_Inf) {
      write(v);
      std::string msg = "Vector (size ";
      msg += std::to_string(v->size);
      msg += ")";
      if (has_Inf)
        warnfail_at_msg(is_strict_mode(),__pretty_function,__file,__line,(msg+" contains Infinite on free!").c_str());
      if (has_NaN)
        warnfail_at_msg(is_strict_mode(),__pretty_function,__file,__line,(msg+" contains NaN on free!").c_str());
    }
  }
  return gsl_vector_free(v);
}

/*
  Helper function to make sure gsl allocations do their job because
  gsl_vector_alloc does not initiatize values (behaviour that changed
  in GSL2) we introduced a 'strict mode' by initializing the buffer
  with NaNs. This happens when NO-CHECKS is not set and with DEBUG
  (i.e. -debug option).
*/
gsl_vector *gsl_vector_safe_alloc(size_t n) {
  gsl_vector *v = gsl_vector_alloc(n);
  enforce_msg(v,"Not enough memory"); // just to be sure when there is no error handler set
  if (is_check_mode() && is_debug_mode()) {
    gsl_vector_set_all(v, nan(""));
  }
  return v;
}

double do_gsl_matrix_safe_get(const gsl_matrix * m, const size_t row, const size_t col,
                              const char *__pretty_function, const char *__file, int __line) {
  enforce(m);
  if (!is_legacy_mode() && (is_debug_mode() || is_check_mode() || is_strict_mode())) {
    auto rows = m->size1; // see above write function
    auto cols = m->size2;
    if (col >= cols || row >= rows) {
      std::string msg = "Matrix out of bounds (" + std::to_string(rows) + "," + std::to_string(cols) + ") ";
      msg += std::to_string(row);
      msg += "r,";
      msg += std::to_string(col);
      fail_at_msg(__file,__line,msg.c_str());
    }
  }
  return gsl_matrix_get(m,row,col);
}


char *do_strtok_safe(char *tokenize, const char *delimiters, const char *__pretty_function, const char *__file, int __line,
                     const char *infile) {
  auto token = strtok(tokenize,delimiters);
  if (tokenize != NULL)
    parse_field = 0;
  if (token == NULL) {
    std::string what = "the line ends after " + std::to_string(parse_field) +
                       " field(s); more were expected. Check the number of columns "
                       "and the separators (spaces, tabs or commas).";
    if (!parse_file.empty())
      gemma_fatal(parse_where() + ": " + what, __file, __line, __pretty_function);
    else if (infile)
      gemma_fatal(string("cannot parse input file '") + infile + "': " + what, __file,
                  __line, __pretty_function);
    else
      gemma_fatal("cannot parse an input file: " + what, __file, __line, __pretty_function);
  }
  parse_field++;
  return token;
}

// Helper function called by macro validate_K(K, check). K is validated
// unless -no-check option is used.
void do_validate_K(const gsl_matrix *K, const char *__pretty_function, const char *__file, int __line) {
  if (is_check_mode()) {
    // debug_msg("Validating K");
    auto eigenvalues = getEigenValues(K);
    const unsigned int count_small = count_abs_small_values(eigenvalues,EIGEN_MINVALUE);
    if (count_small>1) {
      std::string msg = "K has ";
      msg += std::to_string(count_small);
      msg += " eigenvalues close to zero";
      warning_at_msg(__file,__line,msg);
    }
    if (isMatrixIllConditioned(eigenvalues))
      warning_at_msg(__file,__line,"K is ill conditioned!");
    if (!isMatrixSymmetric(K))
      warnfail_at_msg(is_strict_mode(),__pretty_function,__file,__line,"K is not symmetric!" );
    const bool negative_eigen_values = has_negative_values_but_one(eigenvalues);
    if (negative_eigen_values) {
      warning_at_msg(__file,__line,"K has more than one negative eigenvalues!");
    }
    if (count_small>1 && negative_eigen_values && !isMatrixPositiveDefinite(K))
      warnfail_at_msg(is_strict_mode(),__pretty_function,__file,__line,"K is not positive definite!");
    gsl_vector_free(eigenvalues);
  }
}

#ifdef GEMMA_TESTING
#include <cstdlib>
#include <set>
#include <sstream>
// See debug.h. The environment is read once (C++11 guarantees thread-safe init).
bool test_forced_fit_failure(const std::string &rs, char fit) {
  static const std::set<std::string> snps = [] {
    std::set<std::string> s;
    const char *v = std::getenv("GEMMA_TEST_FAIL_SNPS");
    if (v) {
      std::stringstream ss(v);
      std::string item;
      while (std::getline(ss, item, ','))
        if (!item.empty())
          s.insert(item);
      gemma::err() << "**** TESTING: forced fit failure for " << s.size()
                << " SNP(s) (GEMMA_TEST_FAIL_SNPS)" << std::endl;
    }
    return s;
  }();
  static const std::string fits = [] {
    const char *v = std::getenv("GEMMA_TEST_FAIL_FITS");
    return std::string(v ? v : "R");
  }();
  return fits.find(fit) != std::string::npos && snps.count(rs) > 0;
}

// See debug.h.
void test_forced_mvlmm_failure() {
  static const std::string mode = [] {
    const char *v = std::getenv("GEMMA_TEST_MVLMM_FAIL");
    return std::string(v ? v : "");
  }();
  if (mode.empty())
    return;
  gemma::err() << "**** TESTING: forced " << mode << " failure in the mvLMM per-SNP tests"
            << std::endl;
  if (mode == "gsl")
    gsl_error("forced GSL error (GEMMA_TEST_MVLMM_FAIL)", __FILE__, __LINE__, GSL_EFAILED);
  else
    enforce_msg(false, "forced failure (GEMMA_TEST_MVLMM_FAIL)");
}

// See debug.h. Printed once per run.
void test_report_snp_threads(const char *what, int n) {
  static std::once_flag once;
  if (std::getenv("GEMMA_TEST_REPORT_THREADS"))
    std::call_once(once, [&] {
      gemma::err() << "**** TESTING: " << what << " per-SNP tests in " << n
                << " thread(s)" << std::endl;
    });
}
#endif
