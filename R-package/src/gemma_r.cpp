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

// R interface: one entry point that runs GEMMA in-process through the library layer
// (gemma_api.h) with the R data registered as in-memory files (gemma_memfs.h), and
// returns the results (gemma_results.h) as R objects. The R functions in R/*.R build
// the command-line options, so every option means what it means for the command line.

#include <Rcpp.h>

#include <cmath>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "gemma_api.h"
#include "gemma_error.h"
#include "gemma_log.h"
#include "gemma_memfs.h"
#include "gemma_results.h"
#include "version.h"

using namespace Rcpp;

namespace {

// Messages: R's console may only be used from the main thread. Text written by
// other threads (warnings from OpenMP loops) is kept and printed after the run.
struct LogState {
  std::thread::id main_thread;
  bool show_out = false, show_err = false;
  std::mutex mutex;
  std::string pending_out, pending_err;
};
LogState log_state;

void log_text(const char *text, size_t n, bool is_err) {
  if (!(is_err ? log_state.show_err : log_state.show_out))
    return;
  if (std::this_thread::get_id() == log_state.main_thread) {
    std::string s(text, n);
    if (is_err)
      REprintf("%s", s.c_str());
    else
      Rprintf("%s", s.c_str());
  } else {
    std::lock_guard<std::mutex> lock(log_state.mutex);
    (is_err ? log_state.pending_err : log_state.pending_out).append(text, n);
  }
}
void log_out(const char *text, size_t n, void *) { log_text(text, n, false); }
void log_err(const char *text, size_t n, void *) { log_text(text, n, true); }

void flush_pending() {
  std::lock_guard<std::mutex> lock(log_state.mutex);
  if (!log_state.pending_out.empty())
    Rprintf("%s", log_state.pending_out.c_str());
  if (!log_state.pending_err.empty())
    REprintf("%s", log_state.pending_err.c_str());
  log_state.pending_out.clear();
  log_state.pending_err.clear();
}

// Unregisters the in-memory files whatever happens.
struct MemScope {
  ~MemScope() { gemma::memfs_clear(); }
};

std::vector<std::string> strings(SEXP x) {
  std::vector<std::string> v;
  if (Rf_isNull(x))
    return v;
  CharacterVector cv(x);
  for (R_xlen_t i = 0; i < cv.size(); i++)
    v.push_back(as<std::string>(cv[i]));
  return v;
}

// One in-memory file from an R description (see .gemma_mem in R/run.R):
//   list(type = "bimbam", x = <n x p double matrix>, rs =, allele1 =, allele0 =)
//   list(type = "matrix", x = <double matrix>)
//   list(type = "lines", x = <character>)
std::shared_ptr<const gemma::TextSource> make_source(List d) {
  std::string type = as<std::string>(d["type"]);
  if (type == "bimbam") {
    NumericMatrix x = d["x"];
    return gemma::bimbam_source(x.nrow(), x.ncol(), x.begin(), strings(d["rs"]),
                                strings(d["allele1"]), strings(d["allele0"]));
  }
  if (type == "matrix") {
    NumericMatrix x = d["x"];
    return gemma::matrix_source(x.nrow(), x.ncol(), x.begin());
  }
  if (type == "lines")
    return gemma::lines_source(strings(d["x"]));
  stop("unknown in-memory input type '" + type + "'");
}

NumericVector num(const std::vector<double> &v) { return NumericVector(v.begin(), v.end()); }

// Columns in file order; SNP information columns the analysis does not write (e.g.
// alleles and af in BSLMM's param table) are left out.
List snp_table(gemma::SnpTable &t) {
  const size_t n = t.size();
  List out;
  CharacterVector names;
  auto add = [&](const char *name, SEXP v, size_t len) {
    if (len != n)
      return;
    out.push_back(v);
    names.push_back(name);
  };
  add("chr", wrap(t.chr), t.chr.size());
  add("rs", wrap(t.rs), t.rs.size());
  add("ps", NumericVector(t.ps.begin(), t.ps.end()), t.ps.size());
  add("n_miss", num(t.n_miss), t.n_miss.size());
  add("allele1", wrap(t.allele1), t.allele1.size());
  add("allele0", wrap(t.allele0), t.allele0.size());
  add("af", num(t.af), t.af.size());
  for (const auto &c : t.names)
    add(c.c_str(), num(t.col[c]), t.col[c].size());
  out.attr("names") = names;
  return out;
}

} // namespace

// Runs `gemma <args>` with the in-memory files `mem` (a named list); verbose: 0 = no
// messages, 1 = warnings (stderr), 2 = everything the command line prints.
// [[Rcpp::export(.gemma_run)]]
List gemma_run_cpp(CharacterVector args, List mem, int verbose) {
  std::vector<std::string> a = strings(args);
  gemma::Results res;
  gemma::RunSummary sum;
  std::string error;
  {
    MemScope scope;
    if (mem.size() > 0) { // all inputs may be files: an empty list has no names
      CharacterVector mem_names = mem.names();
      for (R_xlen_t i = 0; i < mem.size(); i++)
        gemma::memfs_register(as<std::string>(mem_names[i]), make_source(mem[i]));
    }

    log_state.main_thread = std::this_thread::get_id();
    log_state.show_out = verbose >= 2;
    log_state.show_err = verbose >= 1;
    gemma::set_log_callbacks(log_out, log_err, nullptr);
    try {
      gemma::run(a, res, sum);
    } catch (const std::exception &e) {
      error = e.what();
    }
    flush_pending();
  }
  if (!error.empty()) {
    while (!error.empty() && (error.back() == '\n' || error.back() == ' '))
      error.pop_back();
    if (error.compare(0, 7, "ERROR: ") == 0)
      error = error.substr(7);
    Rcpp::stop(error);
  }

  List matrices;
  for (auto &m : res.matrices) {
    NumericMatrix x(m.second.nrow, m.second.ncol);
    std::copy(m.second.x.begin(), m.second.x.end(), x.begin());
    matrices[m.first] = x;
  }
  List vectors;
  for (auto &v : res.vectors)
    vectors[v.first] = num(v.second);

  NumericMatrix hyp(res.hyp.size(), res.hyp_names.size());
  for (size_t i = 0; i < res.hyp.size(); i++)
    for (size_t j = 0; j < res.hyp_names.size() && j < res.hyp[i].size(); j++)
      hyp(i, j) = res.hyp[i][j];
  if (!res.hyp_names.empty())
    colnames(hyp) = wrap(res.hyp_names);

  List values;
  for (auto &v : sum.value)
    values[v.first] = v.second;
  List vecs;
  for (auto &v : sum.vec)
    vecs[v.first] = num(v.second);

  return List::create(
      _["matrices"] = matrices, _["vectors"] = vectors, _["assoc"] = snp_table(res.assoc),
      _["loco"] = res.loco_table, _["hyp"] = hyp, _["param"] = snp_table(res.param),
      _["bv"] = num(res.bv), _["prdt"] = num(res.prdt), _["values"] = values,
      _["vecs"] = vecs, _["warnings"] = wrap(sum.warnings));
}

// GEMMA version string (e.g. "1.1.0-dev").
// [[Rcpp::export(.gemma_version)]]
std::string gemma_version_cpp() { return GEMMA_VERSION; }
