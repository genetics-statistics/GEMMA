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

#include "gemma_api.h"

#include <mutex>
#include <sstream>

#include "gsl/gsl_errno.h"
#include "gsl/gsl_rng.h"

#include "checks.h"
#include "debug.h"
#include "gemma.h"
#include "gemma_error.h"
#include "gemma_io.h"
#include "gemma_log.h"
#include <cmath>
using std::isnan; // mathfunc.h uses isnan unqualified
#include "mathfunc.h"
#include "param.h"

namespace gemma {

bool library_mode_supported(int a) {
  return a == M_KIN || a == M_KIN2 || a == M_LMM1 || a == M_LMM2 || a == M_LMM3 ||
         a == M_LMM4 || a == 11 || a == 12 || a == 13 || a == 41 || a == 42 ||
         a == 61 || a == 62 || a == 63;
}

namespace {

std::mutex run_mutex; // one run at a time: GEMMA keeps per-run state in globals

// Restores the process-wide settings a run changes.
struct RunScope {
  gsl_error_handler_t *prev_handler;
  bool prev_print;
  RunScope() {
    prev_handler = gsl_set_error_handler(&gemma_gsl_error_handler);
    prev_print = print_errors();
    set_print_errors(false); // the caller reports what()
    reset_error_state();
    debug_reset_run_state();
    checks_reset();
    safe_sqrt_reset();
    param_reset_run_state();
    snp_filter_counts() = SnpFilterCounts();
    // as at the start of a command line run: the seed comes from -seed (or
    // GSL_RNG_SEED / the clock, as on the command line)
    gsl_rng_default_seed = 0;
  }
  ~RunScope() {
    gsl_set_error_handler(prev_handler);
    set_print_errors(prev_print);
  }
};

void fail(const std::string &what) { throw Error("ERROR: " + what + "\n", 1); }

void summarise(const PARAM &p, RunSummary &s) {
  auto v = [&](const char *k, double x) { s.value[k] = x; };
  v("ni_total", (double)p.ni_total);
  v("ni_test", (double)p.ni_test);
  v("ns_total", (double)p.ns_total);
  v("ns_test", (double)p.ns_test);
  v("n_cvt", (double)p.n_cvt);
  v("n_ph", (double)p.n_ph);
  v("l_remle_null", p.l_remle_null);
  v("l_mle_null", p.l_mle_null);
  v("logl_remle_H0", p.logl_remle_H0);
  v("logl_mle_H0", p.logl_mle_H0);
  v("vg_remle_null", p.vg_remle_null);
  v("ve_remle_null", p.ve_remle_null);
  v("vg_mle_null", p.vg_mle_null);
  v("ve_mle_null", p.ve_mle_null);
  v("pve_null", p.pve_null);
  v("pve_se_null", p.pve_se_null);
  v("pheno_mean", p.pheno_mean);
  v("n_accept", (double)p.n_accept);
  v("trace_G", p.trace_G);
  v("random_seed", (double)p.randseed);
  v("n_negative_sqrt", (double)safe_sqrt_negative_count()); // #309, as in the log
  s.vec["beta_remle_null"] = p.beta_remle_null;
  s.vec["se_beta_remle_null"] = p.se_beta_remle_null;
  s.vec["beta_mle_null"] = p.beta_mle_null;
  s.vec["se_beta_mle_null"] = p.se_beta_mle_null;
  s.vec["v_pve"] = p.v_pve;
  s.vec["v_se_pve"] = p.v_se_pve;
  s.vec["v_sigma2"] = p.v_sigma2;
  s.vec["v_se_sigma2"] = p.v_se_sigma2;
  s.vec["v_traceG"] = p.v_traceG;
}

} // namespace

void run(const std::vector<std::string> &args, Results &res, RunSummary &summary) {
  std::lock_guard<std::mutex> lock(run_mutex);
  res.clear();
  summary = RunSummary();
  RunScope scope;

  std::vector<std::string> a = {"gemma"};
  a.insert(a.end(), args.begin(), args.end());
  std::vector<char *> argv;
  for (auto &x : a)
    argv.push_back(const_cast<char *>(x.c_str()));
  argv.push_back(nullptr); // argv[argc] == NULL, as for main(): Assign looks ahead

  GEMMA g;
  PARAM p;
  g.Assign((int)argv.size() - 1, argv.data(), p);
  if (p.error)
    fail("the options were not accepted (see the messages above)");
  if (!library_mode_supported(p.a_mode)) {
    std::ostringstream m;
    m << "analysis mode " << p.a_mode << " is not available in the library";
    fail(m.str());
  }
  p.results = &res;
  p.CheckParam();
  if (p.error)
    fail("the options or input files were not accepted (see the messages above)");
  apply_blas_threads(p);
  g.BatchRun(p);
  if (p.error)
    fail("the analysis stopped (see the messages above)");
  summarise(p, summary);
  summary.warnings = warning_messages();
}

} // namespace gemma
