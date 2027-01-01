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

// The library entry point (1.1): run GEMMA in-process, as the command line would run
// `gemma <args>`, with inputs in memory (gemma_memfs.h), results as data
// (gemma_results.h), messages through the logging sink (gemma_log.h) and errors as
// gemma::Error (gemma_error.h). The R package calls it; a Python module would too.
//
// - args are command-line options without the program name, e.g.
//   {"-g", "mem:geno", "-p", "mem:pheno", "-k", "mem:K", "-lmm", "4", "-threads", "2"};
//   they are parsed and checked by the command line's own code (GEMMA::Assign,
//   PARAM::CheckParam), so every option means what it means on the command line.
// - The random seed is -seed (BSLMM); the per-SNP threads are -threads.
// - Every run starts from the same process state as a fresh command line run
//   (modes, warnings, counters, the GSL default seed); runs are serialised.
// - Analyses: relatedness matrix (-gk), univariate LMM (-lmm 1-4, also -loco all),
//   BSLMM (-bslmm 1-3), prediction (-predict) and variance components (-vc). Other
//   modes write files the library does not capture and are refused.

#ifndef __GEMMA_API_H__
#define __GEMMA_API_H__

#include <map>
#include <string>
#include <vector>

#include "gemma_results.h"

namespace gemma {

// Values GEMMA writes to <prefix>.log.txt, by the names used there where possible:
// ni_total, ni_test, ns_total, ns_test, n_cvt, n_ph, l_remle_null, l_mle_null,
// logl_remle_H0, logl_mle_H0, vg_remle_null, ve_remle_null, vg_mle_null, ve_mle_null,
// pve_null, pve_se_null, pheno_mean, n_accept, trace_G, random_seed;
// vectors: beta_remle_null, se_beta_remle_null, beta_mle_null, se_beta_mle_null, v_pve,
// v_se_pve, v_sigma2, v_se_sigma2, v_traceG; and the distinct warnings of the run.
struct RunSummary {
  std::map<std::string, double> value;
  std::map<std::string, std::vector<double>> vec;
  std::vector<std::string> warnings;
};

// Runs GEMMA; throws gemma::Error on any error (what(): the message the command line
// prints). res and summary are cleared first.
void run(const std::vector<std::string> &args, Results &res, RunSummary &summary);

// Analyses (GEMMA's a_mode values) that run() accepts.
bool library_mode_supported(int a_mode);

} // namespace gemma

#endif
