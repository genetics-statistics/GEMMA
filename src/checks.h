/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2017, Xiang Zhou
    Copyright © 2017, Peter Carbonetto
    Copyright © 2017-2026, Pjotr Prins

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program. If not, see <http://www.gnu.org/licenses/>.
*/

// Output checks ("contracts", v09): every result is classified as ok, flagged or failed
// after it is computed. The checks only read results; they never change them, and the
// *.assoc.txt files are the same with and without them.
//
//   relatedness matrix  every entry finite, else failed
//   eigenvalues of K    finite, else failed; below -EIG_NEG_RTOL x the largest: flagged
//   lambda (null, SNP)  finite and in [l_min, l_max] (relative tolerance LAMBDA_RTOL),
//                       else failed; at l_min or l_max: flagged
//   se                  finite and >= 0, else failed (nan included, see below)
//   p-values            in [0, 1] or nan, else failed; exactly 0: flagged (underflow)
//   consistency         beta, se or a p-value nan (or beta infinite): failed
//   mvLMM               Vg, Ve (null) finite and positive semi-definite, else flagged;
//                       per SNP the same rules with Vbeta_ii in place of se^2
//   conditioning        the projections of the LMM (Pab) lose more than half of the 16
//                       digits: covariates nearly collinear (condition number of W'W with
//                       unit-length columns above COND_MAX) or the phenotype nearly in their
//                       span (y'y / y'P_W y above COND_MAX, e.g. a large mean and a small
//                       spread): every result of the fit (null lambda, SNPs) flagged.
//                       Above COND_INFO (still ok) one informative line (stderr and log)
//                       names the most collinear covariate columns (#175)
//
// The end of the run prints a summary on stderr and in the log, e.g.
//   ## checks: 99,912 SNPs; ok 99,800; flagged 110 (lambda at l_max: 108, p = 0: 2); failed 2
// -checks also writes prefix.checks.txt (chr, rs, ps, status, reasons) next to each
// *.assoc.txt.

#ifndef __CHECKS_H__
#define __CHECKS_H__

#include <iostream>
#include <string>
#include <vector>

#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"

class SUMSTAT;
class MPHSUMSTAT;

enum CheckStatus { CHECK_OK = 0, CHECK_FLAGGED = 1, CHECK_FAILED = 2 };

const double EIG_NEG_RTOL = 1e-6; // eigenvalue below -1e-6 x largest: flagged
const double LAMBDA_RTOL = 1e-5;  // the lambda optimiser's relative tolerance
const double COND_MAX = 1e8;      // digits lost in the projections: 8 of 16
const double COND_INFO = 1e6;     // above: an informative line names the columns (#175)

const char *check_status_name(CheckStatus s);

// Per-SNP rules. `reasons` gets the short reasons ("lambda at l_min", "lambda at l_max",
// "p = 0", ...), one per rule that is not met; the status is the worst of them.
CheckStatus check_lmm_snp(const SUMSTAT &st, int a_mode, double l_min, double l_max,
                          std::vector<std::string> &reasons);
CheckStatus check_mvlmm_snp(const MPHSUMSTAT &st, int a_mode, size_t n_ph,
                            std::vector<std::string> &reasons);

// Run-level rules (recorded for the summary under the category `what`; return the
// status).
CheckStatus check_kinship(const gsl_matrix *K, const std::string &what);
CheckStatus check_eigenvalues(const gsl_vector *eval, const std::string &what);
CheckStatus check_lambda_null(double lambda, double l_min, double l_max,
                              const std::string &what);
CheckStatus check_psd(const std::vector<double> &upper, size_t d, const std::string &what);
// The null-model lambdas that the requested tests use (REML: Wald, -lmm 1/4/5; ML: LRT and
// score, -lmm 2/3/4/9), as categories "null model lambda (REML)" / "(ML)".
void check_lmm_null(int a_mode, double l_remle, double l_mle, double l_min, double l_max);
// Numerical conditioning of the fit that follows: W (individuals x covariates, with the
// intercept) and the phenotype columns of Y (all columns: mvLMM). Category "numerical
// conditioning"; until the next call (or checks_reset), every SNP result and null-model
// lambda gets its reasons ("covariates nearly collinear", "phenotype residual tiny") and
// is at least flagged.
CheckStatus check_conditioning(const gsl_matrix *W, const gsl_matrix *Y);
CheckStatus check_conditioning(const gsl_matrix *W, const gsl_vector *y);
// The current conditioning reasons, to restore them before writing the results of an
// earlier fit (-n-each fits every phenotype first and writes the files at the end).
std::vector<std::string> checks_conditioning();
void checks_set_conditioning(const std::vector<std::string> &reasons);

// Accumulate the per-SNP results of one result file; -checks writes them to `path`
// (rows: chr, rs, ps, status, reasons).
class CheckFile {
public:
  CheckFile(const std::string &path, bool write);
  ~CheckFile();
  void add(const std::string &chr, const std::string &rs, long ps, CheckStatus s,
           const std::vector<std::string> &reasons);

private:
  std::ostream *out;
};

void checks_reset(); // for unit tests
// Label for the run-level checks that follow, e.g. "chromosome 3" (-loco all) or
// "phenotype 7" (-n-each); "" for none.
void checks_set_context(const std::string &context);
// Summary lines ("## checks: ..."); none if nothing was checked.
void write_checks_summary(std::ostream &out);
std::string checks_snp_summary(); // the SNP line without "## " (unit tests)
// The note on ML lambda at l_max without "## "; "" if none (unit tests)
std::string checks_ml_bound_note();

#endif
