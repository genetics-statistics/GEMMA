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

#ifndef __LMM_H__
#define __LMM_H__

#include "timing.h"
#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"
#include "gemma_io.h"
#include "param.h"
#include <functional>
#include <tuple>

using namespace std;

#define LMM_BATCH_SIZE 20000 // used for batch processing

class FUNC_PARAM {

public:
  bool calc_null;
  size_t ni_test;
  size_t n_cvt;
  const gsl_vector *eval;
  const gsl_matrix *Uab;
  // -ml-contrast (v10b B5.1): r, the directions removed from the ML fit (n - r replaces n
  // in the ML log-likelihood); set by CalcLambda('L'). Last member, so the existing
  // aggregate initialisers {calc_null, ni_test, n_cvt, eval, Uab} leave it 0.
  size_t ml_drop;
};

class LMM {

public:
  // IO-related parameters
  int a_mode;    // Analysis mode: 1/2/3/4 for Frequentist tests.
  size_t d_pace; // Display pace.

  string file_bfile;
  string file_geno;
  string file_out;
  string path_out;
  gemma::Results *results = nullptr; // library layer (1.1): no files when set

  string file_gene;

  // LMM related parameters
  double l_min;
  double l_max;
  size_t n_region;
  double l_mle_null;
  bool checks_file;     // -checks (v09): prefix.checks.txt
  bool precise_cov = false; // -precise-cov (v10b B5.2): see precise_cov.h
  double logl_mle_H0;

  // Summary statistics
  size_t ni_total, ni_test; // Number of individuals.
  size_t ns_total, ns_test; // Number of SNPs.
  size_t ng_total, ng_test; // Number of genes.
  size_t n_cvt;
  int n_threads;   // -threads: worker threads for the per-SNP tests (v05)
  size_t snp_block; // genotype block in SNPs (v08: -mem-limit; default LMM_BATCH_SIZE)
  // -n-each (v08): further phenotypes tested on the same UtX blocks, each with its own LMM
  // (null model, results) and Uty; TestColumns runs their TestBatch after this one's
  std::vector<std::pair<LMM *, const gsl_vector *>> co_tests;
  // columns of the genotype blocks for `tested` SNPs: min(snp_block, tested), >= 1 (v08)
  size_t BlockColumns(size_t tested) const;
  Minutes time_UtX; // Time spent on optimization iterations.
  Minutes time_opt; // Time spent on optimization iterations.

  // Indicator for individuals (phenotypes): 0 missing, 1
  // available for analysis.
  vector<int> indicator_idv;

  // Sequence indicator for SNPs: 0 ignored because of (a) maf,
  // (b) miss, (c) non-poly; 1 available for analysis.
  vector<int> indicator_snp;

  vector<SNPINFO> snpInfo; // Record SNP information.
  set<string> setGWASnps;  // Record SNP information.

  // Not included in PARAM.
  vector<SUMSTAT> sumStat; // Output SNPSummary Data.

  // Main functions.
  void CopyFromParam(PARAM &cPar);
  void CopyToParam(PARAM &cPar);
  void AnalyzeGene(const gsl_matrix *U, const gsl_vector *eval,
                   const gsl_matrix *UtW, const gsl_vector *Utx,
                   const gsl_matrix *W, const gsl_vector *x);
  void AnalyzeBimbam(const gsl_matrix *U, const gsl_vector *eval,
                     const gsl_matrix *UtW, const gsl_vector *Uty,
                     const gsl_matrix *W, const gsl_vector *y,
                     const set<string> gwasnps);
  void AnalyzePlink(const gsl_matrix *U, const gsl_vector *eval,
                    const gsl_matrix *UtW, const gsl_vector *Uty,
                    const gsl_matrix *W, const gsl_vector *y,
                    const set<string> gwasnps);
  void AnalyzePlinkGXE(const gsl_matrix *U, const gsl_vector *eval,
                       const gsl_matrix *UtW, const gsl_vector *Uty,
                       const gsl_matrix *W, const gsl_vector *y,
                       const gsl_vector *env);
  void AnalyzeBimbamGXE(const gsl_matrix *U, const gsl_vector *eval,
                        const gsl_matrix *UtW, const gsl_vector *Uty,
                        const gsl_matrix *W, const gsl_vector *y,
                        const gsl_vector *env);
  void WriteFiles();
  void CollectResults(); // library layer (1.1): WriteFiles into *results

  // Per-SNP tests (v05): one SNP, and a batch of SNPs in parallel (-threads) with the
  // results appended to sumStat in SNP order.
  SUMSTAT TestSnp(const gsl_vector *eval, const gsl_matrix *UtW,
                  const gsl_vector *Uty, const gsl_vector *Utx, gsl_matrix *Uab,
                  const std::string &rs);
  void TestBatch(const gsl_matrix *UtXlarge, size_t l,
                 const std::vector<std::string> &rs, const gsl_vector *eval,
                 const gsl_matrix *UtW, const gsl_vector *Uty);

  // Genotype columns of a block of SNPs (v06): the first l BIMBAM lines (converted in
  // parallel; a line the fast converter rejects goes through the serial v0.98.5 code,
  // which reports errors) or .bed rows, into the first l columns of X.
  void ConvertBimbamSerial(const std::string &line, gsl_matrix *X, size_t col,
                           const char *infilen);
  void ConvertBimbamLines(const std::vector<std::string> &lines, size_t l, gsl_matrix *X,
                          const char *infilen);
  void ConvertPlinkRows(const unsigned char *rows, size_t n_bit, size_t l, gsl_matrix *X);
  // U^T X for the first l columns, then the per-SNP tests (TestBatch).
  void TestColumns(const gsl_matrix *U, gsl_matrix *Xlarge, gsl_matrix *UtXlarge,
                   size_t l, const std::vector<std::string> &rs, const gsl_vector *eval,
                   const gsl_matrix *UtW, const gsl_vector *Uty);
  // Built-in LOCO (-loco all, v06): test the SNPs given by their raw BIMBAM lines or
  // .bed rows (n_bit bytes each), in that order; results appended to sumStat.
  void AnalyzeBimbamLines(const gsl_matrix *U, const gsl_vector *eval,
                          const gsl_matrix *UtW, const gsl_vector *Uty,
                          const std::vector<std::string> &lines,
                          const std::vector<std::string> &rs, const char *infilen);
  void AnalyzePlinkRows(const gsl_matrix *U, const gsl_vector *eval,
                        const gsl_matrix *UtW, const gsl_vector *Uty,
                        const std::vector<unsigned char> &rows, size_t n_bit,
                        const std::vector<std::string> &rs);
  SUMSTAT TestGxeSnp(const gsl_matrix *U, const gsl_vector *eval,
                     const gsl_vector *Uty, const gsl_vector *env, gsl_vector *x,
                     double x_mean, gsl_matrix *UtW_expand, gsl_vector *Utx,
                     gsl_matrix *Uab, const std::string &rs);
  void TestGxeBatch(const gsl_matrix *U, const gsl_vector *eval,
                    const gsl_matrix *UtW_expand, const gsl_vector *Uty,
                    const gsl_vector *env, const gsl_matrix *X,
                    const std::vector<double> &x_mean,
                    const std::vector<std::string> &rs, size_t l);

  void CalcRLWald(const double lambda, const FUNC_PARAM &params, double &beta,
                  double &se, double &p_wald);
  void CalcRLScore(const double l, const FUNC_PARAM &params, double &beta,
                   double &se, double &p_score);
};

void MatrixCalcLR(const gsl_matrix *U, const gsl_matrix *UtX,
                  const gsl_vector *Uty, const gsl_vector *K_eval,
                  const double l_min, const double l_max, const size_t n_region,
                  vector<pair<size_t, double>> &pos_loglr);
void CalcLambda(const char func_name, FUNC_PARAM &params, const double l_min,
                const double l_max, const size_t n_region, double &lambda,
                double &logf);
void CalcLambda(const char func_name, const gsl_vector *eval,
                const gsl_matrix *UtW, const gsl_vector *Uty,
                const double l_min, const double l_max, const size_t n_region,
                double &lambda, double &logl_H0);
void CalcUab(const gsl_matrix *UtW, const gsl_vector *Uty, gsl_matrix *Uab);

// -ml-contrast (v10b B5.1, opt-in): ML on contrasts. The r directions of null(K) that the
// covariates span are removed before the ML fits; this replaces n by n - r in the ML
// log-likelihood (and the score statistic). REML is unchanged. Set once before the fits.
void set_ml_contrast(bool on);
bool ml_contrast_on();
// r = the directions of col(W) that K does not see (w'Kw < 1e-8 d_max w'w; in exact
// arithmetic those in null(K)), from the first n_cvt rotated columns of Uab
size_t ml_contrast_drop(const gsl_vector *eval, const gsl_matrix *Uab, size_t n_cvt);
// the largest r of the null-model ML fits so far (-1: none), for the log
long ml_contrast_null_r();

void CalcPve(const gsl_vector *eval, const gsl_matrix *UtW,
             const gsl_vector *Uty, const double lambda, const double trace_G,
             double &pve, double &pve_se);
void CalcLmmVgVeBeta(const gsl_vector *eval, const gsl_matrix *UtW,
                     const gsl_vector *Uty, const double lambda, double &vg,
                     double &ve, gsl_vector *beta, gsl_vector *se_beta);

#endif
