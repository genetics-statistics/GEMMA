/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2017, Xiang Zhou
    Copyright © 2017, Peter Carbonetto
    Copyright © 2017-2022 Pjotr Prins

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

#include <fstream>
#include <iostream>
#include <sstream>

#include <assert.h>
#include <atomic>
#include <bitset>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <regex>
#include <stdio.h>
#include <stdlib.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "gsl/gsl_blas.h"
#include "gsl/gsl_cdf.h"
#include "gsl/gsl_eigen.h"
#include "gsl/gsl_integration.h"
#include "gsl/gsl_linalg.h"
#include "gsl/gsl_matrix.h"
#include "gsl/gsl_min.h"
#include "gsl/gsl_roots.h"
#include "gsl/gsl_vector.h"

#include "gzstream.h"
#include "gemma.h"
#include "gemma_io.h"
#include "geno_reader.h"
#include "fastblas.h"
#include "lapack.h"
#include "checks.h"
#include "lmm.h"
#include "mathfunc.h"
#include "gemma_error.h"
#include "gemma_log.h"

#define P_YY_MIN 0.00000001
// The floor of y'Py in LogL_f/LogRL_f (round-off control) is min(P_YY_MIN,
// P_YY_MIN_REL x y'H^-1 y) (v09): the old absolute floor whenever y'H^-1 y >= 1e-3, a
// relative one for phenotypes of tiny scale, whose y'Py the absolute floor replaced
// (flat likelihood, lambda at l_min; oracle case pheno_tiny).
#define P_YY_MIN_REL 0.00001
static inline double p_yy_floor(const gsl_matrix *Pab, size_t index_yy) {
  const double yHy = gsl_matrix_get(Pab, 0, index_yy); // y'H^-1 y (no covariates out)
  return yHy > 0.0 ? std::min(P_YY_MIN, P_YY_MIN_REL * yHy) : P_YY_MIN;
}

using namespace std;

void LMM::CopyFromParam(PARAM &cPar) {
  a_mode = cPar.a_mode;
  checks_file = cPar.checks_file;
  precise_cov = cPar.precise_cov;
  d_pace = cPar.d_pace;

  file_bfile = cPar.file_bfile;
  file_geno = cPar.file_geno;
  file_out = cPar.file_out;
  path_out = cPar.path_out;
  results = cPar.results;
  file_gene = cPar.file_gene;

  l_min = cPar.l_min;
  l_max = cPar.l_max;
  n_region = cPar.n_region;
  l_mle_null = cPar.l_mle_null;
  logl_mle_H0 = cPar.logl_mle_H0;

  time_UtX = 0.0;
  time_opt = 0.0;

  ni_total = cPar.ni_total;
  ns_total = cPar.ns_total;
  ni_test = cPar.ni_test;
  ns_test = cPar.ns_test;
  n_cvt = cPar.n_cvt;

  ng_total = cPar.ng_total;
  ng_test = 0;

  indicator_idv = cPar.indicator_idv;
  indicator_snp = cPar.indicator_snp;
  snpInfo = cPar.snpInfo;
  setGWASnps = cPar.setGWASnps;
  n_threads = cPar.n_threads;
  snp_block = cPar.snp_block > 0 ? cPar.snp_block : LMM_BATCH_SIZE;

  return;
}

size_t LMM::BlockColumns(size_t tested) const {
  return std::max<size_t>(1, std::min(snp_block, tested));
}

// SNPs with indicator_snp != 0 (an upper bound of the tested SNPs; -loco <chr> tests fewer)
static size_t count_tested(const vector<int> &indicator_snp) {
  size_t c = 0;
  for (int v : indicator_snp)
    c += v != 0;
  return c;
}

void LMM::CopyToParam(PARAM &cPar) {
  cPar.time_UtX = time_UtX;
  cPar.time_opt = time_opt;

  cPar.ng_test = ng_test;

  return;
}

// Library layer (1.1): the rows and columns of <prefix>.assoc.txt as data, at full
// precision (results->assoc); the same SNPs and column names as WriteFiles.
void LMM::CollectResults() {
  gemma::SnpTable &t = results->assoc;
  t = gemma::SnpTable();
  std::vector<std::string> names;
  if (a_mode != M_LMM2) {
    names.push_back("beta");
    names.push_back("se");
  }
  if (a_mode != M_LMM3 && a_mode != M_LMM9)
    names.push_back("logl_H1");
  switch (a_mode) {
  case M_LMM1:
    names.push_back("l_remle");
    names.push_back("p_wald");
    break;
  case M_LMM2:
  case M_LMM9:
    names.push_back("l_mle");
    names.push_back("p_lrt");
    break;
  case M_LMM3:
    names.push_back("p_score");
    break;
  case M_LMM4:
    for (const char *c : {"l_remle", "l_mle", "p_wald", "p_lrt", "p_score"})
      names.push_back(c);
    break;
  }
  for (auto &n : names)
    t.column(n);
  auto add = [&](const SUMSTAT &st) {
    for (auto &n : names) {
      double v = n == "beta" ? st.beta : n == "se" ? st.se : n == "logl_H1" ? st.logl_H1
               : n == "l_remle" ? st.lambda_remle : n == "l_mle" ? st.lambda_mle
               : n == "p_wald" ? st.p_wald : n == "p_lrt" ? st.p_lrt : st.p_score;
      t.col[n].push_back(v);
    }
  };
  if (!file_gene.empty()) {
    for (size_t k = 0; k < sumStat.size(); ++k) {
      t.rs.push_back(snpInfo[k].rs_number);
      add(sumStat[k]);
    }
    return;
  }
  const bool process_gwasnps = setGWASnps.size();
  size_t k = 0;
  for (size_t i = 0; i < snpInfo.size(); ++i) {
    if (indicator_snp[i] == 0)
      continue;
    if (process_gwasnps && setGWASnps.count(snpInfo[i].rs_number) == 0)
      continue;
    const SNPINFO &s = snpInfo[i];
    t.chr.push_back(s.chr);
    t.rs.push_back(s.rs_number);
    t.ps.push_back(s.base_position);
    t.n_miss.push_back((double)s.n_miss);
    t.allele1.push_back(s.a_minor);
    t.allele0.push_back(s.a_major);
    t.af.push_back(s.maf);
    add(sumStat[k++]);
  }
}

void LMM::WriteFiles() {
  string file_str;
  debug_msg("LMM::WriteFiles");
  if (results) { // library layer (1.1): data instead of a file
    CollectResults();
    return;
  }

  file_str = path_out + "/" + file_out;
  file_str += ".assoc.txt";

  ofstream outfile(file_str.c_str(), ofstream::out);
  if (!outfile) {
    gemma::out() << "error writing file: " << file_str.c_str() << endl;
    return;
  }

  auto common_header = [&] () {
    if (a_mode != M_LMM2) {
      outfile << "beta" << "\t";
      outfile << "se" << "\t";
    }

    if (a_mode != M_LMM3 && a_mode != M_LMM9)
      outfile << "logl_H1" << "\t";

    switch(a_mode) {
    case M_LMM1:
      outfile << "l_remle" << "\t"
              << "p_wald" << endl;
      break;
    case M_LMM2:
    case M_LMM9:
      outfile << "l_mle" << "\t"
              << "p_lrt" << endl;
      break;
    case M_LMM3:
      outfile << "p_score" << endl;
      break;
    case M_LMM4:
      outfile << "l_remle" << "\t"
              << "l_mle" << "\t"
              << "p_wald" << "\t"
              << "p_lrt" << "\t"
              << "p_score" << endl;
      break;
    }
  };

  auto sumstats = [&] (SUMSTAT st) {
    outfile << scientific << setprecision(6);

    if (a_mode != M_LMM2) {
      outfile << st.beta << "\t";
      outfile << st.se << "\t";
    }

    if (a_mode != M_LMM3 && a_mode != M_LMM9)
      outfile << st.logl_H1 << "\t";

    switch(a_mode) {
    case M_LMM1:
      outfile << st.lambda_remle << "\t"
              << st.p_wald << endl;
      break;
    case M_LMM2:
    case M_LMM9:
      outfile << st.lambda_mle << "\t"
              << st.p_lrt << endl;
      break;
    case M_LMM3:
      outfile << st.p_score << endl;
      break;
    case M_LMM4:
      outfile << st.lambda_remle << "\t"
              << st.lambda_mle << "\t"
              << st.p_wald << "\t"
              << st.p_lrt << "\t"
              << st.p_score << endl;
      break;
    }
  };



  if (!file_gene.empty()) {
    outfile << "geneID" << "\t";

    common_header();

    for (vector<SUMSTAT>::size_type t = 0; t < sumStat.size(); ++t) {
      outfile << snpInfo[t].rs_number << "\t";
      sumstats(sumStat[t]);
    }
  } else {
    bool process_gwasnps = setGWASnps.size();

    outfile << "chr" << "\t"
            << "rs" << "\t"
            << "ps" << "\t"
            << "n_miss" << "\t"
            << "allele1" << "\t"
            << "allele0" << "\t"
            << "af" << "\t";

    common_header();

    // output checks (v09): read the results only; -checks writes prefix.checks.txt
    CheckFile checks(path_out + "/" + file_out + ".checks.txt", checks_file);
    vector<string> reasons;
    size_t t = 0;
    for (size_t i = 0; i < snpInfo.size(); ++i) {
      if (indicator_snp[i] == 0)
        continue;
      auto snp = snpInfo[i].rs_number;
      if (process_gwasnps && setGWASnps.count(snp) == 0)
        continue;
      reasons.clear();
      CheckStatus cs = check_lmm_snp(sumStat[t], a_mode, l_min, l_max, reasons);
      checks.add(snpInfo[i].chr, snpInfo[i].rs_number, snpInfo[i].base_position, cs, reasons);
      // cout << t << endl;
      outfile << snpInfo[i].chr << "\t" << snpInfo[i].rs_number << "\t"
              << snpInfo[i].base_position << "\t" << snpInfo[i].n_miss << "\t"
              << snpInfo[i].a_minor << "\t" << snpInfo[i].a_major << "\t"
              << fixed << setprecision(3) << snpInfo[i].maf << "\t";

      sumstats(sumStat[t]);
      t++;
    }
  }

  outfile.close();
  outfile.clear();
  return;
}

/*
   As explained in
   https://github.com/genetics-statistics/GEMMA/issues/94 CalcPab
   returns the Pab matrix. As described For pab, it stores all
   variables in the form of v_a P_p v_b. (Similarly, ppab stores all
   v_a P_p P_p v_b, while pppab stores all v_a P_p P_p P_p v_b. These
   quantities are defined according to the page 6 of this
   supplementary information of Zhou & Stephens (2012),
   https://doi.org/10.1038/ng.2310; see also https://xiangzhou.github.io/).

   In the code, p, a, b are indexes: when p=n_cvt+1, P_p is P_x as in
   that supplementary information; when a=n_cvt+1, v_a=x; and when
   a=n_cvt+2, v_a=y.

   The random effect is always included: Hi_eval holds the eigenvalues of
   H^{-1} = (lambda K + I)^{-1} in the rotated space (1 / (lambda d_i + 1)), so
   row 0 is v_a' H^{-1} v_b and P_p = P_{p-1} - P_{p-1} w_p w_p' P_{p-1} /
   (w_p' P_{p-1} w_p) projects out one fixed effect per row. The same function
   serves the null model (rows up to p = n_cvt, covariates only) and each
   SNP's alternative model (row n_cvt+1 also projects out x), at the lambda
   being evaluated. The old comment here said "null model (without the
   random effects term)", which was not what the code does (#340). The
   e_mode = 1 variant, which started row 0 from v_a' (I - H^{-1}) v_b (vector
   ab from Calcab), was never used and has been removed (#94).

   These quantities were computed based on the initial GEMMA paper,
   and the goal is to finally compute y P_x y, y P_x P_xy,
   y P_x P_x P_x y and the few trace forms (section 3.1.4 on page 5 of
   the supplementary information). Sometimes I was wondering if we
   should compute all these final quantities directly, instead of
   through these complicated recursions. Direct computation may only
   make computation a little slower, but will make the code much
   easier to follow and easier to modify

   a typical call sends n_cvt, a vector Hi_eval and a matrix Uab.

  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);

(gdb) p Uab->size1
$1 = 247
(gdb) p n_cvt
$2 = 1
(gdb) p Uab->size2
$4 = 6
(gdb) p Hi_eval->size
$5 = 247
(gdb) p Pab->size1
$7 = 3
(gdb) p Pab->size2
$8 = 6

  Hi_eval [0..ind] x Uab [ind, n_index]

Iterating through a dataset Hi_eval differs and Uab (last row)
 */

void CalcPab(const size_t n_cvt, const gsl_vector *Hi_eval, const gsl_matrix *Uab,
             gsl_matrix *Pab) {

#if !defined NDEBUG
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2; // result size
  auto ni_test = Uab->size1; // inds
  assert(Uab->size1 == Hi_eval->size);
  assert(Uab->size2 == n_index);

  assert(Pab->size1 == n_cvt+2);
  assert(Pab->size2 == n_index);
  assert(Hi_eval->size == ni_test);
#endif // DEBUG

  // compute Hi_eval (inds) * Uab (inds x n_index) and return in Pab (cvt x n_index).

  double p_ab = 0.0;

  write("CalcPab");
  write(Hi_eval,"Hi_eval");
  write(Uab,"Uab");
  if (is_check_mode())
    assert(!has_nan(Hi_eval));
  assert(!has_nan(Uab));

  for (size_t p = 0; p <= n_cvt + 1; ++p) {        // p walks rows phenotypes + covariates
    for (size_t a = p + 1; a <= n_cvt + 2; ++a) {  // a walks cols in p+1..rest
      for (size_t b = a; b <= n_cvt + 2; ++b) {    // b in a..rest
        size_t index_ab = GetabIndex(a, b, n_cvt); // index in top half matrix, see above
        if (p == 0) { // fills row 0 for each a,b using dot product of Hi_eval . Uab(a)
          // cout << "p is 0 " << index_ab; // walk row 0
          gsl_vector_const_view Uab_col = gsl_matrix_const_column(Uab, index_ab); // get the column
          gsl_blas_ddot(Hi_eval, &Uab_col.vector, &p_ab); // dot product with H_eval
          // cout << p << "r, index_ab " << index_ab << ":" << p_ab << endl;
          gsl_matrix_set(Pab, 0, index_ab, p_ab);
          write(Pab,"Pab int");
        } else {
          // walk the rest of the upper triangle of the matrix (row 1..n). Cols jump with 2 at a time
          // cout << "a" << a << "b" << b << "p" << p << "n_cvt" << n_cvt << endl;
          write(Pab,"Pab int");
          size_t index_aw = GetabIndex(a, p, n_cvt);
          size_t index_bw = GetabIndex(b, p, n_cvt);
          size_t index_ww = GetabIndex(p, p, n_cvt);

          // auto rows = Pab->size1; // n_cvt+2
          double ps_ab = gsl_matrix_safe_get(Pab, p - 1, index_ab);
          double ps_aw = gsl_matrix_safe_get(Pab, p - 1, index_aw);
          double ps_bw = gsl_matrix_safe_get(Pab, p - 1, index_bw);
          double ps_ww = gsl_matrix_safe_get(Pab, p - 1, index_ww);

          // cout << "unsafe " << p-1 << "," << index_ww << ":" << gsl_matrix_get(Pab,p-1,index_ww) << endl;
          // if (is_check_mode() || is_debug_mode()) assert(ps_ww != 0.0);
          if (ps_ww != 0)
            p_ab = ps_ab - ps_aw * ps_bw / ps_ww;
          else
            p_ab = ps_ab;

          // cout << "set " << p << "r, index_ab " << index_ab << "c: " << p_ab << endl;
          gsl_matrix_set(Pab, p, index_ab, p_ab);
        }
      }
    }
  }
  write(Pab,"Pab");
  // if (is_strict_mode() && (has_nan(Uab) || has_nan(Pab) || has_nan(Hi_eval)))
  //   exit(2);
  return;
}

void CalcPPab(const size_t n_cvt,
              const gsl_vector *HiHi_eval, const gsl_matrix *Uab,
              const gsl_matrix *Pab, gsl_matrix *PPab) {
  size_t index_ab, index_aw, index_bw, index_ww;
  double p2_ab;
  double ps2_ab, ps_aw, ps_bw, ps_ww, ps2_aw, ps2_bw, ps2_ww;

  write("CalcPPab");
  write(HiHi_eval,"Hi_eval");
  write(Uab,"Uab");

  for (size_t p = 0; p <= n_cvt + 1; ++p) {
    for (size_t a = p + 1; a <= n_cvt + 2; ++a) {
      for (size_t b = a; b <= n_cvt + 2; ++b) {
        index_ab = GetabIndex(a, b, n_cvt);
        if (p == 0) {
          gsl_vector_const_view Uab_col =
              gsl_matrix_const_column(Uab, index_ab);
          gsl_blas_ddot(HiHi_eval, &Uab_col.vector, &p2_ab);
          gsl_matrix_set(PPab, 0, index_ab, p2_ab);
        } else {
          index_aw = GetabIndex(a, p, n_cvt);
          index_bw = GetabIndex(b, p, n_cvt);
          index_ww = GetabIndex(p, p, n_cvt);

          ps2_ab = gsl_matrix_safe_get(PPab, p - 1, index_ab);
          ps_aw = gsl_matrix_safe_get(Pab, p - 1, index_aw);
          ps_bw = gsl_matrix_safe_get(Pab, p - 1, index_bw);
          ps_ww = gsl_matrix_safe_get(Pab, p - 1, index_ww);
          ps2_aw = gsl_matrix_safe_get(PPab, p - 1, index_aw);
          ps2_bw = gsl_matrix_safe_get(PPab, p - 1, index_bw);
          ps2_ww = gsl_matrix_safe_get(PPab, p - 1, index_ww);

          // if (is_check_mode() || is_debug_mode()) assert(ps_ww != 0.0);
          if (ps_ww != 0) {
            p2_ab = ps2_ab + ps_aw * ps_bw * ps2_ww / (ps_ww * ps_ww);
            p2_ab -= (ps_aw * ps2_bw + ps_bw * ps2_aw) / ps_ww;
          }
          else {
            p2_ab = ps2_ab;
          }
          gsl_matrix_set(PPab, p, index_ab, p2_ab);

        }
      }
    }
  }
  write(PPab,"PPab");
  // if (is_strict_mode() && (has_nan(Uab) || has_nan(PPab) || has_nan(HiHi_eval)))
  //   exit(2);
  return;
}

void CalcPPPab(const size_t n_cvt,
               const gsl_vector *HiHiHi_eval, const gsl_matrix *Uab,
               const gsl_matrix *Pab,
               const gsl_matrix *PPab, gsl_matrix *PPPab) {
  size_t index_ab, index_aw, index_bw, index_ww;
  double p3_ab;
  double ps3_ab, ps_aw, ps_bw, ps_ww, ps2_aw, ps2_bw, ps2_ww, ps3_aw, ps3_bw,
      ps3_ww;
  write("CalcPPPab");
  write(HiHiHi_eval,"HiHiHi_eval");
  write(Uab,"Uab");

  for (size_t p = 0; p <= n_cvt + 1; ++p) {
    for (size_t a = p + 1; a <= n_cvt + 2; ++a) {
      for (size_t b = a; b <= n_cvt + 2; ++b) {
        index_ab = GetabIndex(a, b, n_cvt);
        if (p == 0) {
          gsl_vector_const_view Uab_col =
              gsl_matrix_const_column(Uab, index_ab);
          gsl_blas_ddot(HiHiHi_eval, &Uab_col.vector, &p3_ab);
          gsl_matrix_set(PPPab, 0, index_ab, p3_ab);
        } else {
          index_aw = GetabIndex(a, p, n_cvt);
          index_bw = GetabIndex(b, p, n_cvt);
          index_ww = GetabIndex(p, p, n_cvt);

          ps3_ab = gsl_matrix_safe_get(PPPab, p - 1, index_ab);
          ps_aw = gsl_matrix_safe_get(Pab, p - 1, index_aw);
          ps_bw = gsl_matrix_safe_get(Pab, p - 1, index_bw);
          ps_ww = gsl_matrix_safe_get(Pab, p - 1, index_ww);
          ps2_aw = gsl_matrix_safe_get(PPab, p - 1, index_aw);
          ps2_bw = gsl_matrix_safe_get(PPab, p - 1, index_bw);
          ps2_ww = gsl_matrix_safe_get(PPab, p - 1, index_ww);
          ps3_aw = gsl_matrix_safe_get(PPPab, p - 1, index_aw);
          ps3_bw = gsl_matrix_safe_get(PPPab, p - 1, index_bw);
          ps3_ww = gsl_matrix_safe_get(PPPab, p - 1, index_ww);

          // if (is_check_mode() || is_debug_mode()) assert(ps_ww != 0.0);
          if (ps_ww != 0) {
            p3_ab = ps3_ab -
              ps_aw * ps_bw * ps2_ww * ps2_ww / (ps_ww * ps_ww * ps_ww);
            p3_ab -= (ps_aw * ps3_bw + ps_bw * ps3_aw + ps2_aw * ps2_bw) / ps_ww;
            p3_ab += (ps_aw * ps2_bw * ps2_ww + ps_bw * ps2_aw * ps2_ww +
                      ps_aw * ps_bw * ps3_ww) /
              (ps_ww * ps_ww);
          }
          else {
            p3_ab = ps3_ab;
          }
          gsl_matrix_set(PPPab, p, index_ab, p3_ab);
        }
      }
    }
  }
  write(PPPab,"PPPab");
  // if (is_strict_mode() && (has_nan(Uab) || has_nan(PPPab) || has_nan(HiHiHi_eval)))
  //  exit(2);
  return;
}

// Per-thread workspace of the likelihood functions below (v07): the vectors and Pab
// matrices that v0.98.5 allocated on every call. ones: a vector of 1s (traces, Iab).
struct LikWork {
  size_t n = 0, n_cvt = 0;
  gsl_vector *v_temp = nullptr, *Hi_eval = nullptr, *HiHi_eval = nullptr,
             *HiHiHi_eval = nullptr, *ones = nullptr;
  gsl_matrix *Pab = nullptr, *PPab = nullptr, *PPPab = nullptr, *Iab = nullptr;
  void release() {
    for (gsl_vector *v : {v_temp, Hi_eval, HiHi_eval, HiHiHi_eval, ones})
      if (v)
        gsl_vector_free(v);
    for (gsl_matrix *m : {Pab, PPab, PPPab, Iab})
      if (m)
        gsl_matrix_free(m);
  }
  ~LikWork() { release(); }
};

static LikWork &lik_work(size_t n, size_t n_cvt) {
  thread_local LikWork w;
  if (w.n != n || w.n_cvt != n_cvt || w.Pab == nullptr) {
    w.release();
    const size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;
    w.n = n;
    w.n_cvt = n_cvt;
    w.v_temp = gsl_vector_safe_alloc(n);
    w.Hi_eval = gsl_vector_safe_alloc(n);
    w.HiHi_eval = gsl_vector_safe_alloc(n);
    w.HiHiHi_eval = gsl_vector_safe_alloc(n);
    w.ones = gsl_vector_safe_alloc(n);
    gsl_vector_set_all(w.ones, 1.0);
    w.Pab = gsl_matrix_safe_alloc(n_cvt + 2, n_index);
    w.PPab = gsl_matrix_safe_alloc(n_cvt + 2, n_index);
    w.PPPab = gsl_matrix_safe_alloc(n_cvt + 2, n_index);
    w.Iab = gsl_matrix_safe_alloc(n_cvt + 2, n_index);
  }
  return w;
}

#if defined(__clang__)
#define GEMMA_NO_FP_CONTRACT
#elif defined(__GNUC__)
#define GEMMA_NO_FP_CONTRACT __attribute__((optimize("fp-contract=off")))
#else
#define GEMMA_NO_FP_CONTRACT
#endif

// v_temp = eval * l + 1, Hi_eval = 1 / v_temp, and (level >= 2) HiHi_eval = Hi^2,
// (level 3) HiHiHi_eval = Hi^3, in one pass with the operations and rounding of the
// v0.98.5 GSL vector calls (memcpy, scale, add_constant, set_all + div, memcpy + mul);
// floating-point contraction (FMA) is off so the values are the same on every platform.
static GEMMA_NO_FP_CONTRACT void lik_weights(const gsl_vector *eval, double l, int level,
                                             LikWork &w) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
  const size_t n = eval->size;
  for (size_t i = 0; i < n; ++i) {
    double v = gsl_vector_get(eval, i) * l;
    v = v + 1.0;
    const double h = 1.0 / v;
    gsl_vector_set(w.v_temp, i, v);
    gsl_vector_set(w.Hi_eval, i, h);
    if (level >= 2) {
      const double hh = h * h;
      gsl_vector_set(w.HiHi_eval, i, hh);
      if (level >= 3)
        gsl_vector_set(w.HiHiHi_eval, i, hh * h);
    }
  }
}

// -ml-contrast (v10b B5.1, opt-in): ML on contrasts. If some direction W a of the
// covariates lies in null(K) (an intercept and a centred K: K 1 = 0), its rotated
// coordinates have eigenvalue 0, P removes them, and log|H| does not see them, so the ML
// log-likelihood grows like +r/2 log(lambda) and its maximum is l_max. Removing those r
// directions first (ML on the n - r contrasts orthogonal to them, with the c - r other
// covariate directions) is an isometry of the complement in the H metric (H = I on
// null(K)): y'Py, x'Px, x'Py and log|H| are unchanged and only n becomes n - r in
// l(lambda) = n/2 (log n - log 2pi - 1) - 1/2 log|H| - n/2 log(y'Py) (and in the score
// statistic). REML (and so beta, se and the Wald test) is unchanged.
// Design: b5_design_v10b.md section 1; unit tests compare with the explicit contrasts.
namespace {
bool g_ml_contrast = false;
std::atomic<long> g_ml_contrast_null_r(-1);
} // namespace

void set_ml_contrast(bool on) {
  g_ml_contrast = on;
  g_ml_contrast_null_r = -1;
}
bool ml_contrast_on() { return g_ml_contrast; }
long ml_contrast_null_r() { return g_ml_contrast_null_r.load(); }

// r = the number of directions w = W a of col(W) that K does not see: the generalized
// eigenvalues mu of (W~' D W~ / d_max, W~' W~), i.e. mu = w'Kw / (d_max w'w), below 1e-8.
// In exact arithmetic these are the directions of col(W) in null(K) (r = n_cvt - rank of
// W~ on the rows with eigenvalue != 0). A relative cut, not "eigenvalue == 0": a K read back
// from a text file (-gk, then -k) is centred only to its printed digits, so null(K) has
// eigenvalues of order 1e-10, some above EigenDecomp_Zeroed's cut, and the intercept spreads
// over them; for the ML fit such a direction is still null (lambda d <= 1e5 x 1e-9 d_max).
// Computed as: column-scaled W~'W~ = V L V' (directions with L < 1e-12 are collinear
// covariates, left out), then the eigenvalues of L^-1/2 V' (W~'DW~ / d_max) V L^-1/2.
size_t ml_contrast_drop(const gsl_vector *eval, const gsl_matrix *Uab, size_t n_cvt) {
  if (n_cvt == 0)
    return 0;
  const size_t n = eval->size;
  double dmax = 0.0, dmin = 0.0;
  for (size_t i = 0; i < n; i++) {
    const double d = gsl_vector_get(eval, i);
    dmax = i == 0 ? d : std::max(dmax, d);
    dmin = i == 0 ? d : std::min(dmin, d);
  }
  const double cut = 1e-8;
  if (!(dmax > 0.0) || dmin >= cut * dmax)
    return 0; // K = 0 (lambda plays no part), or no direction K cannot see
  // Gram matrices (full and K-weighted), columns scaled to unit full norm
  vector<double> norm(n_cvt);
  for (size_t a = 0; a < n_cvt; a++) {
    const size_t ia = GetabIndex(a + 1, a + 1, n_cvt);
    double s = 0.0;
    for (size_t i = 0; i < n; i++)
      s += gsl_matrix_get(Uab, i, ia);
    norm[a] = s > 0.0 ? sqrt(s) : 1.0;
  }
  gsl_matrix *F = gsl_matrix_alloc(n_cvt, n_cvt), *G = gsl_matrix_alloc(n_cvt, n_cvt);
  for (size_t a = 0; a < n_cvt; a++)
    for (size_t b = a; b < n_cvt; b++) {
      const size_t iab = GetabIndex(a + 1, b + 1, n_cvt);
      double sf = 0.0, sg = 0.0;
      for (size_t i = 0; i < n; i++) {
        const double u = gsl_matrix_get(Uab, i, iab);
        sf += u;
        sg += std::max(gsl_vector_get(eval, i), 0.0) / dmax * u;
      }
      const double d = norm[a] * norm[b];
      gsl_matrix_set(F, a, b, sf / d);
      gsl_matrix_set(F, b, a, sf / d);
      gsl_matrix_set(G, a, b, sg / d);
      gsl_matrix_set(G, b, a, sg / d);
    }
  gsl_vector *L = gsl_vector_alloc(n_cvt);
  gsl_matrix *V = gsl_matrix_alloc(n_cvt, n_cvt);
  gsl_eigen_symmv_workspace *wv = gsl_eigen_symmv_alloc(n_cvt);
  gsl_eigen_symmv(F, L, V, wv); // F is destroyed
  gsl_eigen_symmv_free(wv);
  vector<size_t> keep;
  for (size_t k = 0; k < n_cvt; k++)
    if (gsl_vector_get(L, k) >= 1e-12)
      keep.push_back(k);
  size_t r = 0;
  if (!keep.empty()) {
    const size_t m = keep.size();
    gsl_matrix *M = gsl_matrix_alloc(m, m);
    for (size_t p = 0; p < m; p++)
      for (size_t q = p; q < m; q++) {
        double s = 0.0;
        for (size_t a = 0; a < n_cvt; a++)
          for (size_t b = 0; b < n_cvt; b++)
            s += gsl_matrix_get(V, a, keep[p]) * gsl_matrix_get(G, a, b) *
                 gsl_matrix_get(V, b, keep[q]);
        s /= sqrt(gsl_vector_get(L, keep[p]) * gsl_vector_get(L, keep[q]));
        gsl_matrix_set(M, p, q, s);
        gsl_matrix_set(M, q, p, s);
      }
    gsl_vector *mu = gsl_vector_alloc(m);
    gsl_eigen_symm_workspace *ws = gsl_eigen_symm_alloc(m);
    gsl_eigen_symm(M, mu, ws);
    gsl_eigen_symm_free(ws);
    for (size_t k = 0; k < m; k++)
      if (gsl_vector_get(mu, k) < cut)
        r++;
    gsl_vector_free(mu);
    gsl_matrix_free(M);
  }
  gsl_vector_free(L);
  gsl_matrix_free(V);
  gsl_matrix_free(F);
  gsl_matrix_free(G);
  return r;
}

double LogL_f(double l, void *params) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;

  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
  } else {
    nc_total = n_cvt + 1;
  }

  double f = 0.0, logdet_h = 0.0, d;
  size_t index_yy;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *v_temp = w.v_temp;

  lik_weights(p->eval, l, 1, w); // v_temp, Hi_eval

  for (size_t i = 0; i < (p->eval)->size; ++i) {
    d = gsl_vector_get(v_temp, i);
    logdet_h += safe_log(fabs(d));
  }

  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);

  // n of the ML log-likelihood: ni_test, or n - r with -ml-contrast (ml_drop)
  const double n_ml = (double)(ni_test - p->ml_drop);
  double c = 0.5 * n_ml * (safe_log(n_ml) - safe_log(2 * M_PI) - 1.0);

  index_yy = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_yy);

  const double p_yy_min = p_yy_floor(Pab, index_yy);
  if (P_yy >= 0.0 && (P_yy < p_yy_min)) P_yy = p_yy_min; // control potential round-off

  if (is_check_mode() || is_debug_mode()) {
    // cerr << "P_yy is" << P_yy << endl;
    assert(!is_nan(P_yy));
    assert(P_yy > 0.0);
  }
  f = c - 0.5 * logdet_h - 0.5 * n_ml * safe_log(P_yy);
  if (is_check_mode() || is_debug_mode()) {
    assert(!is_nan(f));
  }
  return f;
}

double LogL_dev1(double l, void *params) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2; // represents top half of covariate matrix
  (void)n_index; // used by the debug-build asserts only

  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
  } else {
    nc_total = n_cvt + 1;
  }

  double dev1 = 0.0, trace_Hi = 0.0;
  size_t index_yy;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_matrix *PPab = w.PPab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *HiHi_eval = w.HiHi_eval;

  lik_weights(p->eval, l, 2, w); // v_temp, Hi_eval, HiHi_eval


  gsl_blas_ddot(Hi_eval, w.ones, &trace_Hi);


  /*
(gdb) p Uab->size1
$1 = 247
(gdb) p n_cvt
$2 = 1
(gdb) p Uab->size2
$4 = 6
(gdb) p Hi_eval->size
$5 = 247
(gdb) p Pab->size1
$7 = 3
(gdb) p Pab->size2
$8 = 6
  */

#if !defined NDEBUG
  auto Uab = p->Uab;
  assert(n_index == (n_cvt + 2 + 1) * (n_cvt + 2) / 2);
  assert(Uab->size1 == ni_test);
  assert(Uab->size2 == n_index); // n_cvt == 1 -> n_index == 6?

  assert(Pab->size1 == n_cvt+2);
  assert(Pab->size2 == n_index);


  assert(Hi_eval->size == ni_test);
#endif // DEBUG

  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);
  CalcPPab(n_cvt, HiHi_eval, p->Uab, Pab, PPab);

  double trace_HiK = ((double)ni_test - trace_Hi) / l;

  index_yy = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);

  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_yy);
  double PP_yy = gsl_matrix_safe_get(PPab, nc_total, index_yy);
  double yPKPy = (P_yy - PP_yy) / l;
  dev1 = -0.5 * trace_HiK + 0.5 * (double)(ni_test - p->ml_drop) * yPKPy / P_yy;


  return dev1;
}

double LogL_dev2(double l, void *params) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;

  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
  } else {
    nc_total = n_cvt + 1;
  }

  double dev2 = 0.0, trace_Hi = 0.0, trace_HiHi = 0.0;
  size_t index_yy;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_matrix *PPab = w.PPab;
  gsl_matrix *PPPab = w.PPPab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *HiHi_eval = w.HiHi_eval;
  gsl_vector *HiHiHi_eval = w.HiHiHi_eval;

  lik_weights(p->eval, l, 3, w); // v_temp, Hi_eval, HiHi_eval, HiHiHi_eval


  gsl_blas_ddot(Hi_eval, w.ones, &trace_Hi);
  gsl_blas_ddot(HiHi_eval, w.ones, &trace_HiHi);


  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);
  CalcPPab(n_cvt, HiHi_eval, p->Uab, Pab, PPab);
  CalcPPPab(n_cvt, HiHiHi_eval, p->Uab, Pab, PPab, PPPab);

  double trace_HiKHiK = ((double)ni_test + trace_HiHi - 2 * trace_Hi) / (l * l);

  index_yy = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_yy);
  double PP_yy = gsl_matrix_safe_get(PPab, nc_total, index_yy);
  double PPP_yy = gsl_matrix_safe_get(PPPab, nc_total, index_yy);

  double yPKPy = (P_yy - PP_yy) / l;
  double yPKPKPy = (P_yy + PPP_yy - 2.0 * PP_yy) / (l * l);

  dev2 = 0.5 * trace_HiKHiK -
         0.5 * (double)(ni_test - p->ml_drop) * (2.0 * yPKPKPy * P_yy - yPKPy * yPKPy) /
             (P_yy * P_yy);


  return dev2;
}

void LogL_dev12(double l, void *params, double *dev1, double *dev2) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;

  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
  } else {
    nc_total = n_cvt + 1;
  }

  double trace_Hi = 0.0, trace_HiHi = 0.0;
  size_t index_yy;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_matrix *PPab = w.PPab;
  gsl_matrix *PPPab = w.PPPab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *HiHi_eval = w.HiHi_eval;
  gsl_vector *HiHiHi_eval = w.HiHiHi_eval;

  lik_weights(p->eval, l, 3, w); // v_temp, Hi_eval, HiHi_eval, HiHiHi_eval


  gsl_blas_ddot(Hi_eval, w.ones, &trace_Hi);
  gsl_blas_ddot(HiHi_eval, w.ones, &trace_HiHi);


  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);
  CalcPPab(n_cvt, HiHi_eval, p->Uab, Pab, PPab);
  CalcPPPab(n_cvt, HiHiHi_eval, p->Uab, Pab, PPab, PPPab);

  double trace_HiK = ((double)ni_test - trace_Hi) / l;
  double trace_HiKHiK = ((double)ni_test + trace_HiHi - 2 * trace_Hi) / (l * l);

  index_yy = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);

  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_yy);
  double PP_yy = gsl_matrix_safe_get(PPab, nc_total, index_yy);
  double PPP_yy = gsl_matrix_safe_get(PPPab, nc_total, index_yy);

  double yPKPy = (P_yy - PP_yy) / l;
  double yPKPKPy = (P_yy + PPP_yy - 2.0 * PP_yy) / (l * l);

  *dev1 = -0.5 * trace_HiK + 0.5 * (double)(ni_test - p->ml_drop) * yPKPy / P_yy;
  *dev2 = 0.5 * trace_HiKHiK -
          0.5 * (double)(ni_test - p->ml_drop) * (2.0 * yPKPKPy * P_yy - yPKPy * yPKPy) /
              (P_yy * P_yy);


  return;
}

double LogRL_f(double l, void *params) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;

  double df;
  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
    df = (double)ni_test - (double)n_cvt;
  } else {
    nc_total = n_cvt + 1;
    df = (double)ni_test - (double)n_cvt - 1.0;
  }

  double f = 0.0, logdet_h = 0.0, logdet_hiw = 0.0, d;
  size_t index_ww;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_matrix *Iab = w.Iab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *v_temp = w.v_temp;

  lik_weights(p->eval, l, 1, w); // v_temp, Hi_eval

  for (size_t i = 0; i < (p->eval)->size; ++i) {
    d = gsl_vector_get(v_temp, i);
    logdet_h += safe_log(fabs(d));
  }

  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);
  CalcPab(n_cvt, w.ones, p->Uab, Iab);

  // Calculate |WHiW|-|WW|.
  logdet_hiw = 0.0;
  for (size_t i = 0; i < nc_total; ++i) {
    index_ww = GetabIndex(i + 1, i + 1, n_cvt);
    d = gsl_matrix_safe_get(Pab, i, index_ww);
    logdet_hiw += safe_log(d);
    d = gsl_matrix_safe_get(Iab, i, index_ww);
    logdet_hiw -= safe_log(d);
  }
  index_ww = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_ww);
  // P_yy is positive and may get zeroed printf("P_yy=%f",P_yy);
  const double p_yy_min = p_yy_floor(Pab, index_ww);
  if (P_yy >= 0.0 && (P_yy < p_yy_min)) P_yy = p_yy_min; // control potential round-off

  double c = 0.5 * df * (safe_log(df) - safe_log(2 * M_PI) - 1.0);
  f = c - 0.5 * logdet_h - 0.5 * logdet_hiw - 0.5 * df * safe_log(P_yy);

  return f;
}

double LogRL_dev1(double l, void *params) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;

  double df;
  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
    df = (double)ni_test - (double)n_cvt;
  } else {
    nc_total = n_cvt + 1;
    df = (double)ni_test - (double)n_cvt - 1.0;
  }

  double dev1 = 0.0, trace_Hi = 0.0;
  size_t index_ww;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_matrix *PPab = w.PPab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *HiHi_eval = w.HiHi_eval;

  // write(p->eval, "p->eval");
  lik_weights(p->eval, l, 2, w); // v_temp, Hi_eval, HiHi_eval


  gsl_blas_ddot(Hi_eval, w.ones, &trace_Hi);


  write(p->eval, "p->eval2");
  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);
  CalcPPab(n_cvt, HiHi_eval, p->Uab, Pab, PPab);

  // Calculate tracePK and trace PKPK.
  double trace_P = trace_Hi;
  double ps_ww, ps2_ww;
  for (size_t i = 0; i < nc_total; ++i) {
    index_ww = GetabIndex(i + 1, i + 1, n_cvt);
    ps_ww = gsl_matrix_safe_get(Pab, i, index_ww);
    ps2_ww = gsl_matrix_safe_get(PPab, i, index_ww);
    trace_P -= ps2_ww / ps_ww;
  }
  double trace_PK = (df - trace_P) / l;

  // Calculate yPKPy, yPKPKPy.
  index_ww = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_ww);
  double PP_yy = gsl_matrix_safe_get(PPab, nc_total, index_ww);
  double yPKPy = (P_yy - PP_yy) / l;

  dev1 = -0.5 * trace_PK + 0.5 * df * yPKPy / P_yy;


  return dev1;
}

double LogRL_dev2(double l, void *params) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;

  double df;
  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
    df = (double)ni_test - (double)n_cvt;
  } else {
    nc_total = n_cvt + 1;
    df = (double)ni_test - (double)n_cvt - 1.0;
  }

  double dev2 = 0.0, trace_Hi = 0.0, trace_HiHi = 0.0;
  size_t index_ww;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_matrix *PPab = w.PPab;
  gsl_matrix *PPPab = w.PPPab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *HiHi_eval = w.HiHi_eval;
  gsl_vector *HiHiHi_eval = w.HiHiHi_eval;

  lik_weights(p->eval, l, 3, w); // v_temp, Hi_eval, HiHi_eval, HiHiHi_eval


  gsl_blas_ddot(Hi_eval, w.ones, &trace_Hi);
  gsl_blas_ddot(HiHi_eval, w.ones, &trace_HiHi);


  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);
  CalcPPab(n_cvt, HiHi_eval, p->Uab, Pab, PPab);
  CalcPPPab(n_cvt, HiHiHi_eval, p->Uab, Pab, PPab, PPPab);

  // Calculate tracePK and trace PKPK.
  double trace_P = trace_Hi, trace_PP = trace_HiHi;
  double ps_ww, ps2_ww, ps3_ww;
  for (size_t i = 0; i < nc_total; ++i) {
    index_ww = GetabIndex(i + 1, i + 1, n_cvt);
    ps_ww = gsl_matrix_safe_get(Pab, i, index_ww);
    ps2_ww = gsl_matrix_safe_get(PPab, i, index_ww);
    ps3_ww = gsl_matrix_safe_get(PPPab, i, index_ww);
    trace_P -= ps2_ww / ps_ww;
    trace_PP += ps2_ww * ps2_ww / (ps_ww * ps_ww) - 2.0 * ps3_ww / ps_ww;
  }
  double trace_PKPK = (df + trace_PP - 2.0 * trace_P) / (l * l);

  // Calculate yPKPy, yPKPKPy.
  index_ww = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_ww);
  double PP_yy = gsl_matrix_safe_get(PPab, nc_total, index_ww);
  double PPP_yy = gsl_matrix_safe_get(PPPab, nc_total, index_ww);
  double yPKPy = (P_yy - PP_yy) / l;
  double yPKPKPy = (P_yy + PPP_yy - 2.0 * PP_yy) / (l * l);

  dev2 = 0.5 * trace_PKPK -
         0.5 * df * (2.0 * yPKPKPy * P_yy - yPKPy * yPKPy) / (P_yy * P_yy);


  return dev2;
}

void LogRL_dev12(double l, void *params, double *dev1, double *dev2) {
  FUNC_PARAM *p = (FUNC_PARAM *)params;
  size_t n_cvt = p->n_cvt;
  size_t ni_test = p->ni_test;

  double df;
  size_t nc_total;
  if (p->calc_null == true) {
    nc_total = n_cvt;
    df = (double)ni_test - (double)n_cvt;
  } else {
    nc_total = n_cvt + 1;
    df = (double)ni_test - (double)n_cvt - 1.0;
  }

  double trace_Hi = 0.0, trace_HiHi = 0.0;
  size_t index_ww;

  LikWork &w = lik_work((p->eval)->size, n_cvt);
  gsl_matrix *Pab = w.Pab;
  gsl_matrix *PPab = w.PPab;
  gsl_matrix *PPPab = w.PPPab;
  gsl_vector *Hi_eval = w.Hi_eval;
  gsl_vector *HiHi_eval = w.HiHi_eval;
  gsl_vector *HiHiHi_eval = w.HiHiHi_eval;

  lik_weights(p->eval, l, 3, w); // v_temp, Hi_eval, HiHi_eval, HiHiHi_eval


  gsl_blas_ddot(Hi_eval, w.ones, &trace_Hi);
  gsl_blas_ddot(HiHi_eval, w.ones, &trace_HiHi);


  CalcPab(n_cvt, Hi_eval, p->Uab, Pab);
  CalcPPab(n_cvt, HiHi_eval, p->Uab, Pab, PPab);
  CalcPPPab(n_cvt, HiHiHi_eval, p->Uab, Pab, PPab, PPPab);

  // Calculate tracePK and trace PKPK.
  double trace_P = trace_Hi, trace_PP = trace_HiHi;
  double ps_ww, ps2_ww, ps3_ww;
  for (size_t i = 0; i < nc_total; ++i) {
    index_ww = GetabIndex(i + 1, i + 1, n_cvt);
    ps_ww = gsl_matrix_safe_get(Pab, i, index_ww);
    ps2_ww = gsl_matrix_safe_get(PPab, i, index_ww);
    ps3_ww = gsl_matrix_safe_get(PPPab, i, index_ww);
    trace_P -= ps2_ww / ps_ww;
    trace_PP += ps2_ww * ps2_ww / (ps_ww * ps_ww) - 2.0 * ps3_ww / ps_ww;
  }
  double trace_PK = (df - trace_P) / l;
  double trace_PKPK = (df + trace_PP - 2.0 * trace_P) / (l * l);

  // Calculate yPKPy, yPKPKPy.
  index_ww = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, nc_total, index_ww);
  double PP_yy = gsl_matrix_safe_get(PPab, nc_total, index_ww);
  double PPP_yy = gsl_matrix_safe_get(PPPab, nc_total, index_ww);
  double yPKPy = (P_yy - PP_yy) / l;
  double yPKPKPy = (P_yy + PPP_yy - 2.0 * PP_yy) / (l * l);

  *dev1 = -0.5 * trace_PK + 0.5 * df * yPKPy / P_yy;
  *dev2 = 0.5 * trace_PKPK -
          0.5 * df * (2.0 * yPKPKPy * P_yy - yPKPy * yPKPy) / (P_yy * P_yy);


  return;
}

// True if a test this mode reports came out nan for the current SNP (#275).
static bool snp_test_failed(int a_mode, double p_wald, double p_lrt,
                            double p_score) {
  bool wald = a_mode == M_LMM1 || a_mode == M_LMM4;
  bool lrt = a_mode == M_LMM2 || a_mode == M_LMM4 || a_mode == M_LMM9;
  bool score = a_mode == M_LMM3 || a_mode == M_LMM4 || a_mode == M_LMM9;
  return (wald && std::isnan(p_wald)) || (lrt && std::isnan(p_lrt)) ||
         (score && std::isnan(p_score));
}

#ifdef OPENBLAS
extern "C" {
void openblas_set_num_threads(int num_threads);
int openblas_get_num_threads(void);
}
#endif

void CalcUab(const gsl_matrix *UtW, const gsl_vector *Uty, gsl_matrix *Uab);
void CalcUab(const gsl_matrix *UtW, const gsl_vector *Uty,
             const gsl_vector *Utx, gsl_matrix *Uab);

// With -threads > 1, BLAS runs single-threaded inside the per-SNP parallel region
// (each worker makes its own small BLAS calls); restored afterwards.
struct SingleThreadedBlas {
  int prev = 0;
  bool active;
  explicit SingleThreadedBlas(bool on) : active(on) {
#ifdef OPENBLAS
    if (active) {
      prev = openblas_get_num_threads();
      openblas_set_num_threads(1);
    }
#endif
  }
  ~SingleThreadedBlas() {
#ifdef OPENBLAS
    if (active)
      openblas_set_num_threads(prev);
#endif
  }
};

// Univariate tests of one SNP from its rotated genotypes Utx (v0.98.5 per-SNP code,
// unchanged; Uab is the caller's workspace). Called by one thread at a time per Uab.
SUMSTAT LMM::TestSnp(const gsl_vector *eval, const gsl_matrix *UtW,
                     const gsl_vector *Uty, const gsl_vector *Utx, gsl_matrix *Uab,
                     const std::string &rs) {
  CalcUab(UtW, Uty, Utx, Uab);
  FUNC_PARAM param1 = {false, ni_test, n_cvt, eval, Uab};
  double lambda_mle = 0.0, lambda_remle = 0.0, beta = 0.0, se = 0.0, p_wald = 0.0;
  double p_lrt = 0.0, p_score = 0.0;
  double logl_H1 = 0.0;

  // 3 is before 1.
  if (a_mode == M_LMM3 || a_mode == M_LMM4 || a_mode == M_LMM9) {
    CalcRLScore(l_mle_null, param1, beta, se, p_score);
  }

  if (a_mode == M_LMM1 || a_mode == M_LMM4) {
    CalcLambda('R', param1, l_min, l_max, n_region, lambda_remle, logl_H1);
    if (test_forced_fit_failure(rs, 'R'))
      lambda_remle = logl_H1 = nan(""); // test hook (-DGEMMA_TESTING)
    if (isnan(logl_H1) || isnan(lambda_remle)) {
      // failed fit: no Wald test, nothing carried over (#308)
      lambda_remle = beta = se = p_wald = nan("");
    } else {
      CalcRLWald(lambda_remle, param1, beta, se, p_wald);
    }
  }

  if (a_mode == M_LMM2 || a_mode == M_LMM4 || a_mode == M_LMM9) {
    CalcLambda('L', param1, l_min, l_max, n_region, lambda_mle, logl_H1);
    if (test_forced_fit_failure(rs, 'L'))
      lambda_mle = logl_H1 = nan(""); // test hook (-DGEMMA_TESTING)
    if (isnan(logl_H1) || isnan(lambda_mle)) {
      lambda_mle = p_lrt = nan(""); // failed fit (#308)
    } else {
      p_lrt = gsl_cdf_chisq_Q(2.0 * (logl_H1 - logl_mle_H0), 1);
    }
  }
  SUMSTAT r = {beta, se, lambda_remle, lambda_mle, p_wald, p_lrt, p_score, logl_H1};
  return r;
}

// The l SNPs in the columns of UtXlarge, tested by n_threads workers (-threads, v05).
// Each worker has its own Utx/Uab; results, failed-SNP counts and GSL errors are
// collected per SNP and merged in SNP order, so the output does not depend on the
// number of threads.
void LMM::TestBatch(const gsl_matrix *UtXlarge, size_t l,
                    const std::vector<std::string> &rs, const gsl_vector *eval,
                    const gsl_matrix *UtW, const gsl_vector *Uty) {
  const size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;
  std::vector<SUMSTAT> res(l);
  std::vector<size_t> n_err(l, 0);
  std::vector<std::string> first_err(l);
  const int nt = n_threads > 1 ? n_threads : 1;
  test_report_snp_threads("LMM", nt); // test hook (-DGEMMA_TESTING)
  gemma_clock_t time_start = gemma_clock();
  gemma::ParallelErrors perr; // a fatal error in a worker is rethrown below (1.1)
  {
    SingleThreadedBlas blas1(nt > 1);
#pragma omp parallel num_threads(nt) if (nt > 1)
    {
      gsl_vector *Utx = NULL;
      gsl_matrix *Uab = NULL;
      perr.run(-1, [&] {
        Utx = gsl_vector_safe_alloc(UtXlarge->size1);
        Uab = gsl_matrix_safe_alloc(UtXlarge->size1, n_index);
        gsl_matrix_set_zero(Uab);
        CalcUab(UtW, Uty, Uab); // covariate and phenotype parts; TestSnp adds the SNP's
      });
#pragma omp for schedule(dynamic, 8)
      for (long i = 0; i < (long)l; i++)
        perr.run(i, [&] {
          gsl_vector_const_view col = gsl_matrix_const_column(UtXlarge, i);
          gsl_vector_memcpy(Utx, &col.vector);
          GslSnpScope gsl_snp_scope; // GSL errors in this SNP are counted (#275)
          res[i] = TestSnp(eval, UtW, Uty, Utx, Uab, rs[i]);
          gsl_snp_take(n_err[i], first_err[i]);
        });
      if (Utx)
        gsl_vector_safe_free(Utx);
      if (Uab)
        gsl_matrix_safe_free(Uab);
    }
  }
  perr.rethrow();
  time_opt += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
  for (size_t i = 0; i < l; i++) {
    gsl_snp_merge(n_err[i], first_err[i]);
    if (snp_test_failed(a_mode, res[i].p_wald, res[i].p_lrt, res[i].p_score))
      count_failed_snp();
    sumStat.push_back(res[i]);
  }
}

// GxE tests of one SNP (v0.98.5 per-SNP code of AnalyzeBimbamGXE/AnalyzePlinkGXE,
// unchanged). x is the SNP's genotype vector after mean imputation and the x_mean > 1
// flip; it is overwritten. UtW_expand holds UtW and Ut*env; its last column is set here.
SUMSTAT LMM::TestGxeSnp(const gsl_matrix *U, const gsl_vector *eval,
                        const gsl_vector *Uty, const gsl_vector *env, gsl_vector *x,
                        double x_mean, gsl_matrix *UtW_expand, gsl_vector *Utx,
                        gsl_matrix *Uab, const std::string &rs) {
  double lambda_mle = 0, lambda_remle = 0, beta = 0, se = 0, p_wald = 0;
  double p_lrt = 0, p_score = 0;
  double logl_H1 = 0.0, logl_H0 = 0.0;
  gsl_vector_view UtW_expand_x =
      gsl_matrix_column(UtW_expand, UtW_expand->size2 - 1);
  gsl_blas_dgemv(CblasTrans, 1.0, U, x, 0.0, &UtW_expand_x.vector);
  gsl_vector_mul(x, env);
  gsl_blas_dgemv(CblasTrans, 1.0, U, x, 0.0, Utx);

  gsl_matrix_set_zero(Uab);
  CalcUab(UtW_expand, Uty, Uab);

  if (a_mode == 2 || a_mode == 4) {
    FUNC_PARAM param0 = {true, ni_test, n_cvt + 2, eval, Uab};
    CalcLambda('L', param0, l_min, l_max, n_region, lambda_mle, logl_H0);
  }

  CalcUab(UtW_expand, Uty, Utx, Uab);

  FUNC_PARAM param1 = {false, ni_test, n_cvt + 2, eval, Uab};
  lambda_mle = lambda_remle = beta = se = 0.0; // per SNP: nothing carried over (#308)
  p_wald = p_lrt = p_score = logl_H1 = 0.0;

  // 3 is before 1.
  if (a_mode == 3 || a_mode == 4 || a_mode == 9) {
    CalcRLScore(l_mle_null, param1, beta, se, p_score);
  }

  if (a_mode == 1 || a_mode == 4) {
    CalcLambda('R', param1, l_min, l_max, n_region, lambda_remle, logl_H1);
    if (test_forced_fit_failure(rs, 'R'))
      lambda_remle = logl_H1 = nan(""); // test hook (-DGEMMA_TESTING)
    if (isnan(logl_H1) || isnan(lambda_remle)) {
      // failed fit: no Wald test, nothing carried over (#308)
      lambda_remle = beta = se = p_wald = nan("");
    } else {
      CalcRLWald(lambda_remle, param1, beta, se, p_wald);
    }
  }

  if (a_mode == 2 || a_mode == 4 || a_mode == 9) {
    CalcLambda('L', param1, l_min, l_max, n_region, lambda_mle, logl_H1);
    if (test_forced_fit_failure(rs, 'L'))
      lambda_mle = logl_H1 = nan(""); // test hook (-DGEMMA_TESTING)
    if (isnan(logl_H1) || isnan(lambda_mle)) {
      lambda_mle = p_lrt = nan(""); // failed fit (#308)
    } else {
      p_lrt = gsl_cdf_chisq_Q(2.0 * (logl_H1 - logl_H0), 1);
    }
  }

  if (x_mean > 1) {
    beta *= -1;
  }
  SUMSTAT r = {beta, se, lambda_remle, lambda_mle, p_wald, p_lrt, p_score, logl_H1};
  return r;
}

// GxE tests of the l SNPs in the columns of X (-threads workers, results in SNP order).
void LMM::TestGxeBatch(const gsl_matrix *U, const gsl_vector *eval,
                       const gsl_matrix *UtW_expand, const gsl_vector *Uty,
                       const gsl_vector *env, const gsl_matrix *X,
                       const std::vector<double> &x_mean,
                       const std::vector<std::string> &rs, size_t l) {
  const size_t n_index = (n_cvt + 2 + 2 + 1) * (n_cvt + 2 + 2) / 2;
  std::vector<SUMSTAT> res(l);
  std::vector<size_t> n_err(l, 0);
  std::vector<std::string> first_err(l);
  const int nt = n_threads > 1 ? n_threads : 1;
  test_report_snp_threads("LMM", nt); // test hook (-DGEMMA_TESTING)
  gemma_clock_t time_start = gemma_clock();
  gemma::ParallelErrors perr; // a fatal error in a worker is rethrown below (1.1)
  {
    SingleThreadedBlas blas1(nt > 1);
#pragma omp parallel num_threads(nt) if (nt > 1)
    {
      gsl_vector *x = NULL, *Utx = NULL;
      gsl_matrix *Uab = NULL, *UtWe = NULL;
      perr.run(-1, [&] {
        x = gsl_vector_safe_alloc(X->size1);
        Utx = gsl_vector_safe_alloc(U->size2);
        Uab = gsl_matrix_safe_alloc(U->size2, n_index);
        UtWe = gsl_matrix_safe_alloc(UtW_expand->size1, UtW_expand->size2);
        gsl_matrix_memcpy(UtWe, UtW_expand);
      });
#pragma omp for schedule(dynamic, 8)
      for (long i = 0; i < (long)l; i++)
        perr.run(i, [&] {
          gsl_vector_const_view col = gsl_matrix_const_column(X, i);
          gsl_vector_memcpy(x, &col.vector);
          GslSnpScope gsl_snp_scope; // GSL errors in this SNP are counted (#275)
          res[i] = TestGxeSnp(U, eval, Uty, env, x, x_mean[i], UtWe, Utx, Uab, rs[i]);
          gsl_snp_take(n_err[i], first_err[i]);
        });
      if (x)
        gsl_vector_safe_free(x);
      if (Utx)
        gsl_vector_safe_free(Utx);
      if (Uab)
        gsl_matrix_safe_free(Uab);
      if (UtWe)
        gsl_matrix_safe_free(UtWe);
    }
  }
  perr.rethrow();
  time_opt += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
  for (size_t i = 0; i < l; i++) {
    gsl_snp_merge(n_err[i], first_err[i]);
    if (snp_test_failed(a_mode, res[i].p_wald, res[i].p_lrt, res[i].p_score))
      count_failed_snp();
    sumStat.push_back(res[i]);
  }
}

void LMM::CalcRLWald(const double l, const FUNC_PARAM &params, double &beta,
                     double &se, double &p_wald) {
  size_t n_cvt = params.n_cvt;
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  int df = (int)ni_test - (int)n_cvt - 1;

  gsl_matrix *Pab = gsl_matrix_safe_alloc(n_cvt + 2, n_index);
  gsl_vector *Hi_eval = gsl_vector_safe_alloc(params.eval->size);
  gsl_vector *v_temp = gsl_vector_safe_alloc(params.eval->size);

  gsl_vector_safe_memcpy(v_temp, params.eval);
  gsl_vector_scale(v_temp, l);
  gsl_vector_set_all(Hi_eval, 1.0);
  gsl_vector_add_constant(v_temp, 1.0);
  gsl_vector_div(Hi_eval, v_temp);

  CalcPab(n_cvt, Hi_eval, params.Uab, Pab);

  size_t index_yy = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  size_t index_xx = GetabIndex(n_cvt + 1, n_cvt + 1, n_cvt);
  size_t index_xy = GetabIndex(n_cvt + 2, n_cvt + 1, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, n_cvt, index_yy);
  double P_xx = gsl_matrix_safe_get(Pab, n_cvt, index_xx);
  double P_xy = gsl_matrix_safe_get(Pab, n_cvt, index_xy);
  double Px_yy = gsl_matrix_safe_get(Pab, n_cvt + 1, index_yy);

  beta = P_xy / P_xx;
  double tau = (double)df / Px_yy;
  se = safe_sqrt(1.0 / (tau * P_xx));
  p_wald = gsl_cdf_fdist_Q((P_yy - Px_yy) * tau, 1.0, df);

  gsl_matrix_free(Pab);
  gsl_vector_safe_free(Hi_eval);
  gsl_vector_safe_free(v_temp);
  return;
}


void LMM::CalcRLScore(const double l, const FUNC_PARAM &params, double &beta,
                      double &se, double &p_score) {
  size_t n_cvt = params.n_cvt;
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  int df = (int)ni_test - (int)n_cvt - 1;

  gsl_matrix *Pab = gsl_matrix_safe_alloc(n_cvt + 2, n_index);
  gsl_vector *Hi_eval = gsl_vector_safe_alloc(params.eval->size);
  gsl_vector *v_temp = gsl_vector_safe_alloc(params.eval->size);

  gsl_vector_safe_memcpy(v_temp, params.eval);
  gsl_vector_scale(v_temp, l);
  gsl_vector_set_all(Hi_eval, 1.0);
  gsl_vector_add_constant(v_temp, 1.0);
  gsl_vector_div(Hi_eval, v_temp);

  CalcPab(n_cvt, Hi_eval, params.Uab, Pab);

  size_t index_yy = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  size_t index_xx = GetabIndex(n_cvt + 1, n_cvt + 1, n_cvt);
  size_t index_xy = GetabIndex(n_cvt + 2, n_cvt + 1, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, n_cvt, index_yy);
  double P_xx = gsl_matrix_safe_get(Pab, n_cvt, index_xx);
  double P_xy = gsl_matrix_safe_get(Pab, n_cvt, index_xy);
  double Px_yy = gsl_matrix_safe_get(Pab, n_cvt + 1, index_yy);

  beta = P_xy / P_xx;
  double tau = (double)df / Px_yy;
  se = safe_sqrt(1.0 / (tau * P_xx));

  // -ml-contrast: n - r in the score statistic too (the score of the contrast likelihood)
  const size_t n_score =
      ni_test - (g_ml_contrast ? ml_contrast_drop(params.eval, params.Uab, n_cvt) : 0);
  p_score =
      gsl_cdf_fdist_Q((double)n_score * P_xy * P_xy / (P_yy * P_xx), 1.0, df);
  // -precise-cov: with orthonormal covariates P_xx of a SNP in col(W) is a rounding
  // residue (> 0) instead of 0, so the score test of an undefined fit would print a
  // number; such a SNP gets nan, as without the flag (x'Px <= 1e-12 x'H^-1 x)
  if (precise_cov) {
    const double xHix = gsl_matrix_safe_get(Pab, 0, index_xx);
    if (!(P_xx > 1e-12 * xHix))
      p_score = nan("");
  }

  gsl_matrix_free(Pab);
  gsl_vector_safe_free(Hi_eval);
  gsl_vector_safe_free(v_temp);
}

void CalcUab(const gsl_matrix *UtW, const gsl_vector *Uty, gsl_matrix *Uab) {
  size_t index_ab;
  size_t n_cvt = UtW->size2;

  // debug_msg("entering");

  gsl_vector *u_a = gsl_vector_safe_alloc(Uty->size);

  for (size_t a = 1; a <= n_cvt + 2; ++a) { // walk columns of pheno+cvt
    if (a == n_cvt + 1) {
      continue;
    }

    if (a == n_cvt + 2) {
      gsl_vector_safe_memcpy(u_a, Uty); // last column is phenotype
    } else {
      gsl_vector_const_view UtW_col = gsl_matrix_const_column(UtW, a - 1);
      gsl_vector_safe_memcpy(u_a, &UtW_col.vector);
    }

    for (size_t b = a; b >= 1; --b) { // back fill other columns
      if (b == n_cvt + 1) {
        continue;
      }

      index_ab = GetabIndex(a, b, n_cvt);
      gsl_vector_view Uab_col = gsl_matrix_column(Uab, index_ab);

      if (b == n_cvt + 2) {
        gsl_vector_safe_memcpy(&Uab_col.vector, Uty);
      } else {
        gsl_vector_const_view UtW_col = gsl_matrix_const_column(UtW, b - 1);
        gsl_vector_safe_memcpy(&Uab_col.vector, &UtW_col.vector);
      }

      gsl_vector_mul(&Uab_col.vector, u_a);
    }
    // cout << "a" << a << endl;
    write(Uab,"Uab iteration");
  }

  gsl_vector_safe_free(u_a);
  return;
}

void CalcUab(const gsl_matrix *UtW, const gsl_vector *Uty,
             const gsl_vector *Utx, gsl_matrix *Uab) {
  size_t index_ab;
  size_t n_cvt = UtW->size2;

  for (size_t b = 1; b <= n_cvt + 2; ++b) {
    index_ab = GetabIndex(n_cvt + 1, b, n_cvt);
    gsl_vector_view Uab_col = gsl_matrix_column(Uab, index_ab);

    if (b == n_cvt + 2) {
      gsl_vector_safe_memcpy(&Uab_col.vector, Uty);
    } else if (b == n_cvt + 1) {
      gsl_vector_safe_memcpy(&Uab_col.vector, Utx);
    } else {
      gsl_vector_const_view UtW_col = gsl_matrix_const_column(UtW, b - 1);
      gsl_vector_safe_memcpy(&Uab_col.vector, &UtW_col.vector);
    }

    gsl_vector_mul(&Uab_col.vector, Utx);
  }

  return;
}


void LMM::AnalyzeGene(const gsl_matrix *U, const gsl_vector *eval,
                      const gsl_matrix *UtW, const gsl_vector *Utx,
                      const gsl_matrix *W, const gsl_vector *x) {
  debug_msg(file_gene);
  igzstream infile(file_gene.c_str(), igzstream::in);
  if (!infile) {
    gemma::out() << "error reading gene expression file:" << file_gene << endl;
    return;
  }

  gemma_clock_t time_start = gemma_clock();

  string line;
  char *ch_ptr;

  double lambda_mle = 0, lambda_remle = 0, beta = 0, se = 0, p_wald = 0;
  double p_lrt = 0, p_score = 0;
  double logl_H1 = 0.0, logl_H0 = 0.0, l_H0;
  int c_phen;
  string rs; // Gene id.
  double d;

  // Calculate basic quantities.
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  gsl_vector *y = gsl_vector_safe_alloc(U->size1);
  gsl_vector *Uty = gsl_vector_safe_alloc(U->size2);
  gsl_matrix *Uab = gsl_matrix_safe_alloc(U->size2, n_index);

  // Header.
  safe_get_line(infile, line);

  for (size_t t = 0; t < ng_total; t++) {
    safeGetline(infile, line);
    if (t % d_pace == 0 || t == ng_total - 1) {
      ProgressBar("Performing Analysis", t, ng_total - 1);
    }
    ch_ptr = strtok_safe2((char *)line.c_str(), " , \t",file_gene.c_str());
    rs = ch_ptr;

    c_phen = 0;
    for (size_t i = 0; i < indicator_idv.size(); ++i) {
      ch_ptr = strtok_safe2(NULL, " , \t",file_gene.c_str());
      if (indicator_idv[i] == 0) {
        continue;
      }

      d = atof(ch_ptr);
      gsl_vector_set(y, c_phen, d);

      c_phen++;
    }

    time_start = gemma_clock();
    gsl_blas_dgemv(CblasTrans, 1.0, U, y, 0.0, Uty);
    time_UtX += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

    // Calculate null.
    time_start = gemma_clock();

    gsl_matrix_set_zero(Uab);

    CalcUab(UtW, Uty, Uab);
    FUNC_PARAM param0 = {false, ni_test, n_cvt, eval, Uab};

    if (a_mode == M_LMM2 || a_mode == M_LMM3 || a_mode == M_LMM4 || a_mode == M_LMM9) {
      CalcLambda('L', param0, l_min, l_max, n_region, l_H0, logl_H0);
    }

    // Calculate alternative.
    CalcUab(UtW, Uty, Utx, Uab);
    FUNC_PARAM param1 = {false, ni_test, n_cvt, eval, Uab};
    GslSnpScope gsl_snp_scope; // GSL errors in this SNP are counted (#275)
    lambda_mle = lambda_remle = beta = se = 0.0; // per SNP: nothing carried over (#308)
    p_wald = p_lrt = p_score = logl_H1 = 0.0;

    // 3 is before 1.
    if (a_mode == M_LMM3 || a_mode == M_LMM4 || a_mode == M_LMM9) {
      CalcRLScore(l_H0, param1, beta, se, p_score);
    }

    if (a_mode == M_LMM1 || a_mode == M_LMM4) {
      CalcLambda('R', param1, l_min, l_max, n_region, lambda_remle, logl_H1);
      if (isnan(logl_H1) || isnan(lambda_remle)) {
        // failed fit: no Wald test, nothing carried over (#308)
        lambda_remle = beta = se = p_wald = nan("");
      } else {
        CalcRLWald(lambda_remle, param1, beta, se, p_wald);
      }
    }

    if (a_mode == M_LMM2 || a_mode == M_LMM4 || a_mode == M_LMM9) {
      CalcLambda('L', param1, l_min, l_max, n_region, lambda_mle, logl_H1);
      if (isnan(logl_H1) || isnan(lambda_mle)) {
        lambda_mle = p_lrt = nan(""); // failed fit (#308)
      } else {
        p_lrt = gsl_cdf_chisq_Q(2.0 * (logl_H1 - logl_H0), 1);
      }
    }

    time_opt += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

    // Store summary data.
    if (snp_test_failed(a_mode, p_wald, p_lrt, p_score))
      count_failed_snp();
    SUMSTAT SNPs = {beta, se, lambda_remle, lambda_mle, p_wald, p_lrt, p_score, logl_H1};
    sumStat.push_back(SNPs);
  }
  gemma::out() << endl;

  gsl_vector_safe_free(y);
  gsl_vector_safe_free(Uty);
  gsl_matrix_safe_free(Uab);

  infile.close();
  infile.clear();

  return;
}


// The serial v0.98.5 conversion of one BIMBAM line into column `col` of X: fields
// split by strtok, "NA" (or a value read as nan) is missing and replaced by the mean of
// the analysed individuals. Malformed lines abort with the usual parser message.
void LMM::ConvertBimbamSerial(const std::string &line_in, gsl_matrix *X, size_t col,
                              const char *infilen) {
  std::string line = line_in;
  std::vector<double> gs(ni_total);
  char *ch_ptr = strtok_safe2((char *)line.c_str(), " , \t", infilen);
  ch_ptr = strtok_safe2(NULL, " , \t", infilen); // skip column
  ch_ptr = strtok_safe2(NULL, " , \t", infilen); // skip column
  gs.assign(ni_total, nan("")); // wipe values
  for (size_t i = 0; i < ni_total; ++i) {
    ch_ptr = strtok_safe2(NULL, " , \t", infilen);
    if (strcmp(ch_ptr, "NA") != 0) {
      gs[i] = atof(ch_ptr);
      if (is_strict_mode() && gs[i] == 0.0)
        enforce_is_float(std::string(ch_ptr)); // only allow for NA and valid numbers
    }
  }
  // drop missing idv and plug mean values for missing geno
  double x_total = 0.0; // sum genotype values to compute x_mean
  size_t pos = 0, n_miss = 0;
  std::vector<char> x_miss(ni_test, 0);
  for (size_t i = 0; i < ni_total; ++i) {
    if (indicator_idv[i] == 0) // skip individual
      continue;
    double geno = gs[i];
    if (isnan(geno)) {
      x_miss[pos] = 1;
      n_miss++;
    } else {
      gsl_matrix_set(X, pos, col, geno);
      x_total += geno;
    }
    pos++;
  }
  enforce(pos == ni_test);
  const double x_mean = x_total / (double)(ni_test - n_miss);
  for (size_t i = 0; i < ni_test; ++i)
    if (x_miss[i])
      gsl_matrix_set(X, i, col, x_mean);
}

void LMM::ConvertBimbamLines(const std::vector<std::string> &lines, size_t l,
                             gsl_matrix *X, const char *infilen) {
  const int nt = n_threads > 1 ? n_threads : 1;
  std::vector<char> bad(l, 0);
  const bool strict = is_strict_mode();
  gemma::ParallelErrors perr; // a fatal error in a worker is rethrown below (1.1)
#pragma omp parallel for num_threads(nt) schedule(dynamic, 64) if (nt > 1)
  for (long k = 0; k < (long)l; k++)
    perr.run(k, [&] {
      bad[k] = !bimbam_line_to_x(lines[k], ni_total, indicator_idv, ni_test, true,
                                 strict, X->data + k, X->tda);
    });
  perr.rethrow();
  for (size_t k = 0; k < l; k++)
    if (bad[k])
      ConvertBimbamSerial(lines[k], X, k, infilen);
}

void LMM::ConvertPlinkRows(const unsigned char *rows, size_t n_bit, size_t l,
                           gsl_matrix *X) {
  const int nt = n_threads > 1 ? n_threads : 1;
  gemma::ParallelErrors perr; // a fatal error in a worker is rethrown below (1.1)
#pragma omp parallel for num_threads(nt) schedule(dynamic, 64) if (nt > 1)
  for (long k = 0; k < (long)l; k++)
    perr.run(k, [&] {
      plink_row_to_x(rows + (size_t)k * n_bit, ni_total, indicator_idv, ni_test,
                     X->data + k, X->tda);
    });
  perr.rethrow();
}

void LMM::TestColumns(const gsl_matrix *U, gsl_matrix *Xlarge, gsl_matrix *UtXlarge,
                      size_t l, const std::vector<std::string> &rs,
                      const gsl_vector *eval, const gsl_matrix *UtW,
                      const gsl_vector *Uty) {
  gsl_matrix_view Xlarge_sub = gsl_matrix_submatrix(Xlarge, 0, 0, Xlarge->size1, l);
  gsl_matrix_view UtXlarge_sub =
      gsl_matrix_submatrix(UtXlarge, 0, 0, UtXlarge->size1, l);

  gemma_clock_t time_start = gemma_clock();
  fast_dgemm("T", "N", 1.0, U, &Xlarge_sub.matrix, 0.0, &UtXlarge_sub.matrix);
  time_UtX += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

  gsl_matrix_set_zero(Xlarge);
  TestBatch(&UtXlarge_sub.matrix, l, rs, eval, UtW, Uty);
  for (auto &co : co_tests) // -n-each (v08): the same UtX for the other phenotypes
    co.first->TestBatch(&UtXlarge_sub.matrix, l, rs, eval, UtW, co.second);
}

void LMM::AnalyzeBimbamLines(const gsl_matrix *U, const gsl_vector *eval,
                             const gsl_matrix *UtW, const gsl_vector *Uty,
                             const std::vector<std::string> &lines,
                             const std::vector<std::string> &rs, const char *infilen) {
  const size_t msize = BlockColumns(lines.size());
  const size_t inds = U->size1;
  gsl_matrix *Xlarge = gsl_matrix_safe_alloc(inds, msize);
  gsl_matrix *UtXlarge = gsl_matrix_safe_alloc(inds, msize);
  gsl_matrix_set_zero(Xlarge);
  std::vector<std::string> block(msize), block_rs(msize);
  for (size_t s0 = 0; s0 < lines.size(); s0 += msize) {
    const size_t l = std::min(msize, lines.size() - s0);
    for (size_t k = 0; k < l; k++) {
      block[k] = lines[s0 + k];
      block_rs[k] = rs[s0 + k];
    }
    ConvertBimbamLines(block, l, Xlarge, infilen);
    TestColumns(U, Xlarge, UtXlarge, l, block_rs, eval, UtW, Uty);
  }
  gsl_matrix_safe_free(Xlarge);
  gsl_matrix_safe_free(UtXlarge);
}

void LMM::AnalyzePlinkRows(const gsl_matrix *U, const gsl_vector *eval,
                           const gsl_matrix *UtW, const gsl_vector *Uty,
                           const std::vector<unsigned char> &rows, size_t n_bit,
                           const std::vector<std::string> &rs) {
  const size_t msize = BlockColumns(rs.size());
  const size_t inds = U->size1;
  gsl_matrix *Xlarge = gsl_matrix_safe_alloc(inds, msize);
  gsl_matrix *UtXlarge = gsl_matrix_safe_alloc(inds, msize);
  gsl_matrix_set_zero(Xlarge);
  std::vector<std::string> block_rs(msize);
  for (size_t s0 = 0; s0 < rs.size(); s0 += msize) {
    const size_t l = std::min(msize, rs.size() - s0);
    for (size_t k = 0; k < l; k++)
      block_rs[k] = rs[s0 + k];
    ConvertPlinkRows(rows.data() + s0 * n_bit, n_bit, l, Xlarge);
    TestColumns(U, Xlarge, UtXlarge, l, block_rs, eval, UtW, Uty);
  }
  gsl_matrix_safe_free(Xlarge);
  gsl_matrix_safe_free(UtXlarge);
}

// BIMBAM genotypes. Lines are read serially (gzip decompression stays serial) in blocks
// of up to LMM_BATCH_SIZE tested SNPs; with -threads N the lines of a block are converted
// to genotype columns in parallel (v06). The conversion gives exactly the values of the
// serial v0.98.5 reader (bimbam_line_to_x); a line it rejects is converted by that serial
// code (convert_serial), which reports a malformed line with the same message as before.
void LMM::AnalyzeBimbam(const gsl_matrix *U, const gsl_vector *eval,
                        const gsl_matrix *UtW, const gsl_vector *Uty,
                        const gsl_matrix *W, const gsl_vector *y,
                        const set<string> gwasnps) {
  debug_msg(file_geno);
  GenoReader rd(file_geno, "", ni_total); // block-streaming reader (v07)
  const char *infilen = rd.file();

  write(W, "W");
  write(y, "y");
  // Subset/LOCO support
  bool process_gwasnps = gwasnps.size();
  if (process_gwasnps)
    debug_msg("Analyze subset of SNPs (LOCO)");

  // Calculate basic quantities.
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  const size_t inds = U->size1;
  enforce(inds == ni_test);
  gsl_matrix *Uab = gsl_matrix_safe_alloc(U->size2, n_index);

  // Genotype blocks of up to snp_block tested SNPs (v08: -mem-limit), not wider than
  // the number of tested SNPs
  const size_t msize = BlockColumns(count_tested(indicator_snp));
  gsl_matrix *Xlarge = gsl_matrix_safe_alloc(inds, msize);
  gsl_matrix *UtXlarge = gsl_matrix_safe_alloc(inds, msize);
  enforce_msg(Xlarge && UtXlarge, "Xlarge memory check"); // just to be sure
  enforce(Xlarge->size1 == inds);
  gsl_matrix_set_zero(Xlarge);
  gsl_matrix_set_zero(Uab);
  CalcUab(UtW, Uty, Uab);
  std::vector<std::string> batch_rs; // SNP names of the current batch

  const auto num_snps = indicator_snp.size();
  enforce_msg(num_snps > 0,"Zero SNPs to process - data corrupt?");
  if (num_snps < 50) {
    gemma::err() << num_snps << " SNPs" << endl;
    warning_msg("very few SNPs processed");
  }

  // index of the last tested line: lines after it are not read (as in v0.98.5)
  size_t t_end = 0;
  for (size_t t = 0; t < num_snps; ++t)
    if (indicator_snp[t] != 0)
      t_end = t + 1;

  // a tested line, unless -loco <chr> leaves it out; its SNP name goes to batch_rs
  std::string snp;
  auto take = [&](size_t t, const std::string *line) {
    if (indicator_snp[t] == 0)
      return false;
    if (!bimbam_line_snp(*line, snp))
      ConvertBimbamSerial(*line, Xlarge, 0, infilen); // no field at all: reports the error
    // check whether SNP is included in gwasnps (used by LOCO)
    if (process_gwasnps && gwasnps.count(snp) == 0)
      return false;
    batch_rs.push_back(snp);
    return true;
  };
  // The text is read in sub-blocks of `sub` lines, converted into the next columns of
  // Xlarge, and the block is tested when it holds msize SNPs (v08): the blocks and the
  // calls are those of v07, but only `sub` raw lines are held at a time, not msize.
  const size_t sub = std::max<size_t>(256, 64 * (size_t)std::max(1, n_threads));
  size_t filled = 0;
  GenoBlock blk;
  while (t_end > 0 &&
         rd.next(std::min(sub, msize - filled), num_snps, t_end - 1, take, blk)) {
    gsl_matrix_view X_next = gsl_matrix_submatrix(Xlarge, 0, filled, inds, blk.size());
    ConvertBimbamLines(blk.lines, blk.size(), &X_next.matrix, infilen);
    filled += blk.size();
    if (filled == msize) {
      TestColumns(U, Xlarge, UtXlarge, filled, batch_rs, eval, UtW, Uty);
      batch_rs.clear();
      filled = 0;
    }
  }
  if (filled > 0) {
    TestColumns(U, Xlarge, UtXlarge, filled, batch_rs, eval, UtW, Uty);
    batch_rs.clear();
  }
  ProgressBar("Reading SNPs", num_snps - 1, num_snps - 1);
  gemma::out() << endl;

  gsl_matrix_safe_free(Uab);
  gsl_matrix_safe_free(Xlarge);
  gsl_matrix_safe_free(UtXlarge);
}

#include "eigenlib.h"

// PLINK genotypes. The .bed rows of a block of up to LMM_BATCH_SIZE tested SNPs are read
// serially and decoded into genotype columns in parallel with -threads N (v06); the
// values are those of the serial v0.98.5 decoder (plink_row_to_x).
void LMM::AnalyzePlink(const gsl_matrix *U, const gsl_vector *eval,
                       const gsl_matrix *UtW, const gsl_vector *Uty,
                       const gsl_matrix *W, const gsl_vector *y,
                       const set<string> gwasnps) {
  debug_msg(file_bfile + ".bed");
  GenoReader rd("", file_bfile, ni_total); // block-streaming reader (v07)

  // Calculate basic quantities.
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  gsl_matrix *Uab = gsl_matrix_alloc(U->size2, n_index);

  // Genotype blocks of up to snp_block tested SNPs (v08: -mem-limit)
  size_t msize = BlockColumns(count_tested(indicator_snp));
  gsl_matrix *Xlarge = gsl_matrix_alloc(U->size1, msize);
  gsl_matrix *UtXlarge = gsl_matrix_alloc(U->size1, msize);
  gsl_matrix_set_zero(Xlarge);
  std::vector<std::string> batch_rs; // SNP names of the current batch

  gsl_matrix_set_zero(Uab);
  CalcUab(UtW, Uty, Uab);

  // tested SNPs; -loco <chr> (v07): only the SNPs of chromosome chr, as AnalyzeBimbam does
  auto take = [&](size_t t, const std::string *) {
    if (indicator_snp[t] == 0)
      return false;
    if (!gwasnps.empty() && gwasnps.count(snpInfo[t].rs_number) == 0)
      return false;
    batch_rs.push_back(snpInfo[t].rs_number);
    return true;
  };
  GenoBlock blk;
  while (!snpInfo.empty() &&
         rd.next(msize, snpInfo.size(), snpInfo.size() - 1, take, blk, "Reading SNPs  ")) {
    ConvertPlinkRows(blk.rows.data(), rd.n_bit(), blk.size(), Xlarge);
    TestColumns(U, Xlarge, UtXlarge, blk.size(), batch_rs, eval, UtW, Uty);
    batch_rs.clear();
  }
  gemma::out() << endl;

  gsl_matrix_free(Uab);

  gsl_matrix_free(Xlarge);
  gsl_matrix_free(UtXlarge);
}

void MatrixCalcLR(const gsl_matrix *U, const gsl_matrix *UtX,
                  const gsl_vector *Uty, const gsl_vector *K_eval,
                  const double l_min, const double l_max, const size_t n_region,
                  vector<pair<size_t, double>> &pos_loglr) {
  double logl_H0, logl_H1, log_lr, lambda0, lambda1;

  gsl_vector *w = gsl_vector_safe_alloc(Uty->size);
  gsl_matrix *Utw = gsl_matrix_safe_alloc(Uty->size, 1);
  gsl_matrix *Uab = gsl_matrix_safe_alloc(Uty->size, 6);
  gsl_matrix_set_zero(Uab); // as every other Uab: CalcUab(null) leaves the genotype columns unset

  gsl_vector_set_all(w, 1.0);
  gsl_vector_view Utw_col = gsl_matrix_column(Utw, 0);
  gsl_blas_dgemv(CblasTrans, 1.0, U, w, 0.0, &Utw_col.vector);

  CalcUab(Utw, Uty, Uab);
  FUNC_PARAM param0 = {true, Uty->size, 1, K_eval, Uab};

  CalcLambda('L', param0, l_min, l_max, n_region, lambda0, logl_H0);

  for (size_t i = 0; i < UtX->size2; ++i) {
    gsl_vector_const_view UtX_col = gsl_matrix_const_column(UtX, i);
    CalcUab(Utw, Uty, &UtX_col.vector, Uab);
    FUNC_PARAM param1 = {false, UtX->size1, 1, K_eval, Uab};

    CalcLambda('L', param1, l_min, l_max, n_region, lambda1, logl_H1);
    log_lr = logl_H1 - logl_H0;

    pos_loglr.push_back(make_pair(i, log_lr));
  }

  gsl_vector_safe_free(w);
  gsl_matrix_safe_free(Utw);
  gsl_matrix_safe_free(Uab);

  return;
}

void CalcLambda(const char func_name, FUNC_PARAM &params, const double l_min,
                const double l_max, const size_t n_region, double &lambda,
                double &logf) {
  // wipe return values
  logf = nan("NAN");
  lambda = nan("NAN");

  if (func_name != 'R' && func_name != 'L' && func_name != 'r' &&
      func_name != 'l') {
    gemma::out() << "func_name only takes 'R' or 'L': 'R' for "
         << "log-restricted likelihood, 'L' for log-likelihood." << endl;
    return;
  }

  // -ml-contrast: r for this ML fit (the covariate columns of Uab; 0 without the option)
  if (func_name == 'L' || func_name == 'l') {
    params.ml_drop =
        g_ml_contrast ? ml_contrast_drop(params.eval, params.Uab, params.n_cvt) : 0;
    if (g_ml_contrast && params.calc_null) {
      long r = (long)params.ml_drop, cur = g_ml_contrast_null_r.load();
      while (r > cur && !g_ml_contrast_null_r.compare_exchange_weak(cur, r)) {
      }
    }
  }

  vector<pair<double, double>> lambda_lh;

  // Evaluate first-order derivates in different intervals.
  assert(l_max >= l_min); // == : BSLMM -hmin == -hmax (its h range is the LRT lambda range)
  double lambda_l, lambda_h,
      lambda_interval = safe_log(l_max / l_min) / (double)n_region;
  double dev1_l, dev1_h, logf_l, logf_h;

  // v07: the upper end of interval i is the lower end of interval i + 1 (the same double:
  // i + 1.0 == (double)(i + 1) exactly), so each grid point is evaluated once
  // (n_region + 1 evaluations instead of 2 n_region; same values)
  double dev1_next = 0.0;
  for (size_t i = 0; i < n_region; ++i) {
    lambda_l = l_min * exp(lambda_interval * i);
    lambda_h = l_min * exp(lambda_interval * (i + 1.0));

    if (func_name == 'R' || func_name == 'r') { // log-restricted likelihood
      dev1_l = i > 0 ? dev1_next : LogRL_dev1(lambda_l, &params);
      dev1_h = LogRL_dev1(lambda_h, &params);
    } else {
      dev1_l = i > 0 ? dev1_next : LogL_dev1(lambda_l, &params);
      dev1_h = LogL_dev1(lambda_h, &params);
    }
    dev1_next = dev1_h;

    if (dev1_l * dev1_h <= 0) {
      lambda_lh.push_back(make_pair(lambda_l, lambda_h));
    }
  }

  // If derivates do not change signs in any interval.
  if (lambda_lh.empty()) {
    if (func_name == 'R' || func_name == 'r') {
      logf_l = LogRL_f(l_min, &params);
      logf_h = LogRL_f(l_max, &params);
    } else {
      logf_l = LogL_f(l_min, &params);
      logf_h = LogL_f(l_max, &params);
    }

    if (logf_l >= logf_h) {
      lambda = l_min;
      logf = logf_l;
    } else {
      lambda = l_max;
      logf = logf_h;
    }
  } else {

    // If derivates change signs.
    double l=0.0, l_temp = 0.0;

    gsl_function F;
    gsl_function_fdf FDF;

    F.params = &params;
    FDF.params = &params;

    if (func_name == 'R' || func_name == 'r') {
      F.function = &LogRL_dev1;
      FDF.f = &LogRL_dev1;
      FDF.df = &LogRL_dev2;
      FDF.fdf = &LogRL_dev12;
    } else {
      F.function = &LogL_dev1;
      FDF.f = &LogL_dev1;
      FDF.df = &LogL_dev2;
      FDF.fdf = &LogL_dev12;
    }

    const gsl_root_fsolver_type *T_f = gsl_root_fsolver_brent;
    const gsl_root_fsolver *s_f = gsl_root_fsolver_alloc(T_f);
    const gsl_root_fdfsolver_type *T_fdf = gsl_root_fdfsolver_newton;
    const gsl_root_fdfsolver *s_fdf = gsl_root_fdfsolver_alloc(T_fdf);

    for (vector<double>::size_type i = 0; i < lambda_lh.size(); ++i) {
      lambda_l = lambda_lh[i].first;
      lambda_h = lambda_lh[i].second;
      // printf("%f,%f\n",lambda_l,lambda_h);
      auto handler = gsl_set_error_handler_off();
      gsl_root_fsolver_set((gsl_root_fsolver*)s_f, &F, lambda_l, lambda_h);

      int status = GSL_FAILURE;
      uint iter = 0;
      const auto max_iter = 100;

      do {
        iter++;
        status = gsl_root_fsolver_iterate((gsl_root_fsolver*)s_f);
        if (status != GSL_SUCCESS && status != GSL_CONTINUE) {
          warning_msg("Brent did not converge");
          break;
        }
        l = gsl_root_fsolver_root(s_f);
        lambda_l = gsl_root_fsolver_x_lower(s_f);
        lambda_h = gsl_root_fsolver_x_upper(s_f);
        status = gsl_root_test_interval(lambda_l, lambda_h, 0, 1e-1);
        if (status != GSL_SUCCESS && status != GSL_CONTINUE) {
          debug_msg("Brent did not converge");
          break;
        }
      } while (status == GSL_CONTINUE && iter < max_iter);

      if (status == GSL_CONTINUE) {
        debug_msg("Brent root did not converge: too many iterations");
        break;
      }

      uint iter2 = 0;
      gsl_root_fdfsolver_set((gsl_root_fdfsolver*)s_fdf, &FDF, l);
      do {
        iter2++;
        status = gsl_root_fdfsolver_iterate((gsl_root_fdfsolver*)s_fdf);
        if (status != GSL_SUCCESS && status != GSL_CONTINUE) {
          debug_msg("Newton did not converge");
          break;
        }
        l_temp = l;
        l = gsl_root_fdfsolver_root((gsl_root_fdfsolver*)s_fdf);
        status = gsl_root_test_delta(l, l_temp, 0, 1e-5);
        if (status != GSL_SUCCESS && status != GSL_CONTINUE) {
          debug_msg("Newton did not converge");
          break;
        }
      } while (status == GSL_CONTINUE && iter2 < max_iter && l > l_min && l < l_max);

      if (status != GSL_SUCCESS) {
        // Newton did not reach its tolerance, e.g. it cycles or steps out of
        // range next to l_min (#273, N1). Refine Brent's root in this bracket to
        // the same relative tolerance (1e-5) and use it, instead of discarding
        // the whole fit. Only reached where v0.98.5 returned nan.
        gsl_root_fsolver_set((gsl_root_fsolver*)s_f, &F, lambda_lh[i].first,
                             lambda_lh[i].second);
        uint iter3 = 0;
        do {
          iter3++;
          status = gsl_root_fsolver_iterate((gsl_root_fsolver*)s_f);
          if (status != GSL_SUCCESS)
            break;
          status = gsl_root_test_interval(gsl_root_fsolver_x_lower(s_f),
                                          gsl_root_fsolver_x_upper(s_f), 0, 1e-5);
        } while (status == GSL_CONTINUE && iter3 < max_iter);
        if (status == GSL_SUCCESS)
          l_temp = gsl_root_fsolver_root(s_f);
        else
          debug_msg("Brent refinement did not converge");
      }

      // cleanup
      gsl_set_error_handler(handler);

      if (status == GSL_CONTINUE) {
        debug_msg("Newton root did not converge: too many iterations");
      }

      if (status == GSL_CONTINUE || status != GSL_SUCCESS) {
        // make sure results are invalid
        logf = nan("NAN");
        lambda = nan("NAN");
        gsl_root_fsolver_free((gsl_root_fsolver*)s_f);
        gsl_root_fdfsolver_free((gsl_root_fdfsolver*)s_fdf);
        return;
      }

      l = l_temp;
      if (l < l_min) {
        l = l_min;
      }
      if (l > l_max) {
        l = l_max;
      }
      if (func_name == 'R' || func_name == 'r') {
        logf_l = LogRL_f(l, &params);
      } else {
        logf_l = LogL_f(l, &params);
      }

      if (i == 0) {
        logf = logf_l;
        lambda = l;
      } else if (logf < logf_l) {
        logf = logf_l;
        lambda = l;
      } else {
      }
    }
    gsl_root_fsolver_free((gsl_root_fsolver*)s_f);
    gsl_root_fdfsolver_free((gsl_root_fdfsolver*)s_fdf);

    if (func_name == 'R' || func_name == 'r') {
      logf_l = LogRL_f(l_min, &params);
      logf_h = LogRL_f(l_max, &params);
    } else {
      logf_l = LogL_f(l_min, &params);
      logf_h = LogL_f(l_max, &params);
    }

    if (logf_l > logf) {
      lambda = l_min;
      logf = logf_l;
    }
    if (logf_h > logf) {
      lambda = l_max;
      logf = logf_h;
    }
  }

  return;
}

// Calculate lambda in the null model.
void CalcLambda(const char func_name, const gsl_vector *eval,
                const gsl_matrix *UtW, const gsl_vector *Uty,
                const double l_min, const double l_max, const size_t n_region,
                double &lambda, double &logl_H0) {

  write(eval,"eval6");

  if (func_name != 'R' && func_name != 'L' && func_name != 'r' &&
      func_name != 'l') {
    gemma::out() << "func_name only takes 'R' or 'L': 'R' for "
         << "log-restricted likelihood, 'L' for log-likelihood." << endl;
    return;
  }

  size_t n_cvt = UtW->size2, ni_test = UtW->size1;
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  // cout << "n_cvt " << n_cvt << ", ni_test " << ni_test << ", n_index " << n_index << endl;

  gsl_matrix *Uab = gsl_matrix_safe_alloc(ni_test, n_index);

  gsl_matrix_set_zero(Uab);
  write(UtW,"UtW");
  write(Uty,"Uty");
  CalcUab(UtW, Uty, Uab);
  write(Uab,"Uab");

  FUNC_PARAM param0 = {true, ni_test, n_cvt, eval, Uab};

  CalcLambda(func_name, param0, l_min, l_max, n_region, lambda, logl_H0);

  gsl_matrix_safe_free(Uab);

  return;
}

// Obtain REMLE estimate for PVE using lambda_remle.
void CalcPve(const gsl_vector *eval, const gsl_matrix *UtW,
             const gsl_vector *Uty, const double lambda, const double trace_G,
             double &pve, double &pve_se) {
  size_t n_cvt = UtW->size2, ni_test = UtW->size1;
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  gsl_matrix *Uab = gsl_matrix_safe_alloc(ni_test, n_index);

  gsl_matrix_set_zero(Uab);
  CalcUab(UtW, Uty, Uab);

  FUNC_PARAM param0 = {true, ni_test, n_cvt, eval, Uab};

  double se = safe_sqrt(-1.0 / LogRL_dev2(lambda, &param0));

  pve = trace_G * lambda / (trace_G * lambda + 1.0);
  pve_se = trace_G / ((trace_G * lambda + 1.0) * (trace_G * lambda + 1.0)) * se;

  gsl_matrix_safe_free(Uab);
  return;
}

// Obtain REML estimate for Vg and Ve using lambda_remle.
// Obtain beta and se(beta) for coefficients.
void CalcLmmVgVeBeta(const gsl_vector *eval, const gsl_matrix *UtW,
                     const gsl_vector *Uty, const double lambda, double &vg,
                     double &ve, gsl_vector *beta, gsl_vector *se_beta) {
  size_t n_cvt = UtW->size2, ni_test = UtW->size1;
  size_t n_index = (n_cvt + 2 + 1) * (n_cvt + 2) / 2;

  write(Uty, "VgVe Uty");
  gsl_matrix *Uab = gsl_matrix_safe_alloc(ni_test, n_index);
  gsl_matrix *Pab = gsl_matrix_safe_alloc(n_cvt + 2, n_index);
  gsl_vector *Hi_eval = gsl_vector_safe_alloc(eval->size);
  gsl_vector *v_temp = gsl_vector_safe_alloc(eval->size);
  gsl_matrix *HiW = gsl_matrix_safe_alloc(eval->size, UtW->size2);
  gsl_matrix *WHiW = gsl_matrix_safe_alloc(UtW->size2, UtW->size2);
  gsl_vector *WHiy = gsl_vector_safe_alloc(UtW->size2);
  gsl_matrix *Vbeta = gsl_matrix_safe_alloc(UtW->size2, UtW->size2);

  gsl_matrix_set_zero(Uab);
  CalcUab(UtW, Uty, Uab);

  gsl_vector_safe_memcpy(v_temp, eval);
  gsl_vector_scale(v_temp, lambda);
  gsl_vector_set_all(Hi_eval, 1.0);
  gsl_vector_add_constant(v_temp, 1.0);
  gsl_vector_div(Hi_eval, v_temp);

  // Calculate beta.
  gsl_matrix_safe_memcpy(HiW, UtW);
  for (size_t i = 0; i < UtW->size2; i++) {
    gsl_vector_view HiW_col = gsl_matrix_column(HiW, i);
    gsl_vector_mul(&HiW_col.vector, Hi_eval);
  }
  fast_dgemm("T", "N", 1.0, HiW, UtW, 0.0, WHiW);
  gsl_blas_dgemv(CblasTrans, 1.0, HiW, Uty, 0.0, WHiy);
  write(WHiW, "VgVe WHiW");
  write(WHiy, "VgVe WHiy");
  int sig;
  gsl_permutation *pmt = gsl_permutation_alloc(UtW->size2);
  LUDecomp(WHiW, pmt, &sig);
  LUSolve(WHiW, pmt, WHiy, beta);
  LUInvert(WHiW, pmt, Vbeta);

  // Calculate vg and ve.
  CalcPab(n_cvt, Hi_eval, Uab, Pab);

  size_t index_yy = GetabIndex(n_cvt + 2, n_cvt + 2, n_cvt);
  double P_yy = gsl_matrix_safe_get(Pab, n_cvt, index_yy);

  ve = P_yy / (double)(ni_test - n_cvt);
  vg = ve * lambda;

  // With ve, calculate se(beta).
  gsl_matrix_scale(Vbeta, ve);

  // Obtain se_beta.
  for (size_t i = 0; i < Vbeta->size1; i++) {
    gsl_vector_set(se_beta, i, safe_sqrt(gsl_matrix_get(Vbeta, i, i)));
  }

  gsl_matrix_safe_free(Uab);
  gsl_matrix_free(Pab);
  gsl_vector_safe_free(Hi_eval);
  gsl_vector_safe_free(v_temp);
  gsl_matrix_safe_free(HiW);
  gsl_matrix_safe_free(WHiW);
  gsl_vector_safe_free(WHiy);
  gsl_matrix_safe_free(Vbeta);

  gsl_permutation_free(pmt);
  return;
}

void LMM::AnalyzeBimbamGXE(const gsl_matrix *U, const gsl_vector *eval,
                           const gsl_matrix *UtW, const gsl_vector *Uty,
                           const gsl_matrix *W, const gsl_vector *y,
                           const gsl_vector *env) {
  debug_msg("entering");
  auto infilen = file_geno.c_str();
  igzstream infile(infilen, igzstream::in);
  if (!infile) {
    gemma::out() << "error reading genotype file:" << file_geno << endl;
    return;
  }

  gemma_clock_t time_start = gemma_clock();

  string line;
  char *ch_ptr;

  double lambda_mle = 0, lambda_remle = 0, beta = 0, se = 0, p_wald = 0;
  double p_lrt = 0, p_score = 0;
  double logl_H1 = 0.0, logl_H0 = 0.0;
  int n_miss, c_phen;
  double geno, x_mean;

  // Calculate basic quantities.
  size_t n_index = (n_cvt + 2 + 2 + 1) * (n_cvt + 2 + 2) / 2;

  gsl_vector *x = gsl_vector_safe_alloc(U->size1);
  gsl_vector *x_miss = gsl_vector_safe_alloc(U->size1);
  gsl_vector *Utx = gsl_vector_safe_alloc(U->size2);
  gsl_matrix *Uab = gsl_matrix_safe_alloc(U->size2, n_index);

  gsl_matrix *UtW_expand = gsl_matrix_safe_alloc(U->size1, UtW->size2 + 2);
  gsl_matrix_view UtW_expand_mat =
      gsl_matrix_submatrix(UtW_expand, 0, 0, U->size1, UtW->size2);
  gsl_matrix_safe_memcpy(&UtW_expand_mat.matrix, UtW);
  gsl_vector_view UtW_expand_env = gsl_matrix_column(UtW_expand, UtW->size2);
  gsl_blas_dgemv(CblasTrans, 1.0, U, env, 0.0, &UtW_expand_env.vector);
  // Block of SNPs tested together (-threads, v05)
  const size_t gxe_block = BlockColumns(count_tested(indicator_snp)); // v08
  gsl_matrix *Xblock = gsl_matrix_safe_alloc(U->size1, gxe_block);
  std::vector<double> block_mean(gxe_block);
  std::vector<std::string> block_rs(gxe_block);
  size_t nb = 0;

  // Start reading genotypes and analyze.
  for (size_t t = 0; t < indicator_snp.size(); ++t) {
    safeGetline(infile, line);
    if (t % d_pace == 0 || t == (ns_total - 1)) {
      ProgressBar("Reading SNPs", t, ns_total - 1);
    }
    if (indicator_snp[t] == 0) {
      continue;
    }

    ch_ptr = strtok_safe2((char *)line.c_str(), " , \t",infilen);
    ch_ptr = strtok_safe2(NULL, " , \t",infilen);
    ch_ptr = strtok_safe2(NULL, " , \t",infilen);

    x_mean = 0.0;
    c_phen = 0;
    n_miss = 0;
    gsl_vector_set_zero(x_miss);
    for (size_t i = 0; i < ni_total; ++i) {
      ch_ptr = strtok_safe2(NULL, " , \t",infilen);
      if (indicator_idv[i] == 0) {
        continue;
      }

      if (strcmp(ch_ptr, "NA") == 0) {
        gsl_vector_set(x_miss, c_phen, 0.0);
        n_miss++;
      } else {
        geno = atof(ch_ptr);

        gsl_vector_set(x, c_phen, geno);
        gsl_vector_set(x_miss, c_phen, 1.0);
        x_mean += geno;
      }
      c_phen++;
    }

    x_mean /= (double)(ni_test - n_miss);

    for (size_t i = 0; i < ni_test; ++i) {
      if (gsl_vector_get(x_miss, i) == 0) {
        gsl_vector_set(x, i, x_mean);
      }
      geno = gsl_vector_get(x, i);
      if (x_mean > 1) {
        gsl_vector_set(x, i, 2 - geno);
      }
    }

    // Collect the SNP; blocks are tested in parallel (-threads, v05).
    gsl_vector_view Xblock_col = gsl_matrix_column(Xblock, nb);
    gsl_vector_safe_memcpy(&Xblock_col.vector, x);
    block_mean[nb] = x_mean;
    block_rs[nb] = snpInfo[t].rs_number;
    if (++nb == Xblock->size2) {
      TestGxeBatch(U, eval, UtW_expand, Uty, env, Xblock, block_mean, block_rs, nb);
      nb = 0;
    }
  }
  if (nb > 0)
    TestGxeBatch(U, eval, UtW_expand, Uty, env, Xblock, block_mean, block_rs, nb);
  gemma::out() << endl;

  gsl_vector_safe_free(x);
  gsl_vector_safe_free(x_miss);
  gsl_vector_safe_free(Utx);
  gsl_matrix_safe_free(Uab);

  gsl_matrix_safe_free(UtW_expand);
  gsl_matrix_safe_free(Xblock);

  infile.close();
  infile.clear();

  return;
}

void LMM::AnalyzePlinkGXE(const gsl_matrix *U, const gsl_vector *eval,
                          const gsl_matrix *UtW, const gsl_vector *Uty,
                          const gsl_matrix *W, const gsl_vector *y,
                          const gsl_vector *env) {
  string file_bed = file_bfile + ".bed";
  debug_msg(file_bed);
  ifstream infile(file_bed.c_str(), ios::binary);
  if (!infile) {
    gemma::out() << "error reading bed file:" << file_bed << endl;
    return;
  }

  gemma_clock_t time_start = gemma_clock();

  char ch[1];
  bitset<8> b;

  double lambda_mle = 0, lambda_remle = 0, beta = 0, se = 0, p_wald = 0;
  double p_lrt = 0, p_score = 0;
  double logl_H1 = 0.0, logl_H0 = 0.0;
  int n_bit, n_miss, ci_total, ci_test;
  double geno, x_mean;

  // Calculate basic quantities.
  size_t n_index = (n_cvt + 2 + 2 + 1) * (n_cvt + 2 + 2) / 2;

  gsl_vector *x = gsl_vector_safe_alloc(U->size1);
  gsl_vector *Utx = gsl_vector_safe_alloc(U->size2);
  gsl_matrix *Uab = gsl_matrix_safe_alloc(U->size2, n_index);

  gsl_matrix *UtW_expand = gsl_matrix_safe_alloc(U->size1, UtW->size2 + 2);
  gsl_matrix_view UtW_expand_mat =
      gsl_matrix_submatrix(UtW_expand, 0, 0, U->size1, UtW->size2);
  gsl_matrix_safe_memcpy(&UtW_expand_mat.matrix, UtW);
  gsl_vector_view UtW_expand_env = gsl_matrix_column(UtW_expand, UtW->size2);
  gsl_blas_dgemv(CblasTrans, 1.0, U, env, 0.0, &UtW_expand_env.vector);
  // Block of SNPs tested together (-threads, v05)
  const size_t gxe_block = BlockColumns(count_tested(indicator_snp)); // v08
  gsl_matrix *Xblock = gsl_matrix_safe_alloc(U->size1, gxe_block);
  std::vector<double> block_mean(gxe_block);
  std::vector<std::string> block_rs(gxe_block);
  size_t nb = 0;

  // Calculate n_bit and c, the number of bit for each SNP.
  if (ni_total % 4 == 0) {
    n_bit = ni_total / 4;
  } else {
    n_bit = ni_total / 4 + 1;
  }

  // Print the first three magic numbers.
  for (int i = 0; i < 3; ++i) {
    infile.read(ch, 1);
    b = ch[0];
  }

  for (vector<SNPINFO>::size_type t = 0; t < snpInfo.size(); ++t) {
    if (t % d_pace == 0 || t == snpInfo.size() - 1) {
      ProgressBar("Reading SNPs", t, snpInfo.size() - 1);
    }
    if (indicator_snp[t] == 0) {
      continue;
    }

    // n_bit, and 3 is the number of magic numbers
    infile.seekg(t * n_bit + 3);

    // Read genotypes.
    x_mean = 0.0;
    n_miss = 0;
    ci_total = 0;
    ci_test = 0;
    for (int i = 0; i < n_bit; ++i) {
      infile.read(ch, 1);
      b = ch[0];

      // Minor allele homozygous: 2.0; major: 0.0.
      for (size_t j = 0; j < 4; ++j) {
        if ((i == (n_bit - 1)) && ci_total == (int)ni_total) {
          break;
        }
        if (indicator_idv[ci_total] == 0) {
          ci_total++;
          continue;
        }

        if (b[2 * j] == 0) {
          if (b[2 * j + 1] == 0) {
            gsl_vector_set(x, ci_test, 2);
            x_mean += 2.0;
          } else {
            gsl_vector_set(x, ci_test, 1);
            x_mean += 1.0;
          }
        } else {
          if (b[2 * j + 1] == 1) {
            gsl_vector_set(x, ci_test, 0);
          } else {
            gsl_vector_set(x, ci_test, -9);
            n_miss++;
          }
        }

        ci_total++;
        ci_test++;
      }
    }

    x_mean /= (double)(ni_test - n_miss);

    for (size_t i = 0; i < ni_test; ++i) {
      geno = gsl_vector_get(x, i);
      if (geno == -9) {
        gsl_vector_set(x, i, x_mean);
        geno = x_mean;
      }
      if (x_mean > 1) {
        gsl_vector_set(x, i, 2 - geno);
      }
    }

    // Collect the SNP; blocks are tested in parallel (-threads, v05).
    gsl_vector_view Xblock_col = gsl_matrix_column(Xblock, nb);
    gsl_vector_safe_memcpy(&Xblock_col.vector, x);
    block_mean[nb] = x_mean;
    block_rs[nb] = snpInfo[t].rs_number;
    if (++nb == Xblock->size2) {
      TestGxeBatch(U, eval, UtW_expand, Uty, env, Xblock, block_mean, block_rs, nb);
      nb = 0;
    }
  }
  if (nb > 0)
    TestGxeBatch(U, eval, UtW_expand, Uty, env, Xblock, block_mean, block_rs, nb);
  gemma::out() << endl;

  gsl_vector_safe_free(x);
  gsl_vector_safe_free(Utx);
  gsl_matrix_safe_free(Uab);

  gsl_matrix_safe_free(UtW_expand);
  gsl_matrix_safe_free(Xblock);

  infile.close();
  infile.clear();

  return;
}
