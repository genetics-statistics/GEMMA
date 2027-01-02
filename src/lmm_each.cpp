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
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program. If not, see <http://www.gnu.org/licenses/>.
*/

// -n-each (v08 task 2): many phenotypes, one pass over the genotypes.
//
// What is shared: the genotype reading and SNP filters (first pass), the
// eigendecomposition of K and UtW (they do not depend on the phenotype), and for each
// block of SNPs the rotated genotypes UtX = U'X (the n^2-per-SNP part of the work).
// What is per phenotype: Uty = U'y (computed with the same n x 1 call as a single run),
// the REML/ML null model and the per-SNP tests (LMM::TestBatch). Every phenotype's
// assoc.txt is therefore byte-identical to a separate run with -n <col>: the same
// analysed individuals (all phenotypes must have the same missing individuals, checked in
// ProcessCvtPhen), the same SNPs, the same UtX columns and the same per-SNP code.

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "checks.h"
#include "debug.h"
#include "gemma.h" // M_LMM1 ... (analysis modes)
#include "lmm.h"
#include "lmm_each.h"
#include "mathfunc.h"

using namespace std;

void LmmEach(PARAM &cPar, const gsl_matrix *U, const gsl_vector *eval, const gsl_matrix *UtW,
             const gsl_matrix *W, const gsl_matrix *Y) {
  const size_t np = Y->size2, n = Y->size1;
  const string prefix = cPar.file_out;
  const int a = cPar.a_mode;
  const bool uses_remle = !(a == M_LMM2 || a == M_LMM3);
  const bool uses_mle = !(a == M_LMM1);

  string null_file = cPar.path_out + "/" + prefix + ".pheno_null.txt";
  ofstream null_out(null_file.c_str());
  enforce_msg(null_out, ("cannot write " + null_file).c_str());
  null_out << "pheno\tstatus\tl_remle\tl_mle\tlogl_remle_H0\tlogl_mle_H0\tvg_remle\tve_remle"
           << "\tvg_mle\tve_mle\tpve\tse_pve" << endl;

  vector<gsl_matrix *> Yk(np, nullptr), UtYk(np, nullptr);
  vector<unique_ptr<LMM>> lmm;  // one per fitted phenotype
  vector<size_t> col;           // their phenotype columns
  vector<size_t> idx;           // their index in Y
  vector<vector<string>> cond;  // their output-check conditioning reasons
  gsl_vector *beta = gsl_vector_safe_alloc(W->size2);
  gsl_vector *se_beta = gsl_vector_safe_alloc(W->size2);
  gemma::out() << "## -n-each: " << np << " phenotypes" << endl;
  for (size_t k = 0; k < np; k++) {
    Yk[k] = gsl_matrix_safe_alloc(n, 1);
    UtYk[k] = gsl_matrix_safe_alloc(n, 1);
    gsl_vector_const_view y = gsl_matrix_const_column(Y, k);
    gsl_vector_view yk = gsl_matrix_column(Yk[k], 0);
    gsl_vector_memcpy(&yk.vector, &y.vector);
    CalcUtX(U, Yk[k], UtYk[k]); // as the single run: U' times an n x 1 matrix
    gsl_vector_view Uty = gsl_matrix_column(UtYk[k], 0);
    // null model: the calls of the univariate main track (gemma.cpp)
    CalcLambda('L', eval, UtW, &Uty.vector, cPar.l_min, cPar.l_max, cPar.n_region,
               cPar.l_mle_null, cPar.logl_mle_H0);
    CalcLmmVgVeBeta(eval, UtW, &Uty.vector, cPar.l_mle_null, cPar.vg_mle_null,
                    cPar.ve_mle_null, beta, se_beta);
    CalcLambda('R', eval, UtW, &Uty.vector, cPar.l_min, cPar.l_max, cPar.n_region,
               cPar.l_remle_null, cPar.logl_remle_H0);
    CalcLmmVgVeBeta(eval, UtW, &Uty.vector, cPar.l_remle_null, cPar.vg_remle_null,
                    cPar.ve_remle_null, beta, se_beta);
    const bool remle_failed =
        std::isnan(cPar.logl_remle_H0) || std::isnan(cPar.l_remle_null);
    const bool mle_failed = std::isnan(cPar.logl_mle_H0) || std::isnan(cPar.l_mle_null);
    const size_t c = cPar.p_column[k];
    if ((remle_failed && uses_remle) || (mle_failed && uses_mle)) {
      // a separate run stops here (check_null_model); the other phenotypes go on
      warning_msg("-n-each: phenotype " << c << ": the null model could not be fitted "
                  "(REML lambda " << cPar.l_remle_null << ", ML lambda " << cPar.l_mle_null
                  << "); phenotype skipped, no " << prefix << ".p" << c << ".assoc.txt");
      null_out << c << "\tskipped: null model failed" << endl;
      continue;
    }
    checks_set_context("phenotype " + to_string(c)); // output checks (v09)
    check_conditioning(W, &y.vector);
    cond.push_back(checks_conditioning());
    check_lmm_null(cPar.a_mode, cPar.l_remle_null, cPar.l_mle_null, cPar.l_min, cPar.l_max);
    checks_set_context("");
    CalcPve(eval, UtW, &Uty.vector, cPar.l_remle_null, cPar.trace_G, cPar.pve_null,
            cPar.pve_se_null);
    if (remle_failed) {
      cPar.pve_null = nan("");
      cPar.pve_se_null = nan("");
    }
    null_out << c << "\tok\t" << scientific << setprecision(6) << cPar.l_remle_null << "\t"
             << cPar.l_mle_null << "\t" << cPar.logl_remle_H0 << "\t" << cPar.logl_mle_H0
             << "\t" << cPar.vg_remle_null << "\t" << cPar.ve_remle_null << "\t"
             << cPar.vg_mle_null << "\t" << cPar.ve_mle_null << "\t" << cPar.pve_null
             << "\t" << cPar.pve_se_null << endl;
    null_out.unsetf(ios_base::floatfield);
    lmm.emplace_back(new LMM());
    lmm.back()->CopyFromParam(cPar); // takes this phenotype's l_mle_null, logl_mle_H0
    lmm.back()->file_out = prefix + ".p" + to_string(c);
    if (lmm.size() > 1) { // only the first keeps the SNP information (restored to write)
      vector<SNPINFO>().swap(lmm.back()->snpInfo);
    }
    col.push_back(c);
    idx.push_back(k);
  }
  null_out.close();
  gsl_vector_safe_free(beta);
  gsl_vector_safe_free(se_beta);

  if (!lmm.empty()) {
    LMM &first = *lmm[0];
    // views into UtYk (allocated until the end); reserved so that the pointers stay valid
    vector<gsl_vector_view> uty;
    uty.reserve(lmm.size());
    for (size_t j = 1; j < lmm.size(); j++) {
      uty.push_back(gsl_matrix_column(UtYk[idx[j]], 0));
      first.co_tests.push_back(make_pair(lmm[j].get(), &uty.back().vector));
    }
    gsl_vector_view Uty0 = gsl_matrix_column(UtYk[idx[0]], 0);
    gsl_vector_const_view y0 = gsl_matrix_const_column(Yk[idx[0]], 0);
    if (!cPar.file_bfile.empty())
      first.AnalyzePlink(U, eval, UtW, &Uty0.vector, W, &y0.vector, cPar.setGWASnps);
    else
      first.AnalyzeBimbam(U, eval, UtW, &Uty0.vector, W, &y0.vector, cPar.setGWASnps);
    for (size_t j = 0; j < lmm.size(); j++) {
      if (j > 0)
        lmm[j]->snpInfo = first.snpInfo;
      checks_set_conditioning(cond[j]);
      lmm[j]->WriteFiles();
      if (j > 0)
        vector<SNPINFO>().swap(lmm[j]->snpInfo);
    }
    first.CopyToParam(cPar); // time_UtX; the per-SNP test time of the first phenotype
    Minutes t_opt;
    for (auto &l : lmm)
      t_opt += l->time_opt;
    cPar.time_opt = t_opt;
  }
  gemma::out() << "## -n-each: " << lmm.size() << " of " << np << " phenotypes tested; null "
       << "models in " << null_file << endl;
  // the null-model log values differ per phenotype: see <prefix>.pheno_null.txt
  cPar.l_mle_null = cPar.l_remle_null = nan("");
  cPar.logl_mle_H0 = cPar.logl_remle_H0 = nan("");
  cPar.vg_mle_null = cPar.ve_mle_null = cPar.vg_remle_null = cPar.ve_remle_null = nan("");
  cPar.pve_null = cPar.pve_se_null = nan("");
  cPar.beta_mle_null.clear();
  cPar.se_beta_mle_null.clear();
  cPar.beta_remle_null.clear();
  cPar.se_beta_remle_null.clear();
  for (size_t k = 0; k < np; k++) {
    gsl_matrix_safe_free(Yk[k]);
    gsl_matrix_safe_free(UtYk[k]);
  }
}
