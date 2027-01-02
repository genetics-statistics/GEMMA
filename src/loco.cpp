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

// Built-in leave-one-chromosome-out LMM (-loco all, v06).
//
// With centred genotypes x_j (all individuals, missing values replaced by the SNP
// mean, as -gk 1 computes them), the kinship matrix of a SNP set A is
// K_A = S_A / |A| with S_A = sum_{j in A} x_j x_j^T. For chromosome c,
//   K_{-c} = (S - S_c) / (p - p_c),
// where S, p are the sum and count over all tested SNPs with a chromosome and S_c, p_c
// over those of chromosome c. Pass 1 reads the genotypes once and accumulates S; pass 2
// takes the chromosomes one at a time (in the order they first appear in the genotype
// file): it accumulates S_c, forms K_{-c}, restricts it to the analysed individuals and
// centres it (as the -k path does), eigen-decomposes it, fits the null model and tests
// the chromosome's SNPs. Memory is O(n^2) (S, S_c and the eigen-decomposition) plus the
// raw genotype lines/rows of one chromosome, not O(n^2 x chromosomes). A BIMBAM file
// sorted by chromosome is read twice in total; otherwise it is re-read per chromosome.
//
// With -loco-gk 2 (v07) every x_j is also divided by the SNP's standard deviation, as
// -gk 2 computes it (missing values counted at the mean; SNPs with variance 0 are not
// scaled), so K_{-c} equals the matrix of -gk 2 -loco c; the same formula applies.
//
// The rows of the single *.assoc.txt are those of the separate -gk 1 -loco <chr> and
// -lmm -loco <chr> runs, in genotype-file order; per-chromosome null models go to
// <prefix>.loco.txt. Chromosomes without tested SNPs are reported and skipped (#145).

#include <algorithm>
#include <sstream>
#include <cmath>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <string>
#include <vector>

#include "gsl/gsl_matrix.h"
#include "gsl/gsl_permutation.h"
#include "gsl/gsl_vector.h"

#include "checks.h"
#include "debug.h"
#include "fastblas.h"
#include "gemma.h"
#include "gemma_io.h"
#include "geno_reader.h"
#include "gzstream.h"
#include "lapack.h"
#include "lmm.h"
#include "loco.h"
#include "mathfunc.h"
#include "gemma_error.h"

using namespace std;

namespace {

struct LocoChr {
  string chr;
  vector<size_t> snps; // genotype-file indices t of the tested SNPs, increasing
};

// S += sum of x x^T over the SNPs of r (kinship columns of all ni_total individuals),
// in blocks of K_BATCH_SIZE SNPs; the columns are computed in parallel.
void add_kinship(GenoReader &src, const GenoBlock &r, size_t l, size_t ni_total,
                 int nt, bool standardise, gsl_matrix *Xk, gsl_matrix *S) {
  const bool strict = is_strict_mode();
  for (size_t s0 = 0; s0 < l; s0 += Xk->size2) {
    const size_t b = std::min((size_t)Xk->size2, l - s0);
    vector<char> bad(b, 0);
    gemma::ParallelErrors perr; // a fatal error in a worker is rethrown below (1.1)
#pragma omp parallel for num_threads(nt) schedule(dynamic, 64) if (nt > 1)
    for (long k = 0; k < (long)b; k++)
      perr.run(k, [&] {
        if (src.plink())
          kin_plink(r.rows.data() + (s0 + k) * src.n_bit(), ni_total, standardise,
                    Xk->data + k, Xk->tda);
        else
          bad[k] = !kin_bimbam(r.lines[s0 + k], ni_total, strict, standardise,
                               Xk->data + k, Xk->tda);
      });
    perr.rethrow();
    for (size_t k = 0; k < b; k++)
      if (bad[k])
        kin_bimbam_serial(r.lines[s0 + k], ni_total, src.file(), standardise,
                          Xk->data + k, Xk->tda);
    gsl_matrix_view X = gsl_matrix_submatrix(Xk, 0, 0, ni_total, b);
    fast_eigen_dgemm("N", "T", 1.0, &X.matrix, &X.matrix, 1.0, S);
  }
}

Minutes minutes_since(gemma_clock_t t0) {
  return (gemma_clock() - t0) / (double(CLOCKS_PER_SEC) * 60.0);
}

} // namespace

void LocoAll(PARAM &cPar, const gsl_matrix *Y, const gsl_matrix *W) {
  const size_t ni_total = cPar.ni_total, ni_test = cPar.ni_test;
  const int nt = cPar.n_threads > 1 ? cPar.n_threads : 1;
  const bool plink = !cPar.file_bfile.empty();
  const bool standardise = cPar.loco_k_mode == 2; // -loco-gk 2 (v07)

  // Chromosome of every tested SNP: the .bim column (PLINK) or the annotation (-a;
  // SNPs without an annotation are left out, as with -loco <chr>).
  vector<LocoChr> chrs;
  map<string, size_t> chr_index;
  vector<size_t> all;     // tested SNPs with a chromosome, file order
  vector<size_t> snp_chr; // chromosome index per entry of `all`
  size_t runs = 0;
  for (size_t t = 0; t < cPar.indicator_snp.size(); ++t) {
    if (cPar.indicator_snp[t] == 0)
      continue;
    string chr;
    if (plink) {
      chr = cPar.snpInfo[t].chr;
    } else {
      auto it = cPar.mapRS2chr.find(cPar.snpInfo[t].rs_number);
      if (it == cPar.mapRS2chr.end())
        continue;
      chr = it->second;
    }
    auto ci = chr_index.find(chr);
    size_t c;
    if (ci == chr_index.end()) {
      c = chrs.size();
      chr_index[chr] = c;
      chrs.push_back(LocoChr{chr, {}});
    } else {
      c = ci->second;
    }
    if (snp_chr.empty() || snp_chr.back() != c)
      runs++;
    chrs[c].snps.push_back(t);
    all.push_back(t);
    snp_chr.push_back(c);
  }
  enforce_msg(!all.empty(), "-loco all: no tested SNP has a chromosome (BIMBAM: check "
                            "that the SNP ids of the -a annotation file match)");

  // #145: chromosomes of the annotation without tested SNPs are reported and skipped
  if (!plink) {
    set<string> skipped;
    for (auto &kv : cPar.mapRS2chr)
      if (chr_index.find(kv.second) == chr_index.end())
        skipped.insert(kv.second);
    for (auto &chr : skipped)
      gemma::out() << "## LOCO: chromosome " << chr
           << " has no tested SNPs; skipped (#145)" << endl;
  }
  if (runs > chrs.size())
    gemma::out() << "## LOCO: the genotype file is not sorted by chromosome; it is read once "
            "more for each chromosome" << endl;

  GenoReader src(cPar.file_geno, cPar.file_bfile, cPar.ni_total);
  const size_t kblock = std::min((size_t)K_BATCH_SIZE, all.size());
  gsl_matrix *Xk = gsl_matrix_safe_alloc(ni_total, kblock);
  gsl_matrix *S = gsl_matrix_safe_alloc(ni_total, ni_total);
  gsl_matrix *Sc = gsl_matrix_safe_alloc(ni_total, ni_total);
  gsl_matrix_set_zero(S);

  // Pass 1: S over all tested SNPs with a chromosome.
  gemma::out() << "LOCO: calculating the " << (standardise ? "standardised" : "centred")
       << " relatedness sums over " << all.size() << " SNPs on " << chrs.size()
       << " chromosome(s) ..." << endl;
  gemma_clock_t t0 = gemma_clock();
  {
    GenoBlock r;
    for (size_t s0 = 0; s0 < all.size(); s0 += kblock) {
      const size_t s1 = std::min(all.size(), s0 + kblock);
      src.read(all, s0, s1, r);
      add_kinship(src, r, s1 - s0, ni_total, nt, standardise, Xk, S);
    }
  }
  cPar.time_G += minutes_since(t0);

  gsl_matrix *G = gsl_matrix_safe_alloc(ni_test, ni_test);
  gsl_matrix *U = gsl_matrix_safe_alloc(ni_test, ni_test);
  gsl_vector *eval = gsl_vector_safe_alloc(ni_test);
  gsl_matrix *UtW = gsl_matrix_safe_alloc(ni_test, W->size2);
  gsl_matrix *UtY = gsl_matrix_safe_alloc(ni_test, Y->size2);
  gsl_vector *beta = gsl_vector_safe_alloc(W->size2);
  gsl_vector *se_beta = gsl_vector_safe_alloc(W->size2);
  vector<size_t> idv; // analysed individuals among all
  for (size_t i = 0; i < ni_total; ++i)
    if (cPar.indicator_idv[i])
      idv.push_back(i);
  enforce(idv.size() == ni_test);

  string loco_file = cPar.path_out + "/" + cPar.file_out + ".loco.txt";
  // library layer (1.1): the table goes to cPar.results->loco_table instead
  ofstream loco_file_out;
  std::ostringstream loco_mem;
  if (!cPar.results) {
    loco_file_out.open(loco_file.c_str());
    enforce_msg(loco_file_out, ("cannot write " + loco_file).c_str());
  }
  std::ostream &loco_out = cPar.results ? (std::ostream &)loco_mem : loco_file_out;
  loco_out << "chr\tn_test\tn_kin\tstatus\tl_remle\tl_mle\tlogl_remle_H0\tlogl_mle_H0"
           << "\tvg_remle\tve_remle\tpve\tse_pve" << endl;

  vector<SUMSTAT> res(cPar.indicator_snp.size());
  vector<char> done(cPar.indicator_snp.size(), 0);
  Minutes time_UtX, time_opt;
  const size_t p = all.size();

  check_conditioning(W, Y); // output checks (v09); the same W and y for every chromosome
  for (auto &C : chrs) {
    const size_t pc = C.snps.size();
    gemma::out() << "LOCO: chromosome " << C.chr << " (" << pc << " SNPs)" << endl;
    if (p == pc) {
      gemma::out() << "## LOCO: chromosome " << C.chr << ": no SNPs on other chromosomes for "
           << "the relatedness matrix; skipped" << endl;
      loco_out << C.chr << "\t" << pc << "\t0\tskipped: no other chromosomes" << endl;
      continue;
    }
    // raw data of the chromosome, used for S_c and for the tests
    GenoBlock r;
    t0 = gemma_clock();
    src.read(C.snps, 0, pc, r);
    gsl_matrix_set_zero(Sc);
    add_kinship(src, r, pc, ni_total, nt, standardise, Xk, Sc);
    // K_{-c} = (S - S_c) / (p - p_c), analysed individuals, centred (as with -k)
    gsl_matrix_sub(Sc, S);
    gsl_matrix_scale(Sc, -1.0);
    gsl_matrix_scale(Sc, 1.0 / (double)(p - pc));
    for (size_t i = 0; i < ni_test; ++i)
      for (size_t j = 0; j < ni_test; ++j)
        gsl_matrix_set(G, i, j, gsl_matrix_get(Sc, idv[i], idv[j]));
    cPar.time_G += minutes_since(t0);
    CenterMatrix(G);
    validate_K(G);
    checks_set_context("chromosome " + C.chr); // output checks (v09)

    t0 = gemma_clock();
    cPar.trace_G = EigenDecomp_Zeroed(G, U, eval, 0);
    cPar.time_eigen += minutes_since(t0);

    // null model (as the main -lmm track)
    CalcUtX(U, W, UtW);
    CalcUtX(U, Y, UtY);
    gsl_vector_view UtY_col = gsl_matrix_column(UtY, 0);
    CalcLambda('L', eval, UtW, &UtY_col.vector, cPar.l_min, cPar.l_max, cPar.n_region,
               cPar.l_mle_null, cPar.logl_mle_H0);
    CalcLmmVgVeBeta(eval, UtW, &UtY_col.vector, cPar.l_mle_null, cPar.vg_mle_null,
                    cPar.ve_mle_null, beta, se_beta);
    CalcLambda('R', eval, UtW, &UtY_col.vector, cPar.l_min, cPar.l_max, cPar.n_region,
               cPar.l_remle_null, cPar.logl_remle_H0);
    CalcLmmVgVeBeta(eval, UtW, &UtY_col.vector, cPar.l_remle_null, cPar.vg_remle_null,
                    cPar.ve_remle_null, beta, se_beta);
    const bool remle_failed =
        std::isnan(cPar.logl_remle_H0) || std::isnan(cPar.l_remle_null);
    const bool mle_failed = std::isnan(cPar.logl_mle_H0) || std::isnan(cPar.l_mle_null);
    const int a = cPar.a_mode;
    const bool uses_remle = !(a == M_LMM2 || a == M_LMM3);
    const bool uses_mle = !(a == M_LMM1);
    if ((remle_failed && uses_remle) || (mle_failed && uses_mle)) {
      warning_msg("LOCO chromosome " << C.chr << ": the null model could not be fitted "
                  "(REML lambda " << cPar.l_remle_null << ", ML lambda "
                  << cPar.l_mle_null << "); chromosome skipped");
      loco_out << C.chr << "\t" << pc << "\t" << p - pc
               << "\tskipped: null model failed" << endl;
      continue;
    }
    check_lmm_null(a, cPar.l_remle_null, cPar.l_mle_null, cPar.l_min, cPar.l_max);
    CalcPve(eval, UtW, &UtY_col.vector, cPar.l_remle_null, cPar.trace_G, cPar.pve_null,
            cPar.pve_se_null);
    if (remle_failed) {
      cPar.pve_null = nan("");
      cPar.pve_se_null = nan("");
    }
    loco_out << C.chr << "\t" << pc << "\t" << p - pc << "\tok\t" << scientific
             << setprecision(6) << cPar.l_remle_null << "\t" << cPar.l_mle_null << "\t"
             << cPar.logl_remle_H0 << "\t" << cPar.logl_mle_H0 << "\t"
             << cPar.vg_remle_null << "\t" << cPar.ve_remle_null << "\t"
             << cPar.pve_null << "\t" << cPar.pve_se_null << endl;
    loco_out.unsetf(ios_base::floatfield);

    // tests of the chromosome's SNPs
    LMM cLmm;
    cLmm.CopyFromParam(cPar);
    vector<string> rs(pc);
    for (size_t k = 0; k < pc; k++)
      rs[k] = cPar.snpInfo[C.snps[k]].rs_number;
    if (plink)
      cLmm.AnalyzePlinkRows(U, eval, UtW, &UtY_col.vector, r.rows, src.n_bit(), rs);
    else
      cLmm.AnalyzeBimbamLines(U, eval, UtW, &UtY_col.vector, r.lines, rs, src.file());
    enforce(cLmm.sumStat.size() == pc);
    for (size_t k = 0; k < pc; k++) {
      res[C.snps[k]] = cLmm.sumStat[k];
      done[C.snps[k]] = 1;
    }
    time_UtX += cLmm.time_UtX;
    time_opt += cLmm.time_opt;
  }
  if (cPar.results)
    cPar.results->loco_table = loco_mem.str();
  else
    loco_file_out.close();
  checks_set_context("");

  // one *.assoc.txt in genotype-file order with the SNPs of the tested chromosomes
  LMM cOut;
  cOut.CopyFromParam(cPar);
  cOut.setGWASnps.clear();
  cOut.sumStat.clear();
  for (size_t t = 0; t < done.size(); ++t) {
    if (!done[t])
      continue;
    cOut.setGWASnps.insert(cPar.snpInfo[t].rs_number);
    cOut.sumStat.push_back(res[t]);
  }
  if (cOut.setGWASnps.empty())
    cOut.setGWASnps.insert(""); // no rows (an empty set would mean "every SNP")
  cOut.WriteFiles();
  cPar.time_UtX = time_UtX;
  cPar.time_opt = time_opt;
  // the null-model log values differ per chromosome: see <prefix>.loco.txt
  cPar.l_mle_null = cPar.l_remle_null = nan("");
  cPar.logl_mle_H0 = cPar.logl_remle_H0 = nan("");
  cPar.vg_mle_null = cPar.ve_mle_null = cPar.vg_remle_null = cPar.ve_remle_null = nan("");
  cPar.pve_null = cPar.pve_se_null = nan("");
  cPar.beta_mle_null.clear();
  cPar.se_beta_mle_null.clear();
  cPar.beta_remle_null.clear();
  cPar.se_beta_remle_null.clear();
  if (src.reopened())
    gemma::out() << "## LOCO: the genotype file was read " << src.reopened() + 2 << " times"
         << endl;

  gsl_matrix_safe_free(Xk);
  gsl_matrix_safe_free(S);
  gsl_matrix_safe_free(Sc);
  gsl_matrix_safe_free(G);
  gsl_matrix_safe_free(U);
  gsl_vector_safe_free(eval);
  gsl_matrix_safe_free(UtW);
  gsl_matrix_safe_free(UtY);
  gsl_vector_safe_free(beta);
  gsl_vector_safe_free(se_beta);
}
