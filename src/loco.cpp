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

#include "debug.h"
#include "fastblas.h"
#include "gemma.h"
#include "gemma_io.h"
#include "gzstream.h"
#include "lapack.h"
#include "lmm.h"
#include "loco.h"
#include "mathfunc.h"

using namespace std;

namespace {

inline bool sep(char c) { return c == ' ' || c == ',' || c == '\t'; }

// -gk 2 scaling of a centred column (BimbamKin/PlinkKin, k_mode 2): var is the sum of
// squares of the non-missing values; missing values count at the mean.
void standardise_column(double mean, double var, size_t n_miss, size_t ni_total, double *x,
                        size_t stride) {
  var += mean * mean * (double)n_miss;
  var /= (double)ni_total;
  var -= mean * mean;
  if (var != 0) {
    const double s = 1.0 / sqrt(var); // gsl_vector_scale(geno, 1.0 / sqrt(geno_var))
    for (size_t i = 0; i < ni_total; ++i)
      x[i * stride] *= s;
  }
}

// Kinship column of one BIMBAM line as BimbamKin (-gk 1) computes it: all ni_total
// individuals, fields split on runs of " ,\t", a field starting with "NA" is missing,
// missing -> mean, then centred. False if the line has too few fields or (strict) a
// field read as 0.0 is not a number; the caller then uses kin_bimbam_serial.
bool kin_bimbam(const string &line, size_t ni_total, bool strict, bool standardise,
                double *x, size_t stride) {
  thread_local vector<unsigned char> miss;
  miss.assign(ni_total, 0);
  const char *p = line.c_str();
  for (int f = 0; f < 3; f++) {
    while (*p && sep(*p))
      p++;
    if (!*p)
      return false;
    while (*p && !sep(*p))
      p++;
  }
  double mean = 0.0, var = 0.0;
  size_t n_miss = 0;
  for (size_t i = 0; i < ni_total; ++i) {
    while (*p && sep(*p))
      p++;
    if (!*p)
      return false;
    const char *t = p;
    while (*p && !sep(*p))
      p++;
    const size_t len = p - t;
    if (len >= 2 && t[0] == 'N' && t[1] == 'A') {
      miss[i] = 1;
      n_miss++;
    } else {
      const double d = geno_strtod(t, NULL);
      if (strict && d == 0.0 && !looks_like_float(t, len))
        return false;
      x[i * stride] = d;
      mean += d;
      var += d * d;
    }
  }
  mean /= (double)(ni_total - n_miss);
  for (size_t i = 0; i < ni_total; ++i) {
    if (miss[i])
      x[i * stride] = mean;
    x[i * stride] += -1.0 * mean; // gsl_vector_add_constant(geno, -1.0 * geno_mean)
  }
  if (standardise)
    standardise_column(mean, var, n_miss, ni_total, x, stride);
  return true;
}

// The same with the code of BimbamKin, for lines kin_bimbam rejects: reports the error.
void kin_bimbam_serial(const string &line, size_t ni_total, const char *infilen,
                       bool standardise, double *x, size_t stride) {
  vector<char> buf(line.begin(), line.end());
  buf.push_back('\0');
  vector<const char *> tokens;
  char *token = strtok_safe2(buf.data(), " ,\t", infilen);
  while (token) {
    tokens.push_back(token);
    token = strtok(NULL, " ,\t");
  }
  size_t k = 3;
  double mean = 0.0, var = 0.0;
  size_t n_miss = 0;
  vector<char> miss(ni_total, 0);
  for (size_t i = 0; i < ni_total; ++i) {
    enforce_str(k < tokens.size(), line + " number of fields");
    const char *field = tokens[k++];
    if (strncmp(field, "NA", 2) == 0) {
      miss[i] = 1;
      n_miss++;
    } else {
      double d = atof(field);
      if (is_strict_mode() && d == 0.0)
        enforce_is_float(std::string(field));
      x[i * stride] = d;
      mean += d;
      var += d * d;
    }
  }
  mean /= (double)(ni_total - n_miss);
  for (size_t i = 0; i < ni_total; ++i) {
    if (miss[i])
      x[i * stride] = mean;
    x[i * stride] += -1.0 * mean;
  }
  if (standardise)
    standardise_column(mean, var, n_miss, ni_total, x, stride);
}

// Kinship column of one .bed row as PlinkKin (-gk 1) computes it.
void kin_plink(const unsigned char *row, size_t ni_total, bool standardise, double *x,
               size_t stride) {
  static const double code_geno[4] = {2.0, -9.0, 1.0, 0.0};
  double mean = 0.0, var = 0.0;
  size_t n_miss = 0;
  for (size_t i = 0; i < ni_total; ++i) {
    const int code = (row[i >> 2] >> (2 * (i & 3))) & 3;
    x[i * stride] = code_geno[code];
    if (code == 1)
      n_miss++;
    else if (code != 3) {
      mean += code_geno[code];
      var += code_geno[code] * code_geno[code];
    }
  }
  mean /= (double)(ni_total - n_miss);
  for (size_t i = 0; i < ni_total; ++i) {
    if (x[i * stride] == -9.0)
      x[i * stride] = mean;
    x[i * stride] += -1.0 * mean;
  }
  if (standardise)
    standardise_column(mean, var, n_miss, ni_total, x, stride);
}

// Sequential access to the lines of a BIMBAM file by line index; going back reopens
// the file.
class BimbamReader {
public:
  explicit BimbamReader(const string &file) : file_(file) { open(); }
  ~BimbamReader() { delete in_; }
  void get(size_t t, string &line) {
    if (t < next_) {
      open();
      reopened_++;
    }
    while (next_ <= t) {
      safeGetline(*in_, line);
      next_++;
    }
  }
  size_t reopened() const { return reopened_; }

private:
  void open() {
    delete in_;
    in_ = new igzstream(file_.c_str(), igzstream::in);
    enforce_msg(*in_, "error reading genotype file");
    next_ = 0;
  }
  string file_;
  igzstream *in_ = nullptr;
  size_t next_ = 0, reopened_ = 0;
};

struct LocoChr {
  string chr;
  vector<size_t> snps; // genotype-file indices t of the tested SNPs, increasing
};

// Raw genotype data of a list of SNPs: BIMBAM lines or .bed rows.
struct RawGeno {
  vector<string> lines;
  vector<unsigned char> rows;
};

class GenoSource {
public:
  GenoSource(const PARAM &cPar) : plink_(!cPar.file_bfile.empty()) {
    if (plink_) {
      file_ = cPar.file_bfile + ".bed";
      bed_.open(file_.c_str(), ios::binary);
      enforce_msg(bed_, "error reading genotype (.bed) file");
      n_bit_ = cPar.ni_total % 4 == 0 ? cPar.ni_total / 4 : cPar.ni_total / 4 + 1;
    } else {
      file_ = cPar.file_geno;
      bimbam_ = new BimbamReader(file_);
    }
  }
  ~GenoSource() { delete bimbam_; }
  bool plink() const { return plink_; }
  size_t n_bit() const { return n_bit_; }
  const char *file() const { return file_.c_str(); }
  size_t reopened() const { return bimbam_ ? bimbam_->reopened() : 0; }
  // raw data of SNPs ts[from, to) (file indices) into r (replacing its content)
  void read(const vector<size_t> &ts, size_t from, size_t to, RawGeno &r) {
    const size_t l = to - from;
    if (plink_) {
      r.rows.resize(l * n_bit_);
      for (size_t k = 0; k < l; k++) {
        bed_.seekg(ts[from + k] * n_bit_ + 3);
        bed_.read(reinterpret_cast<char *>(r.rows.data() + k * n_bit_), n_bit_);
      }
    } else {
      r.lines.resize(l);
      for (size_t k = 0; k < l; k++)
        bimbam_->get(ts[from + k], r.lines[k]);
    }
  }

private:
  bool plink_;
  string file_;
  ifstream bed_;
  size_t n_bit_ = 0;
  BimbamReader *bimbam_ = nullptr;
};

// S += sum of x x^T over the SNPs of r (kinship columns of all ni_total individuals),
// in blocks of K_BATCH_SIZE SNPs; the columns are computed in parallel.
void add_kinship(GenoSource &src, const RawGeno &r, size_t l, size_t ni_total,
                 int nt, bool standardise, gsl_matrix *Xk, gsl_matrix *S) {
  const bool strict = is_strict_mode();
  for (size_t s0 = 0; s0 < l; s0 += Xk->size2) {
    const size_t b = std::min((size_t)Xk->size2, l - s0);
    vector<char> bad(b, 0);
#pragma omp parallel for num_threads(nt) schedule(dynamic, 64) if (nt > 1)
    for (long k = 0; k < (long)b; k++) {
      if (src.plink())
        kin_plink(r.rows.data() + (s0 + k) * src.n_bit(), ni_total, standardise,
                  Xk->data + k, Xk->tda);
      else
        bad[k] = !kin_bimbam(r.lines[s0 + k], ni_total, strict, standardise,
                             Xk->data + k, Xk->tda);
    }
    for (size_t k = 0; k < b; k++)
      if (bad[k])
        kin_bimbam_serial(r.lines[s0 + k], ni_total, src.file(), standardise,
                          Xk->data + k, Xk->tda);
    gsl_matrix_view X = gsl_matrix_submatrix(Xk, 0, 0, ni_total, b);
    fast_eigen_dgemm("N", "T", 1.0, &X.matrix, &X.matrix, 1.0, S);
  }
}

double minutes_since(clock_t t0) {
  return (clock() - t0) / (double(CLOCKS_PER_SEC) * 60.0);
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
      cout << "## LOCO: chromosome " << chr
           << " has no tested SNPs; skipped (#145)" << endl;
  }
  if (runs > chrs.size())
    cout << "## LOCO: the genotype file is not sorted by chromosome; it is read once "
            "more for each chromosome" << endl;

  GenoSource src(cPar);
  const size_t kblock = std::min((size_t)K_BATCH_SIZE, all.size());
  gsl_matrix *Xk = gsl_matrix_safe_alloc(ni_total, kblock);
  gsl_matrix *S = gsl_matrix_safe_alloc(ni_total, ni_total);
  gsl_matrix *Sc = gsl_matrix_safe_alloc(ni_total, ni_total);
  gsl_matrix_set_zero(S);

  // Pass 1: S over all tested SNPs with a chromosome.
  cout << "LOCO: calculating the " << (standardise ? "standardised" : "centred")
       << " relatedness sums over " << all.size() << " SNPs on " << chrs.size()
       << " chromosome(s) ..." << endl;
  clock_t t0 = clock();
  {
    RawGeno r;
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
  ofstream loco_out(loco_file.c_str());
  enforce_msg(loco_out, ("cannot write " + loco_file).c_str());
  loco_out << "chr\tn_test\tn_kin\tstatus\tl_remle\tl_mle\tlogl_remle_H0\tlogl_mle_H0"
           << "\tvg_remle\tve_remle\tpve\tse_pve" << endl;

  vector<SUMSTAT> res(cPar.indicator_snp.size());
  vector<char> done(cPar.indicator_snp.size(), 0);
  double time_UtX = 0.0, time_opt = 0.0;
  const size_t p = all.size();

  for (auto &C : chrs) {
    const size_t pc = C.snps.size();
    cout << "LOCO: chromosome " << C.chr << " (" << pc << " SNPs)" << endl;
    if (p == pc) {
      cout << "## LOCO: chromosome " << C.chr << ": no SNPs on other chromosomes for "
           << "the relatedness matrix; skipped" << endl;
      loco_out << C.chr << "\t" << pc << "\t0\tskipped: no other chromosomes" << endl;
      continue;
    }
    // raw data of the chromosome, used for S_c and for the tests
    RawGeno r;
    t0 = clock();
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

    t0 = clock();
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
  loco_out.close();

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
    cout << "## LOCO: the genotype file was read " << src.reopened() + 2 << " times"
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
