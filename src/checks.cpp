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

// Output checks (v09); the rules are listed in checks.h.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <utility>

#include "gsl/gsl_eigen.h"
#include "gsl/gsl_linalg.h"

#include "checks.h"
#include "debug.h"
#include "param.h"

using namespace std;

const char *check_status_name(CheckStatus s) {
  return s == CHECK_OK ? "ok" : s == CHECK_FLAGGED ? "flagged" : "failed";
}

namespace {

// One run-level check category (relatedness matrix, eigenvalues, null model, ...): how
// often it was checked (e.g. once per LOCO chromosome), counts by status, and the
// details of each check.
struct RunItem {
  string category;
  size_t n = 0, count[3] = {0, 0, 0};
  vector<pair<CheckStatus, string>> details;
};

// Counts of the run: SNP results by status, reasons by status (in first-seen order),
// result files, and the run-level checks.
struct Tally {
  size_t n = 0, files = 0, count[3] = {0, 0, 0};
  vector<pair<string, size_t>> reasons[3];
  vector<RunItem> run;
  string context; // e.g. "chromosome 3" while -loco all fits chromosome 3
  vector<string> conditioning; // reasons of the last check_conditioning (flagged)
  string collinear_info;       // condition number of W'W above COND_INFO (#175): columns
  // ML lambda at l_max (v10a): per-SNP ML fits and null-model ML fits, and how many hit it
  size_t ml_snps = 0, ml_snps_lmax = 0, null_ml = 0, null_ml_lmax = 0;
  void reason(CheckStatus s, const string &r) {
    for (auto &x : reasons[s])
      if (x.first == r) {
        x.second++;
        return;
      }
    reasons[s].push_back(make_pair(r, (size_t)1));
  }
};

// Text after the counts of the l_max note (no "="; one line). Wording from the v10a study.
const char *const ML_BOUND_NOTE_TEXT =
    ". With a centred relatedness matrix and an intercept the ML likelihood can keep rising"
    " up to -lmax, so the LRT and score results are those at -lmax. In simulations (v10) of"
    " small samples the Wald test (-lmm 1, REML) stayed closest to nominal, the LRT was"
    " somewhat liberal and the score test conservative with less power. Use -lmm 1 for small"
    " samples (manual: Small samples, ML lambda at -lmax).";

Tally &tally() {
  static Tally t;
  return t;
}

void note(CheckStatus &worst, CheckStatus s, vector<string> &reasons, const string &r) {
  if (s > worst)
    worst = s;
  reasons.push_back(r);
}

bool at_lmax(double l, double l_max) {
  return std::isfinite(l) && l >= l_max * (1.0 - LAMBDA_RTOL) && l <= l_max * (1.0 + LAMBDA_RTOL);
}

// lambda: finite and in [l_min, l_max] up to the optimiser's tolerance; at a bound: flagged
// ("lambda at l_min" / "lambda at l_max"; one reason "lambda at bound" in v09)
void check_lambda(double l, double l_min, double l_max, const char *name,
                  CheckStatus &worst, vector<string> &reasons) {
  if (!std::isfinite(l))
    note(worst, CHECK_FAILED, reasons, string(name) + " not finite");
  else if (l < l_min * (1.0 - LAMBDA_RTOL) || l > l_max * (1.0 + LAMBDA_RTOL))
    note(worst, CHECK_FAILED, reasons, string(name) + " outside [l_min, l_max]");
  else if (l <= l_min * (1.0 + LAMBDA_RTOL))
    note(worst, CHECK_FLAGGED, reasons, "lambda at l_min");
  else if (l >= l_max * (1.0 - LAMBDA_RTOL))
    note(worst, CHECK_FLAGGED, reasons, "lambda at l_max");
}

// p-value: in [0, 1] or nan; 0 flagged (underflow); nan counted by the caller
void check_p(double p, CheckStatus &worst, vector<string> &reasons) {
  if (std::isnan(p))
    return;
  if (!(p >= 0.0 && p <= 1.0))
    note(worst, CHECK_FAILED, reasons, "p outside [0, 1]");
  else if (p == 0.0)
    note(worst, CHECK_FLAGGED, reasons, "p = 0");
}

string with_commas(size_t v) {
  string s = to_string(v);
  for (int i = (int)s.size() - 3; i > 0; i -= 3)
    s.insert(i, ",");
  return s;
}

void record_run(const string &category, CheckStatus s, const string &detail) {
  Tally &t = tally();
  RunItem *it = nullptr;
  for (auto &x : t.run)
    if (x.category == category)
      it = &x;
  if (!it) {
    t.run.push_back(RunItem());
    it = &t.run.back();
    it->category = category;
  }
  it->n++;
  it->count[s]++;
  it->details.push_back(make_pair(s, t.context.empty() ? detail : t.context + ": " + detail));
}

// reasons of the last conditioning check: at least flagged
void add_conditioning(CheckStatus &worst, vector<string> &reasons) {
  for (auto &r : tally().conditioning)
    note(worst, CHECK_FLAGGED, reasons, r);
}

bool is_flag_reason(const string &r) {
  return r == "lambda at l_min" || r == "lambda at l_max" || r == "p = 0" ||
         r == "covariates nearly collinear" ||
         r == "phenotype residual tiny";
}

} // namespace

CheckStatus check_lmm_snp(const SUMSTAT &st, int a_mode, double l_min, double l_max,
                          vector<string> &reasons) {
  CheckStatus worst = CHECK_OK;
  const bool remle = a_mode == 1 || a_mode == 4;
  const bool mle = a_mode == 2 || a_mode == 4 || a_mode == 9;
  const bool beta_se = !(a_mode == 2 || a_mode == 9);
  bool any_nan = false;
  if (beta_se) {
    if (std::isnan(st.beta) || std::isnan(st.se))
      any_nan = true;
    else if (!std::isfinite(st.beta))
      note(worst, CHECK_FAILED, reasons, "beta not finite");
    if (!std::isnan(st.se) && !(std::isfinite(st.se) && st.se >= 0.0))
      note(worst, CHECK_FAILED, reasons, "se negative or infinite");
  }
  if (remle && !std::isnan(st.lambda_remle))
    check_lambda(st.lambda_remle, l_min, l_max, "lambda", worst, reasons);
  if (mle && !std::isnan(st.lambda_mle)) {
    check_lambda(st.lambda_mle, l_min, l_max, "lambda", worst, reasons);
    Tally &t = tally();
    t.ml_snps++;
    if (at_lmax(st.lambda_mle, l_max))
      t.ml_snps_lmax++;
  }
  if (remle) {
    any_nan = any_nan || std::isnan(st.lambda_remle) || std::isnan(st.p_wald);
    check_p(st.p_wald, worst, reasons);
  }
  if (mle) {
    any_nan = any_nan || std::isnan(st.lambda_mle) || std::isnan(st.p_lrt);
    check_p(st.p_lrt, worst, reasons);
  }
  if (a_mode == 3 || a_mode == 4) {
    any_nan = any_nan || std::isnan(st.p_score);
    check_p(st.p_score, worst, reasons);
  }
  if (any_nan)
    note(worst, CHECK_FAILED, reasons, "nan result");
  add_conditioning(worst, reasons);
  // the same reason twice (e.g. both lambdas at a bound) counts once
  vector<string> u;
  for (auto &r : reasons) {
    bool seen = false;
    for (auto &x : u)
      seen = seen || x == r;
    if (!seen)
      u.push_back(r);
  }
  reasons.swap(u);
  return worst;
}

CheckStatus check_mvlmm_snp(const MPHSUMSTAT &st, int a_mode, size_t n_ph,
                            vector<string> &reasons) {
  CheckStatus worst = CHECK_OK;
  bool any_nan = false;
  for (double b : st.v_beta) {
    if (std::isnan(b))
      any_nan = true;
    else if (!std::isfinite(b))
      note(worst, CHECK_FAILED, reasons, "beta not finite");
  }
  // Vbeta: upper triangle by rows; the diagonal entries are variances
  size_t c = 0;
  bool bad_var = false;
  for (size_t i = 0; i < n_ph; i++)
    for (size_t j = i; j < n_ph; j++, c++) {
      if (c >= st.v_Vbeta.size())
        break;
      double v = st.v_Vbeta[c];
      if (std::isnan(v))
        any_nan = true;
      else if (!std::isfinite(v) || (i == j && v < 0.0))
        bad_var = true;
    }
  if (bad_var)
    note(worst, CHECK_FAILED, reasons, "se negative or infinite");
  if (a_mode == 1 || a_mode == 4) {
    any_nan = any_nan || std::isnan(st.p_wald);
    check_p(st.p_wald, worst, reasons);
  }
  if (a_mode == 2 || a_mode == 4) {
    any_nan = any_nan || std::isnan(st.p_lrt);
    check_p(st.p_lrt, worst, reasons);
  }
  if (a_mode == 3 || a_mode == 4) {
    any_nan = any_nan || std::isnan(st.p_score);
    check_p(st.p_score, worst, reasons);
  }
  if (any_nan)
    note(worst, CHECK_FAILED, reasons, "nan result");
  add_conditioning(worst, reasons);
  return worst;
}

CheckStatus check_kinship(const gsl_matrix *K, const string &what) {
  size_t bad = 0;
  for (size_t i = 0; i < K->size1; i++) {
    const double *row = gsl_matrix_const_ptr(K, i, 0);
    for (size_t j = 0; j < K->size2; j++)
      if (!std::isfinite(row[j]))
        bad++;
  }
  CheckStatus s = bad ? CHECK_FAILED : CHECK_OK;
  ostringstream m;
  m << K->size1 << " x " << K->size2;
  if (bad)
    m << ", " << with_commas(bad) << " entries not finite";
  record_run(what, s, m.str());
  return s;
}

CheckStatus check_eigenvalues(const gsl_vector *eval, const string &what) {
  size_t bad = 0, neg = 0;
  double mx = -INFINITY, mn = INFINITY;
  for (size_t i = 0; i < eval->size; i++) {
    double v = gsl_vector_get(eval, i);
    if (!std::isfinite(v)) {
      bad++;
      continue;
    }
    mx = max(mx, v);
    mn = min(mn, v);
  }
  for (size_t i = 0; i < eval->size; i++) {
    double v = gsl_vector_get(eval, i);
    if (std::isfinite(v) && v < -EIG_NEG_RTOL * max(mx, 0.0))
      neg++;
  }
  CheckStatus s = bad ? CHECK_FAILED : neg ? CHECK_FLAGGED : CHECK_OK;
  ostringstream m;
  m << eval->size << " values, largest " << mx << ", smallest " << mn;
  if (bad)
    m << ", " << bad << " not finite";
  if (neg)
    m << ", " << neg << " below -" << EIG_NEG_RTOL << " x largest";
  record_run(what, s, m.str());
  return s;
}

CheckStatus check_lambda_null(double lambda, double l_min, double l_max,
                              const string &what) {
  CheckStatus s = CHECK_OK;
  vector<string> r;
  if (std::isnan(lambda))
    note(s, CHECK_FAILED, r, "not fitted");
  else
    check_lambda(lambda, l_min, l_max, "lambda", s, r);
  add_conditioning(s, r);
  ostringstream m;
  m << lambda;
  for (auto &x : r)
    m << ", " << x;
  record_run(what, s, m.str());
  return s;
}

CheckStatus check_psd(const vector<double> &upper, size_t d, const string &what) {
  CheckStatus s = CHECK_OK;
  ostringstream m;
  if (upper.size() < d * (d + 1) / 2) {
    record_run(what, CHECK_FAILED, "not estimated");
    return CHECK_FAILED;
  }
  gsl_matrix *A = gsl_matrix_alloc(d, d);
  size_t c = 0;
  bool finite = true;
  for (size_t i = 0; i < d; i++)
    for (size_t j = i; j < d; j++, c++) {
      finite = finite && std::isfinite(upper[c]);
      gsl_matrix_set(A, i, j, upper[c]);
      gsl_matrix_set(A, j, i, upper[c]);
    }
  if (!finite) {
    s = CHECK_FLAGGED;
    m << "not finite";
  } else {
    gsl_vector *ev = gsl_vector_alloc(d);
    gsl_eigen_symm_workspace *w = gsl_eigen_symm_alloc(d);
    gsl_eigen_symm(A, ev, w);
    gsl_eigen_symm_free(w);
    double mx = gsl_vector_max(ev), mn = gsl_vector_min(ev);
    gsl_vector_free(ev);
    if (mn < -EIG_NEG_RTOL * max(mx, 0.0)) {
      s = CHECK_FLAGGED;
      m << "not positive semi-definite, ";
    }
    m << "eigenvalues " << mn << " to " << mx;
  }
  gsl_matrix_free(A);
  record_run(what, s, m.str());
  return s;
}

void check_lmm_null(int a_mode, double l_remle, double l_mle, double l_min, double l_max) {
  if (a_mode != 2 && a_mode != 3 && a_mode != 9)
    check_lambda_null(l_remle, l_min, l_max, "null model lambda (REML)");
  if (a_mode != 1 && a_mode != 5) {
    check_lambda_null(l_mle, l_min, l_max, "null model lambda (ML)");
    Tally &t = tally();
    t.null_ml++;
    if (at_lmax(l_mle, l_max))
      t.null_ml_lmax++;
  }
}

// #175: the columns of W with the largest weights in the eigenvector of the smallest
// eigenvalue of A (W'W with unit-length columns): weight >= 0.3 x the largest, at most 5.
// One line in the end-of-run summary (stderr and log); the status and the results are not changed.
static string collinear_columns_info(const gsl_matrix *A0, double cond) {
  const size_t c = A0->size1;
  gsl_matrix *A = gsl_matrix_alloc(c, c), *V = gsl_matrix_alloc(c, c);
  gsl_matrix_memcpy(A, A0);
  gsl_vector *ev = gsl_vector_alloc(c);
  gsl_eigen_symmv_workspace *w = gsl_eigen_symmv_alloc(c);
  gsl_eigen_symmv(A, ev, V, w);
  gsl_eigen_symmv_free(w);
  size_t k = gsl_vector_min_index(ev);
  double vmax = 0.0;
  for (size_t j = 0; j < c; j++)
    vmax = max(vmax, fabs(gsl_matrix_get(V, j, k)));
  vector<pair<double, size_t>> wt;
  for (size_t j = 0; j < c; j++)
    if (fabs(gsl_matrix_get(V, j, k)) >= 0.3 * vmax)
      wt.push_back(make_pair(-fabs(gsl_matrix_get(V, j, k)), j));
  sort(wt.begin(), wt.end());
  if (wt.size() > 5)
    wt.resize(5);
  vector<size_t> cols;
  for (auto &x : wt)
    cols.push_back(x.second + 1);
  sort(cols.begin(), cols.end());
  gsl_vector_free(ev);
  gsl_matrix_free(V);
  gsl_matrix_free(A);
  ostringstream m;
  m << "covariates: the condition number of W'W (unit-length columns) is " << cond
    << ", above " << COND_INFO << "; the most collinear covariate columns (-c) are column"
    << (cols.size() > 1 ? "s " : " ");
  for (size_t i = 0; i < cols.size(); i++)
    m << (i == 0 ? "" : i + 1 == cols.size() ? " and " : ", ") << cols[i];
  m << ". Results are not flagged below " << COND_MAX << " (in high-precision checks they"
    << " kept their printed digits at this conditioning, #175); removing or combining"
    << " these columns makes the fit more robust";
  return m.str();
}

CheckStatus check_conditioning(const gsl_matrix *W, const gsl_matrix *Y) {
  const size_t n = W->size1, c = W->size2;
  Tally &t = tally();
  t.conditioning.clear();
  // W'W with unit-length columns: condition number from its eigenvalues
  double cond = 0.0;
  if (c > 0 && n >= c) {
    gsl_matrix *A = gsl_matrix_alloc(c, c);
    vector<double> norm(c, 0.0);
    for (size_t j = 0; j < c; j++)
      for (size_t i = 0; i < n; i++)
        norm[j] += gsl_matrix_get(W, i, j) * gsl_matrix_get(W, i, j);
    for (size_t a = 0; a < c; a++)
      for (size_t b = a; b < c; b++) {
        double v = 0.0;
        for (size_t i = 0; i < n; i++)
          v += gsl_matrix_get(W, i, a) * gsl_matrix_get(W, i, b);
        v = norm[a] > 0 && norm[b] > 0 ? v / sqrt(norm[a] * norm[b]) : 0.0;
        gsl_matrix_set(A, a, b, v);
        gsl_matrix_set(A, b, a, v);
      }
    gsl_matrix *A0 = gsl_matrix_alloc(c, c); // gsl_eigen_symm overwrites A
    gsl_matrix_memcpy(A0, A);
    gsl_vector *ev = gsl_vector_alloc(c);
    gsl_eigen_symm_workspace *w = gsl_eigen_symm_alloc(c);
    gsl_eigen_symm(A, ev, w);
    gsl_eigen_symm_free(w);
    double mx = gsl_vector_max(ev), mn = gsl_vector_min(ev);
    cond = mn > 0 ? mx / mn : INFINITY;
    if (cond > COND_INFO && t.collinear_info.empty())
      t.collinear_info = collinear_columns_info(A0, cond);
    gsl_vector_free(ev);
    gsl_matrix_free(A0);
    gsl_matrix_free(A);
  }
  // y'y / y'P_W y for each phenotype column (the largest): the residual of y after W, by
  // Householder QR (Q'y below the first c entries), which keeps its own digits
  double ratio = 0.0;
  if (n > c) {
    gsl_matrix *QR = gsl_matrix_alloc(n, c);
    gsl_vector *tau = gsl_vector_alloc(c > 0 ? c : 1), *r = gsl_vector_alloc(n);
    if (c > 0) {
      gsl_matrix_memcpy(QR, W);
      gsl_linalg_QR_decomp(QR, tau);
    }
    for (size_t k = 0; k < Y->size2; k++) {
      gsl_matrix_get_col(r, Y, k);
      double yy = 0.0, res = 0.0;
      for (size_t i = 0; i < n; i++)
        yy += gsl_vector_get(r, i) * gsl_vector_get(r, i);
      if (c > 0)
        gsl_linalg_QR_QTvec(QR, tau, r);
      for (size_t i = c; i < n; i++)
        res += gsl_vector_get(r, i) * gsl_vector_get(r, i);
      if (yy > 0)
        ratio = max(ratio, res > 0 ? yy / res : INFINITY);
    }
    gsl_vector_free(r);
    gsl_vector_free(tau);
    gsl_matrix_free(QR);
  }
  CheckStatus s = CHECK_OK;
  vector<string> reasons;
  if (cond > COND_MAX)
    note(s, CHECK_FLAGGED, reasons, "covariates nearly collinear");
  if (ratio > COND_MAX)
    note(s, CHECK_FLAGGED, reasons, "phenotype residual tiny");
  ostringstream m;
  m << "condition number of W'W " << cond << ", y'y / y'P_W y " << ratio;
  for (auto &x : reasons)
    m << ", " << x;
  if (s != CHECK_OK)
    m << ": every result of this fit flagged (digits lost; see the manual)";
  record_run("numerical conditioning", s, m.str());
  t.conditioning = reasons;
  return s;
}

CheckStatus check_conditioning(const gsl_matrix *W, const gsl_vector *y) {
  gsl_matrix *Y = gsl_matrix_alloc(y->size, 1); // y may be a column view (stride > 1)
  gsl_matrix_set_col(Y, 0, y);
  CheckStatus s = check_conditioning(W, Y);
  gsl_matrix_free(Y);
  return s;
}

CheckFile::CheckFile(const string &path, bool write) : out(nullptr) {
  tally().files++;
  if (!write)
    return;
  ofstream *f = new ofstream(path.c_str());
  enforce_msg(*f, ("cannot write " + path).c_str());
  *f << "chr\trs\tps\tstatus\treasons" << endl;
  out = f;
}

CheckFile::~CheckFile() { delete out; }

void CheckFile::add(const string &chr, const string &rs, long ps, CheckStatus s,
                    const vector<string> &reasons) {
  Tally &t = tally();
  t.n++;
  t.count[s]++;
  if (s != CHECK_OK) {
    // the summary counts each reason under its own status ("lambda at l_min/l_max", "p = 0", ...)
    // are the flagged ones), so a failed SNP adds its failed reasons only
    for (auto &r : reasons) {
      if ((s == CHECK_FLAGGED) == is_flag_reason(r))
        t.reason(s, r);
    }
  }
  if (out) {
    *out << chr << "\t" << rs << "\t" << ps << "\t" << check_status_name(s) << "\t";
    if (reasons.empty())
      *out << "-";
    for (size_t i = 0; i < reasons.size(); i++)
      *out << (i ? "; " : "") << reasons[i];
    *out << "\n";
  }
}

void checks_reset() { tally() = Tally(); }

void checks_set_context(const string &context) { tally().context = context; }

vector<string> checks_conditioning() { return tally().conditioning; }

void checks_set_conditioning(const vector<string> &reasons) {
  tally().conditioning = reasons;
}

string checks_snp_summary() {
  const Tally &t = tally();
  ostringstream m;
  m << "checks: " << with_commas(t.n) << " SNPs";
  if (t.files > 1)
    m << " in " << t.files << " result files";
  m << "; ok " << with_commas(t.count[CHECK_OK]);
  const char *names[3] = {"ok", "flagged", "failed"};
  for (int s = CHECK_FLAGGED; s <= CHECK_FAILED; s++) {
    m << "; " << names[s] << " " << with_commas(t.count[s]);
    if (!t.reasons[s].empty()) {
      m << " (";
      for (size_t i = 0; i < t.reasons[s].size(); i++)
        m << (i ? ", " : "") << t.reasons[s][i].first << ": "
          << with_commas(t.reasons[s][i].second);
      m << ")";
    }
  }
  return m.str();
}

// One line when an ML lambda is at l_max (v10a): with a centred relatedness matrix (K 1 = 0)
// and an intercept, the ML log-likelihood grows like 1/2 log(lambda) for large lambda, so its
// maximum over [l_min, l_max] can be the bound itself. No "=" in it (log readers).
string checks_ml_bound_note() {
  const Tally &t = tally();
  if (t.null_ml_lmax == 0 && t.ml_snps_lmax == 0)
    return "";
  ostringstream m;
  m << "checks: note: ML lambda at l_max (-lmax) for ";
  if (t.null_ml_lmax > 0) {
    m << "the null model";
    if (t.null_ml > 1)
      m << " in " << with_commas(t.null_ml_lmax) << " of " << with_commas(t.null_ml)
        << " fits";
    if (t.ml_snps_lmax > 0)
      m << " and ";
  }
  if (t.ml_snps_lmax > 0)
    m << with_commas(t.ml_snps_lmax) << " of " << with_commas(t.ml_snps) << " SNPs";
  m << ML_BOUND_NOTE_TEXT;
  return m.str();
}

void write_checks_summary(ostream &out) {
  const Tally &t = tally();
  for (auto &it : t.run) {
    out << "## checks: " << it.category << ": ";
    if (it.n == 1) {
      out << check_status_name(it.details[0].first) << " (" << it.details[0].second << ")"
          << endl;
      continue;
    }
    out << it.n << " checked; ok " << it.count[CHECK_OK] << "; flagged "
        << it.count[CHECK_FLAGGED] << "; failed " << it.count[CHECK_FAILED];
    size_t shown = 0;
    for (auto &d : it.details)
      if (d.first != CHECK_OK && shown++ < 10)
        out << (shown == 1 ? " (" : "; ") << check_status_name(d.first) << ": " << d.second;
    if (shown)
      out << (shown > 10 ? "; ..." : "") << ")";
    out << endl;
  }
  if (!t.collinear_info.empty())
    out << "## " << t.collinear_info << endl;
  if (t.files > 0)
    out << "## " << checks_snp_summary() << endl;
  const string note = checks_ml_bound_note();
  if (!note.empty())
    out << "## " << note << endl;
}
