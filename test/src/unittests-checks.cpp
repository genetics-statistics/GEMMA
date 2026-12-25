// Unit tests of the output checks (v09 task 2, src/checks.cpp): every rule with constructed
// inputs. One file per topic, so that merges do not touch other tests' files.
#include <catch2/catch.hpp>

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"

#include "checks.h"
#include "param.h"

using namespace std;

static const double NaN = nan("");
static const double L_MIN = 1e-5, L_MAX = 1e5;

static SUMSTAT good() {
  SUMSTAT s = {0.25, 0.1, 0.8, 0.7, 0.012, 0.011, 0.013, -120.5};
  return s;
}

static CheckStatus lmm(const SUMSTAT &s, int mode, vector<string> &r) {
  r.clear();
  return check_lmm_snp(s, mode, L_MIN, L_MAX, r);
}

static bool has(const vector<string> &r, const string &x) {
  for (auto &y : r)
    if (y == x)
      return true;
  return false;
}

TEST_CASE("checks: ordinary univariate LMM results are ok", "[checks]") {
  vector<string> r;
  for (int mode : {1, 2, 3, 4, 9}) {
    REQUIRE(lmm(good(), mode, r) == CHECK_OK);
    REQUIRE(r.empty());
  }
}

TEST_CASE("checks: lambda at a bound is flagged, outside or not finite failed", "[checks]") {
  vector<string> r;
  SUMSTAT s = good();
  s.lambda_remle = L_MIN;
  REQUIRE(lmm(s, 1, r) == CHECK_FLAGGED);
  REQUIRE(has(r, "lambda at l_min"));
  REQUIRE(lmm(s, 2, r) == CHECK_OK); // -lmm 2 uses lambda_mle only
  s = good();
  s.lambda_mle = L_MAX * (1 - 1e-7); // within the optimiser's tolerance
  REQUIRE(lmm(s, 2, r) == CHECK_FLAGGED);
  s.lambda_remle = L_MIN; // both at l_min: one reason
  s.lambda_mle = L_MIN;
  REQUIRE(lmm(s, 4, r) == CHECK_FLAGGED);
  REQUIRE(r.size() == 1);
  s = good();
  s.lambda_remle = 1.2e-5; // interior maximum close to l_min: ok
  REQUIRE(lmm(s, 1, r) == CHECK_OK);
  s.lambda_remle = 0.5 * L_MIN;
  REQUIRE(lmm(s, 1, r) == CHECK_FAILED);
  REQUIRE(has(r, "lambda outside [l_min, l_max]"));
  s.lambda_remle = INFINITY;
  REQUIRE(lmm(s, 1, r) == CHECK_FAILED);
  REQUIRE(has(r, "lambda not finite"));
}

TEST_CASE("checks: se must be finite and non-negative", "[checks]") {
  vector<string> r;
  SUMSTAT s = good();
  s.se = -0.1;
  REQUIRE(lmm(s, 1, r) == CHECK_FAILED);
  REQUIRE(has(r, "se negative or infinite"));
  s.se = INFINITY;
  REQUIRE(lmm(s, 3, r) == CHECK_FAILED);
  s.se = 0.0;
  REQUIRE(lmm(s, 1, r) == CHECK_OK);
  s.se = -0.1; // -lmm 2 prints no se
  REQUIRE(lmm(s, 2, r) == CHECK_OK);
}

TEST_CASE("checks: p-values in [0, 1]; 0 is flagged", "[checks]") {
  vector<string> r;
  SUMSTAT s = good();
  s.p_wald = 0.0;
  REQUIRE(lmm(s, 1, r) == CHECK_FLAGGED);
  REQUIRE(has(r, "p = 0"));
  s.p_wald = 1.0;
  REQUIRE(lmm(s, 1, r) == CHECK_OK);
  s.p_wald = 1.0 + 1e-12;
  REQUIRE(lmm(s, 1, r) == CHECK_FAILED);
  REQUIRE(has(r, "p outside [0, 1]"));
  s = good();
  s.p_score = -1e-300;
  REQUIRE(lmm(s, 3, r) == CHECK_FAILED);
  REQUIRE(lmm(s, 1, r) == CHECK_OK); // -lmm 1 prints no p_score
}

TEST_CASE("checks: nan in beta, se or p is failed", "[checks]") {
  vector<string> r;
  for (int which = 0; which < 4; which++) {
    SUMSTAT s = good();
    double *v[4] = {&s.beta, &s.se, &s.p_wald, &s.p_lrt};
    *v[which] = NaN;
    REQUIRE(lmm(s, 4, r) == CHECK_FAILED);
    REQUIRE(has(r, "nan result"));
  }
  SUMSTAT s = good();
  s.lambda_remle = s.beta = s.se = s.p_wald = NaN; // failed fit (#308)
  REQUIRE(lmm(s, 1, r) == CHECK_FAILED);
  s = good();
  s.beta = INFINITY;
  REQUIRE(lmm(s, 1, r) == CHECK_FAILED);
  REQUIRE(has(r, "beta not finite"));
}

TEST_CASE("checks: multivariate LMM rules", "[checks]") {
  MPHSUMSTAT m;
  m.v_beta = {0.1, -0.2};
  m.v_Vbeta = {0.01, 0.002, 0.02}; // 11, 12, 22
  m.p_wald = 0.3;
  m.p_lrt = 0.31;
  m.p_score = 0.29;
  vector<string> r;
  REQUIRE(check_mvlmm_snp(m, 4, 2, r) == CHECK_OK);
  m.v_Vbeta[2] = -0.02; // a negative variance
  REQUIRE(check_mvlmm_snp(m, 4, 2, r) == CHECK_FAILED);
  m.v_Vbeta[2] = 0.02;
  m.v_Vbeta[1] = -0.002; // a covariance may be negative
  r.clear();
  REQUIRE(check_mvlmm_snp(m, 4, 2, r) == CHECK_OK);
  m.p_lrt = 0.0;
  r.clear();
  REQUIRE(check_mvlmm_snp(m, 4, 2, r) == CHECK_FLAGGED);
  m.p_lrt = 0.31;
  m.v_beta[0] = NaN;
  r.clear();
  REQUIRE(check_mvlmm_snp(m, 1, 2, r) == CHECK_FAILED);
}

TEST_CASE("checks: relatedness matrix, eigenvalues, null lambda, Vg/Ve", "[checks]") {
  checks_reset();
  gsl_matrix *K = gsl_matrix_alloc(3, 3);
  gsl_matrix_set_identity(K);
  REQUIRE(check_kinship(K, "relatedness matrix") == CHECK_OK);
  gsl_matrix_set(K, 1, 2, NaN);
  REQUIRE(check_kinship(K, "relatedness matrix") == CHECK_FAILED);
  gsl_matrix_free(K);

  gsl_vector *e = gsl_vector_alloc(3);
  gsl_vector_set(e, 0, 2.0);
  gsl_vector_set(e, 1, 1.0);
  gsl_vector_set(e, 2, -1e-12); // round-off of a singular K: ok
  REQUIRE(check_eigenvalues(e, "eigenvalues") == CHECK_OK);
  gsl_vector_set(e, 2, -1e-3); // below -1e-6 x 2: flagged
  REQUIRE(check_eigenvalues(e, "eigenvalues") == CHECK_FLAGGED);
  gsl_vector_set(e, 2, NaN);
  REQUIRE(check_eigenvalues(e, "eigenvalues") == CHECK_FAILED);
  gsl_vector_free(e);

  REQUIRE(check_lambda_null(0.5, L_MIN, L_MAX, "null lambda") == CHECK_OK);
  REQUIRE(check_lambda_null(L_MAX, L_MIN, L_MAX, "null lambda") == CHECK_FLAGGED);
  REQUIRE(check_lambda_null(NaN, L_MIN, L_MAX, "null lambda") == CHECK_FAILED);

  REQUIRE(check_psd({1.0, 0.5, 1.0}, 2, "Vg") == CHECK_OK);
  REQUIRE(check_psd({1.0, 2.0, 1.0}, 2, "Vg") == CHECK_FLAGGED); // eigenvalues -1, 3
  REQUIRE(check_psd({1.0, NaN, 1.0}, 2, "Vg") == CHECK_FLAGGED);

  std::ostringstream o;
  write_checks_summary(o);
  REQUIRE(o.str().find("## checks: relatedness matrix: 2 checked; ok 1; flagged 0; "
                       "failed 1") != string::npos);
  REQUIRE(o.str().find("## checks: Vg: 3 checked; ok 1; flagged 2; failed 0") !=
          string::npos);
}

TEST_CASE("checks: summary line counts SNPs by status and reason", "[checks]") {
  checks_reset();
  {
    CheckFile f("", false);
    vector<string> r;
    SUMSTAT s = good();
    for (int i = 0; i < 997; i++)
      f.add("1", "rs", i, lmm(s, 4, r), r);
    s.lambda_remle = L_MIN;
    f.add("1", "rs", 1, lmm(s, 4, r), r);
    s = good();
    s.p_lrt = 0.0;
    f.add("1", "rs", 2, lmm(s, 4, r), r);
    s.p_wald = NaN; // failed, and p = 0 is not counted under flagged
    f.add("1", "rs", 3, lmm(s, 4, r), r);
  }
  REQUIRE(checks_snp_summary() == "checks: 1,000 SNPs; ok 997; flagged 2 (lambda at l_min: "
                                  "1, p = 0: 1); failed 1 (nan result: 1)");
  checks_reset();
}

// W: intercept + one covariate; y = a + b x + noise
static void fill(gsl_matrix *W, gsl_vector *y, double shift, double collinear) {
  const size_t n = W->size1;
  for (size_t i = 0; i < n; i++) {
    double x = sin(1.0 + i * 0.7), e = cos(2.0 + i * 1.3), d = cos(0.3 + i * 2.1);
    gsl_matrix_set(W, i, 0, 1.0);
    gsl_matrix_set(W, i, 1, x);
    if (W->size2 > 2)
      gsl_matrix_set(W, i, 2, x + collinear * d);
    gsl_vector_set(y, i, shift + 0.5 * x + e);
  }
}

TEST_CASE("checks: numerical conditioning of the covariates and the phenotype", "[checks]") {
  const size_t n = 50;
  gsl_matrix *W2 = gsl_matrix_alloc(n, 2), *W3 = gsl_matrix_alloc(n, 3);
  gsl_vector *y = gsl_vector_alloc(n);
  vector<string> r;
  checks_reset();

  fill(W2, y, 3.0, 0.0); // well conditioned
  REQUIRE(check_conditioning(W2, y) == CHECK_OK);
  REQUIRE(lmm(good(), 4, r) == CHECK_OK);

  fill(W2, y, 1e6, 0.0); // y'y / y'P_W y ~ 1e12: half the digits lost
  REQUIRE(check_conditioning(W2, y) == CHECK_FLAGGED);
  REQUIRE(lmm(good(), 4, r) == CHECK_FLAGGED);
  REQUIRE(has(r, "phenotype residual tiny"));
  REQUIRE(check_lambda_null(0.5, L_MIN, L_MAX, "null model lambda (REML)") == CHECK_FLAGGED);

  fill(W3, y, 3.0, 1e-7); // condition number of W'W ~ 1e14
  REQUIRE(check_conditioning(W3, y) == CHECK_FLAGGED);
  REQUIRE(lmm(good(), 1, r) == CHECK_FLAGGED);
  REQUIRE(has(r, "covariates nearly collinear"));
  REQUIRE(!has(r, "phenotype residual tiny")); // each check replaces the previous one

  fill(W3, y, 3.0, 1e-2); // correlated, but far from the limit
  REQUIRE(check_conditioning(W3, y) == CHECK_OK);
  REQUIRE(lmm(good(), 1, r) == CHECK_OK);

  fill(W3, y, 1e6, 1e-7); // both; a failed SNP stays failed
  REQUIRE(check_conditioning(W3, y) == CHECK_FLAGGED);
  SUMSTAT s = good();
  s.p_wald = NaN;
  REQUIRE(lmm(s, 1, r) == CHECK_FAILED);
  REQUIRE(has(r, "covariates nearly collinear"));
  REQUIRE(has(r, "phenotype residual tiny"));

  checks_reset(); // clears the conditioning state
  REQUIRE(lmm(good(), 4, r) == CHECK_OK);
  gsl_matrix_free(W2);
  gsl_matrix_free(W3);
  gsl_vector_free(y);
}
