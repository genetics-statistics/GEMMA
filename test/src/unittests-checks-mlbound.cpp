// Unit tests of the ML-at-l_max checks (v10a A1, src/checks.cpp): "lambda at bound" is split
// into "lambda at l_min" and "lambda at l_max", and an end-of-run note is written when the
// null-model or a per-SNP ML lambda is at l_max.
#include <catch2/catch.hpp>

#include <sstream>
#include <string>
#include <vector>

#include "checks.h"
#include "param.h"

using namespace std;

static const double LO = 1e-5, HI = 1e5;

static SUMSTAT ok_snp() {
  SUMSTAT s = {0.25, 0.1, 0.8, 0.7, 0.012, 0.011, 0.013, -120.5};
  return s;
}

static bool has(const vector<string> &r, const string &x) {
  for (auto &y : r)
    if (y == x)
      return true;
  return false;
}

static string summary() {
  ostringstream o;
  write_checks_summary(o);
  return o.str();
}

TEST_CASE("checks: lambda at l_min and at l_max are separate reasons", "[checks][mlbound]") {
  checks_reset();
  vector<string> r;
  SUMSTAT s = ok_snp();
  s.lambda_remle = LO;
  REQUIRE(check_lmm_snp(s, 1, LO, HI, r) == CHECK_FLAGGED);
  REQUIRE(has(r, "lambda at l_min"));
  REQUIRE(!has(r, "lambda at bound"));
  r.clear();
  s = ok_snp();
  s.lambda_mle = HI * (1 - 1e-7); // within the optimiser's tolerance
  REQUIRE(check_lmm_snp(s, 2, LO, HI, r) == CHECK_FLAGGED);
  REQUIRE(has(r, "lambda at l_max"));
  r.clear();
  s.lambda_remle = LO; // REML at l_min and ML at l_max: two reasons
  REQUIRE(check_lmm_snp(s, 4, LO, HI, r) == CHECK_FLAGGED);
  REQUIRE(r.size() == 2);
  REQUIRE(has(r, "lambda at l_min"));
  REQUIRE(has(r, "lambda at l_max"));
  checks_reset();
}

TEST_CASE("checks: the summary counts l_min and l_max separately", "[checks][mlbound]") {
  checks_reset();
  {
    CheckFile f("", false);
    vector<string> r;
    SUMSTAT s = ok_snp();
    f.add("1", "rs1", 1, check_lmm_snp(s, 4, LO, HI, r), r);
    r.clear();
    s.lambda_remle = LO;
    f.add("1", "rs2", 2, check_lmm_snp(s, 4, LO, HI, r), r);
    r.clear();
    s = ok_snp();
    s.lambda_mle = HI;
    f.add("1", "rs3", 3, check_lmm_snp(s, 4, LO, HI, r), r);
  }
  REQUIRE(checks_snp_summary() == "checks: 3 SNPs; ok 1; flagged 2 (lambda at l_min: 1, "
                                  "lambda at l_max: 1); failed 0");
  checks_reset();
}

TEST_CASE("checks: note when the ML lambda is at l_max", "[checks][mlbound]") {
  checks_reset();
  {
    CheckFile f("", false);
    vector<string> r;
    SUMSTAT s = ok_snp();
    s.lambda_mle = HI;
    for (int i = 0; i < 3; i++) {
      r.clear();
      f.add("1", "rs", i, check_lmm_snp(s, 4, LO, HI, r), r);
    }
    r.clear();
    s = ok_snp();
    f.add("1", "rs", 9, check_lmm_snp(s, 4, LO, HI, r), r);
  }
  check_lmm_null(4, 0.8, HI, LO, HI);
  string out = summary();
  INFO(out);
  REQUIRE(out.find("## checks: null model lambda (ML): flagged (100000, lambda at l_max)") !=
          string::npos);
  const size_t k = out.find("## checks: note: ML lambda at l_max");
  REQUIRE(k != string::npos);
  const string note = out.substr(k, out.find('\n', k) - k);
  REQUIRE(note.find("null model") != string::npos);
  REQUIRE(note.find("3 of 4 SNPs") != string::npos);
  REQUIRE(note.find("-lmm 1") != string::npos);
  REQUIRE(note.find('=') == string::npos); // log readers take "key = value" lines
  checks_reset();
}

TEST_CASE("checks: no note for REML at l_max or ML at l_min", "[checks][mlbound]") {
  checks_reset();
  {
    CheckFile f("", false);
    vector<string> r;
    SUMSTAT s = ok_snp();
    s.lambda_remle = HI; // REML at l_max (h2 near 1): flagged, but no ML note
    s.lambda_mle = LO;
    f.add("1", "rs", 1, check_lmm_snp(s, 4, LO, HI, r), r);
  }
  check_lmm_null(4, HI, LO, LO, HI);
  REQUIRE(summary().find("## checks: note:") == string::npos);
  checks_reset();
  // -lmm 1 never fits ML: no note even if the ML column were at l_max
  {
    CheckFile f("", false);
    vector<string> r;
    SUMSTAT s = ok_snp();
    s.lambda_mle = HI;
    f.add("1", "rs", 1, check_lmm_snp(s, 1, LO, HI, r), r);
  }
  check_lmm_null(1, 0.8, HI, LO, HI);
  REQUIRE(summary().find("## checks: note:") == string::npos);
  checks_reset();
}

TEST_CASE("checks: null-model note counts repeated fits", "[checks][mlbound]") {
  checks_reset();
  for (int c = 0; c < 5; c++) // e.g. -loco all, one null model per chromosome
    check_lmm_null(4, 0.8, c < 2 ? HI : 0.9, LO, HI);
  string out = summary();
  INFO(out);
  const size_t k = out.find("## checks: note: ML lambda at l_max");
  REQUIRE(k != string::npos);
  REQUIRE(out.find("null model in 2 of 5 fits", k) != string::npos);
  checks_reset();
}
