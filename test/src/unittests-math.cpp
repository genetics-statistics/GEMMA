#include <catch2/catch.hpp>
#include <iostream>
#include <fenv.h>

#include <algorithm>
#include <limits>
#include <numeric>

#include "debug.h"
#include "mathfunc.h"
#include "fastblas.h"
#include "fastopenblas.h"
#include "param.h"
#include "gemma_io.h"
#include <cstring>
#include <random>
#include "gemma.h"

using namespace std;

TEST_CASE("calcPab", "[math]") {
  REQUIRE(GetabIndex(1,1,3) == 0);
  REQUIRE(GetabIndex(1,2,3) == 1);
  REQUIRE(GetabIndex(1,3,3) == 2);
  REQUIRE(GetabIndex(2,2,3) == 5);
  REQUIRE(GetabIndex(2,3,3) == 6);
  REQUIRE(GetabIndex(3,3,3) == 9);
  REQUIRE(GetabIndex(2,1,3) == 1); // reverse
}

TEST_CASE( "Math functions", "[math]" ) {
  debug_set_debug_mode(true);
  debug_set_no_check_mode(false);
  debug_set_strict_mode(true);
  double data[] = { 2,-1, 0,
                   -1, 2,-1,
                    0,-1, 2};
  gsl_matrix *m = gsl_matrix_alloc(3,3);
  copy(data, data+9, m->data);
  REQUIRE( isMatrixPositiveDefinite(m) );
  REQUIRE( isMatrixSymmetric(m) );
  // REQUIRE( checkMatrixEigen(m,0.001) );

  double data1[] = {1.0,0,0,
                    0,3.0,0,
                    0,0,2.0};
  copy(data1, data1+9, m->data);
  REQUIRE( isMatrixPositiveDefinite(m) );
  // REQUIRE( checkMatrixEigen(m) );

  double data2[] = {1,1,1,
                    1,1,1,
                    1,1,0.5};
  copy(data2, data2+9, m->data);
  REQUIRE( !isMatrixPositiveDefinite(m));
  // REQUIRE( !checkMatrixEigen(m) );

  double data3[] = {1.0,  0,  0,
                    3.0,3.0,  0,
                      0,  0,2.0};
  copy(data3, data3+9, m->data);
  REQUIRE( !isMatrixPositiveDefinite(m) );
  REQUIRE( !isMatrixSymmetric(m) );
  // REQUIRE( checkMatrixEigen(m) );

  // ---- NaN checks
  vector<double> v = {1.0, 2.0};
  // REQUIRE (!isnan(std::accumulate(v.begin(), v.end(), 0)));
  vector<double> v2 = {1.0, 2.0, std::numeric_limits<double>::quiet_NaN()};
  REQUIRE (isnan(v2[2]));
  REQUIRE(has_nan(v2));
  // test minus nan
  vector<double> v3 = {1.0, 2.0, -std::numeric_limits<double>::quiet_NaN()};
  REQUIRE (isnan(v3[2]));
  REQUIRE(has_nan(v3));
}

TEST_CASE("cblas_dgemm", "[math]") {
   double *A, *B, *C;
   int m, n, k, i, j;
   double alpha, beta;

   printf ("\n This example computes real matrix C=alpha*A*B+beta*C using \n"
           " Intel(R) MKL function dgemm, where A, B, and  C are matrices and \n"
           " alpha and beta are double precision scalars\n\n");

   m = 2000, k = 200, n = 1000;
   printf (" Initializing data for matrix multiplication C=A*B for matrix \n"
           " A(%ix%i) and matrix B(%ix%i)\n\n", m, k, k, n);
   alpha = 1.0; beta = 0.0;

   printf (" Allocating memory for matrices aligned on 64-byte boundary for better \n"
           " performance \n\n");
   A = (double *)malloc( m*k*sizeof( double ));
   B = (double *)malloc( k*n*sizeof( double ));
   C = (double *)malloc( m*n*sizeof( double ));

   printf (" Intializing matrix data \n\n");
   for (i = 0; i < (m*k); i++) {
     A[i] = (double)(i+1);
   }

   for (i = 0; i < (k*n); i++) {
     B[i] = (double)(-i-1);
   }

   for (i = 0; i < (m*n); i++) {
     C[i] = 0.0;
   }

   printf (" Computing matrix product using Intel(R) MKL dgemm function via CBLAS interface \n\n");
   assert(m==2000);
   assert(k==200);
   assert(n==1000);
   //cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
   //            m, n, k, alpha, A, k, B, n, beta, C, n);
   fast_cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                    m, n, k, alpha, A, k, B, n, beta, C, n);

   REQUIRE(trunc(C[0]) == -2666620100.0 );
   REQUIRE(trunc(C[1]) == -2666640200.0 );
   REQUIRE(trunc(C[2003]) == -10627000400.0 );

}

TEST_CASE("fast_dgemm", "[math]") {
   double *A, *B, *C;
   int m, n, k, i, j;
   double alpha, beta;

   printf ("\n This example computes real matrix C=alpha*A*B+beta*C using \n"
           " Intel(R) MKL function dgemm, where A, B, and  C are matrices and \n"
           " alpha and beta are double precision scalars\n\n");

   m = 2000, k = 200, n = 1000;
   printf (" Initializing data for matrix multiplication C=A*B for matrix \n"
           " A(%ix%i) and matrix B(%ix%i)\n\n", m, k, k, n);
   alpha = 1.0; beta = 0.0;

   printf (" Allocating memory for matrices aligned on 64-byte boundary for better \n"
           " performance \n\n");
   A = (double *)malloc( m*k*sizeof( double ));
   B = (double *)malloc( k*n*sizeof( double ));
   C = (double *)malloc( m*n*sizeof( double ));

   printf (" Intializing matrix data \n\n");
   for (i = 0; i < (m*k); i++) {
     A[i] = (double)(i+1);
   }

   for (i = 0; i < (k*n); i++) {
     B[i] = (double)(-i-1);
   }

   for (i = 0; i < (m*n); i++) {
     C[i] = 0.0;
   }

   printf (" Computing matrix product using Intel(R) MKL dgemm function via CBLAS interface \n\n");
   // cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
   //            m, n, k, alpha, A, k, B, n, beta, C, n);
   // eigenlib_dgemm(const char *TransA, const char *TransB, const double alpha,
   //                const gsl_matrix *A, const gsl_matrix *B, const double beta,
   //                gsl_matrix *C) {
   gsl_matrix *AM = gsl_matrix_safe_alloc(m,k); // rows x cols
   gsl_matrix *BM = gsl_matrix_safe_alloc(k,n);
   gsl_matrix *CM = gsl_matrix_calloc(m,n);

   fast_copy(AM,A);
   fast_copy(BM,B);
   fast_copy(CM,C);
   fast_dgemm("N","N",alpha,AM,BM,beta,CM);
   printf ("\n Computations completed.\n\n");
   A = AM->data;
   B = BM->data;
   C = CM->data;

   REQUIRE(trunc(C[0]) == -2666620100.0 );
   REQUIRE(trunc(C[1]) == -2666640200.0 );
   REQUIRE(trunc(C[2003]) == -10627000400.0 );

}

// The following code is normally disabled as it stops the unit tests!

#ifdef TEST_SIGFPE

#include <stdio.h>
#include <sys/types.h>
#include <unistd.h>
#include <signal.h>

void sighandler(int signum)
{
    printf("Process %d got signal %d\n", getpid(), signum);
    signal(signum, SIG_DFL);
    kill(getpid(), signum);
}

TEST_CASE("NaN handlers", "[math]") {

  signal(SIGFPE, sighandler);
  feenableexcept(FE_INVALID   |
                 FE_DIVBYZERO |
                 FE_OVERFLOW  |
                 FE_UNDERFLOW);
  double dirty = 0.0;
  double nanval= 0.0/dirty;
  printf("Succeeded! dirty=%lf, nanval=%lf\n",dirty,nanval);
}

#endif // TEST_SIGFPE

TEST_CASE("safe_sqrt round-off threshold (#309, decision 2)", "[math]") {
  debug_set_debug_mode(false);
  debug_set_no_check_mode(true);
  // positive arguments: the ordinary square root, however small
  REQUIRE(safe_sqrt(4.0) == 2.0);
  REQUIRE(safe_sqrt(1e-30) == sqrt(1e-30));
  REQUIRE(safe_sqrt(0.0) == 0.0);
  // -1e-12 <= d < 0 is round-off of a true zero: the result is 0
  REQUIRE(safe_sqrt(-1e-30) == 0.0);
  REQUIRE(safe_sqrt(-1e-13) == 0.0);
  REQUIRE(safe_sqrt(-1e-12) == 0.0);
  // anything more negative is nan and counted for the end-of-run warning
  size_t n0 = safe_sqrt_negative_count();
  REQUIRE(std::isnan(safe_sqrt(-2e-12)));
  REQUIRE(std::isnan(safe_sqrt(-1e-6)));
  REQUIRE(std::isnan(safe_sqrt(-5e-4)));  // was sqrt(5e-4) with the 1e-3 rule
  REQUIRE(std::isnan(safe_sqrt(-1.0)));
  REQUIRE(safe_sqrt_negative_count() == n0 + 4);
  REQUIRE(std::isnan(safe_sqrt(nan(""))));
}

// v07: fast exact parser for genotype tokens; must return exactly strtod's value and end
TEST_CASE("geno_strtod equals strtod", "[parse]") {
  std::vector<std::string> toks = {"0", "1", "2", "0.0", "1.000", "2.", ".5", "0.5", "0.1",
    "0.123", "1.999", "-0", "-1.25", "+2", "0.333333333333333", "123456789012345",
    "9007199254740993", "0.1234567890123456789", "1e-3", "1E2", "nan", "inf", "0x1A",
    "NA", "", ".", "-", "1.2.3", "12abc", "00012", "0.000001", "1234.5678"};
  std::mt19937_64 r(42);
  for (int k = 0; k < 20000; ++k) {
    const int digits = 1 + r() % 17, frac = r() % 12;
    std::string s = std::to_string(r() % 1000000000000000000ULL).substr(0, digits);
    if (frac) {
      std::string f = std::to_string(r());
      s += "." + f.substr(0, frac);
    }
    toks.push_back(s);
  }
  for (const auto &t : toks) {
    for (const char *sep : {"", ",", " ", "\t"}) {
      std::string line = t + sep + "7";
      char *e1, *e2;
      const double a = strtod(line.c_str(), &e1);
      const double b = geno_strtod(line.c_str(), &e2);
      INFO("token '" << t << "' sep '" << sep << "'");
      REQUIRE(e1 == e2);
      REQUIRE(std::memcmp(&a, &b, sizeof a) == 0); // bitwise, incl. -0.0 and nan payload
    }
  }
}

// OpenBLAS 0.3.34 known issue (Xiang, 2026-12-20): warn only for the exact combination
// AMD CPU with AVX-512 + OpenBLAS 0.3.34 + OPENBLAS_CORETYPE forcing a non-AVX-512 kernel.
TEST_CASE("OpenBLAS 0.3.34 coretype warning", "[openblas]") {
  const std::string c34 = "OpenBLAS 0.3.34  USE64BITINT DYNAMIC_ARCH NO_AFFINITY Cooperlake MAX_THREADS=128";
  const std::string c33 = "OpenBLAS 0.3.33 DYNAMIC_ARCH NO_AFFINITY Haswell MAX_THREADS=64";
  const std::string c35 = "OpenBLAS 0.3.35 DYNAMIC_ARCH Haswell";
  // the combination
  REQUIRE(openblas_coretype_issue(c34, "Haswell", true, true));
  REQUIRE(openblas_coretype_issue(c34, "ZEN", true, true));
  REQUIRE(openblas_coretype_issue(c34, "sandybridge", true, true));
  // AVX-512 kernels forced: fine
  REQUIRE_FALSE(openblas_coretype_issue(c34, "SkylakeX", true, true));
  REQUIRE_FALSE(openblas_coretype_issue(c34, "COOPERLAKE", true, true));
  REQUIRE_FALSE(openblas_coretype_issue(c34, "SapphireRapids", true, true));
  // nothing forced, or empty
  REQUIRE_FALSE(openblas_coretype_issue(c34, nullptr, true, true));
  REQUIRE_FALSE(openblas_coretype_issue(c34, "", true, true));
  // other versions (0.3.340 is not 0.3.34)
  REQUIRE_FALSE(openblas_coretype_issue(c33, "Haswell", true, true));
  REQUIRE_FALSE(openblas_coretype_issue(c35, "Haswell", true, true));
  REQUIRE_FALSE(openblas_coretype_issue("OpenBLAS 0.3.340 Haswell", "Haswell", true, true));
  REQUIRE_FALSE(openblas_coretype_issue("", "Haswell", true, true));
  // not AMD, or no AVX-512
  REQUIRE_FALSE(openblas_coretype_issue(c34, "Haswell", false, true));
  REQUIRE_FALSE(openblas_coretype_issue(c34, "Haswell", true, false));
}
