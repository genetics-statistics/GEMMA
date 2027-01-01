/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2017, Xiang Zhou
    Copyright © 2017, Peter Carbonetto
    Copyright © 2017-2020, Pjotr Prins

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

#include <algorithm>    // std::min
#include <climits>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <vector>
#include "debug.h"
#include "mathfunc.h"
#include <string.h>
#include "fastblas.h"

const char *FastblasTrans = "T";
const char *FastblasNoTrans = "N";

using namespace std;

/*
   Reasonably fast function to copy data from standard C array into
   gsl_matrix. Avoid it for performance critical sections.
*/
gsl_matrix *fast_copy(gsl_matrix *m, const double *mem) {
  auto rows = m->size1;
  auto cols = m->size2;
  if (is_strict_mode()) { // slower correct version
    for (size_t r=0; r<rows; r++) {
      for (size_t c=0; c<cols; c++) {
        gsl_matrix_set(m,r,c,mem[r*cols+c]);
      }
    }
  } else { // faster goes by row
    auto v = gsl_vector_calloc(cols);
    enforce(v); // just to be sure
    for (size_t r=0; r<rows; r++) {
      assert(v->size == cols);
      assert(v->block->size == cols);
      assert(v->stride == 1);
      memcpy(v->block->data,&mem[r*cols],cols*sizeof(double));
      gsl_matrix_set_row(m,r,v);
    }
    gsl_vector_free(v);
  }
  return m;
}

/*
    Helper function fast_cblas_dgemm runs the local dgemm
*/
void fast_cblas_dgemm(const enum CBLAS_ORDER Order,
                      const enum CBLAS_TRANSPOSE TransA,
                      const enum CBLAS_TRANSPOSE TransB,
                      const size_t M,
                      const size_t N,
                      const size_t K,
                      const double alpha,
                      const double *A,
                      const size_t lda,
                      const double *B,
                      const size_t ldb,
                      const double beta,
                      double *C,
                      const size_t ldc) {
#ifndef NDEBUG
  if (is_debug_mode()) {
    #ifdef DISABLED
    size_t i,j;
    printf (" Top left corner of matrix A: \n");
    for (i=0; i<min(M,6); i++) {
      for (j=0; j<min(K,6); j++) {
        printf ("%12.0f", A[j+i*K]);
      }
      printf ("\n");
    }

    printf ("\n Top left corner of matrix B: \n");
    for (i=0; i<min(K,6); i++) {
      for (j=0; j<min(N,6); j++) {
        printf ("%12.0f", B[j+i*N]);
      }
      printf ("\n");
    }

    printf ("\n Top left corner of matrix C: \n");
    for (i=0; i<min(M,6); i++) {
      for (j=0; j<min(N,6); j++) {
        printf ("%12.5G", C[j+i*N]);
      }
      printf ("\n");
    }
    #endif

    gemma::out() << scientific << setprecision(3) << "* RowMajor " << Order << "\t" ;
    gemma::out() << "transA " << TransA << "\t" ;
    gemma::out() << "transB " << TransB << "\t" ;
    gemma::out() << "m " << M << "\t" ;
    gemma::out() << "n " << N << "\t" ;
    gemma::out() << "k " << K << "\n" ;
    gemma::out() << "* lda " << lda << "\t" ;
    gemma::out() << "ldb " << ldb << "\t" ;
    gemma::out() << "ldc " << ldc << "\t" ;
    gemma::out() << "alpha " << alpha << "\t" ;
    gemma::out() << "beta " << beta << "\n" ;
    gemma::out() << "* A03 " << A[3] << "\t" ;
    gemma::out() << "B03 " << B[3] << "\t" ;
    gemma::out() << "C03 " << C[3] << "\t" ;
    gemma::out() << "Asum " << sum(A,M,K) << "\t" ;
    gemma::out() << "Bsum " << sum(B,K,N) << "\n" ;
    gemma::out() << "Csum " << sum(C,M,N) << "\n" ;
  }
#endif // NDEBUG

  // Check for (integer) overflows
  enforce(M>0);
  enforce(N>0);
  enforce(K>0);

  // check_int_mult_overflow(560000,8000); // fails on default int (32-bits)
  check_int_mult_overflow(M,K);
  check_int_mult_overflow(N,K);
  check_int_mult_overflow(M,N);

  cblas_dgemm(Order,TransA,TransB,M,N,K,alpha,A,lda,B,ldb,beta,C,ldc);

#ifndef NDEBUG
  #ifdef DISABLED
  if (is_debug_mode()) {
    printf (" Top left corner of matrix A (cols=k %i, rows=m %i): \n",K,M);
    for (i=0; i<min(M,6); i++) {
      for (j=0; j<min(K,6); j++) {
        printf ("%12.0f", A[j+i*K]);
      }
      printf ("\n");
    }

    printf ("\n Top left corner of matrix B: \n");
    for (i=0; i<min(K,6); i++) {
      for (j=0; j<min(N,6); j++) {
        printf ("%12.0f", B[j+i*N]);
      }
      printf ("\n");
    }

    printf ("\n Top left corner of matrix C: \n");
    for (i=0; i<min(M,6); i++) {
      for (j=0; j<min(N,6); j++) {
      printf ("%12.5G", C[j+i*N]);
      }
      printf ("\n");
    }
  }
  #endif
#endif // NDEBUG
}

/*
    Largest side of one cblas_dgemm block. BLAS takes 32-bit int dimensions
    (#120: 6000 individuals x 560K SNPs overflowed), so every product is split
    into blocks of at most 46340 rows, columns and inner terms; then even the
    product of two sides fits in an int (46340^2 < 2^31). The environment
    variable GEMMA_DGEMM_BLOCK (for tests) forces a smaller block.
*/
static size_t dgemm_block_size() {
  static size_t block = 0;
  if (block == 0) {
    block = 46340;
    const char *e = getenv("GEMMA_DGEMM_BLOCK");
    if (e != NULL && atol(e) > 0 && (size_t)atol(e) < block) {
      block = (size_t)atol(e);
      gemma::err() << "**** INFO: GEMMA_DGEMM_BLOCK=" << block
           << ": matrix products are split into blocks of at most " << block
           << " (testing)" << endl;
    }
  }
  return block;
}

/*
    Helper function fast_cblas_dgemm converts a GEMMA layout to cblas_dgemm,
    in blocks (see dgemm_block_size). A product whose sides all fit in one block
    is a single call, exactly as before. Splitting the inner dimension K changes
    the order of summation (rounding only).
*/
static void fast_cblas_dgemm(const char *TransA, const char *TransB, const double alpha,
                             const gsl_matrix *A, const gsl_matrix *B, const double beta,
                             gsl_matrix *C) {
  // C++ is row-major
  auto transA = (*TransA == 'N' || *TransA == 'n' ? CblasNoTrans : CblasTrans);
  auto transB = (*TransB == 'N' || *TransB == 'n' ? CblasNoTrans : CblasTrans);
  const size_t M   = C->size1;
  const size_t N   = C->size2;
  const size_t MA  = (transA == CblasNoTrans) ? A->size1 : A->size2;
  const size_t NA  = (transA == CblasNoTrans) ? A->size2 : A->size1;
  const size_t MBx = (transB == CblasNoTrans) ? B->size1 : B->size2;
  const size_t NB  = (transB == CblasNoTrans) ? B->size2 : B->size1;

  if (!(M == MA && N == NB && NA == MBx)) {  /* [MxN] = [MAxNA][MBxNB] */
    fail_msg("Range error in dgemm");
  }
  const size_t K = NA;
  enforce(M>0);
  enforce(N>0);
  enforce(K>0);
  // leading dimensions are passed as int and cannot be split
  enforce_msg(A->tda <= (size_t)INT_MAX && B->tda <= (size_t)INT_MAX &&
              C->tda <= (size_t)INT_MAX,
              "matrix row too long for 32-bit BLAS (more than 2^31-1 columns)");

  const size_t bs = dgemm_block_size();
  for (size_t i0 = 0; i0 < M; i0 += bs) {
    const size_t mi = std::min(bs, M - i0);
    for (size_t j0 = 0; j0 < N; j0 += bs) {
      const size_t nj = std::min(bs, N - j0);
      for (size_t k0 = 0; k0 < K; k0 += bs) {
        const size_t kk = std::min(bs, K - k0);
        const double *a = (transA == CblasNoTrans) ? A->data + i0 * A->tda + k0
                                                   : A->data + k0 * A->tda + i0;
        const double *b = (transB == CblasNoTrans) ? B->data + k0 * B->tda + j0
                                                   : B->data + j0 * B->tda + k0;
        double *c = C->data + i0 * C->tda + j0;
        cblas_dgemm(CblasRowMajor, transA, transB, (int)mi, (int)nj, (int)kk,
                    alpha, a, (int)A->tda, b, (int)B->tda,
                    (k0 == 0) ? beta : 1.0, c, (int)C->tda);
      }
    }
  }
}


/*
   Use the fast/supported way to call BLAS dgemm
*/

void fast_dgemm(const char *TransA, const char *TransB, const double alpha,
                const gsl_matrix *A, const gsl_matrix *B, const double beta,
                gsl_matrix *C) {
  fast_cblas_dgemm(TransA,TransB,alpha,A,B,beta,C);

#ifdef DISABLE
  if (is_check_mode()) {
    // ---- validate with original implementation
    gsl_matrix *C1 = gsl_matrix_alloc(C->size1,C->size2);
    eigenlib_dgemm(TransA,TransB,alpha,A,B,beta,C1);
    enforce_msg(gsl_matrix_equal(C,C1),"dgemm outcomes are not equal for fast & eigenlib");
    gsl_matrix_free(C1);
  }
#endif
}

void fast_eigen_dgemm(const char *TransA, const char *TransB, const double alpha,
                      const gsl_matrix *A, const gsl_matrix *B, const double beta,
                      gsl_matrix *C) {
    fast_cblas_dgemm(TransA,TransB,alpha,A,B,beta,C);
}

/*
 *  Inverse in place
 */

#include <gsl/gsl_permutation.h>
// #include <gsl/gsl_linalg.h>

extern "C" {
  int gsl_linalg_LU_invert(const gsl_matrix * LU, const gsl_permutation * p, gsl_matrix * inverse);
  int gsl_linalg_LU_decomp(gsl_matrix * A, gsl_permutation * p, int * signum);
}

void gsl_matrix_inv(gsl_matrix *m)
{
    size_t n=m->size1;

    gsl_matrix *temp1=gsl_matrix_calloc(n,n);
    gsl_matrix_memcpy(temp1,m);

    gsl_permutation *p=gsl_permutation_calloc(n);
    int sign=0;
    gsl_linalg_LU_decomp(temp1,p,&sign);
    gsl_matrix *inverse=gsl_matrix_calloc(n,n);

    gsl_linalg_LU_invert(temp1,p,inverse);
    gsl_matrix_memcpy(m,inverse);

    gsl_permutation_free(p);
    gsl_matrix_free(temp1);
    gsl_matrix_free(inverse);

}

void fast_inverse(gsl_matrix *m) {
    gsl_matrix_inv(m);
}
