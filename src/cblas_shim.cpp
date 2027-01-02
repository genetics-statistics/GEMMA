/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2027, Xiang Zhou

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

// CBLAS on top of a Fortran BLAS (library layer, 1.1, A6).
//
// GEMMA calls CBLAS (cblas_dgemm directly; GSL's gsl_blas_* call cblas_*). R supplies
// a Fortran BLAS ($(BLAS_LIBS): R's reference BLAS, OpenBLAS, MKL, Accelerate, ...)
// but no CBLAS symbols. This file defines the double-precision CBLAS functions that
// GEMMA's computations use as thin wrappers over the Fortran routines, so that the R
// package computes with whatever BLAS R was built with. Every other cblas_* symbol
// (single precision, complex, rarely used routines) comes from GSL's own gslcblas,
// linked after this file as the fallback.
//
// Row-major calls (GSL always uses CblasRowMajor) are mapped to the column-major
// Fortran routines on the transposed problem, which gives the same arithmetic.
//
// Compiled only with -DGEMMA_CBLAS_SHIM (the R package). With
// -DGEMMA_CBLAS_SHIM_PREFIX the functions are named gemma_shim_cblas_* instead, so
// that the unit tests can compare them with the CBLAS of a command-line build.

#if defined(GEMMA_CBLAS_SHIM) || defined(GEMMA_CBLAS_SHIM_PREFIX)

#include <cstddef>

#include "gsl/gsl_cblas.h"

#ifdef GEMMA_CBLAS_SHIM_PREFIX
#define SHIM(name) gemma_shim_##name
#else
#define SHIM(name) name
#endif

// Fortran BLAS, with the hidden string lengths of gfortran (and R's FCONE)
typedef size_t fclen;
extern "C" {
void dgemm_(const char *ta, const char *tb, const int *m, const int *n, const int *k,
            const double *alpha, const double *a, const int *lda, const double *b,
            const int *ldb, const double *beta, double *c, const int *ldc, fclen, fclen);
void dgemv_(const char *t, const int *m, const int *n, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy, fclen);
void dsymv_(const char *uplo, const int *n, const double *alpha, const double *a,
            const int *lda, const double *x, const int *incx, const double *beta,
            double *y, const int *incy, fclen);
void dtrmv_(const char *uplo, const char *t, const char *diag, const int *n,
            const double *a, const int *lda, double *x, const int *incx, fclen, fclen,
            fclen);
void dtrsv_(const char *uplo, const char *t, const char *diag, const int *n,
            const double *a, const int *lda, double *x, const int *incx, fclen, fclen,
            fclen);
void dger_(const int *m, const int *n, const double *alpha, const double *x,
           const int *incx, const double *y, const int *incy, double *a, const int *lda);
void dsyr_(const char *uplo, const int *n, const double *alpha, const double *x,
           const int *incx, double *a, const int *lda, fclen);
void dsyr2_(const char *uplo, const int *n, const double *alpha, const double *x,
            const int *incx, const double *y, const int *incy, double *a, const int *lda,
            fclen);
void dsyrk_(const char *uplo, const char *t, const int *n, const int *k,
            const double *alpha, const double *a, const int *lda, const double *beta,
            double *c, const int *ldc, fclen, fclen);
void dsyr2k_(const char *uplo, const char *t, const int *n, const int *k,
             const double *alpha, const double *a, const int *lda, const double *b,
             const int *ldb, const double *beta, double *c, const int *ldc, fclen, fclen);
void dsymm_(const char *side, const char *uplo, const int *m, const int *n,
            const double *alpha, const double *a, const int *lda, const double *b,
            const int *ldb, const double *beta, double *c, const int *ldc, fclen, fclen);
void dtrmm_(const char *side, const char *uplo, const char *ta, const char *diag,
            const int *m, const int *n, const double *alpha, const double *a,
            const int *lda, double *b, const int *ldb, fclen, fclen, fclen, fclen);
void dtrsm_(const char *side, const char *uplo, const char *ta, const char *diag,
            const int *m, const int *n, const double *alpha, const double *a,
            const int *lda, double *b, const int *ldb, fclen, fclen, fclen, fclen);
double ddot_(const int *n, const double *x, const int *incx, const double *y,
             const int *incy);
double dnrm2_(const int *n, const double *x, const int *incx);
double dasum_(const int *n, const double *x, const int *incx);
int idamax_(const int *n, const double *x, const int *incx);
void daxpy_(const int *n, const double *alpha, const double *x, const int *incx,
            double *y, const int *incy);
void dcopy_(const int *n, const double *x, const int *incx, double *y, const int *incy);
void dscal_(const int *n, const double *alpha, double *x, const int *incx);
void dswap_(const int *n, double *x, const int *incx, double *y, const int *incy);
void drot_(const int *n, double *x, const int *incx, double *y, const int *incy,
           const double *c, const double *s);
}

namespace {
const char *trans(enum CBLAS_TRANSPOSE t) { return t == CblasNoTrans ? "N" : "T"; }
const char *flip(enum CBLAS_TRANSPOSE t) { return t == CblasNoTrans ? "T" : "N"; }
const char *uplo(enum CBLAS_UPLO u, bool row) {
  return (u == CblasUpper) != row ? "U" : "L"; // row-major: the other triangle
}
const char *side(enum CBLAS_SIDE s, bool row) { return (s == CblasLeft) != row ? "L" : "R"; }
const char *diag(enum CBLAS_DIAG d) { return d == CblasUnit ? "U" : "N"; }
} // namespace

extern "C" {

// ---- Level 1 ----
double SHIM(cblas_ddot)(const int N, const double *X, const int incX, const double *Y,
                        const int incY) {
  return ddot_(&N, X, &incX, Y, &incY);
}
double SHIM(cblas_dnrm2)(const int N, const double *X, const int incX) {
  return dnrm2_(&N, X, &incX);
}
double SHIM(cblas_dasum)(const int N, const double *X, const int incX) {
  return dasum_(&N, X, &incX);
}
CBLAS_INDEX SHIM(cblas_idamax)(const int N, const double *X, const int incX) {
  return N > 0 ? (CBLAS_INDEX)(idamax_(&N, X, &incX) - 1) : 0; // CBLAS: 0-based
}
void SHIM(cblas_daxpy)(const int N, const double alpha, const double *X, const int incX,
                       double *Y, const int incY) {
  daxpy_(&N, &alpha, X, &incX, Y, &incY);
}
void SHIM(cblas_dcopy)(const int N, const double *X, const int incX, double *Y,
                       const int incY) {
  dcopy_(&N, X, &incX, Y, &incY);
}
void SHIM(cblas_dscal)(const int N, const double alpha, double *X, const int incX) {
  dscal_(&N, &alpha, X, &incX);
}
void SHIM(cblas_dswap)(const int N, double *X, const int incX, double *Y,
                       const int incY) {
  dswap_(&N, X, &incX, Y, &incY);
}
void SHIM(cblas_drot)(const int N, double *X, const int incX, double *Y, const int incY,
                      const double c, const double s) {
  drot_(&N, X, &incX, Y, &incY, &c, &s);
}

// ---- Level 2 ----
void SHIM(cblas_dgemv)(const enum CBLAS_ORDER order, const enum CBLAS_TRANSPOSE TransA,
                       const int M, const int N, const double alpha, const double *A,
                       const int lda, const double *X, const int incX, const double beta,
                       double *Y, const int incY) {
  if (order == CblasColMajor)
    dgemv_(trans(TransA), &M, &N, &alpha, A, &lda, X, &incX, &beta, Y, &incY, 1);
  else
    dgemv_(flip(TransA), &N, &M, &alpha, A, &lda, X, &incX, &beta, Y, &incY, 1);
}
void SHIM(cblas_dsymv)(const enum CBLAS_ORDER order, const enum CBLAS_UPLO Uplo,
                       const int N, const double alpha, const double *A, const int lda,
                       const double *X, const int incX, const double beta, double *Y,
                       const int incY) {
  dsymv_(uplo(Uplo, order == CblasRowMajor), &N, &alpha, A, &lda, X, &incX, &beta, Y,
         &incY, 1);
}
void SHIM(cblas_dtrmv)(const enum CBLAS_ORDER order, const enum CBLAS_UPLO Uplo,
                       const enum CBLAS_TRANSPOSE TransA, const enum CBLAS_DIAG Diag,
                       const int N, const double *A, const int lda, double *X,
                       const int incX) {
  const bool row = order == CblasRowMajor;
  dtrmv_(uplo(Uplo, row), row ? flip(TransA) : trans(TransA), diag(Diag), &N, A, &lda, X,
         &incX, 1, 1, 1);
}
void SHIM(cblas_dtrsv)(const enum CBLAS_ORDER order, const enum CBLAS_UPLO Uplo,
                       const enum CBLAS_TRANSPOSE TransA, const enum CBLAS_DIAG Diag,
                       const int N, const double *A, const int lda, double *X,
                       const int incX) {
  const bool row = order == CblasRowMajor;
  dtrsv_(uplo(Uplo, row), row ? flip(TransA) : trans(TransA), diag(Diag), &N, A, &lda, X,
         &incX, 1, 1, 1);
}
void SHIM(cblas_dger)(const enum CBLAS_ORDER order, const int M, const int N,
                      const double alpha, const double *X, const int incX, const double *Y,
                      const int incY, double *A, const int lda) {
  if (order == CblasColMajor)
    dger_(&M, &N, &alpha, X, &incX, Y, &incY, A, &lda);
  else
    dger_(&N, &M, &alpha, Y, &incY, X, &incX, A, &lda);
}
void SHIM(cblas_dsyr)(const enum CBLAS_ORDER order, const enum CBLAS_UPLO Uplo,
                      const int N, const double alpha, const double *X, const int incX,
                      double *A, const int lda) {
  dsyr_(uplo(Uplo, order == CblasRowMajor), &N, &alpha, X, &incX, A, &lda, 1);
}
void SHIM(cblas_dsyr2)(const enum CBLAS_ORDER order, const enum CBLAS_UPLO Uplo,
                       const int N, const double alpha, const double *X, const int incX,
                       const double *Y, const int incY, double *A, const int lda) {
  dsyr2_(uplo(Uplo, order == CblasRowMajor), &N, &alpha, X, &incX, Y, &incY, A, &lda, 1);
}

// ---- Level 3 ----
void SHIM(cblas_dgemm)(const enum CBLAS_ORDER Order, const enum CBLAS_TRANSPOSE TransA,
                       const enum CBLAS_TRANSPOSE TransB, const int M, const int N,
                       const int K, const double alpha, const double *A, const int lda,
                       const double *B, const int ldb, const double beta, double *C,
                       const int ldc) {
  if (Order == CblasColMajor)
    dgemm_(trans(TransA), trans(TransB), &M, &N, &K, &alpha, A, &lda, B, &ldb, &beta, C,
           &ldc, 1, 1);
  else // C' = B' A'
    dgemm_(trans(TransB), trans(TransA), &N, &M, &K, &alpha, B, &ldb, A, &lda, &beta, C,
           &ldc, 1, 1);
}
void SHIM(cblas_dsyrk)(const enum CBLAS_ORDER Order, const enum CBLAS_UPLO Uplo,
                       const enum CBLAS_TRANSPOSE Trans, const int N, const int K,
                       const double alpha, const double *A, const int lda,
                       const double beta, double *C, const int ldc) {
  const bool row = Order == CblasRowMajor;
  dsyrk_(uplo(Uplo, row), row ? flip(Trans) : trans(Trans), &N, &K, &alpha, A, &lda,
         &beta, C, &ldc, 1, 1);
}
void SHIM(cblas_dsyr2k)(const enum CBLAS_ORDER Order, const enum CBLAS_UPLO Uplo,
                        const enum CBLAS_TRANSPOSE Trans, const int N, const int K,
                        const double alpha, const double *A, const int lda,
                        const double *B, const int ldb, const double beta, double *C,
                        const int ldc) {
  const bool row = Order == CblasRowMajor;
  dsyr2k_(uplo(Uplo, row), row ? flip(Trans) : trans(Trans), &N, &K, &alpha, A, &lda, B,
          &ldb, &beta, C, &ldc, 1, 1);
}
void SHIM(cblas_dsymm)(const enum CBLAS_ORDER Order, const enum CBLAS_SIDE Side,
                       const enum CBLAS_UPLO Uplo, const int M, const int N,
                       const double alpha, const double *A, const int lda, const double *B,
                       const int ldb, const double beta, double *C, const int ldc) {
  const bool row = Order == CblasRowMajor;
  if (!row)
    dsymm_(side(Side, false), uplo(Uplo, false), &M, &N, &alpha, A, &lda, B, &ldb, &beta,
           C, &ldc, 1, 1);
  else
    dsymm_(side(Side, true), uplo(Uplo, true), &N, &M, &alpha, A, &lda, B, &ldb, &beta, C,
           &ldc, 1, 1);
}
void SHIM(cblas_dtrmm)(const enum CBLAS_ORDER Order, const enum CBLAS_SIDE Side,
                       const enum CBLAS_UPLO Uplo, const enum CBLAS_TRANSPOSE TransA,
                       const enum CBLAS_DIAG Diag, const int M, const int N,
                       const double alpha, const double *A, const int lda, double *B,
                       const int ldb) {
  const bool row = Order == CblasRowMajor;
  if (!row)
    dtrmm_(side(Side, false), uplo(Uplo, false), trans(TransA), diag(Diag), &M, &N, &alpha,
           A, &lda, B, &ldb, 1, 1, 1, 1);
  else
    dtrmm_(side(Side, true), uplo(Uplo, true), trans(TransA), diag(Diag), &N, &M, &alpha,
           A, &lda, B, &ldb, 1, 1, 1, 1);
}
void SHIM(cblas_dtrsm)(const enum CBLAS_ORDER Order, const enum CBLAS_SIDE Side,
                       const enum CBLAS_UPLO Uplo, const enum CBLAS_TRANSPOSE TransA,
                       const enum CBLAS_DIAG Diag, const int M, const int N,
                       const double alpha, const double *A, const int lda, double *B,
                       const int ldb) {
  const bool row = Order == CblasRowMajor;
  if (!row)
    dtrsm_(side(Side, false), uplo(Uplo, false), trans(TransA), diag(Diag), &M, &N, &alpha,
           A, &lda, B, &ldb, 1, 1, 1, 1);
  else
    dtrsm_(side(Side, true), uplo(Uplo, true), trans(TransA), diag(Diag), &N, &M, &alpha,
           A, &lda, B, &ldb, 1, 1, 1, 1);
}

} // extern "C"

#endif
