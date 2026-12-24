// -precise-cov (v10b B5.2): see precise_cov.h. Stub (tests first); implemented next.
#include "precise_cov.h"

PreciseCov::~PreciseCov() {
  if (A)
    gsl_matrix_free(A);
}

void precise_cov_transform(gsl_matrix *, gsl_matrix *, PreciseCov &) {}

void precise_cov_null_beta(const PreciseCov &, size_t, const gsl_vector *, const gsl_matrix *,
                           const gsl_vector *, double, double, gsl_vector *beta,
                           gsl_vector *se_beta) {
  gsl_vector_set_zero(beta);
  gsl_vector_set_zero(se_beta);
}
