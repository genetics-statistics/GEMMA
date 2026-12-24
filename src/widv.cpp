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

#include <cmath>

#include "widv.h"

// v10a: moved here from gemma.cpp (behaviour of v0.98.5, refactor only)
void widv_whiten_kinship(gsl_matrix *K, const gsl_vector *w) {
  for (size_t i = 0; i < K->size1; i++) {
    const double wi = gsl_vector_get(w, i);
    for (size_t j = i; j < K->size2; j++) {
      const double wj = gsl_vector_get(w, j);
      double d = gsl_matrix_get(K, i, j);
      if (wi <= 0 || wj <= 0) {
        d = 0;
      } else {
        d /= std::sqrt(wi * wj);
      }
      gsl_matrix_set(K, i, j, d);
      if (j != i) {
        gsl_matrix_set(K, j, i, d);
      }
    }
  }
}

void widv_scale_eigenvectors(gsl_matrix *U, const gsl_vector *w) {
  for (size_t i = 0; i < U->size1; i++) {
    double wi = gsl_vector_get(w, i);
    if (wi <= 0) {
      wi = 0;
    } else {
      wi = std::sqrt(wi);
    }
    gsl_vector_view Urow = gsl_matrix_row(U, i);
    gsl_vector_scale(&Urow.vector, wi);
  }
}
