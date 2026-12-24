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

#ifndef __WIDV_H__
#define __WIDV_H__

// Residual weights (-widv): individual i has residual variance tau^-1 w_i,
//   Var(y) = tau^-1 (lambda K + D),  D = diag(w).
// GEMMA whitens with D^-1/2: K* = D^-1/2 K D^-1/2 is eigendecomposed (K* = U E U'),
// and the data are rotated with (D^-1/2 U)', so that the rotated covariance is
// tau^-1 (lambda E + I), as without weights.

#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"

// K <- D^-1/2 K D^-1/2 (in place)
void widv_whiten_kinship(gsl_matrix *K, const gsl_vector *w);
// rows of the eigenvectors U of K*: U <- D^-1/2 U, so that U' X = (D^-1/2 U)' X
void widv_scale_eigenvectors(gsl_matrix *U, const gsl_vector *w);

#endif
