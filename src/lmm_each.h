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

#ifndef __LMM_EACH_H__
#define __LMM_EACH_H__

#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"
#include "param.h"

// -n-each (v08): univariate LMM (-lmm 1/2/3/4) for each phenotype column of Y in one run.
// U, eval: eigendecomposition of K; UtW = U'W; W, Y as set up for the LMM (Y: ni_test x
// number of phenotypes). Writes <prefix>.p<col>.assoc.txt per phenotype and
// <prefix>.pheno_null.txt (null model per phenotype).
void LmmEach(PARAM &cPar, const gsl_matrix *U, const gsl_vector *eval, const gsl_matrix *UtW,
             const gsl_matrix *W, const gsl_matrix *Y);

#endif
