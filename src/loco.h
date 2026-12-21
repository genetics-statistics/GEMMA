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

#ifndef __LOCO_H__
#define __LOCO_H__

#include "gsl/gsl_matrix.h"
#include "param.h"

// Built-in leave-one-chromosome-out LMM (-loco all, v06): every chromosome in one run.
// Y (ni_test x 1) and W (ni_test x n_cvt) as set up for the univariate LMM.
void LocoAll(PARAM &cPar, const gsl_matrix *Y, const gsl_matrix *W);

#endif
