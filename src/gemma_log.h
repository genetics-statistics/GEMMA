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

// One logging sink for GEMMA's messages (library layer, 1.1). Code writes to
// gemma::out() (progress and results: stdout of the command line) and gemma::err()
// (warnings, notes, errors: stderr). The command line gets std::cout and std::cerr
// themselves, so its output is byte for byte what it was. A library caller installs
// a callback per stream instead (the R package: Rprintf / REprintf); text then
// arrives in pieces, flushed at every std::endl or explicit flush.
//
// Builds with -DGEMMA_NO_STDIO (the R package) never reference std::cout or std::cerr:
// without a callback the text is discarded.

#ifndef __GEMMA_LOG_H__
#define __GEMMA_LOG_H__

#include <cstddef>
#include <ostream>

namespace gemma {

std::ostream &out();
std::ostream &err();

// text, length, user context. Called with the text of one flush (may hold several
// lines or part of one). nullptr: back to the standard streams.
typedef void (*LogCallback)(const char *text, size_t n, void *context);
void set_log_callbacks(LogCallback out_fn, LogCallback err_fn, void *context);

} // namespace gemma

#endif
