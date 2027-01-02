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

// Inputs in memory (library layer, 1.1). A library caller registers a text source
// under a name ("mem:geno", "mem:pheno", ...) and passes that name where the command
// line takes a file name (-g, -p, -c, -k, -a, -epm, -emu, ...). Every reader that
// opens the name (igzstream, used for genotypes, phenotypes, kinship and annotation;
// gemma::itextstream, used where GEMMA reads plain files with std::ifstream) then
// reads lines generated from the caller's data instead of a file. Nothing is written
// to disk, and the data pass through exactly the parsers and filters (-miss, -maf,
// -r2, -hwe, -notsnp, ...) that files pass through, so a library run and a command
// line run on the same numbers give the same results.
//
// Lines are generated on demand (one SNP at a time for genotypes), so a genotype
// matrix is never held twice as text. Numbers are printed with 17 significant
// digits, which read back as the same double; NaN is printed as NA (missing).

#ifndef __GEMMA_MEMFS_H__
#define __GEMMA_MEMFS_H__

#include <cstddef>
#include <fstream>
#include <istream>
#include <memory>
#include <streambuf>
#include <string>
#include <vector>

namespace gemma {

// A text file as a sequence of lines (without the '\n').
class TextSource {
public:
  virtual ~TextSource() {}
  virtual size_t lines() const = 0;
  virtual void line(size_t i, std::string &out) const = 0;
};

// Registry of in-memory files (names are matched exactly). Not thread safe: register
// before a run, clear after it.
void memfs_register(const std::string &name, std::shared_ptr<const TextSource> src);
void memfs_clear();
std::shared_ptr<const TextSource> memfs_find(const std::string &name);
bool memfs_exists(const std::string &name);

// Reads the text of a source in chunks (the buffer of an igzstream or itextstream).
class MemReader {
public:
  explicit MemReader(std::shared_ptr<const TextSource> src) : src_(src) {}
  // Copies up to max bytes into dst; returns the number copied (0 at the end).
  size_t read(char *dst, size_t max);

private:
  std::shared_ptr<const TextSource> src_;
  size_t next_ = 0;   // next line
  std::string cur_;   // current line + '\n'
  size_t off_ = 0;    // bytes of cur_ already read
};

// Plain-text input stream: the in-memory file if `name` is registered, else the file
// (std::filebuf; the same behaviour as std::ifstream, including failbit when the file
// cannot be opened).
class itextstream : public std::istream {
public:
  explicit itextstream(const char *name,
                       std::ios_base::openmode mode = std::ios_base::in);
  ~itextstream();
  void close();

private:
  class MemBuf;
  std::filebuf file_;
  std::unique_ptr<MemBuf> mem_;
};

// ---- Sources built from the caller's data (pointers must stay valid while used) ----

// Number formatting used by all sources: 17 significant digits, "NA" for NaN.
void append_number(std::string &s, double d);

// BIMBAM mean genotypes: x is n x p, column-major (x[i + j * n] = dosage of individual
// i at SNP j; NaN = missing). One line per SNP: "rs,allele1,allele0,x_1j,...,x_nj".
std::shared_ptr<TextSource> bimbam_source(size_t n, size_t p, const double *x,
                                          const std::vector<std::string> &rs,
                                          const std::vector<std::string> &allele1,
                                          const std::vector<std::string> &allele0);

// A numeric matrix as whitespace-separated text, one row per line (phenotypes,
// covariates, relatedness matrix). a is nrow x ncol, column-major; NaN = NA.
std::shared_ptr<TextSource> matrix_source(size_t nrow, size_t ncol, const double *a);

// Lines given as strings (annotation, -epm parameter file, -emu log line, ...).
std::shared_ptr<TextSource> lines_source(std::vector<std::string> lines);

} // namespace gemma

#endif
