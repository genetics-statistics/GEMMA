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

// One block-streaming interface to the genotypes (v07): BIMBAM mean genotype files
// (gzipped or not) and PLINK .bed files. Used by the relatedness matrix (-gk), LMM,
// mvLMM, -loco all and BSLMM. The reader only does I/O: it returns the raw data of a
// block of SNPs (BIMBAM lines, .bed rows) in file order; each consumer converts them with
// its own conversion (bimbam_line_to_x, plink_row_to_x, kin_bimbam, ...), so values and
// error messages stay those of v0.98.5. A further format (VCF/BCF, BGEN, ...) would add a
// reader with the same block interface and a conversion to dosages.

#ifndef __GENO_READER_H__
#define __GENO_READER_H__

#include <fstream>
#include <functional>
#include <string>
#include <vector>

#include "gzstream.h"

// Raw genotypes of a block of SNPs.
struct GenoBlock {
  std::vector<size_t> t;           // file index (line or .bed row) of each SNP
  std::vector<std::string> lines;  // BIMBAM: the raw lines
  std::vector<unsigned char> rows; // PLINK: n_bit bytes per SNP
  size_t size() const { return t.size(); }
  void clear() {
    t.clear();
    lines.clear();
    rows.clear();
  }
};

class GenoReader {
public:
  // file_bfile non-empty: PLINK <file_bfile>.bed; else the BIMBAM file file_geno.
  // ni_total: individuals in the file (the .fam/phenotype rows).
  GenoReader(const std::string &file_geno, const std::string &file_bfile, size_t ni_total);
  ~GenoReader();
  GenoReader(const GenoReader &) = delete;
  GenoReader &operator=(const GenoReader &) = delete;

  bool plink() const { return plink_; }
  size_t n_bit() const { return n_bit_; } // bytes per .bed row
  const char *file() const { return file_.c_str(); }

  // Sequential streaming. Fills b with the next up to `max` SNPs t (in file order,
  // t < n_snps) for which take(t, line) is true (line: the raw BIMBAM line, or nullptr
  // for PLINK), and returns their number (0 at the end). BIMBAM lines are read only up
  // to the last SNP that can be taken (last_t, inclusive). progress: label for the
  // progress bar ("" = none).
  size_t next(size_t max, size_t n_snps, size_t last_t,
              const std::function<bool(size_t, const std::string *)> &take, GenoBlock &b,
              const char *progress = "Reading SNPs");

  // Random access: the SNPs ts[from, to) (file indices) into b (BIMBAM: going back
  // re-reads the file from the start).
  void read(const std::vector<size_t> &ts, size_t from, size_t to, GenoBlock &b);
  size_t reopened() const { return reopened_; }

private:
  void open_bimbam();
  void bimbam_line(size_t t, std::string &line); // line t (sequential, reopens if needed)

  bool plink_;
  std::string file_;
  size_t ni_total_, n_bit_ = 0;
  std::ifstream bed_;
  igzstream *bimbam_ = nullptr;
  size_t next_line_ = 0; // BIMBAM: index of the next line to read
  size_t next_t_ = 0;    // sequential streaming: next file index to consider
  size_t reopened_ = 0;
};

// Kinship columns (all ni_total individuals; missing values replaced by the SNP mean,
// then centred, as BimbamKin/PlinkKin compute them for -gk 1; standardise: also divided
// by the SNP's standard deviation as for -gk 2). kin_bimbam returns false for a line it
// cannot convert (too few fields, or under -strict a non-number); kin_bimbam_serial then
// reports the error with the v0.98.5 parser.
bool kin_bimbam(const std::string &line, size_t ni_total, bool strict, bool standardise,
                double *x, size_t stride);
void kin_bimbam_serial(const std::string &line, size_t ni_total, const char *infilen,
                       bool standardise, double *x, size_t stride);
void kin_plink(const unsigned char *row, size_t ni_total, bool standardise, double *x,
               size_t stride);

#endif
