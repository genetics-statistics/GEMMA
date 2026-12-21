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

// Block-streaming genotype reader (v07); see geno_reader.h.

#include <cmath>
#include <cstring>
#include <iostream>
#include <regex>
#include <string>
#include <vector>

#include "debug.h"
#include "gemma_io.h"
#include "geno_reader.h"

using namespace std;

GenoReader::GenoReader(const string &file_geno, const string &file_bfile, size_t ni_total)
    : plink_(!file_bfile.empty()), ni_total_(ni_total) {
  if (plink_) {
    file_ = file_bfile + ".bed";
    bed_.open(file_.c_str(), ios::binary);
    enforce_msg(bed_, "error reading genotype (.bed) file");
    n_bit_ = ni_total % 4 == 0 ? ni_total / 4 : ni_total / 4 + 1;
  } else {
    file_ = file_geno;
    open_bimbam();
  }
}

GenoReader::~GenoReader() { delete bimbam_; }

void GenoReader::open_bimbam() {
  delete bimbam_;
  bimbam_ = new igzstream(file_.c_str(), igzstream::in);
  enforce_msg(*bimbam_, "error reading genotype file");
  next_line_ = 0;
}

void GenoReader::bimbam_line(size_t t, string &line) {
  if (t < next_line_) {
    open_bimbam();
    reopened_++;
  }
  while (next_line_ <= t) {
    safeGetline(*bimbam_, line);
    next_line_++;
  }
}

size_t GenoReader::next(size_t max, size_t n_snps, size_t last_t,
                        const function<bool(size_t, const string *)> &take, GenoBlock &b,
                        const char *progress) {
  b.clear();
  const size_t pace = n_snps / 50 > 0 ? n_snps / 50 : 1;
  string line;
  while (next_t_ < n_snps && next_t_ <= last_t && b.size() < max) {
    const size_t t = next_t_++;
    if (progress && *progress && (t % pace == 0 || t == n_snps - 1))
      ProgressBar(progress, t, n_snps - 1);
    if (plink_) {
      if (!take(t, nullptr))
        continue;
      b.rows.resize((b.size() + 1) * n_bit_);
      bed_.seekg(t * n_bit_ + 3); // n_bit, and 3 is the number of magic numbers
      bed_.read(reinterpret_cast<char *>(b.rows.data() + b.size() * n_bit_), n_bit_);
    } else {
      bimbam_line(t, line); // also read SNPs that are not taken
      if (!take(t, &line))
        continue;
      b.lines.push_back(string());
      b.lines.back().swap(line);
    }
    b.t.push_back(t);
  }
  return b.size();
}

void GenoReader::read(const vector<size_t> &ts, size_t from, size_t to, GenoBlock &b) {
  b.clear();
  const size_t l = to - from;
  if (plink_) {
    b.rows.resize(l * n_bit_);
    for (size_t k = 0; k < l; k++) {
      bed_.seekg(ts[from + k] * n_bit_ + 3);
      bed_.read(reinterpret_cast<char *>(b.rows.data() + k * n_bit_), n_bit_);
    }
  } else {
    b.lines.resize(l);
    for (size_t k = 0; k < l; k++)
      bimbam_line(ts[from + k], b.lines[k]);
  }
  b.t.assign(ts.begin() + from, ts.begin() + to);
}

// ---- kinship columns (moved from loco.cpp, v07; unchanged)

namespace {

inline bool sep(char c) { return c == ' ' || c == ',' || c == '\t'; }

// -gk 2 scaling of a centred column (BimbamKin/PlinkKin, k_mode 2): var is the sum of
// squares of the non-missing values; missing values count at the mean.
void standardise_column(double mean, double var, size_t n_miss, size_t ni_total, double *x,
                        size_t stride) {
  var += mean * mean * (double)n_miss;
  var /= (double)ni_total;
  var -= mean * mean;
  if (var != 0) {
    const double s = 1.0 / sqrt(var); // gsl_vector_scale(geno, 1.0 / sqrt(geno_var))
    for (size_t i = 0; i < ni_total; ++i)
      x[i * stride] *= s;
  }
}

} // namespace

// Kinship column of one BIMBAM line as BimbamKin (-gk 1) computes it: all ni_total
// individuals, fields split on runs of " ,\t", a field starting with "NA" is missing,
// missing -> mean, then centred. False if the line has too few fields or (strict) a
// field read as 0.0 is not a number; the caller then uses kin_bimbam_serial.
bool kin_bimbam(const string &line, size_t ni_total, bool strict, bool standardise,
                double *x, size_t stride) {
  thread_local vector<unsigned char> miss;
  miss.assign(ni_total, 0);
  const char *p = line.c_str();
  for (int f = 0; f < 3; f++) {
    while (*p && sep(*p))
      p++;
    if (!*p)
      return false;
    while (*p && !sep(*p))
      p++;
  }
  double mean = 0.0, var = 0.0;
  size_t n_miss = 0;
  for (size_t i = 0; i < ni_total; ++i) {
    while (*p && sep(*p))
      p++;
    if (!*p)
      return false;
    const char *t = p;
    while (*p && !sep(*p))
      p++;
    const size_t len = p - t;
    if (len >= 2 && t[0] == 'N' && t[1] == 'A') {
      miss[i] = 1;
      n_miss++;
    } else {
      const double d = geno_strtod(t, NULL);
      if (strict && d == 0.0 && !looks_like_float(t, len))
        return false;
      x[i * stride] = d;
      mean += d;
      var += d * d;
    }
  }
  mean /= (double)(ni_total - n_miss);
  for (size_t i = 0; i < ni_total; ++i) {
    if (miss[i])
      x[i * stride] = mean;
    x[i * stride] += -1.0 * mean; // gsl_vector_add_constant(geno, -1.0 * geno_mean)
  }
  if (standardise)
    standardise_column(mean, var, n_miss, ni_total, x, stride);
  return true;
}

// The same with the code of BimbamKin, for lines kin_bimbam rejects: reports the error.
void kin_bimbam_serial(const string &line, size_t ni_total, const char *infilen,
                       bool standardise, double *x, size_t stride) {
  vector<char> buf(line.begin(), line.end());
  buf.push_back('\0');
  vector<const char *> tokens;
  char *token = strtok_safe2(buf.data(), " ,\t", infilen);
  while (token) {
    tokens.push_back(token);
    token = strtok(NULL, " ,\t");
  }
  size_t k = 3;
  double mean = 0.0, var = 0.0;
  size_t n_miss = 0;
  vector<char> miss(ni_total, 0);
  for (size_t i = 0; i < ni_total; ++i) {
    enforce_str(k < tokens.size(), line + " number of fields");
    const char *field = tokens[k++];
    if (strncmp(field, "NA", 2) == 0) {
      miss[i] = 1;
      n_miss++;
    } else {
      double d = atof(field);
      if (is_strict_mode() && d == 0.0)
        enforce_is_float(std::string(field));
      x[i * stride] = d;
      mean += d;
      var += d * d;
    }
  }
  mean /= (double)(ni_total - n_miss);
  for (size_t i = 0; i < ni_total; ++i) {
    if (miss[i])
      x[i * stride] = mean;
    x[i * stride] += -1.0 * mean;
  }
  if (standardise)
    standardise_column(mean, var, n_miss, ni_total, x, stride);
}

// Kinship column of one .bed row as PlinkKin (-gk 1) computes it.
void kin_plink(const unsigned char *row, size_t ni_total, bool standardise, double *x,
               size_t stride) {
  static const double code_geno[4] = {2.0, -9.0, 1.0, 0.0};
  double mean = 0.0, var = 0.0;
  size_t n_miss = 0;
  for (size_t i = 0; i < ni_total; ++i) {
    const int code = (row[i >> 2] >> (2 * (i & 3))) & 3;
    x[i * stride] = code_geno[code];
    if (code == 1)
      n_miss++;
    else if (code != 3) {
      mean += code_geno[code];
      var += code_geno[code] * code_geno[code];
    }
  }
  mean /= (double)(ni_total - n_miss);
  for (size_t i = 0; i < ni_total; ++i) {
    if (x[i * stride] == -9.0)
      x[i * stride] = mean;
    x[i * stride] += -1.0 * mean;
  }
  if (standardise)
    standardise_column(mean, var, n_miss, ni_total, x, stride);
}
