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

#include "gemma_memfs.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>

namespace gemma {

static std::map<std::string, std::shared_ptr<const TextSource>> &registry() {
  static std::map<std::string, std::shared_ptr<const TextSource>> r;
  return r;
}

void memfs_register(const std::string &name, std::shared_ptr<const TextSource> src) {
  registry()[name] = src;
}
void memfs_clear() { registry().clear(); }
std::shared_ptr<const TextSource> memfs_find(const std::string &name) {
  auto it = registry().find(name);
  return it == registry().end() ? nullptr : it->second;
}
bool memfs_exists(const std::string &name) { return registry().count(name) > 0; }

size_t MemReader::read(char *dst, size_t max) {
  size_t k = 0;
  while (k < max) {
    if (off_ == cur_.size()) {
      if (next_ >= src_->lines())
        break;
      cur_.clear();
      src_->line(next_++, cur_);
      cur_.push_back('\n');
      off_ = 0;
    }
    size_t m = std::min(max - k, cur_.size() - off_);
    memcpy(dst + k, cur_.data() + off_, m);
    off_ += m;
    k += m;
  }
  return k;
}

class itextstream::MemBuf : public std::streambuf {
public:
  explicit MemBuf(std::shared_ptr<const TextSource> src) : reader_(src) {
    setg(buf_ + 4, buf_ + 4, buf_ + 4);
  }

protected:
  int_type underflow() override {
    if (gptr() < egptr())
      return traits_type::to_int_type(*gptr());
    size_t n_putback = std::min<size_t>(gptr() - eback(), 4);
    memmove(buf_ + (4 - n_putback), gptr() - n_putback, n_putback);
    size_t n = reader_.read(buf_ + 4, sizeof(buf_) - 4);
    if (n == 0)
      return traits_type::eof();
    setg(buf_ + (4 - n_putback), buf_ + 4, buf_ + 4 + n);
    return traits_type::to_int_type(*gptr());
  }

private:
  MemReader reader_;
  char buf_[4 + 65536];
};

itextstream::itextstream(const char *name, std::ios_base::openmode mode)
    : std::istream(nullptr) {
  auto src = memfs_find(name ? name : "");
  if (src) {
    mem_.reset(new MemBuf(src));
    rdbuf(mem_.get());
  } else {
    rdbuf(&file_);
    if (!file_.open(name, mode | std::ios_base::in))
      setstate(std::ios_base::failbit);
  }
}

itextstream::~itextstream() {}

void itextstream::close() {
  if (mem_)
    return;
  if (!file_.close())
    setstate(std::ios_base::failbit);
}

void append_number(std::string &s, double d) {
  if (std::isnan(d)) {
    s += "NA";
    return;
  }
  char b[32];
  int n = snprintf(b, sizeof(b), "%.17g", d);
  s.append(b, (size_t)n);
}

namespace {

class BimbamSource : public TextSource {
public:
  BimbamSource(size_t n, size_t p, const double *x, const std::vector<std::string> &rs,
               const std::vector<std::string> &a1, const std::vector<std::string> &a0)
      : n_(n), p_(p), x_(x), rs_(rs), a1_(a1), a0_(a0) {}
  size_t lines() const override { return p_; }
  void line(size_t j, std::string &out) const override {
    out += rs_[j];
    out += ',';
    out += a1_[j];
    out += ',';
    out += a0_[j];
    const double *col = x_ + j * n_;
    for (size_t i = 0; i < n_; i++) {
      out += ',';
      append_number(out, col[i]);
    }
  }

private:
  size_t n_, p_;
  const double *x_;
  std::vector<std::string> rs_, a1_, a0_;
};

class MatrixSource : public TextSource {
public:
  MatrixSource(size_t nrow, size_t ncol, const double *a) : r_(nrow), c_(ncol), a_(a) {}
  size_t lines() const override { return r_; }
  void line(size_t i, std::string &out) const override {
    for (size_t j = 0; j < c_; j++) {
      if (j)
        out += '\t';
      append_number(out, a_[i + j * r_]);
    }
  }

private:
  size_t r_, c_;
  const double *a_;
};

class LinesSource : public TextSource {
public:
  explicit LinesSource(std::vector<std::string> l) : l_(std::move(l)) {}
  size_t lines() const override { return l_.size(); }
  void line(size_t i, std::string &out) const override { out += l_[i]; }

private:
  std::vector<std::string> l_;
};

} // namespace

std::shared_ptr<TextSource> bimbam_source(size_t n, size_t p, const double *x,
                                          const std::vector<std::string> &rs,
                                          const std::vector<std::string> &allele1,
                                          const std::vector<std::string> &allele0) {
  return std::make_shared<BimbamSource>(n, p, x, rs, allele1, allele0);
}

std::shared_ptr<TextSource> matrix_source(size_t nrow, size_t ncol, const double *a) {
  return std::make_shared<MatrixSource>(nrow, ncol, a);
}

std::shared_ptr<TextSource> lines_source(std::vector<std::string> lines) {
  return std::make_shared<LinesSource>(std::move(lines));
}

} // namespace gemma
