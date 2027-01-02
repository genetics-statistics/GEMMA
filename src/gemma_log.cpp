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

#include "gemma_log.h"

#include <mutex>
#include <streambuf>
#include <string>
#ifndef GEMMA_NO_STDIO
#include <iostream>
#endif

namespace gemma {

namespace {

// Collects text and hands it to the callback at each flush (std::endl, flush()).
// Several threads may write warnings at once: writes and flushes are serialised.
class CallbackBuf : public std::streambuf {
public:
  LogCallback fn = nullptr;
  void *context = nullptr;

protected:
  int_type overflow(int_type c) override {
    if (c != traits_type::eof()) {
      std::lock_guard<std::recursive_mutex> lock(mutex_);
      buf_.push_back(traits_type::to_char_type(c));
    }
    return traits_type::not_eof(c);
  }
  std::streamsize xsputn(const char *s, std::streamsize n) override {
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    buf_.append(s, (size_t)n);
    return n;
  }
  int sync() override {
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    if (!buf_.empty() && fn)
      fn(buf_.data(), buf_.size(), context);
    buf_.clear();
    return 0;
  }

private:
  std::string buf_;
  std::recursive_mutex mutex_;
};

CallbackBuf out_buf, err_buf;
std::ostream lib_out(&out_buf), lib_err(&err_buf);
bool use_callbacks =
#ifdef GEMMA_NO_STDIO
    true;
#else
    false;
#endif

} // namespace

std::ostream &out() {
#ifndef GEMMA_NO_STDIO
  if (!use_callbacks)
    return std::cout;
#endif
  return lib_out;
}

std::ostream &err() {
#ifndef GEMMA_NO_STDIO
  if (!use_callbacks)
    return std::cerr;
#endif
  return lib_err;
}

void set_log_callbacks(LogCallback out_fn, LogCallback err_fn, void *context) {
  lib_out.flush();
  lib_err.flush();
  out_buf.fn = out_fn;
  err_buf.fn = err_fn;
  out_buf.context = err_buf.context = context;
  lib_err.setf(std::ios::unitbuf); // as std::cerr: every message at once
#ifdef GEMMA_NO_STDIO
  use_callbacks = true;
#else
  use_callbacks = out_fn || err_fn;
#endif
}

} // namespace gemma
