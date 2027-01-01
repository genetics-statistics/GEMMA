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

// Results as data (library layer, 1.1). When PARAM::results points to a Results
// object, the analyses put what the command line writes to files into it instead,
// at full double precision, and write no files:
//
//   relatedness matrix (-gk)        matrices["cXX"] / ["sXX"]   <prefix>.cXX.txt
//   LMM per-SNP tests (-lmm)        assoc                        <prefix>.assoc.txt
//   -loco all null models           loco_table (text)            <prefix>.loco.txt
//   BSLMM hyperparameter draws      hyp                          <prefix>.hyp.txt
//   BSLMM per-SNP summaries         param                        <prefix>.param.txt
//   BSLMM breeding values           bv                           <prefix>.bv.txt
//   prediction (-predict)           prdt                         <prefix>.prdt.txt
//
// The null-model summary (log values) stays in PARAM (l_remle_null, pve_null, ...).
// The command line leaves PARAM::results null and writes its files as before.

#ifndef __GEMMA_RESULTS_H__
#define __GEMMA_RESULTS_H__

#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace gemma {

struct Matrix { // column-major
  size_t nrow = 0, ncol = 0;
  std::vector<double> x;
};

// Per-SNP rows: SNP information plus named numeric columns (in file column order).
struct SnpTable {
  std::vector<std::string> chr, rs, allele1, allele0;
  std::vector<long> ps;
  std::vector<double> n_miss, af; // af: NaN where the file has no such column
  std::vector<std::string> names; // numeric columns, in the order of the file
  std::map<std::string, std::vector<double>> col;
  size_t size() const { return rs.size(); }
  std::vector<double> &column(const std::string &name) {
    if (!col.count(name))
      names.push_back(name);
    return col[name];
  }
};

struct Results {
  std::map<std::string, Matrix> matrices; // by file suffix ("cXX", "sXX", ...)
  std::map<std::string, std::vector<double>> vectors;
  SnpTable assoc;
  std::string loco_table;
  // BSLMM: one row per recorded draw; columns h, pve, rho, pge, pi, n_gamma
  std::vector<std::string> hyp_names;
  std::vector<std::vector<double>> hyp;
  SnpTable param;          // alpha, beta, gamma
  std::vector<double> bv;  // all individuals in file order; NaN = not analysed
  std::vector<double> prdt; // all individuals; NaN = not predicted (has a phenotype)
  void clear() { *this = Results(); }
};

} // namespace gemma

#endif
