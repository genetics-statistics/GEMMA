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

// PLINK 2 input (v10b B4); see pgen.h.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "debug.h"
#include "gemma_io.h"
#include "param.h"
#include "pgen.h"

#ifdef WITH_PGEN
#include "pgenlib_ffi_support.h"
#include "pgenlib_read.h"
#endif

using namespace std;

#ifndef WITH_PGEN

bool pgen_supported() { return false; }
string pgenlib_version_string() { return ""; }

void pgen_to_bimbam(PARAM &cPar) {
  (void)cPar;
  fail_msg("this GEMMA was built without pgenlib, so -pfile is not available; rebuild with "
           "make WITH_PGEN=1, or convert the files with plink2 --pfile PREFIX --max-alleles 2 --make-bed "
           "--out NEW and use -bfile NEW");
}

#else

// the vendored pgenlib (contrib/pgenlib/SOURCE.txt); update with the files
#define GEMMA_PGENLIB_VERSION "plink-ng v2.0.0-b.1.6 (vendored)"

bool pgen_supported() { return true; }
string pgenlib_version_string() { return GEMMA_PGENLIB_VERSION; }

namespace {

vector<string> tmp_files; // removed at exit

void remove_tmp_files() {
  for (auto &f : tmp_files)
    remove(f.c_str());
}

bool file_exists(const string &f) {
  ifstream in(f.c_str());
  return (bool)in;
}

vector<string> split_ws(const string &ln) {
  vector<string> v;
  istringstream is(ln);
  string t;
  while (is >> t)
    v.push_back(t);
  return v;
}

void chomp(string &ln) {
  while (!ln.empty() && (ln.back() == '\r' || ln.back() == '\n'))
    ln.pop_back();
}

bool blank(const string &ln) { return ln.find_first_not_of(" \t") == string::npos; }

// a genotype value as BIMBAM text: integers as "0", "1", "2", other dosages with 17
// significant digits (exactly the double of pgenlib's 1/16384 units)
void put_value(string &line, double v) {
  char buf[40];
  if (std::isnan(v)) {
    line += ", NA";
    return;
  }
  if (v == floor(v) && fabs(v) < 1e6)
    snprintf(buf, sizeof(buf), "%.0f", v);
  else
    snprintf(buf, sizeof(buf), "%.17g", v);
  line += ", ";
  line += buf;
}

bool bad_id_char(const string &s) { return s.find_first_of(" ,\t") != string::npos; }

struct Variant {
  string chr, pos, id, ref, alt;
  uint32_t allele_ct;
};

// sample IDs (IID) of a .psam (header "#FID IID ..." or "#IID ...", or no header: .fam
// columns) or a .fam
vector<string> read_samples(const string &file, bool fam) {
  ifstream in(file.c_str());
  if (!in)
    fail_msg("-pfile: cannot open " + file);
  vector<string> ids;
  string ln;
  int iid_col = 1;
  bool first = true;
  size_t lineno = 0;
  while (getline(in, ln)) {
    lineno++;
    chomp(ln);
    if (blank(ln))
      continue;
    if (!fam && first && ln[0] == '#') {
      vector<string> h = split_ws(ln.substr(1));
      iid_col = -1;
      for (size_t j = 0; j < h.size(); j++)
        if (h[j] == "IID")
          iid_col = (int)j;
      if (iid_col < 0)
        fail_msg("-pfile: " + file + ": the header line has no IID column");
      first = false;
      continue;
    }
    first = false;
    if (ln[0] == '#')
      continue;
    vector<string> f = split_ws(ln);
    if ((int)f.size() <= iid_col)
      fail_msg("-pfile: " + file + ": line " + to_string(lineno) + " has too few columns");
    ids.push_back(f[iid_col]);
  }
  return ids;
}

// variants of a .pvar (header "#CHROM POS ID REF ALT ...", "##" lines skipped; without a
// header line the columns are those of a .bim) or a .bim (CHROM ID CM POS ALT REF)
vector<Variant> read_variants(const string &file, bool bim) {
  ifstream in(file.c_str());
  if (!in)
    fail_msg("-pfile: cannot open " + file);
  vector<Variant> vars;
  string ln;
  int c_chr = 0, c_id = 1, c_pos = 3, c_alt = 4, c_ref = 5; // .bim
  bool header_done = bim;
  size_t lineno = 0;
  while (getline(in, ln)) {
    lineno++;
    chomp(ln);
    if (blank(ln))
      continue;
    if (!header_done) {
      if (ln.compare(0, 2, "##") == 0)
        continue;
      if (ln.compare(0, 6, "#CHROM") == 0) {
        vector<string> h = split_ws(ln.substr(1));
        c_chr = c_pos = c_id = c_ref = c_alt = -1;
        for (size_t j = 0; j < h.size(); j++) {
          if (h[j] == "CHROM") c_chr = (int)j;
          else if (h[j] == "POS") c_pos = (int)j;
          else if (h[j] == "ID") c_id = (int)j;
          else if (h[j] == "REF") c_ref = (int)j;
          else if (h[j] == "ALT") c_alt = (int)j;
        }
        if (c_chr < 0 || c_pos < 0 || c_id < 0 || c_ref < 0 || c_alt < 0)
          fail_msg("-pfile: " + file + ": the #CHROM header line needs the columns CHROM, "
                   "POS, ID, REF and ALT");
        header_done = true;
        continue;
      }
      header_done = true; // no header line: .bim columns
    }
    vector<string> f = split_ws(ln);
    const int need = max(max(max(c_chr, c_pos), max(c_id, c_ref)), c_alt);
    if ((int)f.size() <= need)
      fail_msg("-pfile: " + file + ": line " + to_string(lineno) + " has too few columns");
    Variant v;
    v.chr = f[c_chr];
    v.pos = f[c_pos];
    v.id = f[c_id];
    v.ref = f[c_ref];
    v.alt = f[c_alt];
    v.allele_ct = 2;
    for (char ch : v.alt)
      if (ch == ',')
        v.allele_ct++;
    if (v.allele_ct > 255)
      fail_msg("-pfile: " + file + ": line " + to_string(lineno) + " has more than 255 "
               "alleles");
    vars.push_back(v);
  }
  return vars;
}

string with_commas(size_t v) {
  string s = to_string(v);
  for (int i = (int)s.size() - 3; i > 0; i -= 3)
    s.insert(i, ",");
  return s;
}

} // namespace

void pgen_to_bimbam(PARAM &cPar) {
  using namespace plink2;
  const string &pre = cPar.file_pfile;
  if (!cPar.file_geno.empty() || !cPar.file_bfile.empty() || !cPar.file_vcf.empty())
    fail_msg("-pfile cannot be combined with -g, -bfile or -vcf");
  if (!cPar.file_anno.empty())
    fail_msg("-a cannot be combined with -pfile: chromosomes and positions come from the "
             ".pvar file");
  if (cPar.file_pheno.empty())
    fail_msg("-pfile needs a phenotype file (-p), one row per .psam sample in file order");

  const string fpgen = pre + ".pgen";
  if (!file_exists(fpgen))
    fail_msg("-pfile " + pre + ": cannot open " + fpgen);
  string fvar, fsam;
  bool bim = false, fam = false;
  if (file_exists(pre + ".pvar")) {
    fvar = pre + ".pvar";
  } else if (file_exists(pre + ".pvar.zst")) {
    fail_msg("-pfile " + pre + ": " + pre + ".pvar.zst is compressed, which GEMMA does not "
             "read; decompress it first: plink2 --pfile " + pre + " vzs --make-just-pvar "
             "--out " + pre);
  } else if (file_exists(pre + ".bim")) {
    fvar = pre + ".bim";
    bim = true;
  } else {
    fail_msg("-pfile " + pre + ": neither " + pre + ".pvar nor " + pre + ".bim exists");
  }
  if (file_exists(pre + ".psam")) {
    fsam = pre + ".psam";
  } else if (file_exists(pre + ".fam")) {
    fsam = pre + ".fam";
    fam = true;
  } else {
    fail_msg("-pfile " + pre + ": neither " + pre + ".psam nor " + pre + ".fam exists");
  }

  const vector<string> samples = read_samples(fsam, fam);
  const vector<Variant> vars = read_variants(fvar, bim);
  if (samples.empty())
    fail_msg("-pfile: " + fsam + " has no samples");
  if (vars.empty())
    fail_msg("-pfile: " + fvar + " has no variants");

  // phenotype rows = samples in .psam order
  {
    vector<vector<int>> ind_pheno;
    vector<vector<double>> pheno;
    vector<size_t> pcol = cPar.p_column;
    if (pcol.empty())
      pcol.push_back(1);
    if (!ReadFile_pheno(cPar.file_pheno, ind_pheno, pheno, pcol))
      fail_msg("-pfile: cannot read the phenotype file " + cPar.file_pheno);
    if (ind_pheno.size() != samples.size())
      fail_msg("-pfile " + pre + ": " + fsam + " has " + to_string(samples.size()) +
               " samples but the phenotype file " + cPar.file_pheno + " has " +
               to_string(ind_pheno.size()) + " rows; give one row per sample, in the "
               "order of " + fsam);
  }
  {
    ostringstream p;
    p << "pgen samples:";
    for (size_t i = 0; i < samples.size() && i < 3; i++)
      p << (i ? "," : "") << " row " << i + 1 << " = " << samples[i];
    cPar.vcf_log.push_back(p.str());
  }

  // pgenlib: header, then allele counts from the .pvar (validated against the .pgen)
  const uint32_t n_var = (uint32_t)vars.size(), n_sam = (uint32_t)samples.size();
  PgenFileInfo pgfi;
  PgenReader pgr;
  PreinitPgfi(&pgfi);
  PreinitPgr(&pgr);
  PgenHeaderCtrl header_ctrl;
  uintptr_t pgfi_alloc_cacheline_ct;
  char errbuf[kPglErrstrBufBlen];
  errbuf[0] = '\0';
  auto pgl_fail = [&](const string &what) {
    string e = errbuf;
    if (e.compare(0, 7, "Error: ") == 0)
      e = e.substr(7);
    while (!e.empty() && (e.back() == '\n' || e.back() == '.'))
      e.pop_back();
    fail_msg("-pfile " + pre + ": " + what + (e.empty() ? "" : ": " + e));
  };
  if (PgfiInitPhase1(fpgen.c_str(), nullptr, n_var, n_sam, &header_ctrl, &pgfi,
                     &pgfi_alloc_cacheline_ct, errbuf) != kPglRetSuccess)
    pgl_fail("cannot read " + fpgen + " (or it does not match " + fvar + " and " + fsam +
             ")");
  vector<uintptr_t> offsets_store; // allele_idx_offsets need 8-byte alignment only
  uint32_t max_allele_ct = 2;
  for (auto &v : vars)
    max_allele_ct = max(max_allele_ct, v.allele_ct);
  offsets_store.resize(n_var + 1);
  offsets_store[0] = 0;
  for (uint32_t i = 0; i < n_var; i++)
    offsets_store[i + 1] = offsets_store[i] + vars[i].allele_ct;
  if (max_allele_ct > 2 || (header_ctrl & 0x30)) {
    pgfi.allele_idx_offsets = offsets_store.data();
  }
  pgfi.max_allele_ct = max_allele_ct;
  vector<uintptr_t> nonref_store;
  if ((header_ctrl & 0xc0) == 0xc0) {
    nonref_store.resize(DivUp(n_var, kBitsPerWord) + 1);
    pgfi.nonref_flags = nonref_store.data();
  }
  unsigned char *pgfi_alloc = nullptr;
  if (pgfi_alloc_cacheline_ct &&
      cachealigned_malloc(pgfi_alloc_cacheline_ct * kCacheline, &pgfi_alloc))
    fail_msg("-pfile: out of memory");
  uint32_t max_vrec_width;
  uintptr_t pgr_alloc_cacheline_ct;
  if (PgfiInitPhase2(header_ctrl, 1, 0, 0, 0, n_var, &max_vrec_width, &pgfi, pgfi_alloc,
                     &pgr_alloc_cacheline_ct, errbuf) != kPglRetSuccess)
    pgl_fail("cannot read " + fpgen + " (or its allele counts do not match " + fvar + ")");
  if (!pgfi.allele_idx_offsets && (pgfi.gflags & 4))
    fail_msg("-pfile " + pre + ": the .pgen has multi-allelic records and dosages but " +
             fvar + " lists none");
  PgrSetFreadBuf(nullptr, &pgr);
  unsigned char *pgr_alloc = nullptr;
  if (cachealigned_malloc(pgr_alloc_cacheline_ct * kCacheline, &pgr_alloc))
    fail_msg("-pfile: out of memory");
  if (PgrInit(fpgen.c_str(), max_vrec_width, &pgfi, &pgr, pgr_alloc) != kPglRetSuccess) {
    errbuf[0] = '\0';
    pgl_fail("cannot open " + fpgen + " for reading");
  }
  // per-variant buffers (all samples: sample_include unused when sample_ct = raw count)
  const uintptr_t vec_bytes = DivUp(n_sam, kBitsPerVec) * kBytesPerVec;
  const uintptr_t geno_bytes = DivUp(n_sam, kNypsPerVec) * kBytesPerVec;
  const uintptr_t dosage_bytes = DivUp(n_sam, 2 * kInt32PerVec) * kBytesPerVec;
  unsigned char *buf = nullptr;
  if (cachealigned_malloc(geno_bytes + vec_bytes + dosage_bytes + kCacheline, &buf))
    fail_msg("-pfile: out of memory");
  uintptr_t *genovec = reinterpret_cast<uintptr_t *>(buf);
  uintptr_t *dosage_present = reinterpret_cast<uintptr_t *>(buf + geno_bytes);
  uint16_t *dosage_main = reinterpret_cast<uint16_t *>(buf + geno_bytes + vec_bytes);
  PgrSampleSubsetIndex pssi;
  PgrClearSampleSubsetIndex(&pgr, &pssi);
  const double nan_v = numeric_limits<double>::quiet_NaN();
  alignas(16) double pairs[32] = PAIR_TABLE16(0.0, 1.0, 2.0, nan_v);
  vector<double> val(n_sam + 32); // the lookup may write whole vectors

  const string base = cPar.path_out + "/" + cPar.file_out;
  const string fgeno = base + ".pgen_geno.tmp.txt", fanno = base + ".pgen_anno.tmp.txt";
  if (tmp_files.empty())
    atexit(remove_tmp_files);
  tmp_files.push_back(fgeno);
  tmp_files.push_back(fanno);
  ofstream og(fgeno.c_str()), oa(fanno.c_str());
  if (!og || !oa)
    fail_msg("-pfile: cannot write the temporary genotype files " + fgeno + " and " + fanno);

  size_t n_used = 0, n_multi = 0, n_noalt = 0;
  string line;
  for (uint32_t vidx = 0; vidx < n_var; vidx++) {
    const Variant &v = vars[vidx];
    if (v.allele_ct > 2) {
      n_multi++;
      continue;
    }
    if (v.alt == ".") {
      n_noalt++;
      continue;
    }
    string rs = v.id;
    if (rs == ".")
      rs = v.chr + ":" + v.pos + ":" + v.ref + ":" + v.alt;
    const string where = fvar + ", variant " + rs + " (" + v.chr + ":" + v.pos + ")";
    if (bad_id_char(rs))
      fail_msg("-pfile: " + where + ": the SNP ID contains a comma");
    uint32_t dosage_ct = 0;
    if (PgrGetD(nullptr, pssi, n_sam, vidx, &pgr, genovec, dosage_present, dosage_main,
                &dosage_ct) != kPglRetSuccess) {
      errbuf[0] = '\0';
      pgl_fail("cannot read " + where + " from " + fpgen + " (truncated or corrupt file?)");
    }
    Dosage16ToDoubles(pairs, genovec, dosage_present, dosage_main, n_sam, dosage_ct,
                      val.data());
    line = rs + ", " + v.alt + ", " + v.ref;
    for (uint32_t j = 0; j < n_sam; j++)
      put_value(line, val[j]);
    og << line << "\n";
    const long pos = atol(v.pos.c_str());
    if (pos > 0)
      oa << rs << ", " << v.pos << ", " << v.chr << "\n";
    else // unknown position, as NA in a BIMBAM annotation (ps -9 in the output)
      oa << rs << ", NA, " << v.chr << "\n";
    n_used++;
  }
  og.close();
  oa.close();
  if (!og || !oa)
    fail_msg("-pfile: error writing the temporary genotype files " + fgeno + " and " + fanno);

  PglErr reterr = kPglRetSuccess;
  CleanupPgr(&pgr, &reterr);
  CleanupPgfi(&pgfi, &reterr);
  aligned_free(buf);
  aligned_free(pgr_alloc);
  if (pgfi_alloc)
    aligned_free(pgfi_alloc);
  if (n_used == 0)
    fail_msg("-pfile " + pre + ": no usable variants (" + to_string(n_var) + " in " + fvar +
             ")");

  ostringstream m;
  m << "pgen records = " << with_commas(n_var) << " in the file, " << with_commas(n_used)
    << " converted, " << with_commas(n_multi) << " multi-allelic skipped";
  if (n_noalt)
    m << ", " << with_commas(n_noalt) << " with ALT . skipped";
  cPar.vcf_log.push_back(m.str());
  for (auto &s : cPar.vcf_log)
    gemma::out() << "## " << s << endl;
  if (n_multi)
    warning_msg(with_commas(n_multi) + " multi-allelic pgen records skipped; split them "
                "first (plink2 --pfile " + pre + " --make-pgen multiallelics=- --out NEW), or "
                "drop them (plink2 --pfile " + pre + " --max-alleles 2 --make-pgen --out NEW)");

  cPar.file_geno = fgeno;
  cPar.file_anno = fanno;
}

#endif
