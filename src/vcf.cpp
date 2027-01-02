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

// VCF/BCF input (v09); see vcf.h.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "debug.h"
#include "gemma_io.h"
#include "param.h"
#include "vcf.h"

#ifdef WITH_HTSLIB
#include "htslib/hts.h"
#include "htslib/vcf.h"
#endif

using namespace std;

#ifndef WITH_HTSLIB

bool vcf_supported() { return false; }
string htslib_version_string() { return ""; }

void vcf_to_bimbam(PARAM &cPar) {
  (void)cPar;
  fail_msg("this GEMMA was built without htslib, so -vcf is not available; rebuild with "
           "make WITH_HTSLIB=1, or convert the VCF with plink2 --vcf FILE --make-bed and "
           "use -bfile");
}

#else

bool vcf_supported() { return true; }
string htslib_version_string() { return hts_version(); }

namespace {

vector<string> tmp_files; // removed at exit

void remove_tmp_files() {
  for (auto &f : tmp_files)
    remove(f.c_str());
}

string with_commas(size_t v) {
  string s = to_string(v);
  for (int i = (int)s.size() - 3; i > 0; i -= 3)
    s.insert(i, ",");
  return s;
}

// a genotype value as BIMBAM text: integers as "0", "1", "2" (as in a BIMBAM file), other
// dosages with 17 significant digits, i.e. exactly the double of htslib's float
void put_value(string &line, double v) {
  char buf[40];
  if (v == floor(v) && fabs(v) < 1e6)
    snprintf(buf, sizeof(buf), "%.0f", v);
  else
    snprintf(buf, sizeof(buf), "%.17g", v);
  line += ", ";
  line += buf;
}

bool bad_id_char(const string &s) {
  return s.find_first_of(" ,\t") != string::npos;
}

} // namespace

void vcf_to_bimbam(PARAM &cPar) {
  const string &file = cPar.file_vcf;
  if (!cPar.file_geno.empty() || !cPar.file_bfile.empty())
    fail_msg("-vcf cannot be combined with -g or -bfile");
  if (!cPar.file_anno.empty())
    fail_msg("-a cannot be combined with -vcf: chromosomes and positions come from the "
             "VCF records");
  if (cPar.file_ids.empty())
    fail_msg("-vcf needs -ids FILE (one VCF sample ID per row of the phenotype file, in "
             "the same order), or -ids vcf if the phenotype rows are the VCF samples in "
             "header order");
  if (cPar.file_pheno.empty())
    fail_msg("-vcf needs a phenotype file (-p)");

  htsFile *fp = hts_open(file.c_str(), "r");
  if (!fp)
    fail_msg("cannot open VCF/BCF file " + file);
  if (cPar.n_threads > 1)
    hts_set_threads(fp, cPar.n_threads); // BGZF decompression only; values unchanged
  bcf_hdr_t *hdr = bcf_hdr_read(fp);
  if (!hdr)
    fail_msg("cannot read the header of " + file + " (not a VCF or BCF file?)");
  const int ns_vcf = bcf_hdr_nsamples(hdr);

  // phenotype rows and which of them are analysed (all -n columns present)
  vector<vector<int>> ind_pheno;
  vector<vector<double>> pheno;
  vector<size_t> pcol = cPar.p_column;
  if (pcol.empty())
    pcol.push_back(1);
  if (!ReadFile_pheno(cPar.file_pheno, ind_pheno, pheno, pcol))
    fail_msg("cannot read the phenotype file " + cPar.file_pheno);
  const size_t nrow = ind_pheno.size();
  vector<bool> analysed(nrow, true);
  for (size_t i = 0; i < nrow; i++)
    for (int v : ind_pheno[i])
      if (!v)
        analysed[i] = false;

  // VCF column of each phenotype row (-1: not in the VCF)
  vector<int> col(nrow, -1);
  map<string, int> vcf_index;
  for (int j = 0; j < ns_vcf; j++) {
    string id = hdr->samples[j];
    if (vcf_index.count(id))
      fail_msg("sample ID " + id + " occurs twice in the header of " + file);
    vcf_index[id] = j;
  }
  size_t absent = 0;
  if (cPar.file_ids == "vcf") {
    if ((size_t)ns_vcf != nrow)
      fail_msg("-ids vcf: the VCF has " + to_string(ns_vcf) + " samples but the "
               "phenotype file has " + to_string(nrow) + " rows; they must be equal (or "
               "use -ids FILE)");
    for (size_t i = 0; i < nrow; i++)
      col[i] = (int)i;
  } else {
    ifstream in(cPar.file_ids.c_str());
    if (!in)
      fail_msg("cannot open the sample ID file " + cPar.file_ids);
    vector<string> ids;
    string ln;
    while (getline(in, ln)) {
      while (!ln.empty() && (ln.back() == '\r' || ln.back() == ' ' || ln.back() == '\t'))
        ln.pop_back();
      size_t b = ln.find_first_not_of(" \t");
      ids.push_back(b == string::npos ? "" : ln.substr(b));
    }
    while (!ids.empty() && ids.back().empty())
      ids.pop_back();
    if (ids.size() != nrow)
      fail_msg("-ids " + cPar.file_ids + " has " + to_string(ids.size()) + " IDs but the "
               "phenotype file " + cPar.file_pheno + " has " + to_string(nrow) +
               " rows; give one ID per phenotype row, in the same order");
    set<string> seen;
    for (size_t i = 0; i < nrow; i++) {
      if (ids[i].empty())
        fail_msg("-ids " + cPar.file_ids + ": line " + to_string(i + 1) + " is empty");
      if (!seen.insert(ids[i]).second)
        fail_msg("-ids " + cPar.file_ids + ": sample ID " + ids[i] + " occurs twice "
                 "(line " + to_string(i + 1) + ")");
      auto it = vcf_index.find(ids[i]);
      if (it != vcf_index.end()) {
        col[i] = it->second;
      } else if (analysed[i]) {
        fail_msg("-ids " + cPar.file_ids + ": sample ID " + ids[i] + " (line " +
                 to_string(i + 1) + ", phenotype not missing) is not in " + file);
      } else {
        absent++;
      }
    }
  }
  size_t matched = 0;
  for (size_t i = 0; i < nrow; i++)
    if (col[i] >= 0)
      matched++;
  {
    ostringstream m;
    m << "VCF samples = " << ns_vcf << " in the file, " << matched << " matched to "
      << "phenotype rows, " << (ns_vcf - (int)matched) << " not used";
    if (absent)
      m << "; " << absent << " -ids rows with missing phenotypes not in the VCF";
    cPar.vcf_log.push_back(m.str());
    ostringstream p;
    p << "VCF sample matching (first rows) =";
    for (size_t i = 0, k = 0; i < nrow && k < 3; i++)
      if (col[i] >= 0) {
        p << (k ? "," : "") << " row " << i + 1 << " -> " << hdr->samples[col[i]];
        k++;
      }
    cPar.vcf_log.push_back(p.str());
  }

  // value: DS if defined (unless -vcf-field GT), else GT
  const int ds_id = bcf_hdr_id2int(hdr, BCF_DT_ID, "DS");
  const bool has_ds = ds_id >= 0 && bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, ds_id);
  const int gt_id = bcf_hdr_id2int(hdr, BCF_DT_ID, "GT");
  const bool has_gt = gt_id >= 0 && bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, gt_id);
  bool use_ds;
  if (cPar.vcf_field == "DS") {
    if (!has_ds)
      fail_msg("-vcf-field DS: " + file + " does not define FORMAT/DS");
    use_ds = true;
  } else if (cPar.vcf_field == "GT") {
    if (!has_gt)
      fail_msg("-vcf-field GT: " + file + " does not define FORMAT/GT");
    use_ds = false;
  } else {
    if (!has_ds && !has_gt)
      fail_msg(file + " defines neither FORMAT/DS nor FORMAT/GT");
    use_ds = has_ds;
  }
  cPar.vcf_log.push_back(string("VCF value = ") +
                         (use_ds ? "FORMAT/DS (float32 in htslib)" : "FORMAT/GT") +
                         ", haploid calls x " + to_string(cPar.vcf_haploid));

  const string base = cPar.path_out + "/" + cPar.file_out;
  const string fgeno = base + ".vcf_geno.tmp.txt", fanno = base + ".vcf_anno.tmp.txt";
  if (tmp_files.empty())
    atexit(remove_tmp_files);
  tmp_files.push_back(fgeno);
  tmp_files.push_back(fanno);
  ofstream og(fgeno.c_str()), oa(fanno.c_str());
  if (!og || !oa)
    fail_msg("cannot write the temporary genotype files " + fgeno + " and " + fanno);

  bcf1_t *rec = bcf_init();
  int32_t *gt = NULL, ngt_arr = 0;
  float *ds = NULL;
  int nds_arr = 0;
  size_t n_rec = 0, n_used = 0, n_multi = 0, n_symbolic = 0, n_mono = 0, n_nopass = 0,
         n_nods = 0, n_gt_fallback = 0, n_haploid = 0, n_dup = 0;
  set<string> chr_haploid, snp_ids;
  vector<double> val(ns_vcf);
  vector<char> miss(ns_vcf), hap(ns_vcf), gt_miss(ns_vcf);
  vector<double> gt_val(ns_vcf);
  string line;
  int r;
  while ((r = bcf_read(fp, hdr, rec)) == 0) {
    n_rec++;
    bcf_unpack(rec, BCF_UN_ALL);
    const string chr = bcf_hdr_id2name(hdr, rec->rid);
    const long pos = (long)rec->pos + 1;
    if (rec->n_allele < 2 || strcmp(rec->d.allele[1], ".") == 0) {
      n_mono++;
      continue;
    }
    if (rec->n_allele > 2) {
      n_multi++;
      continue;
    }
    const string ref = rec->d.allele[0], alt = rec->d.allele[1];
    if (alt[0] == '<' || alt == "*") {
      n_symbolic++;
      continue;
    }
    const bool pass = rec->d.n_flt == 0 || bcf_has_filter(hdr, rec, (char *)"PASS") == 1;
    if (!pass) {
      n_nopass++;
      if (cPar.vcf_pass)
        continue;
    }
    string rs = rec->d.id;
    if (rs == "." || rs.empty())
      rs = chr + ":" + to_string(pos) + ":" + ref + ":" + alt;
    const string where = file + ", record " + rs + " (" + chr + ":" + to_string(pos) + ")";
    if (bad_id_char(rs))
      fail_msg(where + ": the SNP ID contains a space, comma or tab");
    if (bad_id_char(chr))
      fail_msg(where + ": the chromosome name contains a space, comma or tab");

    // ploidy (from GT) and GT values
    int ngt = has_gt ? bcf_get_genotypes(hdr, rec, &gt, &ngt_arr) : -1;
    const int max_ploidy = ngt > 0 ? ngt / ns_vcf : 0;
    for (int j = 0; j < ns_vcf; j++) {
      miss[j] = 0;
      hap[j] = 0;
      val[j] = 0.0;
      gt_miss[j] = 1;
      gt_val[j] = 0.0;
      if (max_ploidy <= 0)
        continue;
      int32_t *p = gt + j * max_ploidy;
      int ploidy = 0, count = 0;
      bool m = false;
      for (int k = 0; k < max_ploidy; k++) {
        if (p[k] == bcf_int32_vector_end)
          break;
        ploidy++;
        if (bcf_gt_is_missing(p[k]))
          m = true;
        else if (bcf_gt_allele(p[k]) == 1)
          count++;
      }
      hap[j] = ploidy == 1;
      gt_miss[j] = m || ploidy == 0;
      gt_val[j] = (double)count;
    }
    // DS when used and present in the record; a record without DS uses GT (default) or
    // is skipped (-vcf-field DS)
    int nds = use_ds ? bcf_get_format_float(hdr, rec, "DS", &ds, &nds_arr) : -1;
    if (use_ds && nds <= 0) {
      if (cPar.vcf_field == "DS") {
        n_nods++;
        continue;
      }
      n_gt_fallback++;
    }
    if (!use_ds || nds <= 0) {
      if (max_ploidy <= 0)
        fail_msg(where + ": no GT values" + (use_ds ? " and no DS values" : ""));
      for (int j = 0; j < ns_vcf; j++) {
        int32_t *p = gt + j * max_ploidy;
        if (p[0] == bcf_int32_vector_end)
          fail_msg(where + ": no GT value for sample " + string(hdr->samples[j]));
        miss[j] = gt_miss[j];
        val[j] = gt_val[j];
      }
    } else {
      const int per = nds / ns_vcf;
      for (int j = 0; j < ns_vcf; j++) {
        float f = ds[j * per];
        if (bcf_float_is_vector_end(f))
          fail_msg(where + ": no DS value for sample " + string(hdr->samples[j]));
        if (bcf_float_is_missing(f)) {
          miss[j] = 1;
          continue;
        }
        const double v = (double)f;
        if (!(v >= 0.0 && v <= 2.0))
          fail_msg(where + ": DS value " + to_string(v) + " of sample " +
                   string(hdr->samples[j]) + " is outside [0, 2]");
        val[j] = v;
      }
    }
    // this record's line: phenotype rows in order
    line = rs + ", " + alt + ", " + ref;
    bool any_hap = false;
    for (size_t i = 0; i < nrow; i++) {
      const int j = col[i];
      if (j < 0 || miss[j]) {
        line += ", NA";
        continue;
      }
      double v = val[j];
      if (hap[j]) {
        any_hap = true;
        n_haploid++;
        v *= (double)cPar.vcf_haploid;
      }
      put_value(line, v);
    }
    if (any_hap)
      chr_haploid.insert(chr);
    if (!snp_ids.insert(rs).second)
      n_dup++;
    og << line << "\n";
    if (pos > 0)
      oa << rs << ", " << pos << ", " << chr << "\n";
    else // POS 0: unknown position, as NA in a BIMBAM annotation (ps -9 in the output)
      oa << rs << ", NA, " << chr << "\n";
    n_used++;
  }
  if (r < -1)
    fail_msg("error reading " + file + " after record " + to_string(n_rec) +
             " (truncated or corrupt file?)");
  og.close();
  oa.close();
  if (!og || !oa)
    fail_msg("error writing the temporary genotype files " + fgeno + " and " + fanno);
  free(gt);
  free(ds);
  bcf_destroy(rec);
  bcf_hdr_destroy(hdr);
  hts_close(fp);
  if (n_used == 0)
    fail_msg(file + ": no usable records (" + to_string(n_rec) + " records read)");

  ostringstream m;
  m << "VCF records = " << with_commas(n_rec) << " read, " << with_commas(n_used)
    << " used; skipped: multi-allelic " << with_commas(n_multi) << ", symbolic ALT "
    << with_commas(n_symbolic) << ", monomorphic (ALT .) " << with_commas(n_mono);
  if (cPar.vcf_field == "DS")
    m << ", no DS " << with_commas(n_nods);
  m << ", FILTER not PASS " << with_commas(n_nopass)
    << (cPar.vcf_pass ? " (skipped, -vcf-pass)" : " (used; -vcf-pass skips them)");
  if (n_gt_fallback)
    m << "; " << with_commas(n_gt_fallback) << " records without DS read from GT";
  cPar.vcf_log.push_back(m.str());
  if (n_haploid) {
    ostringstream h;
    h << "VCF haploid calls = " << with_commas(n_haploid) << " on chromosome(s)";
    for (auto &c : chr_haploid)
      h << " " << c;
    h << " (coded 0/" << cPar.vcf_haploid << ")";
    cPar.vcf_log.push_back(h.str());
  }
  if (n_dup)
    cPar.vcf_log.push_back("VCF duplicate SNP IDs = " + with_commas(n_dup) +
                           " (rows kept in file order)");
  for (auto &s : cPar.vcf_log)
    gemma::out() << "## " << s << endl;
  if (n_multi)
    warning_msg(with_commas(n_multi) + " multi-allelic VCF records skipped; split them "
                "first: bcftools norm -m- in.vcf.gz -Oz -o split.vcf.gz");

  cPar.file_geno = fgeno;
  cPar.file_anno = fanno;
}

#endif
