/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2017, Xiang Zhou
    Copyright © 2017, Peter Carbonetto
    Copyright © 2017-2021, Pjotr Prins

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

#include <cmath>
#include <cstring>
#include <ctime>
#include <fstream>
#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#ifdef OPENBLAS
extern "C" {
  // these functions are defined in cblas.h - but if we include that we
  // conflicts with other BLAS includes (GSL)
  void openblas_set_num_threads(int num_threads);
  int openblas_get_num_threads(void);
  int openblas_get_parallel(void);
  char* openblas_get_config(void);
  char* openblas_get_corename(void);
}
#else
#pragma message "Not compiling with OPENBLAS"
#endif

#include "gsl/gsl_blas.h"
#include "gsl/gsl_cdf.h"
#include "gsl/gsl_eigen.h"
#include "gsl/gsl_linalg.h"
#include "gsl/gsl_matrix.h"
#include "gsl/gsl_vector.h"
#include "gsl/gsl_version.h"

#include "bslmm.h"
#include "bslmmdap.h"
#include <csignal> // for gsl_error_handler
#include "pgen.h"
#include "vcf.h"
#include "checks.h"
#include "precise_cov.h"
#include "gemma.h"
#include "gemma_io.h"
#include "lapack.h"
#include "ldr.h"
#include "lm.h"
#include "lmm.h"
#include "loco.h"
#include "lmm_each.h"
#include "widv.h"
#include "mathfunc.h"
#include "mvlmm.h"
#include "prdt.h"
#include "varcov.h"
#include "vc.h"
#include "debug.h"
#include "gemma_error.h"
#include "version.h"

using namespace std;

GEMMA::GEMMA(void) : version(GEMMA_VERSION), date(GEMMA_DATE), year(GEMMA_YEAR) {}

// GSL error handler (#275, #274). In a per-SNP test (GslSnpScope) the error is
// counted and GSL's return value (an error status or nan) makes that SNP's results
// nan; WriteLog reports the count. Anywhere else no result would be valid, so GEMMA
// stops with an explanation (with -debug it raises SIGINT for a debugger).
void gemma_gsl_error_handler (const char * reason,
                              const char * file,
                              int line, int gsl_errno) {
  if (in_gsl_snp_scope()) {
    gsl_snp_record_error(reason, file, line);
    return;
  }
  // library layer (1.1): printed as before, then thrown as gemma::Error (exit status 1)
  std::ostringstream text;
  text << "GSL ERROR: " << reason << " in " << file
       << " at line " << line << " errno " << gsl_errno << "\n";
  if (error_stage_what()) { // e.g. the mvLMM per-SNP tests (1.0.1)
    text << "**** FAILED: a numerical error occurred in " << error_stage_what()
         << ", so GEMMA stops.";
    if (error_stage_hint())
      text << " " << error_stage_hint();
    text << " Rerun with -debug for details.\n";
    gemma::stop(text.str(), EXIT_FAILURE, true);
  }
  text << "**** FAILED: a numerical error occurred outside the per-SNP tests "
       << "(while reading or preparing the data, the relatedness matrix, the "
       << "eigen-decomposition or the null model), so GEMMA stops. Check the "
       << "phenotype (enough variance and individuals), the covariates (not "
       << "collinear) and the relatedness matrix (matching individuals, positive "
       << "semi-definite); rerun with -debug for details.\n";
  gemma::stop(text.str(), EXIT_FAILURE, true); // -debug: SIGINT for gdb
}

// Stop if a univariate null model (no SNP) that the requested tests use could not be
// fitted (#275). The Wald test (-lmm 1) is the REML test, the LRT (-lmm 2) and the
// score test (-lmm 3) use the ML null fit, -lmm 5 (residuals) uses the REML fit, and
// -lmm 4 and every other mode use both. A failed fit that is not used gives a warning and nan for the
// log values derived from it (pve and se(pve) for REML), and the run continues.
static void check_null_model(PARAM &cPar, const gsl_vector *y) {
  const bool remle_failed =
      std::isnan(cPar.logl_remle_H0) || std::isnan(cPar.l_remle_null);
  const bool mle_failed = std::isnan(cPar.logl_mle_H0) || std::isnan(cPar.l_mle_null);
  if (!remle_failed && !mle_failed)
    return;
  const int a = cPar.a_mode;
  // any other mode (e.g. -lmm 9, which runs all tests) counts as using both fits
  const bool uses_remle = !(a == M_LMM2 || a == M_LMM3);
  const bool uses_mle = !(a == M_LMM1 || a == M_LMM5);
  if (!((remle_failed && uses_remle) || (mle_failed && uses_mle))) {
    std::ostringstream msg;
    msg << "the " << (remle_failed ? "REML" : "ML")
        << " null model (without SNPs) could not be fitted (log-likelihood "
        << (remle_failed ? cPar.logl_remle_H0 : cPar.logl_mle_H0) << ", lambda "
        << (remle_failed ? cPar.l_remle_null : cPar.l_mle_null)
        << "); the requested test does not use it, so the run continues and the "
        << "null-model values derived from it are written as nan (#275)";
    warning_msg(msg.str()); // repeated in the end-of-run summary and the log
    return;
  }
  double m = 0.0, v = 0.0;
  for (size_t i = 0; i < y->size; i++)
    m += gsl_vector_get(y, i) / y->size;
  for (size_t i = 0; i < y->size; i++)
    v += pow(gsl_vector_get(y, i) - m, 2) / (y->size > 1 ? y->size - 1 : 1);
  std::ostringstream text;
  text << "**** FAILED: the null model (without SNPs) could not be fitted: "
       << "REML log-likelihood " << cPar.logl_remle_H0 << " (lambda "
       << cPar.l_remle_null << "), MLE log-likelihood " << cPar.logl_mle_H0
       << " (lambda " << cPar.l_mle_null << "). Every SNP test depends on it, "
       << "so GEMMA stops.\n"
       << "     The phenotype has " << y->size << " analysed individuals and "
       << "variance " << v << ". Check that the phenotype varies, that the "
       << "covariates are not collinear and do not explain it completely, and "
       << "that the relatedness matrix matches the individuals (#275).\n";
  gemma::stop(text.str());
}

// Pre-flight check of K (#72): pairs of analysed individuals whose relatedness
// correlation K_ij / sqrt(K_ii K_jj) is above 0.99 are duplicated samples (or clones,
// identical twins, inbred lines of the same strain). Warning only.
static void check_K_near_identical(const gsl_matrix *K) {
  size_t n = K->size1, pairs = 0, first_i = 0, first_j = 0;
  for (size_t i = 0; i < n; i++) {
    double kii = gsl_matrix_get(K, i, i);
    if (kii <= 0)
      continue;
    for (size_t j = i + 1; j < n; j++) {
      double kjj = gsl_matrix_get(K, j, j);
      if (kjj <= 0)
        continue;
      if (gsl_matrix_get(K, i, j) / sqrt(kii * kjj) > 0.99) {
        if (pairs == 0) {
          first_i = i;
          first_j = j;
        }
        pairs++;
      }
    }
  }
  if (pairs > 0) {
    std::ostringstream m;
    m << "the relatedness matrix has " << pairs << " pair(s) of near-identical "
      << "individuals (correlation above 0.99), e.g. analysed individuals "
      << first_i + 1 << " and " << first_j + 1 << ": duplicated samples, clones or "
      << "individuals of the same inbred strain. If they are duplicates, keep one of "
      << "each pair (#72).";
    warning_msg(m.str());
  }
}

// Pre-flight check of K (#72, "MAF problems"): the standardized relatedness matrix
// (-gk 2) weights each SNP by 1 / (2p(1-p)), so SNPs with a very low minor allele
// frequency (only possible when -maf is lowered below its default 0.01) can dominate
// K. snpInfo[].maf holds the allele-1 frequency. Warning only.
static void check_K_rare_snps(const PARAM &cPar) {
  if (cPar.a_mode != M_KIN2)
    return;
  size_t rare = 0;
  double min_maf = 1;
  for (size_t t = 0; t < cPar.indicator_snp.size() && t < cPar.snpInfo.size(); t++) {
    if (cPar.indicator_snp[t] == 0)
      continue;
    double f = cPar.snpInfo[t].maf;
    double m = f < 0.5 ? f : 1 - f;
    if (m < 0.01) {
      rare++;
      min_maf = m < min_maf ? m : min_maf;
    }
  }
  if (rare > 0) {
    std::ostringstream w;
    w << rare << " SNP(s) with a minor allele frequency below 0.01 (lowest " << min_maf
      << ") are included in the standardized relatedness matrix (-gk 2), which weights "
      << "each SNP by 1/(2p(1-p)), so a few rare SNPs can dominate it. Use -maf 0.01 "
      << "or the centred matrix (-gk 1) (#72).";
    warning_msg(w.str());
  }
}

#if defined(OPENBLAS) && !defined(OPENBLAS_LEGACY)
#include <openblas_config.h>
#endif

void GEMMA::PrintHeader(void) {

  gemma::out() <<
    "GEMMA " << version << " (" << date << ") by Xiang Zhou, Pjotr Prins and team (C) 2012-" << year << endl;
  return;
}

// --version / -version: version and build information (the same as the log header)
void GEMMA::PrintVersion(void) {
  PrintHeader();
#ifdef __GNUC__
  gemma::out() << "compiler: GCC-compatible " << __GNUC__ << "." << __GNUC_MINOR__ << "."
       << __GNUC_PATCHLEVEL__ << endl;
#endif
  gemma::out() << "GSL " << GSL_VERSION << endl;
  gemma::out() << "htslib " << (vcf_supported() ? htslib_version_string() : "not built in (-vcf not available)") << endl;
  gemma::out() << "pgenlib " << (pgen_supported() ? pgenlib_version_string() : "not built in (-pfile not available)") << endl;
#if defined(OPENBLAS) && !defined(OPENBLAS_LEGACY)
  gemma::out() << "OpenBLAS" << OPENBLAS_VERSION << " - " << openblas_get_config() << endl;
#endif
}

void GEMMA::PrintLicense(void) {
  gemma::out() << endl;
  gemma::out() << "The Software Is Distributed Under GNU General Public "
       << "License, But May Also Require The Following Notifications." << endl;
  gemma::out() << endl;

  gemma::out() << "Including Lapack Routines In The Software May Require"
       << " The Following Notification:" << endl;
  gemma::out() << "Copyright (c) 1992-2010 The University of Tennessee and "
       << "The University of Tennessee Research Foundation.  All rights "
       << "reserved." << endl;
  gemma::out() << "Copyright (c) 2000-2010 The University of California "
       << "Berkeley. All rights reserved." << endl;
  gemma::out() << "Copyright (c) 2006-2010 The University of Colorado Denver. "
       << "All rights reserved." << endl;
  gemma::out() << endl;

  gemma::out() << "$COPYRIGHT$" << endl;
  gemma::out() << "Additional copyrights may follow" << endl;
  gemma::out() << "$HEADER$" << endl;
  gemma::out() << "Redistribution and use in source and binary forms, with or "
       << "without modification, are permitted provided that the following "
       << " conditions are met:" << endl;
  gemma::out() << "- Redistributions of source code must retain the above "
       << "copyright notice, this list of conditions and the following "
       << "disclaimer." << endl;
  gemma::out() << "- Redistributions in binary form must reproduce the above "
       << "copyright notice, this list of conditions and the following "
       << "disclaimer listed in this license in the documentation and/or "
       << "other materials provided with the distribution." << endl;
  gemma::out() << "- Neither the name of the copyright holders nor the names "
       << "of its contributors may be used to endorse or promote products "
       << "derived from this software without specific prior written "
       << "permission." << endl;
  gemma::out() << "The copyright holders provide no reassurances that the "
       << "source code provided does not infringe any patent, copyright, "
       << "or any other "
       << "intellectual property rights of third parties. "
       << "The copyright holders disclaim any liability to any recipient "
       << "for claims brought against "
       << "recipient by any third party for infringement of that parties "
       << "intellectual property rights. " << endl;
  gemma::out() << "THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND "
       << "CONTRIBUTORS \"AS IS\" AND ANY EXPRESS OR IMPLIED WARRANTIES, "
       << "INCLUDING, BUT NOT "
       << "LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND "
       << "FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT "
       << "SHALL THE COPYRIGHT "
       << "OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, "
       << "INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES "
       << "(INCLUDING, BUT NOT "
       << "LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; "
       << "LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) "
       << "HOWEVER CAUSED AND ON ANY "
       << "THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, "
       << "OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY "
       << "OUT OF THE USE "
       << "OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF "
       << "SUCH DAMAGE." << endl;
  gemma::out() << endl;

  return;
}

void GEMMA::PrintHelp(size_t option) {

  if (option == 0) {
    gemma::out() << endl;
    gemma::out() << " type ./gemma -h [num] for detailed help" << endl;
    gemma::out() << " options: " << endl;
    gemma::out() << "  1: quick guide" << endl;
    gemma::out() << "  2: file I/O related" << endl;
    gemma::out() << "  3: SNP QC" << endl;
    gemma::out() << "  4: calculate relatedness matrix" << endl;
    gemma::out() << "  5: perform eigen decomposition" << endl;
    gemma::out() << "  6: perform variance component estimation" << endl;
    gemma::out() << "  7: fit a linear model" << endl;
    gemma::out() << "  8: fit a linear mixed model" << endl;
    gemma::out() << "  9: fit a multivariate linear mixed model" << endl;
    gemma::out() << " 10: fit a Bayesian sparse linear mixed model" << endl;
    gemma::out() << " 11: obtain predicted values" << endl;
    gemma::out() << " 12: calculate snp variance covariance" << endl;
    gemma::out() << " 13: note" << endl;
    gemma::out() << " 14: debug options" << endl;
    gemma::out() << endl;
  }

  if (option == 1) {
    gemma::out() << " QUICK GUIDE" << endl;
    gemma::out() << " to generate a relatedness matrix: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -gk [num] -o [prefix]" << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -gk [num] -o [prefix]"
         << endl;
    gemma::out() << " to generate the S matrix: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -gs -o [prefix]" << endl;
    gemma::out() << "         ./gemma -p [filename] -g [filename] -gs -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -cat [filename] -gs -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -p [filename] -g [filename] -cat [filename] -gs "
            "-o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -sample [num] -gs -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -p [filename] -g [filename] -sample [num] -gs -o "
            "[prefix]"
         << endl;
    gemma::out() << " to generate the q vector: " << endl;
    gemma::out() << "         ./gemma -beta [filename] -gq -o [prefix]" << endl;
    gemma::out() << "         ./gemma -beta [filename] -cat [filename] -gq -o [prefix]"
         << endl;
    gemma::out() << " to generate the ldsc weigthts: " << endl;
    gemma::out() << "         ./gemma -beta [filename] -gw -o [prefix]" << endl;
    gemma::out() << "         ./gemma -beta [filename] -cat [filename] -gw -o [prefix]"
         << endl;
    gemma::out() << " to perform eigen decomposition of the relatedness matrix: "
         << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -k [filename] -eigen -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -k [filename] -eigen "
            "-o [prefix]"
         << endl;
    gemma::out() << " to estimate variance components: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -k [filename] -vc [num] -o "
            "[prefix]"
         << endl;
    gemma::out() << "         ./gemma -p [filename] -k [filename] -vc [num] -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -mk [filename] -vc [num] -o "
            "[prefix]"
         << endl;
    gemma::out()
        << "         ./gemma -p [filename] -mk [filename] -vc [num] -o [prefix]"
        << endl;
    gemma::out() << "         ./gemma -beta [filename] -cor [filename] -vc [num] -o "
            "[prefix]"
         << endl;
    gemma::out() << "         ./gemma -beta [filename] -cor [filename] -cat [filename] "
            "-vc [num] -o [prefix]"
         << endl;
    gemma::out() << "         options for the above two commands: -crt -windowbp [num]"
         << endl;
    gemma::out() << "         ./gemma -mq [filename] -ms [filename] -mv [filename] -vc "
            "[num] -o [prefix]"
         << endl;
    gemma::out() << "         or with summary statistics, replace bfile with mbfile, "
            "or g or mg; vc=1 for HE weights and vc=2 for LDSC weights"
         << endl;
    gemma::out() << "         ./gemma -beta [filename] -bfile [filename] -cat "
            "[filename] -wsnp [filename] -wcat [filename] -vc [num] -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -beta [filename] -bfile [filename] -cat "
            "[filename] -wsnp [filename] -wcat [filename] -ci [num] -o [prefix]"
         << endl;
    gemma::out() << " to fit a linear mixed model: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -k [filename] -lmm [num] -o "
            "[prefix]"
         << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -a [filename] -k "
            "[filename] -lmm [num] -o [prefix]"
         << endl;
    gemma::out() << " to fit a linear mixed model to test g by e effects: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -gxe [filename] -k [filename] "
            "-lmm [num] -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -a [filename] -gxe "
            "[filename] -k [filename] -lmm [num] -o [prefix]"
         << endl;
    gemma::out() << " to fit a univariate linear mixed model with different residual "
            "weights for different individuals: "
         << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -widv [filename] -k [filename] "
            "-lmm [num] -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -a [filename] "
            "-widv [filename] -k [filename] -lmm [num] -o [prefix]"
         << endl;
    gemma::out() << " to fit a multivariate linear mixed model: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -k [filename] -lmm [num] -n "
            "[pheno cols...] -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -a [filename] -k "
            "[filename] -lmm [num] -n [pheno cols...] -o [prefix]"
         << endl;
    gemma::out() << " to fit a Bayesian sparse linear mixed model: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -bslmm [num] -o [prefix]" << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -a [filename] -bslmm "
            "[num] -o [prefix]"
         << endl;
    gemma::out() << " to obtain predicted values: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -epm [filename] -emu [filename] "
            "-ebv [filename] -k [filename] -predict [num] -o [prefix]"
         << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -epm [filename] -emu "
            "[filename] -ebv [filename] -k [filename] -predict [num] -o "
            "[prefix]"
         << endl;
    gemma::out() << " to calculate correlations between SNPs: " << endl;
    gemma::out() << "         ./gemma -bfile [prefix] -calccor -o [prefix]" << endl;
    gemma::out() << "         ./gemma -g [filename] -p [filename] -calccor -o [prefix]"
         << endl;
    gemma::out() << endl;
  }

  if (option == 2) {
    gemma::out() << " FILE I/O RELATED OPTIONS" << endl;
    gemma::out() << " -bfile    [prefix]       "
         << " specify input PLINK binary ped file prefix." << endl;
    gemma::out() << "          requires: *.fam, *.bim and *.bed files" << endl;
    gemma::out() << "          missing value: -9" << endl;
    gemma::out() << "          effect allele (allele1): .bim column 5; genotypes count its "
            "copies"
         << endl;
    gemma::out() << " -vcf      [filename]     "
         << " VCF, bgzipped VCF or BCF genotypes (needs a GEMMA built with htslib,"
         << endl;
    gemma::out() << "                          "
         << " make WITH_HTSLIB=1). allele1 = ALT; value FORMAT/DS if the header"
         << endl;
    gemma::out() << "                          "
         << " defines it, else GT; multi-allelic, symbolic and monomorphic records"
         << endl;
    gemma::out() << "                          "
         << " skipped; CHROM/POS from the records (no -a). Requires -ids and -p" << endl;
    gemma::out() << " -pfile    [prefix]       "
         << " PLINK 2 genotypes PREFIX.pgen + .pvar (or .bim) + .psam (or .fam); needs"
         << endl;
    gemma::out() << "                          "
         << " a GEMMA built with pgenlib (make WITH_PGEN=1). allele1 = ALT; value the"
         << endl;
    gemma::out() << "                          "
         << " ALT dosage if stored, else the hard call; multi-allelic records skipped;"
         << endl;
    gemma::out() << "                          "
         << " rows of -p are the .psam samples in order; CHROM/POS from the .pvar (no -a)"
         << endl;
    gemma::out() << " -ids      [filename|vcf] "
         << " with -vcf: one VCF sample ID per phenotype row, in the row order of -p"
         << endl;
    gemma::out() << "                          "
         << " and -c; vcf: the phenotype rows are the VCF samples in header order"
         << endl;
    gemma::out() << " -vcf-field [DS|GT]       "
         << " with -vcf: read FORMAT/DS or FORMAT/GT (default: DS if defined, else GT)"
         << endl;
    gemma::out() << " -vcf-haploid [1|2]       "
         << " with -vcf: haploid calls (e.g. male X) as 0/1 ALT copies (default) or 0/2"
         << endl;
    gemma::out() << " -vcf-pass                "
         << " with -vcf: use only records with FILTER PASS or . (default: all records)"
         << endl;
    gemma::out() << " -g        [filename]     "
         << " specify input BIMBAM mean genotype file name" << endl;
    gemma::out() << "          format: rs#1, allele1, allele0, genotype for individual "
            "1, genotype for individual 2, ..."
         << endl;
    gemma::out() << "                  rs#2, allele1, allele0, genotype for individual "
            "1, genotype for individual 2, ..."
         << endl;
    gemma::out() << "          genotypes are the expected number of copies of allele1, "
            "the effect allele"
         << endl;
    gemma::out() << "          beta and af in the output refer to allele1, which GEMMA "
            "never recodes,"
         << endl;
    gemma::out() << "          even when it is the major allele (the log counts such SNPs)"
         << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out() << " -p        [filename]     "
         << " specify input BIMBAM-style phenotype file name (when used with PLINK .fam phenotypes are ignored)" << endl;
    gemma::out() << "          format: phenotype for individual 1" << endl;
    gemma::out() << "                  phenotype for individual 2" << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out() << " -a        [filename]     "
         << " specify input BIMBAM SNP annotation file name (optional)" << endl;
    gemma::out() << "          format: rs#1, base_position, chr_number" << endl;
    gemma::out() << "                  rs#2, base_position, chr_number" << endl;
    gemma::out() << "                  ..." << endl;

    gemma::out() << " -gxe      [filename]     "
         << " specify input file that contains a column of environmental "
            "factor for g by e tests"
         << endl;
    gemma::out() << "          format: variable for individual 1" << endl;
    gemma::out() << "                  variable for individual 2" << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out() << " -widv   [filename]     "
         << " weight file contains a column of positive values to be used "
         << "as weights for residuals---each weight corresponds to an "
         << "individual, in which a high weight corresponds to high "
         << "residual error variance for this individual (similar in "
         << "format to phenotype file): Var(e_i) proportional to w_i; NA leaves the "
         << "individual out. Used by -lmm 1-5 and 9 with -k (univariate and "
         << "multivariate LMM, -gxe, -n-each); other analyses stop with an error"
         << endl;
    gemma::out() << "          format: variable for individual 1" << endl;
    gemma::out() << "                  variable for individual 2" << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out() << " -k        [filename]     "
         << " specify input kinship/relatedness matrix file name" << endl;
    gemma::out() << " -mk       [filename]     "
         << " specify input file which contains a list of kinship/relatedness "
            "matrices"
         << endl;
    gemma::out() << " -u        [filename]     "
         << " specify input file containing the eigen vectors of the "
            "kinship/relatedness matrix"
         << endl;
    gemma::out() << " -d        [filename]     "
         << " specify input file containing the eigen values of the "
            "kinship/relatedness matrix"
         << endl;
    gemma::out() << " -c        [filename]     "
         << " specify input covariates file name (optional)" << endl;
    gemma::out() << " -cat      [filename]     "
         << " specify input category file name (optional), which contains rs "
            "cat1 cat2 ..."
         << endl;
    gemma::out() << " -beta     [filename]     "
         << " specify input beta file name (optional), which contains rs beta "
            "se_beta n_total (or n_mis and n_obs) estimates from a lm model"
         << endl;
    gemma::out() << " -cor      [filename]     "
         << " specify input correlation file name (optional), which contains "
            "rs window_size correlations from snps"
         << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out() << "          note: the intercept (a column of 1s) may need to be "
            "included"
         << endl;
    gemma::out() << " -epm      [filename]     "
         << " specify input estimated parameter file name" << endl;
    gemma::out() << " -en [n1] [n2] [n3] [n4]  "
         << " specify values for the input estimated parameter file (with a "
            "header)"
         << endl;
    gemma::out() << "          options: n1: rs column number" << endl;
    gemma::out() << "                   n2: estimated alpha column number (0 to ignore)"
         << endl;
    gemma::out() << "                   n3: estimated beta column number (0 to ignore)"
         << endl;
    gemma::out() << "                   n4: estimated gamma column number (0 to ignore)"
         << endl;
    gemma::out() << "          default: 2 5 6 7 if -ebv is not specified; 2 0 6 7 if "
            "-ebv is specified"
         << endl;
    gemma::out() << " -ebv      [filename]     "
         << " specify input estimated random effect (breeding value) file name"
         << endl;
    gemma::out() << "          format: value for individual 1" << endl;
    gemma::out() << "                  value for individual 2" << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out() << " -emu      [filename]     "
         << " specify input log file name containing estimated mean" << endl;
    gemma::out() << " -mu       [num]          "
         << " specify input estimated mean value" << endl;
    gemma::out() << " -gene     [filename]     "
         << " specify input gene expression file name" << endl;
    gemma::out() << "          format: header" << endl;
    gemma::out() << "                  gene1, count for individual 1, count for "
            "individual 2, ..."
         << endl;
    gemma::out() << "                  gene2, count for individual 1, count for "
            "individual 2, ..."
         << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: not allowed" << endl;
    gemma::out() << " -r        [filename]     "
         << " specify input total read count file name" << endl;
    gemma::out() << "          format: total read count for individual 1" << endl;
    gemma::out() << "                  total read count for individual 2" << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out()
        << " -snps     [filename]     "
        << " specify input snps file name to only analyze a certain set of snps"
        << endl;
    gemma::out() << "          format: rs#1" << endl;
    gemma::out() << "                  rs#2" << endl;
    gemma::out() << "                  ..." << endl;
    gemma::out() << "          missing value: NA" << endl;
    gemma::out() << " -silence                 "
         << " silent terminal display" << endl;
    gemma::out() << " -km       [num]          "
         << " specify input kinship/relatedness file type (default 1)." << endl;
    gemma::out() << "          options: 1: \"n by n matrix\" format" << endl;
    gemma::out() << "                   2: \"id  id  value\" format" << endl;
    gemma::out() << " -n        [num]          "
         << " specify phenotype column in the phenotype/*.fam file (optional; "
            "default 1)"
         << endl;
    gemma::out() << " -pace     [num]          "
         << " specify terminal display update pace (default 1,000 SNPs or "
            "1,000 iterations)."
         << endl;
    gemma::out() << " -outdir   [path]         "
         << " specify output directory path (default \"./output/\")" << endl;
    gemma::out() << " -o        [prefix]       "
         << " specify output file prefix (default \"result\")" << endl;
    gemma::out() << "          output: prefix.cXX.txt or prefix.sXX.txt from "
            "kinship/relatedness matrix estimation"
         << endl;
    gemma::out() << "          output: prefix.assoc.txt and prefix.log.txt form "
            "association tests"
         << endl;
    gemma::out() << endl;
  }

  if (option == 3) {
    gemma::out() << " SNP QC OPTIONS" << endl;
    gemma::out() << " -miss     [num]          "
         << " specify missingness threshold (default 0.05)" << endl;
    gemma::out() << " -maf      [num]          "
         << " specify minor allele frequency threshold (default 0.01)" << endl;
    gemma::out() << " -hwe      [num]          "
         << " specify HWE test p value threshold (default 0; no test)" << endl;
    gemma::out() << " -r2       [num]          "
         << " specify r-squared threshold (default 0.9999)" << endl;
    gemma::out() << " -notsnp                  "
         << " minor allele frequency cutoff is not used" << endl;
    gemma::out() << " SNPs are removed in this order: not in the -snps list, missingness,"
         << endl
         << " minor allele frequency, monomorphic, HWE, r-squared with the"
         << endl
         << " covariates; screen and log report how many each filter removed,"
         << endl
         << " per chromosome. To switch a filter off: -miss 1, -maf 0, -hwe 0"
         << endl
         << " (default), -r2 1. Monomorphic SNPs are always removed." << endl;
    gemma::out() << endl;
  }

  if (option == 4) {
    gemma::out() << " RELATEDNESS MATRIX (K) CALCULATION OPTIONS" << endl;
    gemma::out() << " -loco     [chr]          "
         << " leave one chromosome out (LOCO) by name (BIMBAM: requires -a; "
            "PLINK: .bim chromosomes)"
         << endl;
    gemma::out() << " -a        [filename]     "
         << " specify input BIMBAM SNP annotation file name (LOCO only)"
         << endl;
    gemma::out() << " -gk       [num]          "
         << " specify which type of kinship/relatedness matrix to generate "
            "(default 1)"
         << endl;
    gemma::out() << "          options: 1: centered XX^T/p" << endl;
    gemma::out() << "                   2: standardized XX^T/p" << endl;
    gemma::out() << "          note: non-polymorphic SNPs are excluded " << endl;
    gemma::out() << " -kbin                    "
         << " write K as a binary file (prefix.cXX.bin / .sXX.bin: exact doubles,"
         << endl;
    gemma::out() << "                          "
         << " lower triangle: 4 n^2 bytes, about 1/4 of the text file); -k reads both"
         << endl;
    gemma::out() << "                          "
         << " formats. Results can differ from the text K in the last digits (the"
         << endl;
    gemma::out() << "                          "
         << " text file has 10 significant digits)" << endl;
    gemma::out() << endl;
  }

  if (option == 5) {
    gemma::out() << " EIGEN-DECOMPOSITION OPTIONS" << endl;
    gemma::out() << " -eigen                   "
         << " specify to perform eigen decomposition of the loaded relatedness "
            "matrix"
         << endl;
    gemma::out() << endl;
  }

  if (option == 6) {
    gemma::out() << " VARIANCE COMPONENT ESTIMATION OPTIONS" << endl;
    gemma::out() << " -vc                      "
         << " specify to perform variance component estimation for the loaded "
            "relatedness matrix/matrices"
         << endl;
    gemma::out()
        << "          options (with kinship file):   1: HE regression (default)"
        << endl;
    gemma::out() << "                                         2: REML" << endl;
    gemma::out() << "          options (with beta/cor files): 1: Centered genotypes "
            "(default)"
         << endl;
    gemma::out() << "                                         2: Standardized genotypes"
         << endl;
    gemma::out() << "                                         -crt -windowbp [num]"
         << " specify the window size based on bp (default 1000000; 1Mb)"
         << endl;
    gemma::out() << "                                         -crt -windowcm [num]"
         << " specify the window size based on cm (default 0)" << endl;
    gemma::out() << "                                         -crt -windowns [num]"
         << " specify the window size based on number of snps (default 0)"
         << endl;
    gemma::out() << " -ci       [num]          "
         << " with summary statistics: algorithm for the standard errors (default 1;"
         << endl;
    gemma::out() << "                          "
         << " 1: MQS-HEW, 2: MQS-LDW)" << endl;
    gemma::out() << endl;
  }

  if (option == 7) {
    gemma::out() << " LINEAR MODEL OPTIONS" << endl;
    gemma::out() << " -lm       [num]         "
         << " specify analysis options (default 1)." << endl;
    gemma::out() << "          options: 1: Wald test" << endl;
    gemma::out() << "                   2: Likelihood ratio test" << endl;
    gemma::out() << "                   3: Score test" << endl;
    gemma::out() << "                   4: 1-3" << endl;
    gemma::out() << endl;
  }

  if (option == 8) {
    gemma::out() << " LINEAR MIXED MODEL OPTIONS" << endl;
    gemma::out() << " -lmm      [num]         "
         << " specify analysis options (default 1)." << endl;
    gemma::out() << "          options: 1: Wald test" << endl;
    gemma::out() << "                   2: Likelihood ratio test" << endl;
    gemma::out() << "                   3: Score test" << endl;
    gemma::out() << "                   4: 1-3" << endl;
    gemma::out() << "                   5: Parameter estimation in the null model only" << endl;
    gemma::out() << "                   9: same as option 2, but with additive effect"
         << endl;
    gemma::out() << " -lmin     [num]          "
         << " specify minimal value for lambda (default 1e-5)" << endl;
    gemma::out() << " -lmax     [num]          "
         << " specify maximum value for lambda (default 1e+5)" << endl;
    gemma::out()
         << " -region   [num]          "
         << " specify the number of regions used to evaluate lambda (default 10)"
         << endl;
    gemma::out() << " -loco     [chr]          "
         << " leave one chromosome out (LOCO) by name (BIMBAM: requires -a; "
            "PLINK: .bim chromosomes)"
         << endl;
    gemma::out() << " -loco all                "
         << " LOCO for every chromosome in one run (-lmm 1-4/9, one phenotype, "
            "no -k):"
         << endl;
    gemma::out() << "                          "
         << " computes each chromosome's relatedness matrix (as -gk 1) from the "
            "SNPs"
         << endl;
    gemma::out() << "                          "
         << " on the other chromosomes and writes one .assoc.txt; per-chromosome "
            "null"
         << endl;
    gemma::out() << "                          "
         << " models in <prefix>.loco.txt. Chromosomes: -a annotation (BIMBAM) or "
            ".bim"
         << endl;
    gemma::out() << " -loco-gk  [num]          "
         << " with -loco all: relatedness matrix type, 1 centred (as -gk 1, default) "
            "or 2"
         << endl;
    gemma::out() << "                          "
         << " standardised (as -gk 2)" << endl;
    gemma::out() << " -threads  [num]          "
         << " number of threads for the per-SNP tests (default: OMP_NUM_THREADS"
         << endl;
    gemma::out() << "                          "
         << " if set, else 1). Any -threads above 1 give the same results; -threads 1"
         << endl;
    gemma::out() << "                          "
         << " uses the BLAS threads in the per-SNP tests too (as 0.98.5). With one BLAS"
         << endl;
    gemma::out() << "                          "
         << " thread every -threads setting gives the same results" << endl;
    gemma::out() << " -blas-threads [num]      "
         << " number of OpenBLAS threads for the work outside the per-SNP tests"
         << endl;
    gemma::out() << "                          "
         << " (kinship, eigendecomposition, UtX, BSLMM; default: the environment's,"
         << endl;
    gemma::out() << "                          "
         << " OPENBLAS_NUM_THREADS, else OpenBLAS's own). Inside the per-SNP tests"
         << endl;
    gemma::out() << "                          "
         << " BLAS runs in one thread when -threads > 1. BSLMM results depend on it"
         << endl;
    gemma::out() << " -n-each   [cols]         "
         << " univariate LMM for each listed phenotype column in one run, e.g."
         << endl;
    gemma::out() << "                          "
         << " -n-each 1-100 (lists and ranges). Genotypes, K's eigendecomposition and"
         << endl;
    gemma::out() << "                          "
         << " UtX are computed once. Output prefix.p<col>.assoc.txt (identical to a run"
         << endl;
    gemma::out() << "                          "
         << " with -n <col>) and prefix.pheno_null.txt (null models). The phenotypes"
         << endl;
    gemma::out() << "                          "
         << " must have the same missing individuals. -n 1 2 is the multivariate LMM"
         << endl;
    gemma::out() << " -mem-limit [size]        "
         << " memory budget for the genotype blocks of -lmm, multivariate -lmm and"
         << endl;
    gemma::out() << "                          "
         << " -loco all, e.g. 8G or 512M (plain number: GB). Block = (size - 2 n^2 x 8"
         << endl;
    gemma::out() << "                          "
         << " bytes) / (2 n x 8) SNPs, at most 20,000 (n: analysed individuals). The"
         << endl;
    gemma::out() << "                          "
         << " default budget is 2 GB for the blocks. Results do not depend on it" << endl;
    gemma::out() << " -checks                  "
         << " also write prefix.checks.txt: chr, rs, ps, status (ok, flagged, failed)"
         << endl;
    gemma::out() << "                          "
         << " and reasons of each SNP result. The counts are always printed at the end"
         << endl;
    gemma::out() << "                          "
         << " of -lmm, -loco, -n-each and multivariate -lmm runs (## checks: ...)" << endl;
    gemma::out() << " -precise-cov             "
         << " univariate -lmm 1-4 and 9 (also -n-each, -loco all): centre the phenotype"
         << endl;
    gemma::out() << "                          "
         << " and covariates (when -c has an intercept) and use an orthonormal basis of"
         << endl;
    gemma::out() << "                          "
         << " the covariates (QR); same results in exact arithmetic, fewer digits lost"
         << endl;
    gemma::out() << "                          "
         << " for a shifted phenotype or nearly collinear covariates (opt-in, new in 1.0.1)"
         << endl;
    gemma::out() << " -ml-contrast             "
         << " univariate -lmm 2, 3, 4 and 9 (also -n-each, -loco all): ML on contrasts;"
         << endl;
    gemma::out() << "                          "
         << " remove the directions of null(K) that the covariates span (the intercept"
         << endl;
    gemma::out() << "                          "
         << " with a centred K) before the ML fits, so the ML likelihood is bounded;"
         << endl;
    gemma::out() << "                          "
         << " changes l_mle, p_lrt, p_score, logl_H1 (opt-in, new in 1.0.1)" << endl;
    gemma::out() << endl;
  }

  if (option == 9) {
    gemma::out() << " MULTIVARIATE LINEAR MIXED MODEL OPTIONS" << endl;
    gemma::out() << " -n [pheno cols...] - range of phenotypes" << endl;
    gemma::out() << " -pnr				     "
         << " specify the pvalue threshold to use the Newton-Raphson's method "
            "(default 0.001)"
         << endl;
    gemma::out() << " -emi				     "
         << " specify the maximum number of iterations for the PX-EM method in "
            "the null (default 10000)"
         << endl;
    gemma::out() << " -nri				     "
         << " specify the maximum number of iterations for the "
            "Newton-Raphson's method in the null (default 100)"
         << endl;
    gemma::out() << " -emp				     "
         << " specify the precision for the PX-EM method in the null (default "
            "0.0001)"
         << endl;
    gemma::out() << " -nrp				     "
         << " specify the precision for the Newton-Raphson's method in the "
            "null (default 0.0001)"
         << endl;
    gemma::out() << " -crt				     "
         << " specify to output corrected pvalues for these pvalues that are "
            "below the -pnr threshold"
         << endl;
    gemma::out() << endl;
  }

  if (option == 10) {
    gemma::out() << " MULTI-LOCUS ANALYSIS OPTIONS" << endl;
    gemma::out() << " -bslmm	  [num]			 "
         << " specify analysis options (default 1)." << endl;
    gemma::out() << "          options: 1: BSLMM" << endl;
    gemma::out() << "                   2: standard ridge regression/GBLUP (no mcmc)"
         << endl;
    gemma::out() << "                   3: probit BSLMM (requires 0/1 phenotypes)"
         << endl;
    gemma::out()
        << "                   4: BSLMM with DAP for Hyper Parameter Estimation"
        << endl;
    gemma::out() << "                   5: BSLMM with DAP for Fine Mapping" << endl;

    gemma::out() << "   MCMC OPTIONS" << endl;
    gemma::out() << "   Prior" << endl;
    gemma::out() << " -hmin     [num]          "
         << " specify minimum value for h (default 0)" << endl;
    gemma::out() << " -hmax     [num]          "
         << " specify maximum value for h (default 1)" << endl;
    gemma::out() << " -rmin     [num]          "
         << " specify minimum value for rho (default 0)" << endl;
    gemma::out() << " -rmax     [num]          "
         << " specify maximum value for rho (default 1)" << endl;
    gemma::out() << " -pmin     [num]          "
         << " specify minimum value for log10(pi) (default log10(1/p), where p "
            "is the number of analyzed SNPs )"
         << endl;
    gemma::out() << " -pmax     [num]          "
         << " specify maximum value for log10(pi) (default log10(1) )" << endl;
    gemma::out() << " -smin     [num]          "
         << " specify minimum value for |gamma| (default 0)" << endl;
    gemma::out() << " -smax     [num]          "
         << " specify maximum value for |gamma| (default 300)" << endl;

    gemma::out() << "   Proposal" << endl;
    gemma::out() << " -gmean    [num]          "
         << " specify the mean for the geometric distribution (default: 2000)"
         << endl;
    gemma::out() << " -hscale   [num]          "
         << " specify the step size scale for the proposal distribution of h "
            "(value between 0 and 1, default min(10/sqrt(n),1) )"
         << endl;
    gemma::out() << " -rscale   [num]          "
         << " specify the step size scale for the proposal distribution of rho "
            "(value between 0 and 1, default min(10/sqrt(n),1) )"
         << endl;
    gemma::out() << " -pscale   [num]          "
         << " specify the step size scale for the proposal distribution of "
            "log10(pi) (value between 0 and 1, default min(5/sqrt(n),1) )"
         << endl;

    gemma::out() << "   Others" << endl;
    gemma::out() << " -w        [num]          "
         << " specify burn-in steps (default 100,000)" << endl;
    gemma::out() << " -s        [num]          "
         << " specify sampling steps (default 1,000,000)" << endl;
    gemma::out() << " -rpace    [num]          "
         << " specify recording pace, record one state in every [num] steps "
            "(default 10)"
         << endl;
    gemma::out() << " -wpace    [num]          "
         << " specify writing pace, write values down in every [num] recorded "
            "steps (default 1000)"
         << endl;
    gemma::out() << " -seed     [num]          "
         << " specify random seed (a random seed is generated by default)"
         << endl;
    gemma::out() << " -mh       [num]          "
         << " specify number of MH steps in each iteration (default 10)"
         << endl;
    gemma::out() << "          requires: 0/1 phenotypes and -bslmm 3 option" << endl;
    gemma::out() << endl;
  }

  if (option == 11) {
    gemma::out() << " PREDICTION OPTIONS" << endl;
    gemma::out() << " -predict  [num]			 "
         << " specify prediction options (default 1)." << endl;
    gemma::out() << "          options: 1: predict for individuals with missing "
            "phenotypes"
         << endl;
    gemma::out() << "                   2: predict for individuals with missing "
            "phenotypes, and convert the predicted values to probability "
            "scale. Use only for files fitted with -bslmm 3 option"
         << endl;
    gemma::out() << endl;
  }

  if (option == 12) {
    gemma::out() << " CALC CORRELATION OPTIONS" << endl;
    gemma::out() << " -calccor       			 " << endl;
    gemma::out() << " -windowbp       [num]            "
         << " specify the window size based on bp (default 1000000; 1Mb)"
         << endl;
    gemma::out() << " -windowcm       [num]            "
         << " specify the window size based on cm (default 0; not used)"
         << endl;
    gemma::out() << " -windowns       [num]            "
         << " specify the window size based on number of snps (default 0; not "
            "used)"
         << endl;
    gemma::out() << endl;
  }

  if (option == 13) {
    gemma::out() << " NOTE" << endl;
    gemma::out() << " 1. Only individuals with non-missing phenotoypes and covariates "
            "will be analyzed."
         << endl;
    gemma::out() << " 2. Missing genotoypes will be repalced with the mean genotype of "
            "that SNP."
         << endl;
    gemma::out() << " 3. For lmm analysis, memory should be large enough to hold the "
            "relatedness matrix and to perform eigen decomposition."
         << endl;
    gemma::out() << " 4. For multivariate lmm analysis, use a large -pnr for each snp "
            "will increase computation time dramatically."
         << endl;
    gemma::out() << " 5. For bslmm analysis, in addition to 3, memory should be large "
            "enough to hold the whole genotype matrix."
         << endl;
    gemma::out() << endl;
  }

  if (option == 14) {
    gemma::out() << " DEBUG OPTIONS" << endl;
    gemma::out() << " -check                   enable checks (slower)" << endl;
    gemma::out() << " -no-fpe-check            disable hardware floating point checking" << endl;
    gemma::out() << " -strict                  strict mode will stop when there is a problem" << endl;
    gemma::out() << " -silence                 silent terminal display" << endl;
    gemma::out() << " -debug                   debug output" << endl;
    gemma::out() << " -debug-data              debug data output" << endl;
    gemma::out() << " -nind       [num]        read up to num individuals" << endl;
    gemma::out() << " -issue      [num]        enable tests relevant to issue tracker" << endl;
    gemma::out() << " -legacy                  run gemma in legacy mode" << endl;
    gemma::out() << endl;
  }

  gemma::out() << "The GEMMA software is distributed under the GNU General Public v3" << endl;
  gemma::out() << "   -license    show license information" << endl;
  gemma::out() <<
    "   see also https://xiangzhou.github.io/, https://github.com/genetics-statistics" << endl;
  return;
}

// OPTIONS
// -------
// gk:      21-22
// gs:      25-26
// gq:      27-28
// eigen:   31-32
// lmm:     1-5
// bslmm:   11-15
// predict: 41-43
// lm:      51
// vc:      61
// ci:      66-67
// calccor: 71
// gw:      72

void GEMMA::Assign(int argc, char **argv, PARAM &cPar) {
  string str;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "-bfile") == 0 || strcmp(argv[i], "--bfile") == 0 ||
        strcmp(argv[i], "-b") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_bfile = str;
    } else if (strcmp(argv[i], "-mbfile") == 0 ||
               strcmp(argv[i], "--mbfile") == 0 ||
               strcmp(argv[i], "-mb") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_mbfile = str;
    } else if (strcmp(argv[i], "-silence") == 0 || strcmp(argv[i], "--quiet") == 0) {
      debug_set_quiet_mode(true);
    } else if (strcmp(argv[i], "-g") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_geno = str;
    } else if (strcmp(argv[i], "-mg") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_mgeno = str;
    } else if (strcmp(argv[i], "-p") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_pheno = str;
    } else if (strcmp(argv[i], "-a") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_anno = str;
    } else if (strcmp(argv[i], "-gxe") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_gxe = str;
    } else if (strcmp(argv[i], "-widv") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_weight = str;
    } else if (strcmp(argv[i], "-wsnp") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_wsnp = str;
    } else if (strcmp(argv[i], "-wcat") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_wcat = str;
    } else if (strcmp(argv[i], "-k") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_kin = str;
    } else if (strcmp(argv[i], "-mk") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_mk = str;
    } else if (strcmp(argv[i], "-u") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_ku = str;
    } else if (strcmp(argv[i], "-d") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_kd = str;
    } else if (strcmp(argv[i], "-c") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_cvt = str;
    } else if (strcmp(argv[i], "-cat") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_cat = str;
    } else if (strcmp(argv[i], "-mcat") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_mcat = str;
    } else if (strcmp(argv[i], "-catc") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_catc = str;
    } else if (strcmp(argv[i], "-mcatc") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_mcatc = str;
    } else if (strcmp(argv[i], "-beta") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_beta = str;
    } else if (strcmp(argv[i], "-bf") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_bf = str;
    } else if (strcmp(argv[i], "-hyp") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_hyp = str;
    } else if (strcmp(argv[i], "-cor") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_cor = str;
    } else if (strcmp(argv[i], "-study") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_study = str;
    } else if (strcmp(argv[i], "-ref") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_ref = str;
    } else if (strcmp(argv[i], "-mstudy") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_mstudy = str;
    } else if (strcmp(argv[i], "-mref") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_mref = str;
    } else if (strcmp(argv[i], "-epm") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_epm = str;
    } else if (strcmp(argv[i], "-en") == 0) {
      while (argv[i + 1] != NULL && argv[i + 1][0] != '-') {
        ++i;
        str.clear();
        str.assign(argv[i]);
        cPar.est_column.push_back(atoi(str.c_str()));
      }
    } else if (strcmp(argv[i], "-ebv") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_ebv = str;
    } else if (strcmp(argv[i], "-emu") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_log = str;
    } else if (strcmp(argv[i], "-mu") == 0) {
      if (argv[i + 1] == NULL) {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.pheno_mean = atof(str.c_str());
    } else if (strcmp(argv[i], "-gene") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_gene = str;
    } else if (strcmp(argv[i], "-r") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_read = str;
    } else if (strcmp(argv[i], "-snps") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_snps = str;
    } else if (strcmp(argv[i], "-km") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.k_mode = atoi(str.c_str());
    } else if (strcmp(argv[i], "-n-each") == 0) { // v08: phenotypes, list/ranges
      vector<size_t> cols;
      while (argv[i + 1] != NULL && argv[i + 1][0] != '-') {
        ++i;
        str.assign(argv[i]);
        size_t dash = str.find('-');
        char *e1 = NULL, *e2 = NULL;
        long a = strtol(str.c_str(), &e1, 10), b = a;
        bool ok = e1 != str.c_str();
        if (ok && dash != string::npos) {
          ok = (size_t)(e1 - str.c_str()) == dash;
          b = strtol(str.c_str() + dash + 1, &e2, 10);
          ok = ok && *e2 == '\0' && e2 != str.c_str() + dash + 1;
        } else {
          ok = ok && *e1 == '\0';
        }
        if (!ok || a < 1 || b < a)
          gemma_fatal("-n-each takes phenotype columns and ranges such as 1 2 5-10, got '" +
                      str + "'");
        for (long c = a; c <= b; c++)
          cols.push_back((size_t)c);
      }
      if (cols.empty())
        gemma_fatal("-n-each needs at least one phenotype column, e.g. -n-each 1-100");
      cPar.p_column = cols;
      cPar.n_each = true;
    } else if (strcmp(argv[i], "-n") == 0) { // set pheno column (list/range)
      cPar.n_option = true;
      (cPar.p_column).clear();
      while (argv[i + 1] != NULL && argv[i + 1][0] != '-') {
        ++i;
        str.clear();
        str.assign(argv[i]);
        (cPar.p_column).push_back(atoi(str.c_str()));
      }
    } else if (strcmp(argv[i], "-pace") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.d_pace = atoi(str.c_str());
    } else if (strcmp(argv[i], "-outdir") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.path_out = str;
    } else if (strcmp(argv[i], "-o") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.file_out = str;
    } else if (strcmp(argv[i], "-miss") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.miss_level = atof(str.c_str());
    } else if (strcmp(argv[i], "-maf") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      if (cPar.maf_level != -1) {
        cPar.maf_level = atof(str.c_str());
      }
    } else if (strcmp(argv[i], "-hwe") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.hwe_level = atof(str.c_str());
    } else if (strcmp(argv[i], "-r2") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.r2_level = atof(str.c_str());
    } else if (strcmp(argv[i], "-notsnp") == 0) {
      cPar.maf_level = -1;
    } else if (strcmp(argv[i], "-loco") == 0) {
      assert(argv[i + 1]);
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.loco = str;
    } else if (strcmp(argv[i], "-loco-gk") == 0) {
      enforce_msg(i + 1 < argc, "-loco-gk needs a value (1 or 2)");
      ++i;
      str.assign(argv[i]);
      enforce_msg(str == "1" || str == "2",
                  "-loco-gk takes 1 (centred, as -gk 1) or 2 (standardised, as -gk 2)");
      cPar.loco_k_mode = atoi(str.c_str());
    } else if (strcmp(argv[i], "-gk") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = M_KIN; // default
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 20 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-gs") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 25;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 24 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-gq") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 27;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 26 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-gw") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 72;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 71 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-sample") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.ni_subsample = atoi(str.c_str());
    } else if (strcmp(argv[i], "-eigen") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 31;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 30 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-calccor") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 71;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 70 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-vc") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 61;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 60 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-ci") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 66;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 65 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-pve") == 0) {
      double s = 0;
      while (argv[i + 1] != NULL &&
             (argv[i + 1][0] != '-' || !isalpha(argv[i + 1][1]))) {
        ++i;
        str.clear();
        str.assign(argv[i]);
        cPar.v_pve.push_back(atof(str.c_str()));
        s += atof(str.c_str());
      }
      if (s == 1) {
        gemma::out() << "summation of pve equals one." << endl;
      }
    } else if (strcmp(argv[i], "-blocks") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.n_block = atoi(str.c_str());
    } else if (strcmp(argv[i], "-noconstrain") == 0) {
      cPar.noconstrain = true;
    } else if (strcmp(argv[i], "-lm") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 51;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 50 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-fa") == 0 || strcmp(argv[i], "-lmm") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 1;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = atoi(str.c_str());
    } else if (strcmp(argv[i], "-lmin") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.l_min = atof(str.c_str());
    } else if (strcmp(argv[i], "-lmax") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.l_max = atof(str.c_str());
    } else if (strcmp(argv[i], "-region") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.n_region = atoi(str.c_str());
    } else if (strcmp(argv[i], "-pnr") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.p_nr = atof(str.c_str());
    } else if (strcmp(argv[i], "-emi") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.em_iter = atoi(str.c_str());
    } else if (strcmp(argv[i], "-nri") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.nr_iter = atoi(str.c_str());
    } else if (strcmp(argv[i], "-nind") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.ni_max = atoi(str.c_str()); // for testing purposes
      enforce(cPar.ni_max > 0);
    } else if (strcmp(argv[i], "-issue") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      auto issue = atoi(str.c_str()); // for testing purposes
      enforce(issue > 0);
      debug_set_issue(issue);
    } else if (strcmp(argv[i], "-emp") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.em_prec = atof(str.c_str());
    } else if (strcmp(argv[i], "-nrp") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.nr_prec = atof(str.c_str());
    } else if (strcmp(argv[i], "-crt") == 0) {
      cPar.crt = 1;
    } else if (strcmp(argv[i], "-bslmm") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 11;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 10 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-hmin") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.h_min = atof(str.c_str());
    } else if (strcmp(argv[i], "-hmax") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.h_max = atof(str.c_str());
    } else if (strcmp(argv[i], "-rmin") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.rho_min = atof(str.c_str());
    } else if (strcmp(argv[i], "-rmax") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.rho_max = atof(str.c_str());
    } else if (strcmp(argv[i], "-pmin") == 0) {
      if (argv[i + 1] == NULL) {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.logp_min = atof(str.c_str()) * log(10.0);
    } else if (strcmp(argv[i], "-pmax") == 0) {
      if (argv[i + 1] == NULL) {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.logp_max = atof(str.c_str()) * log(10.0);
    } else if (strcmp(argv[i], "-smin") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.s_min = atoi(str.c_str());
    } else if (strcmp(argv[i], "-smax") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.s_max = atoi(str.c_str());
    } else if (strcmp(argv[i], "-gmean") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.geo_mean = atof(str.c_str());
    } else if (strcmp(argv[i], "-hscale") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.h_scale = atof(str.c_str());
    } else if (strcmp(argv[i], "-rscale") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.rho_scale = atof(str.c_str());
    } else if (strcmp(argv[i], "-pscale") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.logp_scale = atof(str.c_str()) * log(10.0);
    } else if (strcmp(argv[i], "-w") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.w_step = atoi(str.c_str());
    } else if (strcmp(argv[i], "-s") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.s_step = atoi(str.c_str());
    } else if (strcmp(argv[i], "-rpace") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.r_pace = atoi(str.c_str());
    } else if (strcmp(argv[i], "-wpace") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.w_pace = atoi(str.c_str());
    } else if (strcmp(argv[i], "-seed") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.randseed = atol(str.c_str());
    } else if (strcmp(argv[i], "-mh") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.n_mh = atoi(str.c_str());
    } else if (strcmp(argv[i], "-predict") == 0) {
      if (cPar.a_mode != 0) {
        cPar.error = true;
        gemma::out() << "error! only one of -gk -gs -eigen -vc -lm -lmm -bslmm "
                "-predict -calccor options is allowed."
             << endl;
        break;
      }
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        cPar.a_mode = 41;
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.a_mode = 40 + atoi(str.c_str());
    } else if (strcmp(argv[i], "-windowcm") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.window_cm = atof(str.c_str());
    } else if (strcmp(argv[i], "-windowbp") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.window_bp = atoi(str.c_str());
    } else if (strcmp(argv[i], "-windowns") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.window_ns = atoi(str.c_str());
    } else if (strcmp(argv[i], "-debug-data") == 0) {
      // cPar.mode_debug = true;
      debug_set_debug_data_mode(true);
      debug_set_debug_mode(true);
    } else if (strcmp(argv[i], "-debug-dump") == 0) {
      debug_set_debug_dump_mode(true, (char *)cPar.path_out.c_str());
      debug_set_debug_mode(true);
    } else if (strcmp(argv[i], "-threads") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-') {
        continue;
      }
      ++i;
      str.clear();
      str.assign(argv[i]);
      cPar.n_threads = atoi(str.c_str());
      if (cPar.n_threads < 1)
        gemma_fatal("-threads needs a number of threads of at least 1, got '" + str + "'");
    } else if (strcmp(argv[i], "-blas-threads") == 0) {
      // v08 (decision 8): OpenBLAS threads outside the per-SNP regions
      str = (argv[i + 1] == NULL) ? "" : argv[i + 1];
      char *end = NULL;
      long v = str.empty() ? 0 : strtol(str.c_str(), &end, 10);
      if (str.empty() || *end != '\0' || v < 1 || v > 4096)
        gemma_fatal("-blas-threads needs a number of threads of at least 1, got '" + str + "'");
      ++i;
      cPar.n_blas_threads = (int)v;
    } else if (strcmp(argv[i], "-mem-limit") == 0) {
      // v08: memory budget for the genotype blocks of LMM/mvLMM/-loco all
      str = (argv[i + 1] == NULL) ? "" : argv[i + 1];
      char *end = NULL;
      double v = str.empty() ? 0 : strtod(str.c_str(), &end);
      double unit = 0;
      if (!str.empty() && end != str.c_str()) {
        string u(end);
        if (u.empty() || u == "G" || u == "g") unit = 1024.0 * 1024 * 1024;
        else if (u == "M" || u == "m") unit = 1024.0 * 1024;
        else if (u == "K" || u == "k") unit = 1024.0;
        else if (u == "B" || u == "b") unit = 1.0;
      }
      if (unit == 0 || !(v > 0) || v * unit < 1)
        gemma_fatal("-mem-limit needs a size such as 8G, 512M or 2 (GB), got '" + str + "'");
      ++i;
      cPar.mem_limit = (size_t)(v * unit);
    } else if (strcmp(argv[i], "-vcf") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-')
        gemma_fatal("-vcf needs a VCF or BCF file name");
      cPar.file_vcf = argv[++i]; // v09 (vcf.h)
    } else if (strcmp(argv[i], "-pfile") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-')
        gemma_fatal("-pfile needs a PLINK 2 file prefix (PREFIX.pgen, .pvar, .psam)");
      cPar.file_pfile = argv[++i]; // v10b (pgen.h)
    } else if (strcmp(argv[i], "-ids") == 0) {
      if (argv[i + 1] == NULL || argv[i + 1][0] == '-')
        gemma_fatal("-ids needs a file of sample IDs, or vcf");
      cPar.file_ids = argv[++i];
    } else if (strcmp(argv[i], "-vcf-field") == 0) {
      str = argv[i + 1] == NULL ? "" : argv[i + 1];
      if (str != "DS" && str != "GT")
        gemma_fatal("-vcf-field needs DS or GT, got '" + str + "'");
      cPar.vcf_field = str;
      ++i;
    } else if (strcmp(argv[i], "-vcf-haploid") == 0) {
      str = argv[i + 1] == NULL ? "" : argv[i + 1];
      if (str != "1" && str != "2")
        gemma_fatal("-vcf-haploid needs 1 (haploid calls 0/1) or 2 (0/2), got '" + str + "'");
      cPar.vcf_haploid = atoi(str.c_str());
      ++i;
    } else if (strcmp(argv[i], "-vcf-pass") == 0) {
      cPar.vcf_pass = true;
    } else if (strcmp(argv[i], "-checks") == 0) {
      cPar.checks_file = true; // v09: prefix.checks.txt (output checks per SNP)
    } else if (strcmp(argv[i], "-ml-contrast") == 0) {
      cPar.ml_contrast = true; // v10b B5.1 (opt-in): see lmm.h
    } else if (strcmp(argv[i], "-precise-cov") == 0) {
      cPar.precise_cov = true; // v10b B5.2 (opt-in): see precise_cov.h
    } else if (strcmp(argv[i], "-kbin") == 0) {
      cPar.kbin = true; // v08: -gk writes prefix.cXX.bin / .sXX.bin
    } else if (strcmp(argv[i], "-debug") == 0) {
      // cPar.mode_debug = true;
      debug_set_debug_mode(true);
    } else if (strcmp(argv[i], "-check") == 0) {
      // cPar.mode_check = false;
      debug_set_check_mode(true);
    } else if (strcmp(argv[i], "-no-check") == 0) {
      // cPar.mode_check = false;
      debug_set_no_check_mode(true);
    } else if (strcmp(argv[i], "-no-fpe-check") == 0) {
      // cPar.mode_check = false;
      debug_set_no_fpe_check_mode(true);
    } else if (strcmp(argv[i], "-strict") == 0) {
      // cPar.mode_strict = true;
      debug_set_strict_mode(true);
      debug_set_debug_mode(true);
    } else if (strcmp(argv[i], "-legacy") == 0) {
      debug_set_legacy_mode(true);
      warning_msg("you are running in legacy mode - support may drop in future versions of gemma");
    } else {
      gemma::out() << "error! unrecognized option: " << argv[i] << endl;
      cPar.error = true;
      continue;
    }
  }

  // Change prediction mode to 43 if the epm file is not provided.
  if (cPar.a_mode == 41 && cPar.file_epm.empty()) {
    cPar.a_mode = 43;
  }

  // -threads (v05): default OMP_NUM_THREADS if set, else 1
  if (cPar.n_threads == 0) {
    const char *omp = getenv("OMP_NUM_THREADS");
    cPar.n_threads = (omp && atoi(omp) > 0) ? atoi(omp) : 1;
  }
#ifndef _OPENMP
  if (cPar.n_threads > 1) {
    warning_msg("this GEMMA was built without OpenMP; -threads " << cPar.n_threads
                << " is ignored and the per-SNP tests run in one thread");
    cPar.n_threads = 1;
  }
#endif

  return;
}

bool openblas_coretype_issue(const std::string &openblas_config, const char *coretype,
                             bool cpu_amd, bool cpu_avx512f) {
  if (!cpu_amd || !cpu_avx512f || coretype == NULL || *coretype == '\0')
    return false;
  std::istringstream is(openblas_config);
  std::string name, version;
  is >> name >> version;
  if (name != "OpenBLAS" || version != "0.3.34")
    return false;
  std::string core(coretype);
  std::transform(core.begin(), core.end(), core.begin(), ::tolower);
  // the AVX-512 kernels of OpenBLAS' DYNAMIC_ARCH x86_64 builds are not affected
  for (const char *k : {"skylakex", "cooperlake", "sapphirerapids"})
    if (core == k)
      return false;
  return true;
}

void check_openblas_known_issues() {
#if defined(OPENBLAS) && defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
  __builtin_cpu_init();
  const bool amd = __builtin_cpu_is("amd");
  const bool avx512f = __builtin_cpu_supports("avx512f");
  const char *coretype = getenv("OPENBLAS_CORETYPE");
  if (openblas_coretype_issue(openblas_get_config(), coretype, amd, avx512f))
    warning_msg("OpenBLAS 0.3.34 with OPENBLAS_CORETYPE " << coretype
                << " (a kernel without AVX-512) can crash with a segmentation fault on AMD "
                   "CPUs with AVX-512 (Zen 4/5). Unset OPENBLAS_CORETYPE, or set "
                   "OPENBLAS_L2_SIZE to 2048, or use OpenBLAS 0.3.33 or 0.3.35 or later "
                   "(see INSTALL.md, Known issues)");
#endif
}

// -blas-threads (v08, decision 8) and the start-of-run line with both thread counts.
void apply_blas_threads(const PARAM &cPar) {
#ifdef OPENBLAS
  string source;
  if (cPar.n_blas_threads > 0) {
    openblas_set_num_threads(cPar.n_blas_threads);
    source = "-blas-threads";
  } else {
    const char *e = getenv("OPENBLAS_NUM_THREADS");
    source = (e && atoi(e) > 0) ? "OPENBLAS_NUM_THREADS"
                                : "OpenBLAS default: OMP_NUM_THREADS or the CPU count";
  }
  gemma::out() << "## threads: per-SNP tests " << cPar.n_threads << " (-threads), BLAS "
       << openblas_get_num_threads() << " (" << source << ")" << endl;
#else
  if (cPar.n_blas_threads > 0)
    warning_msg("this GEMMA was not built with OpenBLAS; -blas-threads "
                << cPar.n_blas_threads
                << " is ignored (set your BLAS library's own thread variable)");
  gemma::out() << "## threads: per-SNP tests " << cPar.n_threads
       << " (-threads), BLAS: set by the BLAS library" << endl;
#endif
}

void GEMMA::BatchRun(PARAM &cPar) {
  gemma_clock_t time_begin, time_start;
  time_begin = gemma_clock();

  // if (is_check_mode()) enable_segfpe(); // fast NaN checking by default

  // Read Files.
  gemma::out() << "Reading Files ... " << endl;
  cPar.ReadFiles();
  if (cPar.error == true) {
    gemma::out() << "error! fail to read files. " << endl;
    return;
  }
  cPar.CheckData();
  if (cPar.error == true) {
    gemma::out() << "error! fail to check data. " << endl;
    return;
  }

  // Prediction for bslmm
  if (cPar.a_mode == 41 || cPar.a_mode == 42) {
    gsl_vector *y_prdt;

    if (cPar.ni_total == cPar.ni_test) {
      // nobody to predict: every SNP used to be reported as missing for all
      // individuals and every prediction was NA (#254)
      std::ostringstream text;
      text << "**** FAILED: -predict found no individuals to predict. It predicts "
           << "the phenotypes of the individuals whose value is NA in the "
           << "phenotype file (-p), and every one of the " << cPar.ni_total
           << " individuals has a value.\n";
      gemma::stop(text.str());
    }
    y_prdt = gsl_vector_safe_alloc(cPar.ni_total - cPar.ni_test);

    // set to zero
    gsl_vector_set_zero(y_prdt);

    PRDT cPRDT;
    cPRDT.CopyFromParam(cPar);

    // add breeding value if needed
    if (!cPar.file_kin.empty() && !cPar.file_ebv.empty()) {
      gemma::out() << "Adding Breeding Values ... " << endl;

      gsl_matrix *G = gsl_matrix_safe_alloc(cPar.ni_total, cPar.ni_total);
      gsl_vector *u_hat = gsl_vector_safe_alloc(cPar.ni_test);

      // read kinship matrix and set u_hat
      vector<int> indicator_all;
      size_t c_bv = 0;
      for (size_t i = 0; i < cPar.indicator_idv.size(); i++) {
        indicator_all.push_back(1);
        if (cPar.indicator_bv[i] == 1) {
          gsl_vector_set(u_hat, c_bv, cPar.vec_bv[i]);
          c_bv++;
        }
      }

      ReadFile_kin(cPar.file_kin, indicator_all, cPar.mapID2num, cPar.k_mode,
                   cPar.error, G);
      if (cPar.error == true) {
        gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
        return;
      }

      // read u
      cPRDT.AddBV(G, u_hat, y_prdt);

      gsl_matrix_safe_free(G);
      gsl_vector_safe_free(u_hat);
    }

    // add beta
    if (!cPar.file_bfile.empty()) {
      cPRDT.AnalyzePlink(y_prdt);
    } else {
      cPRDT.AnalyzeBimbam(y_prdt);
    }

    // add mu
    gsl_vector_add_constant(y_prdt, cPar.pheno_mean);

    // convert y to probability if needed
    if (cPar.a_mode == 42) {
      double d;
      for (size_t i = 0; i < y_prdt->size; i++) {
        d = gsl_vector_get(y_prdt, i);
        d = gsl_cdf_gaussian_P(d, 1.0);
        gsl_vector_set(y_prdt, i, d);
      }
    }

    cPRDT.CopyToParam(cPar);

    cPRDT.WriteFiles(y_prdt);

    gsl_vector_safe_free(y_prdt);
  }

  // Prediction with kinship matrix only; for one or more phenotypes
  if (cPar.a_mode == 43) {
    // first, use individuals with full phenotypes to obtain estimates of Vg and
    // Ve
    gsl_matrix *Y = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_ph);
    gsl_matrix *W = gsl_matrix_safe_alloc(Y->size1, cPar.n_cvt);
    gsl_matrix *G = gsl_matrix_safe_alloc(Y->size1, Y->size1);
    gsl_matrix *U = gsl_matrix_safe_alloc(Y->size1, Y->size1);
    gsl_matrix *UtW = gsl_matrix_safe_alloc(Y->size1, W->size2);
    gsl_matrix *UtY = gsl_matrix_safe_alloc(Y->size1, Y->size2);
    gsl_vector *eval = gsl_vector_safe_alloc(Y->size1);

    gsl_matrix *Y_full = gsl_matrix_safe_alloc(cPar.ni_cvt, cPar.n_ph);
    gsl_matrix *W_full = gsl_matrix_safe_alloc(Y_full->size1, cPar.n_cvt);

    // set covariates matrix W and phenotype matrix Y
    // an intercept should be included in W,
    cPar.CopyCvtPhen(W, Y, 0);
    cPar.CopyCvtPhen(W_full, Y_full, 1);

    gsl_matrix *Y_hat = gsl_matrix_safe_alloc(Y_full->size1, cPar.n_ph);
    gsl_matrix *G_full = gsl_matrix_safe_alloc(Y_full->size1, Y_full->size1);
    gsl_matrix *H_full = gsl_matrix_safe_alloc(Y_full->size1 * Y_hat->size2,
                                          Y_full->size1 * Y_hat->size2);

    // read relatedness matrix G, and matrix G_full
    ReadFile_kin(cPar.file_kin, cPar.indicator_idv, cPar.mapID2num, cPar.k_mode,
                 cPar.error, G);
    if (cPar.error == true) {
      gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
      return;
    }
    // This is not so elegant. Reads twice to select on idv and then cvt
    ReadFile_kin(cPar.file_kin, cPar.indicator_cvt, cPar.mapID2num, cPar.k_mode,
                 cPar.error, G_full);
    if (cPar.error == true) {
      gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
      return;
    }

    // center matrix G
    CenterMatrix(G);
    CenterMatrix(G_full);
    validate_K(G);

    // eigen-decomposition and calculate trace_G
    gemma::out() << "Start Eigen-Decomposition..." << endl;
    time_start = gemma_clock();
    cPar.trace_G = EigenDecomp_Zeroed(G, U, eval, 0);
    // write(eval,"eval zeroed");
    cPar.time_eigen = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

    write(W, "W before UtW");
    // calculate UtW and Uty
    CalcUtX(U, W, UtW);
    CalcUtX(U, Y, UtY);

    // calculate variance component and beta estimates
    // and then obtain predicted values
    if (cPar.n_ph == 1) {
      gsl_vector *beta = gsl_vector_safe_alloc(W->size2);
      gsl_vector *se_beta = gsl_vector_safe_alloc(W->size2);

      double lambda, logl, vg, ve;
      gsl_vector_view UtY_col = gsl_matrix_column(UtY, 0);

      // obtain estimates
      CalcLambda('R', eval, UtW, &UtY_col.vector, cPar.l_min, cPar.l_max,
                 cPar.n_region, lambda, logl);
      CalcLmmVgVeBeta(eval, UtW, &UtY_col.vector, lambda, vg, ve, beta,
                      se_beta);

      gemma::out() << "REMLE estimate for vg in the null model = " << vg << endl;
      gemma::out() << "REMLE estimate for ve in the null model = " << ve << endl;
      cPar.vg_remle_null = vg;
      cPar.ve_remle_null = ve;

      // obtain Y_hat from fixed effects
      gsl_vector_view Yhat_col = gsl_matrix_column(Y_hat, 0);
      gsl_blas_dgemv(CblasNoTrans, 1.0, W_full, beta, 0.0, &Yhat_col.vector);

      // obtain H
      gsl_matrix_set_identity(H_full);
      gsl_matrix_scale(H_full, ve);
      gsl_matrix_scale(G_full, vg);
      gsl_matrix_add(H_full, G_full);

      // free matrices
      gsl_vector_safe_free(beta);
      gsl_vector_safe_free(se_beta);
    } else {
      gsl_matrix *Vg = gsl_matrix_safe_alloc(cPar.n_ph, cPar.n_ph);
      gsl_matrix *Ve = gsl_matrix_safe_alloc(cPar.n_ph, cPar.n_ph);
      gsl_matrix *B = gsl_matrix_safe_alloc(cPar.n_ph, W->size2);
      gsl_matrix *se_B = gsl_matrix_safe_alloc(cPar.n_ph, W->size2);

      // obtain estimates
      CalcMvLmmVgVeBeta(eval, UtW, UtY, cPar.em_iter, cPar.nr_iter,
                        cPar.em_prec, cPar.nr_prec, cPar.l_min, cPar.l_max,
                        cPar.n_region, Vg, Ve, B, se_B);

      gemma::out() << "REMLE estimate for Vg in the null model: " << endl;
      for (size_t i = 0; i < Vg->size1; i++) {
        for (size_t j = 0; j <= i; j++) {
          gemma::out() << tab(j) << gsl_matrix_get(Vg, i, j);
        }
        gemma::out() << endl;
      }
      gemma::out() << "REMLE estimate for Ve in the null model: " << endl;
      for (size_t i = 0; i < Ve->size1; i++) {
        for (size_t j = 0; j <= i; j++) {
          gemma::out() << tab(j) << gsl_matrix_get(Ve, i, j);
        }
        gemma::out() << endl;
      }
      cPar.Vg_remle_null.clear();
      cPar.Ve_remle_null.clear();
      for (size_t i = 0; i < Vg->size1; i++) {
        for (size_t j = i; j < Vg->size2; j++) {
          cPar.Vg_remle_null.push_back(gsl_matrix_get(Vg, i, j));
          cPar.Ve_remle_null.push_back(gsl_matrix_get(Ve, i, j));
        }
      }

      // obtain Y_hat from fixed effects
      gsl_blas_dgemm(CblasNoTrans, CblasTrans, 1.0, W_full, B, 0.0, Y_hat);

      // obtain H
      KroneckerSym(G_full, Vg, H_full);
      for (size_t i = 0; i < G_full->size1; i++) {
        gsl_matrix_view H_sub = gsl_matrix_submatrix(
            H_full, i * Ve->size1, i * Ve->size2, Ve->size1, Ve->size2);
        gsl_matrix_add(&H_sub.matrix, Ve);
      }

      // free matrices
      gsl_matrix_safe_free(Vg);
      gsl_matrix_safe_free(Ve);
      gsl_matrix_safe_free(B);
      gsl_matrix_safe_free(se_B);
    }

    PRDT cPRDT;

    cPRDT.CopyFromParam(cPar);

    gemma::out() << "Predicting Missing Phentypes ... " << endl;
    time_start = gemma_clock();
    cPRDT.MvnormPrdt(Y_hat, H_full, Y_full);
    cPar.time_opt = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

    cPRDT.WriteFiles(Y_full);

    gsl_matrix_safe_free(Y);
    gsl_matrix_safe_free(W);
    gsl_matrix_safe_free(G);
    gsl_matrix_safe_free(U);
    gsl_matrix_safe_free(UtW);
    gsl_matrix_safe_free(UtY);
    gsl_vector_safe_free(eval);

    gsl_matrix_safe_free(Y_full);
    gsl_matrix_safe_free(Y_hat);
    gsl_matrix_safe_free(W_full);
    gsl_matrix_safe_free(G_full);
    gsl_matrix_safe_free(H_full);
  }

  // Generate Kinship matrix (optionally using LOCO)
  if (cPar.a_mode == M_KIN || cPar.a_mode == M_KIN2) {
    gemma::out() << "Calculating Relatedness Matrix ... " << endl;
    check_K_rare_snps(cPar);

    gsl_matrix *G = gsl_matrix_safe_alloc(cPar.ni_total, cPar.ni_total);
    enforce_msg(G, "allocate G"); // just to be sure

    time_start = gemma_clock();

    cPar.CalcKin(G);

    cPar.time_G = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
    if (cPar.error == true) {
      gemma::out() << "error! fail to calculate relatedness matrix. " << endl;
      return;
    }

    // Now we have the Kinship matrix test it
    validate_K(G);

    const char *ksuffix = cPar.a_mode == M_KIN ? "cXX" : "sXX"; // else M_KIN2
    check_kinship(G, "relatedness matrix"); // output checks (v09)
    if (cPar.kbin)
      cPar.WriteMatrixBinary(G, ksuffix); // -kbin (v08): exact doubles, lower triangle
    else
      cPar.WriteMatrix(G, ksuffix);

    gsl_matrix_safe_free(G);
  }

  // Compute the LDSC weights (not implemented yet)
  if (cPar.a_mode == 72) {
    gemma::out() << "Calculating Weights ... " << endl;

    VARCOV cVarcov;
    cVarcov.CopyFromParam(cPar);

    // if (is_check_mode()) disable_segfpe(); // disable fast NaN checking for now

    if (!cPar.file_bfile.empty()) {
      cVarcov.AnalyzePlink();
    } else {
      cVarcov.AnalyzeBimbam();
    }

    cVarcov.CopyToParam(cPar);
  }

  // Compute the S matrix (and its variance), that is used for
  // variance component estimation using summary statistics.
  if (cPar.a_mode == 25 || cPar.a_mode == 26) {
    gemma::out() << "Calculating the S Matrix ... " << endl;

    gsl_matrix *S = gsl_matrix_safe_alloc(cPar.n_vc * 2, cPar.n_vc);
    gsl_vector *ns = gsl_vector_safe_alloc(cPar.n_vc + 1);
    gsl_matrix_set_zero(S);
    gsl_vector_set_zero(ns);

    gsl_matrix_view S_mat = gsl_matrix_submatrix(S, 0, 0, cPar.n_vc, cPar.n_vc);
    gsl_matrix_view Svar_mat =
        gsl_matrix_submatrix(S, cPar.n_vc, 0, cPar.n_vc, cPar.n_vc);
    gsl_vector_view ns_vec = gsl_vector_subvector(ns, 0, cPar.n_vc);

    gsl_matrix *K = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_vc * cPar.ni_test);
    gsl_matrix *A = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_vc * cPar.ni_test);
    gsl_matrix_set_zero(K);
    gsl_matrix_set_zero(A);

    gsl_vector *y = gsl_vector_safe_alloc(cPar.ni_test);
    gsl_matrix *W = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_cvt);

    cPar.CopyCvtPhen(W, y, 0);

    set<string> setSnps_beta;
    map<string, double> mapRS2wA, mapRS2wK;

    cPar.ObtainWeight(setSnps_beta, mapRS2wK);

    time_start = gemma_clock();
    cPar.CalcS(mapRS2wA, mapRS2wK, W, A, K, &S_mat.matrix, &Svar_mat.matrix,
               &ns_vec.vector);
    cPar.time_G = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
    if (cPar.error == true) {
      gemma::out() << "error! fail to calculate the S matrix. " << endl;
      return;
    }

    gsl_vector_set(ns, cPar.n_vc, cPar.ni_test);

    cPar.WriteMatrix(S, "S");
    cPar.WriteVector(ns, "size");
    cPar.WriteVar("snps");

    gsl_matrix_safe_free(S);
    gsl_vector_safe_free(ns);

    gsl_matrix_safe_free(A);
    gsl_matrix_safe_free(K);

    gsl_vector_safe_free(y);
    gsl_matrix_safe_free(K);
  }

  // Compute the q vector, that is used for variance component estimation using
  // summary statistics
  if (cPar.a_mode == 27 || cPar.a_mode == 28) {
    gsl_matrix *Vq = gsl_matrix_safe_alloc(cPar.n_vc, cPar.n_vc);
    gsl_vector *q = gsl_vector_safe_alloc(cPar.n_vc);
    gsl_vector *s = gsl_vector_safe_alloc(cPar.n_vc + 1);
    gsl_vector_set_zero(q);
    gsl_vector_set_zero(s);

    gsl_vector_view s_vec = gsl_vector_subvector(s, 0, cPar.n_vc);

    vector<size_t> vec_cat, vec_ni;
    vector<double> vec_weight, vec_z2;
    map<string, double> mapRS2weight;
    mapRS2weight.clear();

    time_start = gemma_clock();
    ReadFile_beta(cPar.file_beta, cPar.mapRS2cat, mapRS2weight, vec_cat, vec_ni,
                  vec_weight, vec_z2, cPar.ni_total, cPar.ns_total,
                  cPar.ns_test);
    gemma::out() << "## number of total individuals = " << cPar.ni_total << endl;
    gemma::out() << "## number of total SNPs/var = " << cPar.ns_total << endl;
    gemma::out() << "## number of analyzed SNPs/var = " << cPar.ns_test << endl;
    gemma::out() << "## number of variance components = " << cPar.n_vc << endl;
    gemma::out() << "Calculating the q vector ... " << endl;
    Calcq(cPar.n_block, vec_cat, vec_ni, vec_weight, vec_z2, Vq, q,
          &s_vec.vector);
    cPar.time_G = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

    if (cPar.error == true) {
      gemma::out() << "error! fail to calculate the q vector. " << endl;
      return;
    }

    gsl_vector_set(s, cPar.n_vc, cPar.ni_total);

    cPar.WriteMatrix(Vq, "Vq");
    cPar.WriteVector(q, "q");
    cPar.WriteVector(s, "size");
    gsl_matrix_safe_free(Vq);
    gsl_vector_safe_free(q);
    gsl_vector_safe_free(s);
  }

  // Calculate SNP covariance.
  if (cPar.a_mode == 71) {
    VARCOV cVarcov;
    cVarcov.CopyFromParam(cPar);

    // if (is_check_mode()) disable_segfpe(); // fast NaN checking for now

    if (!cPar.file_bfile.empty()) {
      cVarcov.AnalyzePlink();
    } else {
      cVarcov.AnalyzeBimbam();
    }

    cVarcov.CopyToParam(cPar);
  }

  // LM.
  if (cPar.a_mode == 51 || cPar.a_mode == 52 || cPar.a_mode == 53 ||
      cPar.a_mode == 54) { // Fit LM
    gsl_matrix *Y = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_ph);
    gsl_matrix *W = gsl_matrix_safe_alloc(Y->size1, cPar.n_cvt);

    // set covariates matrix W and phenotype matrix Y
    // an intercept should be included in W,
    cPar.CopyCvtPhen(W, Y, 0);

    // Fit LM or mvLM
    if (cPar.n_ph == 1) {
      LM cLm;
      cLm.CopyFromParam(cPar);

      gsl_vector_view Y_col = gsl_matrix_column(Y, 0);

      // if (is_check_mode()) disable_segfpe(); // disable fast NaN checking for now

      if (!cPar.file_gene.empty()) {
        cLm.AnalyzeGene(W,
                        &Y_col.vector); // y is the predictor, not the phenotype
      } else if (!cPar.file_bfile.empty()) {
        cLm.AnalyzePlink(W, &Y_col.vector);
      } else {
        cLm.AnalyzeBimbam(W, &Y_col.vector);
      }

      cLm.WriteFiles();
      cLm.CopyToParam(cPar);
    }
    // release all matrices and vectors
    gsl_matrix_safe_free(Y);
    gsl_matrix_safe_free(W);
  }

  // VC estimation with one or multiple kinship matrices
  // REML approach only
  // if file_kin or file_ku/kd is provided, then a_mode is changed to 5 already,
  // in param.cpp
  // for one phenotype only;
  if (cPar.a_mode == 61 || cPar.a_mode == 62 || cPar.a_mode == 63) {
    if (!cPar.file_beta.empty()) {
      // need to obtain a common set of SNPs between beta file and the genotype
      // file; these are saved in mapRS2wA and mapRS2wK
      // normalize the weight in mapRS2wK to have an average of one; each
      // element of mapRS2wA is 1
      // update indicator_snps, so that the numbers are in accordance with
      // mapRS2wK
      set<string> setSnps_beta;
      ReadFile_snps_header(cPar.file_beta, setSnps_beta);

      map<string, double> mapRS2wA, mapRS2wK;
      cPar.ObtainWeight(setSnps_beta, mapRS2wK);

      cPar.UpdateSNP(mapRS2wK);

      // Setup matrices and vectors.
      gsl_matrix *S = gsl_matrix_safe_alloc(cPar.n_vc * 2, cPar.n_vc);
      gsl_matrix *Vq = gsl_matrix_safe_alloc(cPar.n_vc, cPar.n_vc);
      gsl_vector *q = gsl_vector_safe_alloc(cPar.n_vc);
      gsl_vector *s = gsl_vector_safe_alloc(cPar.n_vc + 1);

      gsl_matrix *K = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_vc * cPar.ni_test);
      gsl_matrix *A = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_vc * cPar.ni_test);

      gsl_vector *y = gsl_vector_safe_alloc(cPar.ni_test);
      gsl_matrix *W = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_cvt);

      gsl_matrix_set_zero(K);
      gsl_matrix_set_zero(A);

      gsl_matrix_set_zero(S);
      gsl_matrix_set_zero(Vq);
      gsl_vector_set_zero(q);
      gsl_vector_set_zero(s);

      cPar.CopyCvtPhen(W, y, 0);

      gsl_matrix_view S_mat =
          gsl_matrix_submatrix(S, 0, 0, cPar.n_vc, cPar.n_vc);
      gsl_matrix_view Svar_mat =
          gsl_matrix_submatrix(S, cPar.n_vc, 0, cPar.n_vc, cPar.n_vc);
      gsl_vector_view s_vec = gsl_vector_subvector(s, 0, cPar.n_vc);

      vector<size_t> vec_cat, vec_ni;
      vector<double> vec_weight, vec_z2;

      // read beta, based on the mapRS2wK
      ReadFile_beta(cPar.file_beta, cPar.mapRS2cat, mapRS2wK, vec_cat, vec_ni,
                    vec_weight, vec_z2, cPar.ni_study, cPar.ns_study,
                    cPar.ns_test);

      gemma::out() << "Study Panel: " << endl;
      gemma::out() << "## number of total individuals = " << cPar.ni_study << endl;
      gemma::out() << "## number of total SNPs/var = " << cPar.ns_study << endl;
      gemma::out() << "## number of analyzed SNPs/var = " << cPar.ns_test << endl;
      gemma::out() << "## number of variance components = " << cPar.n_vc << endl;

      // compute q
      Calcq(cPar.n_block, vec_cat, vec_ni, vec_weight, vec_z2, Vq, q,
            &s_vec.vector);

      // compute S
      time_start = gemma_clock();
      cPar.CalcS(mapRS2wA, mapRS2wK, W, A, K, &S_mat.matrix, &Svar_mat.matrix,
                 &s_vec.vector);
      cPar.time_G += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
      if (cPar.error == true) {
        gemma::out() << "error! fail to calculate the S matrix. " << endl;
        return;
      }

      // compute vc estimates
      CalcVCss(Vq, &S_mat.matrix, &Svar_mat.matrix, q, &s_vec.vector,
               cPar.ni_study, cPar.v_pve, cPar.v_se_pve, cPar.pve_total,
               cPar.se_pve_total, cPar.v_sigma2, cPar.v_se_sigma2,
               cPar.v_enrich, cPar.v_se_enrich);

      assert(!has_nan(cPar.v_se_pve));

      // if LDSC weights, then compute the weights and run the above steps again
      if (cPar.a_mode == 62) {
        // compute the weights and normalize the weights for A
        cPar.UpdateWeight(1, mapRS2wK, cPar.ni_study, &s_vec.vector, mapRS2wA);

        // read beta file again, and update weigths vector
        ReadFile_beta(cPar.file_beta, cPar.mapRS2cat, mapRS2wA, vec_cat, vec_ni,
                      vec_weight, vec_z2, cPar.ni_study, cPar.ns_total,
                      cPar.ns_test);

        // compute q
        Calcq(cPar.n_block, vec_cat, vec_ni, vec_weight, vec_z2, Vq, q,
              &s_vec.vector);

        // compute S
        time_start = gemma_clock();
        cPar.CalcS(mapRS2wA, mapRS2wK, W, A, K, &S_mat.matrix, &Svar_mat.matrix,
                   &s_vec.vector);
        cPar.time_G += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
        if (cPar.error == true) {
          gemma::out() << "error! fail to calculate the S matrix. " << endl;
          return;
        }

        // compute vc estimates
        CalcVCss(Vq, &S_mat.matrix, &Svar_mat.matrix, q, &s_vec.vector,
                 cPar.ni_study, cPar.v_pve, cPar.v_se_pve, cPar.pve_total,
                 cPar.se_pve_total, cPar.v_sigma2, cPar.v_se_sigma2,
                 cPar.v_enrich, cPar.v_se_enrich);
        assert(!has_nan(cPar.v_se_pve));
      }


      gsl_vector_set(s, cPar.n_vc, cPar.ni_test);

      cPar.WriteMatrix(S, "S");
      cPar.WriteMatrix(Vq, "Vq");
      cPar.WriteVector(q, "q");
      cPar.WriteVector(s, "size");

      gsl_matrix_safe_free(S);
      gsl_matrix_safe_free(Vq);
      gsl_vector_safe_free(q);
      gsl_vector_safe_free(s);

      gsl_matrix_safe_free(A);
      gsl_matrix_safe_free(K);
      gsl_vector_safe_free(y);
      gsl_matrix_safe_free(W);
    } else if (!cPar.file_study.empty() || !cPar.file_mstudy.empty()) {
      if (!cPar.file_study.empty()) {
        string sfile = cPar.file_study + ".size.txt";
        CountFileLines(sfile, cPar.n_vc);
      } else {
        string file_name;
        igzstream infile(cPar.file_mstudy.c_str(), igzstream::in);
        if (!infile) {
          gemma::out() << "error! fail to open mstudy file: " << cPar.file_study
               << endl;
          return;
        }

        safeGetline(infile, file_name);

        infile.clear();
        infile.close();

        string sfile = file_name + ".size.txt";
        CountFileLines(sfile, cPar.n_vc);
      }

      cPar.n_vc = cPar.n_vc - 1;

      gsl_matrix *S = gsl_matrix_safe_alloc(2 * cPar.n_vc, cPar.n_vc);
      gsl_matrix *Vq = gsl_matrix_safe_alloc(cPar.n_vc, cPar.n_vc);
      // gsl_matrix *V=gsl_matrix_safe_alloc (cPar.n_vc+1,
      // (cPar.n_vc*(cPar.n_vc+1))/2*(cPar.n_vc+1) );
      // gsl_matrix *Vslope=gsl_matrix_safe_alloc (n_lines+1,
      // (n_lines*(n_lines+1))/2*(n_lines+1) );
      gsl_vector *q = gsl_vector_safe_alloc(cPar.n_vc);
      gsl_vector *s_study = gsl_vector_safe_alloc(cPar.n_vc);
      gsl_vector *s_ref = gsl_vector_safe_alloc(cPar.n_vc);
      gsl_vector *s = gsl_vector_safe_alloc(cPar.n_vc + 1);

      gsl_matrix_set_zero(S);
      gsl_matrix_view S_mat =
          gsl_matrix_submatrix(S, 0, 0, cPar.n_vc, cPar.n_vc);
      gsl_matrix_view Svar_mat =
          gsl_matrix_submatrix(S, cPar.n_vc, 0, cPar.n_vc, cPar.n_vc);

      gsl_matrix_set_zero(Vq);
      // gsl_matrix_set_zero(V);
      // gsl_matrix_set_zero(Vslope);
      gsl_vector_set_zero(q);
      gsl_vector_set_zero(s_study);
      gsl_vector_set_zero(s_ref);

      if (!cPar.file_study.empty()) {
        ReadFile_study(cPar.file_study, Vq, q, s_study, cPar.ni_study);
      } else {
        ReadFile_mstudy(cPar.file_mstudy, Vq, q, s_study, cPar.ni_study);
      }

      if (!cPar.file_ref.empty()) {
        ReadFile_ref(cPar.file_ref, &S_mat.matrix, &Svar_mat.matrix, s_ref,
                     cPar.ni_ref);
      } else {
        ReadFile_mref(cPar.file_mref, &S_mat.matrix, &Svar_mat.matrix, s_ref,
                      cPar.ni_ref);
      }

      gemma::out() << "## number of variance components = " << cPar.n_vc << endl;
      gemma::out() << "## number of individuals in the sample = " << cPar.ni_study
           << endl;
      gemma::out() << "## number of individuals in the reference = " << cPar.ni_ref
           << endl;

      CalcVCss(Vq, &S_mat.matrix, &Svar_mat.matrix, q, s_study, cPar.ni_study,
               cPar.v_pve, cPar.v_se_pve, cPar.pve_total, cPar.se_pve_total,
               cPar.v_sigma2, cPar.v_se_sigma2, cPar.v_enrich,
               cPar.v_se_enrich);
      assert(!has_nan(cPar.v_se_pve));

      gsl_vector_view s_sub = gsl_vector_subvector(s, 0, cPar.n_vc);
      gsl_vector_safe_memcpy(&s_sub.vector, s_ref);
      gsl_vector_set(s, cPar.n_vc, cPar.ni_ref);

      cPar.WriteMatrix(S, "S");
      cPar.WriteMatrix(Vq, "Vq");
      cPar.WriteVector(q, "q");
      cPar.WriteVector(s, "size");

      gsl_matrix_safe_free(S);
      gsl_matrix_safe_free(Vq);
      // gsl_matrix_safe_free (V);
      // gsl_matrix_safe_free (Vslope);
      gsl_vector_safe_free(q);
      gsl_vector_safe_free(s_study);
      gsl_vector_safe_free(s_ref);
      gsl_vector_safe_free(s);
    } else {
      gsl_matrix *Y = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_ph);
      gsl_matrix *W = gsl_matrix_safe_alloc(Y->size1, cPar.n_cvt);
      gsl_matrix *G = gsl_matrix_safe_alloc(Y->size1, Y->size1 * cPar.n_vc);

      // set covariates matrix W and phenotype matrix Y
      // an intercept should be included in W,
      cPar.CopyCvtPhen(W, Y, 0);

      // read kinship matrices
      if (!(cPar.file_mk).empty()) {
        ReadFile_mk(cPar.file_mk, cPar.indicator_idv, cPar.mapID2num,
                    cPar.k_mode, cPar.error, G);
        if (cPar.error == true) {
          gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
          return;
        }

        // center matrix G, and obtain v_traceG
        double d = 0;
        (cPar.v_traceG).clear();
        for (size_t i = 0; i < cPar.n_vc; i++) {
          gsl_matrix_view G_sub =
              gsl_matrix_submatrix(G, 0, i * G->size1, G->size1, G->size1);
          CenterMatrix(&G_sub.matrix);
          d = 0;
          for (size_t j = 0; j < G->size1; j++) {
            d += gsl_matrix_get(&G_sub.matrix, j, j);
          }
          d /= (double)G->size1;
          (cPar.v_traceG).push_back(d);
        }
      } else if (!(cPar.file_kin).empty()) {
        ReadFile_kin(cPar.file_kin, cPar.indicator_idv, cPar.mapID2num,
                     cPar.k_mode, cPar.error, G);
        if (cPar.error == true) {
          gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
          return;
        }

        // center matrix G
        CenterMatrix(G);
        validate_K(G);

        (cPar.v_traceG).clear();
        double d = 0;
        for (size_t j = 0; j < G->size1; j++) {
          d += gsl_matrix_get(G, j, j);
        }
        d /= (double)G->size1;
        (cPar.v_traceG).push_back(d);
      }
      // fit multiple variance components
      if (cPar.n_ph == 1) {
        //		  if (cPar.n_vc==1) {
        //		  } else {
        gsl_vector_view Y_col = gsl_matrix_column(Y, 0);
        VC cVc;
        cVc.CopyFromParam(cPar);
        if (cPar.a_mode == 61) {
          cVc.CalcVChe(G, W, &Y_col.vector);
        } else if (cPar.a_mode == 62) {
          cVc.CalcVCreml(cPar.noconstrain, G, W, &Y_col.vector);
        } else {
          cVc.CalcVCacl(G, W, &Y_col.vector);
        }
        cVc.CopyToParam(cPar);
        // obtain pve from sigma2
        // obtain se_pve from se_sigma2

        //}
      }
    }
  }

  // compute confidence intervals with additional summary statistics
  // we do not check the sign of z-scores here, but they have to be matched with
  // the genotypes
  if (cPar.a_mode == 66 || cPar.a_mode == 67) {
    // read reference file first
    gsl_matrix *S = gsl_matrix_safe_alloc(cPar.n_vc, cPar.n_vc);
    gsl_matrix *Svar = gsl_matrix_safe_alloc(cPar.n_vc, cPar.n_vc);
    gsl_vector *s_ref = gsl_vector_safe_alloc(cPar.n_vc);

    gsl_matrix_set_zero(S);
    gsl_matrix_set_zero(Svar);
    gsl_vector_set_zero(s_ref);

    if (!cPar.file_ref.empty()) {
      ReadFile_ref(cPar.file_ref, S, Svar, s_ref, cPar.ni_ref);
    } else {
      ReadFile_mref(cPar.file_mref, S, Svar, s_ref, cPar.ni_ref);
    }

    // need to obtain a common set of SNPs between beta file and the genotype
    // file; these are saved in mapRS2wA and mapRS2wK
    // normalize the weight in mapRS2wK to have an average of one; each element
    // of mapRS2wA is 1
    set<string> setSnps_beta;
    ReadFile_snps_header(cPar.file_beta, setSnps_beta);

    // obtain the weights for wA, which contains the SNP weights for SNPs used
    // in the model
    map<string, double> mapRS2wK;
    cPar.ObtainWeight(setSnps_beta, mapRS2wK);

    // set up matrices and vector
    gsl_matrix *Xz = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_vc);
    gsl_matrix *XWz = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_vc);
    gsl_matrix *XtXWz =
        gsl_matrix_safe_alloc(mapRS2wK.size(), cPar.n_vc * cPar.n_vc);
    gsl_vector *w = gsl_vector_safe_alloc(mapRS2wK.size());
    gsl_vector *w1 = gsl_vector_safe_alloc(mapRS2wK.size());
    gsl_vector *z = gsl_vector_safe_alloc(mapRS2wK.size());
    gsl_vector *s_vec = gsl_vector_safe_alloc(cPar.n_vc);

    vector<size_t> vec_cat, vec_size;
    vector<double> vec_z;

    map<string, double> mapRS2z, mapRS2wA;
    map<string, string> mapRS2A1;
    string file_str;

    // update s_vec, the number of snps in each category
    for (size_t i = 0; i < cPar.n_vc; i++) {
      vec_size.push_back(0);
    }

    for (map<string, double>::const_iterator it = mapRS2wK.begin();
         it != mapRS2wK.end(); ++it) {
      vec_size[cPar.mapRS2cat[it->first]]++;
    }

    for (size_t i = 0; i < cPar.n_vc; i++) {
      gsl_vector_set(s_vec, i, vec_size[i]);
    }

    // update mapRS2wA using v_pve and s_vec
    if (cPar.a_mode == 66) {
      for (map<string, double>::const_iterator it = mapRS2wK.begin();
           it != mapRS2wK.end(); ++it) {
        mapRS2wA[it->first] = 1;
      }
    } else {
      cPar.UpdateWeight(0, mapRS2wK, cPar.ni_test, s_vec, mapRS2wA);
    }

    // read in z-scores based on allele 0, and save that into a vector
    ReadFile_beta(cPar.file_beta, mapRS2wA, mapRS2A1, mapRS2z);

    // update snp indicator, save weights to w, save z-scores to vec_z, save
    // category label to vec_cat
    // sign of z is determined by matching alleles
    cPar.UpdateSNPnZ(mapRS2wA, mapRS2A1, mapRS2z, w, z, vec_cat);

    // compute an n by k matrix of X_iWz
    gemma::out() << "Calculating Xz ... " << endl;

    gsl_matrix_set_zero(Xz);
    gsl_vector_set_all(w1, 1);

    if (!cPar.file_bfile.empty()) {
      file_str = cPar.file_bfile + ".bed";
      PlinkXwz(file_str, cPar.d_pace, cPar.indicator_idv, cPar.indicator_snp,
               vec_cat, w1, z, 0, Xz);
    } else if (!cPar.file_geno.empty()) {
      BimbamXwz(cPar.file_geno, cPar.d_pace, cPar.indicator_idv,
                cPar.indicator_snp, vec_cat, w1, z, 0, Xz);
    } else if (!cPar.file_mbfile.empty()) {
      MFILEXwz(1, cPar.file_mbfile, cPar.d_pace, cPar.indicator_idv,
               cPar.mindicator_snp, vec_cat, w1, z, Xz);
    } else if (!cPar.file_mgeno.empty()) {
      MFILEXwz(0, cPar.file_mgeno, cPar.d_pace, cPar.indicator_idv,
               cPar.mindicator_snp, vec_cat, w1, z, Xz);
    }
    if (cPar.a_mode == 66) {
      gsl_matrix_safe_memcpy(XWz, Xz);
    } else if (cPar.a_mode == 67) {
      gemma::out() << "Calculating XWz ... " << endl;

      gsl_matrix_set_zero(XWz);

      if (!cPar.file_bfile.empty()) {
        file_str = cPar.file_bfile + ".bed";
        PlinkXwz(file_str, cPar.d_pace, cPar.indicator_idv, cPar.indicator_snp,
                 vec_cat, w, z, 0, XWz);
      } else if (!cPar.file_geno.empty()) {
        BimbamXwz(cPar.file_geno, cPar.d_pace, cPar.indicator_idv,
                  cPar.indicator_snp, vec_cat, w, z, 0, XWz);
      } else if (!cPar.file_mbfile.empty()) {
        MFILEXwz(1, cPar.file_mbfile, cPar.d_pace, cPar.indicator_idv,
                 cPar.mindicator_snp, vec_cat, w, z, XWz);
      } else if (!cPar.file_mgeno.empty()) {
        MFILEXwz(0, cPar.file_mgeno, cPar.d_pace, cPar.indicator_idv,
                 cPar.mindicator_snp, vec_cat, w, z, XWz);
      }
    }
    // compute an p by k matrix of X_j^TWX_iWz
    gemma::out() << "Calculating XtXWz ... " << endl;
    gsl_matrix_set_zero(XtXWz);

    if (!cPar.file_bfile.empty()) {
      file_str = cPar.file_bfile + ".bed";
      PlinkXtXwz(file_str, cPar.d_pace, cPar.indicator_idv, cPar.indicator_snp,
                 XWz, 0, XtXWz);
    } else if (!cPar.file_geno.empty()) {
      BimbamXtXwz(cPar.file_geno, cPar.d_pace, cPar.indicator_idv,
                  cPar.indicator_snp, XWz, 0, XtXWz);
    } else if (!cPar.file_mbfile.empty()) {
      MFILEXtXwz(1, cPar.file_mbfile, cPar.d_pace, cPar.indicator_idv,
                 cPar.mindicator_snp, XWz, XtXWz);
    } else if (!cPar.file_mgeno.empty()) {
      MFILEXtXwz(0, cPar.file_mgeno, cPar.d_pace, cPar.indicator_idv,
                 cPar.mindicator_snp, XWz, XtXWz);
    }
    // compute confidence intervals
    CalcCIss(Xz, XWz, XtXWz, S, Svar, w, z, s_vec, vec_cat, cPar.v_pve,
             cPar.v_se_pve, cPar.pve_total, cPar.se_pve_total, cPar.v_sigma2,
             cPar.v_se_sigma2, cPar.v_enrich, cPar.v_se_enrich);
    assert(!has_nan(cPar.v_se_pve));

    gsl_matrix_safe_free(S);
    gsl_matrix_safe_free(Svar);
    gsl_vector_safe_free(s_ref);

    gsl_matrix_safe_free(Xz);
    gsl_matrix_safe_free(XWz);
    gsl_matrix_safe_free(XtXWz);
    gsl_vector_safe_free(w);
    gsl_vector_safe_free(w1);
    gsl_vector_safe_free(z);
    gsl_vector_safe_free(s_vec);
  }

  // LMM or mvLMM or Eigen-Decomposition
  // Built-in LOCO (-loco all, v06): kinship, eigen-decomposition, null model and tests
  // per chromosome (loco.cpp)
  if (cPar.loco == "all" && (cPar.a_mode == M_LMM1 || cPar.a_mode == M_LMM2 ||
                             cPar.a_mode == M_LMM3 || cPar.a_mode == M_LMM4 ||
                             cPar.a_mode == M_LMM9)) {
    gsl_matrix *Y = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_ph);
    gsl_matrix *W = gsl_matrix_safe_alloc(Y->size1, cPar.n_cvt);
    cPar.CopyCvtPhen(W, Y, 0);
    PreciseCov pcov; // -precise-cov (v10b B5.2): before every rotation of W and y
    if (cPar.precise_cov) {
      precise_cov_transform(W, Y, pcov);
      cPar.precise_cov_centred = pcov.centred;
    }
    cPar.SetSnpBlock();
    gemma::out() << "## genotype block = " << cPar.snp_block << " SNPs" << endl;
    LocoAll(cPar, Y, W);
    gsl_matrix_safe_free(Y);
    gsl_matrix_safe_free(W);
  } else if (cPar.a_mode == M_LMM1 || cPar.a_mode == M_LMM2 || cPar.a_mode == M_LMM3 ||
      cPar.a_mode == M_LMM4 || cPar.a_mode == M_LMM5 || cPar.a_mode == M_LMM9 ||
      cPar.a_mode == M_EIGEN) { // Fit LMM or mvLMM or eigen
    write(cPar.a_mode, "Mode");
    if (cPar.a_mode != M_EIGEN) {
      cPar.SetSnpBlock();
      gemma::out() << "## genotype block = " << cPar.snp_block << " SNPs" << endl;
    }
    gsl_matrix *Y = gsl_matrix_safe_alloc(cPar.ni_test, cPar.n_ph);
    enforce_msg(Y, "allocate Y"); // just to be sure
    gsl_matrix *W = gsl_matrix_safe_alloc(Y->size1, cPar.n_cvt);
    gsl_matrix *B = gsl_matrix_safe_alloc(Y->size2, W->size2); // B is a d by c
                                                          // matrix
    gsl_matrix *se_B = gsl_matrix_safe_alloc(Y->size2, W->size2);
    gsl_matrix *G = gsl_matrix_safe_alloc(Y->size1, Y->size1);
    gsl_matrix *U = gsl_matrix_safe_alloc(Y->size1, Y->size1);
    gsl_matrix *UtW = gsl_matrix_calloc(Y->size1, W->size2);
    gsl_matrix *UtY = gsl_matrix_calloc(Y->size1, Y->size2);
    gsl_vector *eval = gsl_vector_calloc(Y->size1);
    gsl_vector *env = gsl_vector_safe_alloc(Y->size1);
    gsl_vector *weight = gsl_vector_safe_alloc(Y->size1);
    debug_msg("Started on LMM");
    assert_issue(is_issue(26), UtY->data[0] == 0.0);

    // set covariates matrix W and phenotype matrix Y
    // an intercept should be included in W,
    cPar.CopyCvtPhen(W, Y, 0);
    if (!cPar.file_gxe.empty()) {
      cPar.CopyGxe(env);
    }
    // -precise-cov (v10b B5.2): centre y and W (intercept), W -> Q, before the rotation;
    // the null-model covariate effects are mapped back below (precise_cov.h)
    PreciseCov pcov;
    if (cPar.precise_cov) {
      precise_cov_transform(W, Y, pcov);
      cPar.precise_cov_centred = pcov.centred;
    }

    // read relatedness matrix G
    if (!(cPar.file_kin).empty()) {
      ReadFile_kin(cPar.file_kin, cPar.indicator_idv, cPar.mapID2num,
                   cPar.k_mode, cPar.error, G);
      debug_msg("Read K/GRM file");
      if (cPar.error == true) {
        gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
        return;
      }
      check_K_near_identical(G);

      // center matrix G
      CenterMatrix(G);
      validate_K(G);
      write(G, "G");

      // is residual weights are provided, then
      if (!cPar.file_weight.empty()) { // residual weights (-widv): K* = D^-1/2 K D^-1/2
        cPar.CopyWeight(weight);
        widv_whiten_kinship(G, weight);
      }

      // eigen-decomposition and calculate trace_G - main track
      gemma::out() << "Start Eigen-Decomposition..." << endl;
      time_start = gemma_clock();

      if (cPar.a_mode == M_EIGEN) {
        cPar.trace_G = EigenDecomp_Zeroed(G, U, eval, 0);
      } else {
        cPar.trace_G = EigenDecomp_Zeroed(G, U, eval, 0);
      }
      // write(eval,"eval");

      if (!cPar.file_weight.empty()) {
        widv_scale_eigenvectors(U, weight);
      }

      cPar.time_eigen =
          (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
    } else {
      ReadFile_eigenU(cPar.file_ku, cPar.error, U);
      if (cPar.error == true) {
        gemma::out() << "error! fail to read the U file. " << endl;
        return;
      }

      ReadFile_eigenD(cPar.file_kd, cPar.error, eval);
      if (cPar.error == true) {
        gemma::out() << "error! fail to read the D file. " << endl;
        return;
      }

      cPar.trace_G = 0.0;
      for (size_t i = 0; i < eval->size; i++) {
        if (gsl_vector_get(eval, i) < 1e-10) {
          gsl_vector_set(eval, i, 0);
        }
        cPar.trace_G += gsl_vector_get(eval, i);
      }
      cPar.trace_G /= (double)eval->size;
    }
    // K is not needed after the eigendecomposition (v08): free it before the genotype
    // blocks are allocated (n^2 doubles; 200 MB at n = 5,000)
    gsl_matrix_safe_free(G);
    G = NULL;
    // write(eval,"eval2");

    if (cPar.a_mode == M_EIGEN) {
      cPar.WriteMatrix(U, "eigenU");
      cPar.WriteVector(eval, "eigenD");
    } else if (!cPar.file_gene.empty()) { // Run with gene file
      // calculate UtW and Uty
      CalcUtX(U, W, UtW);
      CalcUtX(U, Y, UtY);

      assert_issue(is_issue(26), ROUND(UtY->data[0]) == -16.6143);

      LMM cLmm;
      cLmm.CopyFromParam(cPar);

      gsl_vector_view Y_col = gsl_matrix_column(Y, 0);
      gsl_vector_view UtY_col = gsl_matrix_column(UtY, 0);

      cLmm.AnalyzeGene(U, eval, UtW, &UtY_col.vector, W,
                       &Y_col.vector); // y is the predictor, not the phenotype

      cLmm.WriteFiles();
      cLmm.CopyToParam(cPar);
    } else {
      write("LMM Main track", "LMM Main track");
      // calculate UtW and Uty
      write(W, "W");
      write(Y, "Y");
      write(U, "U");
      CalcUtX(U, W, UtW);
      CalcUtX(U, Y, UtY);
      assert_issue(is_issue(26), ROUND(UtY->data[0]) == -16.6143);
      check_conditioning(W, Y); // output checks (v09): digits lost in the projections

      // calculate REMLE/MLE estimate and pve for univariate model
      // -n-each fits its null models per phenotype (LmmEach), also for one column (v10c)
      if (cPar.n_ph == 1 && !cPar.n_each) { // one phenotype
        gsl_vector_view beta = gsl_matrix_row(B, 0);
        gsl_vector_view se_beta = gsl_matrix_row(se_B, 0);
        gsl_vector_view UtY_col = gsl_matrix_column(UtY, 0);

        assert_issue(is_issue(26), ROUND(UtY->data[0]) == -16.6143);

        CalcLambda('L', eval, UtW, &UtY_col.vector, cPar.l_min, cPar.l_max,
                   cPar.n_region, cPar.l_mle_null, cPar.logl_mle_H0);
        assert(!isnan(UtY->data[0]));

        CalcLmmVgVeBeta(eval, UtW, &UtY_col.vector, cPar.l_mle_null,
                        cPar.vg_mle_null, cPar.ve_mle_null, &beta.vector,
                        &se_beta.vector);

        assert(!isnan(UtY->data[0]));

        if (cPar.precise_cov) // effects of the original covariates
          precise_cov_null_beta(pcov, 0, eval, UtW, &UtY_col.vector, cPar.l_mle_null,
                                cPar.ve_mle_null, &beta.vector, &se_beta.vector);
        cPar.beta_mle_null.clear();
        cPar.se_beta_mle_null.clear();
        assert(!isnan(B->data[0]));
        assert(!isnan(se_B->data[0]));
        for (size_t i = 0; i < B->size2; i++) {
          cPar.beta_mle_null.push_back(gsl_matrix_get(B, 0, i));
          cPar.se_beta_mle_null.push_back(gsl_matrix_get(se_B, 0, i));
        }
        assert(!isnan(UtY->data[0]));
        assert(!isnan(cPar.beta_mle_null.front()));
        assert(!isnan(cPar.se_beta_mle_null.front()));

        // the following functions do not modify eval
        CalcLambda('R', eval, UtW, &UtY_col.vector, cPar.l_min, cPar.l_max,
                   cPar.n_region, cPar.l_remle_null, cPar.logl_remle_H0);
        CalcLmmVgVeBeta(eval, UtW, &UtY_col.vector, cPar.l_remle_null,
                        cPar.vg_remle_null, cPar.ve_remle_null, &beta.vector,
                        &se_beta.vector);

        if (cPar.precise_cov) // effects of the original covariates
          precise_cov_null_beta(pcov, 0, eval, UtW, &UtY_col.vector, cPar.l_remle_null,
                                cPar.ve_remle_null, &beta.vector, &se_beta.vector);
        cPar.beta_remle_null.clear();
        cPar.se_beta_remle_null.clear();
        assert(!isnan(B->data[0]));
        assert(!isnan(se_B->data[0]));

        for (size_t i = 0; i < B->size2; i++) {
          cPar.beta_remle_null.push_back(gsl_matrix_get(B, 0, i));
          cPar.se_beta_remle_null.push_back(gsl_matrix_get(se_B, 0, i));
        }

        gsl_vector_const_view Y_col = gsl_matrix_const_column(Y, 0);
        check_null_model(cPar, &Y_col.vector);
        check_lmm_null(cPar.a_mode, cPar.l_remle_null, cPar.l_mle_null, cPar.l_min,
                       cPar.l_max); // output checks (v09)
        CalcPve(eval, UtW, &UtY_col.vector, cPar.l_remle_null, cPar.trace_G,
                cPar.pve_null, cPar.pve_se_null);
        if (std::isnan(cPar.l_remle_null) || std::isnan(cPar.logl_remle_H0)) {
          // REML null fit failed but is not used by the test (check_null_model)
          cPar.pve_null = nan("");
          cPar.pve_se_null = nan("");
        }
        debug_msg("main print summary");
        cPar.PrintSummary();

        // calculate and output residuals
        if (cPar.a_mode == M_LMM5) {
          gsl_vector *Utu_hat = gsl_vector_safe_alloc(Y->size1);
          gsl_vector *Ute_hat = gsl_vector_safe_alloc(Y->size1);
          gsl_vector *u_hat = gsl_vector_safe_alloc(Y->size1);
          gsl_vector *e_hat = gsl_vector_safe_alloc(Y->size1);
          gsl_vector *y_hat = gsl_vector_safe_alloc(Y->size1);

          // obtain Utu and Ute
          gsl_vector_safe_memcpy(y_hat, &UtY_col.vector);
          gsl_blas_dgemv(CblasNoTrans, -1.0, UtW, &beta.vector, 1.0, y_hat);

          double d, u, e;
          for (size_t i = 0; i < eval->size; i++) {
            d = gsl_vector_get(eval, i);
            u = cPar.l_remle_null * d / (cPar.l_remle_null * d + 1.0) *
                gsl_vector_get(y_hat, i);
            e = 1.0 / (cPar.l_remle_null * d + 1.0) * gsl_vector_get(y_hat, i);
            gsl_vector_set(Utu_hat, i, u);
            gsl_vector_set(Ute_hat, i, e);
          }

          // obtain u and e
          gsl_blas_dgemv(CblasNoTrans, 1.0, U, Utu_hat, 0.0, u_hat);
          gsl_blas_dgemv(CblasNoTrans, 1.0, U, Ute_hat, 0.0, e_hat);

          // output residuals
          cPar.WriteVector(u_hat, "residU");
          cPar.WriteVector(e_hat, "residE");

          gsl_vector_safe_free(u_hat);
          gsl_vector_safe_free(e_hat);
          gsl_vector_safe_free(y_hat);
        } // output residuals
      }

      write(UtW, "UtW");

      // Fit LMM or mvLMM (w. LOCO)
      if (cPar.a_mode == M_LMM1 || cPar.a_mode == M_LMM2 || cPar.a_mode == M_LMM3 ||
          cPar.a_mode == M_LMM4 || cPar.a_mode == M_LMM9) {
        if (cPar.n_ph == 1 && !cPar.n_each) { // -n-each: LmmEach below, any count
          debug_msg("fit LMM (one phenotype)");
          LMM cLmm;
          cLmm.CopyFromParam(cPar); // set parameters

          // if (is_check_mode()) disable_segfpe(); // disable fast NaN checking for now

          gsl_vector_view Y_col = gsl_matrix_column(Y, 0);
          gsl_vector_view UtY_col = gsl_matrix_column(UtY, 0);
          write(&Y_col.vector, "Y_col");

          if (!cPar.file_bfile.empty()) {
            // PLINK analysis
            if (cPar.file_gxe.empty()) {
              cLmm.AnalyzePlink(U, eval, UtW, &UtY_col.vector, W,
                                &Y_col.vector, cPar.setGWASnps);
            }
            else {
              cLmm.AnalyzePlinkGXE(U, eval, UtW, &UtY_col.vector, W,
                                   &Y_col.vector, env);
            }
          }
          else {
            // BIMBAM analysis

            if (cPar.file_gxe.empty()) {
              cLmm.AnalyzeBimbam(U, eval, UtW, &UtY_col.vector, W,
                                 &Y_col.vector, cPar.setGWASnps);
            } else {
              cLmm.AnalyzeBimbamGXE(U, eval, UtW, &UtY_col.vector, W,
                                    &Y_col.vector, env);
            }
          }
          cLmm.WriteFiles();
          cLmm.CopyToParam(cPar);
        } else if (cPar.n_each) {
          debug_msg("fit LMM for each phenotype (-n-each)");
          LmmEach(cPar, U, eval, UtW, W, Y);
        } else {
          debug_msg("fit mvLMM (multiple phenotypes)");
          check_mvlmm_sample_size(cPar.ni_test, cPar.n_ph, cPar.n_cvt);
          MVLMM cMvlmm;
          cMvlmm.CopyFromParam(cPar); // set parameters

          // if (is_check_mode()) disable_segfpe(); // disable fast NaN checking

          // write(eval,"eval3");

          if (!cPar.file_bfile.empty()) {
            if (cPar.file_gxe.empty()) {
              cMvlmm.AnalyzePlink(U, eval, UtW, UtY);
            } else {
              cMvlmm.AnalyzePlinkGXE(U, eval, UtW, UtY, env);
            }
          } else {
            if (cPar.file_gxe.empty()) {
              cMvlmm.AnalyzeBimbam(U, eval, UtW, UtY);
            } else {
              cMvlmm.AnalyzeBimbamGXE(U, eval, UtW, UtY, env);
            }
          }

          cMvlmm.WriteFiles();
          cMvlmm.CopyToParam(cPar);
        }
      }
    }

    // release all matrices and vectors
    gsl_matrix_safe_free(Y);
    gsl_matrix_safe_free(W);
    gsl_matrix_warn_free(B); // sometimes unused
    gsl_matrix_warn_free(se_B);
    if (G)
      gsl_matrix_warn_free(G);
    gsl_matrix_safe_free(U);
    gsl_matrix_safe_free(UtW);
    gsl_matrix_safe_free(UtY);
    gsl_vector_safe_free(eval);
    gsl_vector_free(env); // sometimes unused
  }

  // BSLMM
  if (cPar.a_mode == 11 || cPar.a_mode == 12 || cPar.a_mode == 13) {
    gsl_vector *y = gsl_vector_safe_alloc(cPar.ni_test);
    gsl_matrix *W = gsl_matrix_safe_alloc(y->size, cPar.n_cvt);
    gsl_matrix *G = gsl_matrix_safe_alloc(y->size, y->size);
    gsl_matrix *UtX = gsl_matrix_safe_alloc(y->size, cPar.ns_test);

    // set covariates matrix W and phenotype vector y
    // an intercept should be included in W,
    cPar.CopyCvtPhen(W, y, 0);

    // center y, even for case/control data
    cPar.pheno_mean = CenterVector(y);

    // run bvsr if rho==1
    if (cPar.rho_min == 1 && cPar.rho_max == 1) {
      // read genotypes X (not UtX)
      cPar.ReadGenotypes(UtX, G, false);

      // perform BSLMM analysis
      BSLMM cBslmm;
      cBslmm.CopyFromParam(cPar);
      time_start = gemma_clock();
      cBslmm.MCMC(UtX, y);
      cPar.time_opt = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
      cBslmm.CopyToParam(cPar);
      // else, if rho!=1
    } else {
      gsl_matrix *U = gsl_matrix_safe_alloc(y->size, y->size);
      gsl_vector *eval = gsl_vector_safe_alloc(y->size);
      gsl_matrix *UtW = gsl_matrix_safe_alloc(y->size, W->size2);
      gsl_vector *Uty = gsl_vector_safe_alloc(y->size);

      // read relatedness matrix G
      if (!(cPar.file_kin).empty()) {
        cPar.ReadGenotypes(UtX, G, false);

        // read relatedness matrix G
        ReadFile_kin(cPar.file_kin, cPar.indicator_idv, cPar.mapID2num,
                     cPar.k_mode, cPar.error, G);
        if (cPar.error == true) {
          gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
          return;
        }

        // center matrix G
        CenterMatrix(G);
        validate_K(G);
      } else {
        cPar.ReadGenotypes(UtX, G, true);
      }

      // eigen-decomposition and calculate trace_G
      gemma::out() << "Start Eigen-Decomposition..." << endl;
      time_start = gemma_clock();

      cPar.trace_G = EigenDecomp_Zeroed(G, U, eval, 0);

      cPar.time_eigen =
          (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

      // calculate UtW and Uty
      CalcUtX(U, W, UtW);
      CalcUtX(U, y, Uty);

      // calculate REMLE/MLE estimate and pve
      CalcLambda('L', eval, UtW, Uty, cPar.l_min, cPar.l_max, cPar.n_region,
                 cPar.l_mle_null, cPar.logl_mle_H0);
      CalcLambda('R', eval, UtW, Uty, cPar.l_min, cPar.l_max, cPar.n_region,
                 cPar.l_remle_null, cPar.logl_remle_H0);
      CalcPve(eval, UtW, Uty, cPar.l_remle_null, cPar.trace_G, cPar.pve_null,
              cPar.pve_se_null);

      cPar.PrintSummary();

      // Creat and calcualte UtX, use a large memory
      gemma::out() << "Calculating UtX..." << endl;
      time_start = gemma_clock();
      CalcUtX(U, UtX);
      cPar.time_UtX = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

      // perform BSLMM or BSLMMDAP analysis
      if (cPar.a_mode == 11 || cPar.a_mode == 12 || cPar.a_mode == 13) {
        BSLMM cBslmm;
        cBslmm.CopyFromParam(cPar);
        time_start = gemma_clock();
        if (cPar.a_mode == 12) { // ridge regression
          cBslmm.RidgeR(U, UtX, Uty, eval, cPar.l_remle_null);
        } else { // Run MCMC
          cBslmm.MCMC(U, UtX, Uty, eval, y);
        }
        cPar.time_opt =
            (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
        cBslmm.CopyToParam(cPar);
      } else {
      }

      // release all matrices and vectors
      gsl_matrix_safe_free(G);
      gsl_matrix_safe_free(U);
      gsl_matrix_safe_free(UtW);
      gsl_vector_safe_free(eval);
      gsl_vector_safe_free(Uty);
    }
    gsl_matrix_safe_free(W);
    gsl_vector_safe_free(y);
    gsl_matrix_safe_free(UtX);
  }

  // BSLMM-DAP
  if (cPar.a_mode == 14 || cPar.a_mode == 15 || cPar.a_mode == 16) {
    if (cPar.a_mode == 14) {
      gsl_vector *y = gsl_vector_safe_alloc(cPar.ni_test);
      gsl_matrix *W = gsl_matrix_safe_alloc(y->size, cPar.n_cvt);
      gsl_matrix *G = gsl_matrix_safe_alloc(y->size, y->size);
      gsl_matrix *UtX = gsl_matrix_safe_alloc(y->size, cPar.ns_test);

      // set covariates matrix W and phenotype vector y
      // an intercept should be included in W,
      cPar.CopyCvtPhen(W, y, 0);

      // center y, even for case/control data
      cPar.pheno_mean = CenterVector(y);

      // run bvsr if rho==1
      if (cPar.rho_min == 1 && cPar.rho_max == 1) {
        // read genotypes X (not UtX)
        cPar.ReadGenotypes(UtX, G, false);

        // perform BSLMM analysis
        BSLMM cBslmm;
        cBslmm.CopyFromParam(cPar);
        time_start = gemma_clock();
        cBslmm.MCMC(UtX, y);
        cPar.time_opt =
            (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
        cBslmm.CopyToParam(cPar);
        // else, if rho!=1
      } else {
        gsl_matrix *U = gsl_matrix_safe_alloc(y->size, y->size);
        gsl_vector *eval = gsl_vector_safe_alloc(y->size);
        gsl_matrix *UtW = gsl_matrix_safe_alloc(y->size, W->size2);
        gsl_vector *Uty = gsl_vector_safe_alloc(y->size);

        // read relatedness matrix G
        if (!(cPar.file_kin).empty()) {
          cPar.ReadGenotypes(UtX, G, false);

          // read relatedness matrix G
          ReadFile_kin(cPar.file_kin, cPar.indicator_idv, cPar.mapID2num,
                       cPar.k_mode, cPar.error, G);
          if (cPar.error == true) {
            gemma::out() << "error! fail to read kinship/relatedness file. " << endl;
            return;
          }

          // center matrix G
          CenterMatrix(G);
          validate_K(G);

        } else {
          cPar.ReadGenotypes(UtX, G, true);
        }

        // eigen-decomposition and calculate trace_G
        gemma::out() << "Start Eigen-Decomposition..." << endl;
        time_start = gemma_clock();
        cPar.trace_G = EigenDecomp_Zeroed(G, U, eval, 0);
        cPar.time_eigen =
            (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

        // calculate UtW and Uty
        CalcUtX(U, W, UtW);
        CalcUtX(U, y, Uty);

        // calculate REMLE/MLE estimate and pve
        CalcLambda('L', eval, UtW, Uty, cPar.l_min, cPar.l_max, cPar.n_region,
                   cPar.l_mle_null, cPar.logl_mle_H0);
        CalcLambda('R', eval, UtW, Uty, cPar.l_min, cPar.l_max, cPar.n_region,
                   cPar.l_remle_null, cPar.logl_remle_H0);
        CalcPve(eval, UtW, Uty, cPar.l_remle_null, cPar.trace_G, cPar.pve_null,
                cPar.pve_se_null);

        cPar.PrintSummary();

        // Creat and calcualte UtX, use a large memory
        gemma::out() << "Calculating UtX..." << endl;
        time_start = gemma_clock();
        CalcUtX(U, UtX);
        cPar.time_UtX =
            (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);

        // perform analysis; assume X and y are already centered
        BSLMMDAP cBslmmDap;
        cBslmmDap.CopyFromParam(cPar);
        time_start = gemma_clock();
        cBslmmDap.DAP_CalcBF(U, UtX, Uty, eval, y);
        cPar.time_opt =
            (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
        cBslmmDap.CopyToParam(cPar);

        // release all matrices and vectors
        gsl_matrix_safe_free(G);
        gsl_matrix_safe_free(U);
        gsl_matrix_safe_free(UtW);
        gsl_vector_safe_free(eval);
        gsl_vector_safe_free(Uty);
      }

      gsl_matrix_safe_free(W);
      gsl_vector_safe_free(y);
      gsl_matrix_safe_free(UtX);
    } else if (cPar.a_mode == 15) {
      // perform EM algorithm and estimate parameters
      vector<string> vec_rs;
      vector<double> vec_sa2, vec_sb2, wab;
      vector<vector<vector<double>>> BF;

      // read hyp and bf files (functions defined in BSLMMDAP)
      ReadFile_hyb(cPar.file_hyp, vec_sa2, vec_sb2, wab);
      ReadFile_bf(cPar.file_bf, vec_rs, BF);

      cPar.ns_test = vec_rs.size();
      if (wab.size() != BF[0][0].size()) {
        gemma::out() << "error! hyp and bf files dimension do not match" << endl;
      }

      // load annotations
      gsl_matrix *Ac = NULL;
      gsl_matrix_int *Ad = NULL;
      gsl_vector_int *dlevel = NULL;
      size_t kc, kd;
      if (!cPar.file_cat.empty()) {
        ReadFile_cat(cPar.file_cat, vec_rs, Ac, Ad, dlevel, kc, kd);
      } else {
        kc = 0;
        kd = 0;
      }

      gemma::out() << "## number of blocks = " << BF.size() << endl;
      gemma::out() << "## number of analyzed SNPs/var = " << vec_rs.size() << endl;
      gemma::out() << "## grid size for hyperparameters = " << wab.size() << endl;
      gemma::out() << "## number of continuous annotations = " << kc << endl;
      gemma::out() << "## number of discrete annotations = " << kd << endl;

      // DAP_EstimateHyper (const size_t kc, const size_t kd, const
      // vector<string> &vec_rs, const vector<double> &vec_sa2, const
      // vector<double> &vec_sb2, const vector<double> &wab, const
      // vector<vector<vector<double> > > &BF, gsl_matrix *Ac, gsl_matrix_int
      // *Ad, gsl_vector_int *dlevel);

      // perform analysis
      BSLMMDAP cBslmmDap;
      cBslmmDap.CopyFromParam(cPar);
      time_start = gemma_clock();
      cBslmmDap.DAP_EstimateHyper(kc, kd, vec_rs, vec_sa2, vec_sb2, wab, BF, Ac,
                                  Ad, dlevel);
      cPar.time_opt = (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
      cBslmmDap.CopyToParam(cPar);

      gsl_matrix_safe_free(Ac);
      gsl_matrix_int_free(Ad);
      gsl_vector_int_free(dlevel);
    } else {
      //
    }
  }

  cPar.time_total = (gemma_clock() - time_begin) / (double(CLOCKS_PER_SEC) * 60.0);

  return;
}

// #include "Eigen/Dense"

// "time on" (processor time, as in 0.98.5) and, on the next line, the elapsed time of
// the same step (v10a).
static void log_time(ofstream &outfile, const char *step, const Minutes &m) {
  outfile << "##      time on " << step << " = " << m.cpu << " min " << endl;
  outfile << "##      wall-clock time, " << step << " = " << m.wall << " min" << endl;
}

void GEMMA::WriteLog(int argc, char **argv, PARAM &cPar) {
  string file_str;
  file_str = cPar.path_out + "/" + cPar.file_out;
  file_str += ".log.txt";

  ofstream outfile(file_str.c_str(), ofstream::out);
  if (!outfile) {
    gemma::out() << "error writing log file: " << file_str.c_str() << endl;
    return;
  }

  outfile << "##" << endl;
  outfile << "## GEMMA Version    = " << version << " (" << date << ")" << endl;
  outfile << "## Build profile    = " << GEMMA_PROFILE << endl ;
  #ifdef __GNUC__
  outfile << "## GCC version      = " << __GNUC__ << "." << __GNUC_MINOR__ << "." << __GNUC_PATCHLEVEL__ << endl;
  #endif
  outfile << "## GSL Version      = " << GSL_VERSION << endl;
  if (vcf_supported())
    outfile << "## htslib           = " << htslib_version_string() << endl; // v09
  if (pgen_supported())
    outfile << "## pgenlib = " << pgenlib_version_string() << endl; // v10b
  // outfile << "## Eigen Version    = " << EIGEN_WORLD_VERSION << "." << EIGEN_MAJOR_VERSION << "." << EIGEN_MINOR_VERSION << endl;
#ifdef OPENBLAS

  #ifndef OPENBLAS_LEGACY
  outfile << "## OpenBlas         =" << OPENBLAS_VERSION << " - " << openblas_get_config() << endl;
  outfile << "##   arch           = " << openblas_get_corename() << endl;
  outfile << "##   threads        = " << openblas_get_num_threads() << endl;
  outfile << "##   SNP threads    = " << cPar.n_threads << endl; // -threads (v05)
  #else
  outfile << "## OpenBlas         = " << openblas_get_config() << endl;
  #endif
  string* pStr = new string[4] { "sequential", "threaded", "openmp" };
  outfile << "##   parallel type  = " << pStr[openblas_get_parallel()] << endl;
#endif

  if (cPar.snp_block > 0) // LMM, mvLMM, -loco all (v08; -mem-limit)
    outfile << "## genotype block   = " << cPar.snp_block << endl;
  outfile << "##" << endl;
  outfile << "## Command Line Input = ";
  for (int i = 0; i < argc; i++) {
    outfile << argv[i] << " ";
  }
  outfile << endl;

  outfile << "##" << endl;
  time_t rawtime;
  time(&rawtime);
  tm *ptm = localtime(&rawtime);

  outfile << "## Date = " << asctime(ptm);

  outfile << "##" << endl;
  outfile << "## Summary Statistics:" << endl;
  if (!cPar.file_cor.empty() || !cPar.file_study.empty() ||
      !cPar.file_mstudy.empty()) {
    outfile << "## number of total individuals in the sample = "
            << cPar.ni_study << endl;
    outfile << "## number of total individuals in the reference = "
            << cPar.ni_ref << endl;
    outfile << "## number of variance components = " << cPar.n_vc << endl;

    outfile << "## pve estimates = ";
    for (size_t i = 0; i < cPar.v_pve.size(); i++) {
      outfile << "  " << cPar.v_pve[i];
    }
    outfile << endl;

    outfile << "## se(pve) = ";
    for (size_t i = 0; i < cPar.v_se_pve.size(); i++) {
      outfile << "  " << cPar.v_se_pve[i];
    }
    outfile << endl;
    assert(!has_nan(cPar.v_se_pve));

    if (cPar.n_vc > 1) {
      outfile << "## total pve = " << cPar.pve_total << endl;
      outfile << "## se(total pve) = " << cPar.se_pve_total << endl;
    }

    outfile << "## sigma2 per snp = ";
    for (size_t i = 0; i < cPar.v_sigma2.size(); i++) {
      outfile << "  " << cPar.v_sigma2[i];
    }
    outfile << endl;

    outfile << "## se(sigma2 per snp) = ";
    for (size_t i = 0; i < cPar.v_se_sigma2.size(); i++) {
      outfile << "  " << cPar.v_se_sigma2[i];
    }
    outfile << endl;

    outfile << "## enrichment = ";
    for (size_t i = 0; i < cPar.v_enrich.size(); i++) {
      outfile << "  " << cPar.v_enrich[i];
    }
    outfile << endl;

    outfile << "## se(enrichment) = ";
    for (size_t i = 0; i < cPar.v_se_enrich.size(); i++) {
      outfile << "  " << cPar.v_se_enrich[i];
    }
    outfile << endl;
  } else if (!cPar.file_beta.empty() &&
             (cPar.a_mode == 61 || cPar.a_mode == 62)) {
    outfile << "## number of total individuals in the sample = "
            << cPar.ni_study << endl;
    outfile << "## number of total individuals in the reference = "
            << cPar.ni_total << endl;
    outfile << "## number of total SNPs/var in the sample = " << cPar.ns_study
            << endl;
    outfile << "## number of total SNPs/var in the reference panel = "
            << cPar.ns_total << endl;
    outfile << "## number of analyzed SNPs/var = " << cPar.ns_test << endl;
    outfile << "## number of variance components = " << cPar.n_vc << endl;
  } else if (!cPar.file_beta.empty() &&
             (cPar.a_mode == 66 || cPar.a_mode == 67)) {
    outfile << "## number of total individuals in the sample = "
            << cPar.ni_total << endl;
    outfile << "## number of total individuals in the reference = "
            << cPar.ni_ref << endl;
    outfile << "## number of total SNPs/var in the sample = " << cPar.ns_total
            << endl;
    outfile << "## number of analyzed SNPs/var = " << cPar.ns_test << endl;
    outfile << "## number of variance components = " << cPar.n_vc << endl;

    outfile << "## pve estimates = ";
    for (size_t i = 0; i < cPar.v_pve.size(); i++) {
      outfile << "  " << cPar.v_pve[i];
    }
    outfile << endl;

    outfile << "## se(pve) = ";
    for (size_t i = 0; i < cPar.v_se_pve.size(); i++) {
      outfile << "  " << cPar.v_se_pve[i];
    }
    outfile << endl;

    if (cPar.n_vc > 1) {
      outfile << "## total pve = " << cPar.pve_total << endl;
      outfile << "## se(total pve) = " << cPar.se_pve_total << endl;
    }

    outfile << "## sigma2 per snp = ";
    for (size_t i = 0; i < cPar.v_sigma2.size(); i++) {
      outfile << "  " << cPar.v_sigma2[i];
    }
    outfile << endl;

    outfile << "## se(sigma2 per snp) = ";
    for (size_t i = 0; i < cPar.v_se_sigma2.size(); i++) {
      outfile << "  " << cPar.v_se_sigma2[i];
    }
    outfile << endl;

    outfile << "## enrichment = ";
    for (size_t i = 0; i < cPar.v_enrich.size(); i++) {
      outfile << "  " << cPar.v_enrich[i];
    }
    outfile << endl;

    outfile << "## se(enrichment) = ";
    for (size_t i = 0; i < cPar.v_se_enrich.size(); i++) {
      outfile << "  " << cPar.v_se_enrich[i];
    }
    outfile << endl;
  } else {
    outfile << "## number of total individuals = " << cPar.ni_total << endl;

    if (cPar.a_mode == 43) {
      outfile << "## number of analyzed individuals = " << cPar.ni_cvt << endl;
      outfile << "## number of individuals with full phenotypes = "
              << cPar.ni_test << endl;
    } else if (cPar.a_mode != 27 && cPar.a_mode != 28) {
      outfile << "## number of analyzed individuals = " << cPar.ni_test << endl;
    }

    outfile << "## number of covariates = " << cPar.n_cvt << endl;
    if (cPar.ml_contrast) {
      const long r = ml_contrast_null_r();
      outfile << "## ML on contrasts (-ml-contrast): r = " << (r < 0 ? 0 : r)
              << " direction(s) of null(K) spanned by the covariates removed from the ML "
                 "fits (null model)"
              << endl;
    }
    if (cPar.precise_cov) {
      outfile << "## precise covariates (-precise-cov): "
              << (cPar.precise_cov_centred
                      ? "y and covariates centred, covariates replaced by an orthonormal "
                        "basis (QR)"
                      : "covariates replaced by an orthonormal basis (QR); no intercept, "
                        "nothing centred")
              << endl;
    }
    outfile << "## number of phenotypes = " << cPar.n_ph << endl;
    if (cPar.a_mode == 43) {
      outfile << "## number of observed data = " << cPar.np_obs << endl;
      outfile << "## number of missing data = " << cPar.np_miss << endl;
    }
    if (cPar.a_mode == 25 || cPar.a_mode == 26 || cPar.a_mode == 27 ||
        cPar.a_mode == 28 || cPar.a_mode == 61 || cPar.a_mode == 62 ||
        cPar.a_mode == 63 || cPar.a_mode == 66 || cPar.a_mode == 67) {
      outfile << "## number of variance components = " << cPar.n_vc << endl;
    }

    if (!(cPar.file_gene).empty()) {
      outfile << "## number of total genes = " << cPar.ng_total << endl;
      outfile << "## number of analyzed genes = " << cPar.ng_test << endl;
    } else if (cPar.file_epm.empty()) {
      outfile << "## number of total SNPs/var = " << cPar.ns_total << endl;
      outfile << "## number of analyzed SNPs/var = " << cPar.ns_test << endl;
      WriteSnpFilterReport(outfile, cPar, true);
    } else {
      outfile << "## number of analyzed SNPs/var = " << cPar.ns_test << endl;
    }

    if (cPar.a_mode == 13) {
      outfile << "## number of cases = " << cPar.ni_case << endl;
      outfile << "## number of controls = " << cPar.ni_control << endl;
    }
  }

  if ((cPar.a_mode == 61 || cPar.a_mode == 62 || cPar.a_mode == 63) &&
      cPar.file_cor.empty() && cPar.file_study.empty() &&
      cPar.file_mstudy.empty()) {
    //	        outfile<<"## REMLE log-likelihood in the null model =
    //"<<cPar.logl_remle_H0<<endl;
    if (cPar.n_ph == 1) {
      outfile << "## pve estimates = ";
      for (size_t i = 0; i < cPar.v_pve.size(); i++) {
        outfile << "  " << cPar.v_pve[i];
      }
      outfile << endl;

      outfile << "## se(pve) = ";
      for (size_t i = 0; i < cPar.v_se_pve.size(); i++) {
        outfile << "  " << cPar.v_se_pve[i];
      }
      outfile << endl;

      if (cPar.n_vc > 1) {
        outfile << "## total pve = " << cPar.pve_total << endl;
        outfile << "## se(total pve) = " << cPar.se_pve_total << endl;
      }

      outfile << "## sigma2 estimates = ";
      for (size_t i = 0; i < cPar.v_sigma2.size(); i++) {
        outfile << "  " << cPar.v_sigma2[i];
      }
      outfile << endl;

      outfile << "## se(sigma2) = ";
      for (size_t i = 0; i < cPar.v_se_sigma2.size(); i++) {
        outfile << "  " << cPar.v_se_sigma2[i];
      }
      outfile << endl;

      if (!cPar.file_beta.empty()) {
        outfile << "## enrichment = ";
        for (size_t i = 0; i < cPar.v_enrich.size(); i++) {
          outfile << "  " << cPar.v_enrich[i];
        }
        outfile << endl;

        outfile << "## se(enrichment) = ";
        for (size_t i = 0; i < cPar.v_se_enrich.size(); i++) {
          outfile << "  " << cPar.v_se_enrich[i];
        }
        outfile << endl;
      }
    }
  }

  if (cPar.a_mode == 1 || cPar.a_mode == 2 || cPar.a_mode == 3 ||
      cPar.a_mode == 4 || cPar.a_mode == 5 || cPar.a_mode == 9 ||
      cPar.a_mode == 11 ||
      cPar.a_mode == 12 || cPar.a_mode == 13) {
    outfile << "## REMLE log-likelihood in the null model = "
            << cPar.logl_remle_H0 << endl;
    outfile << "## MLE log-likelihood in the null model = " << cPar.logl_mle_H0
            << endl;
    if (cPar.n_each) { // v08: one null model per phenotype
      outfile << "## -n-each: null models per phenotype in " << cPar.file_out
              << ".pheno_null.txt" << endl;
    } else if (cPar.n_ph == 1) {
      // outfile<<"## lambda REMLE estimate in the null (linear mixed) model =
      // "<<cPar.l_remle_null<<endl;
      // outfile<<"## lambda MLE estimate in the null (linear mixed) model =
      // "<<cPar.l_mle_null<<endl;
      outfile << "## pve estimate in the null model = " << cPar.pve_null
              << endl;
      outfile << "## se(pve) in the null model = " << cPar.pve_se_null << endl;
      outfile << "## vg estimate in the null model = " << cPar.vg_remle_null
              << endl;
      outfile << "## ve estimate in the null model = " << cPar.ve_remle_null
              << endl;
      outfile << "## beta estimate in the null model = ";
      for (size_t i = 0; i < cPar.beta_remle_null.size(); i++) {
        outfile << "  " << cPar.beta_remle_null[i];
      }
      outfile << endl;
      outfile << "## se(beta) = ";
      for (size_t i = 0; i < cPar.se_beta_remle_null.size(); i++) {
        outfile << "  " << cPar.se_beta_remle_null[i];
      }
      outfile << endl;

    } else {
      size_t c;
      outfile << "## REMLE estimate for Vg in the null model: " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j <= i; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << cPar.Vg_remle_null[c];
        }
        outfile << endl;
      }
      outfile << "## se(Vg): " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j <= i; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << safe_sqrt(cPar.VVg_remle_null[c]);
        }
        outfile << endl;
      }
      outfile << "## REMLE estimate for Ve in the null model: " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j <= i; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << cPar.Ve_remle_null[c];
        }
        outfile << endl;
      }
      outfile << "## se(Ve): " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j <= i; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << safe_sqrt(cPar.VVe_remle_null[c]);
        }
        outfile << endl;
      }

      outfile << "## MLE estimate for Vg in the null model: " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j < cPar.n_ph; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << cPar.Vg_mle_null[c];
        }
        outfile << endl;
      }
      outfile << "## se(Vg): " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j <= i; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << safe_sqrt(cPar.VVg_mle_null[c]);
        }
        outfile << endl;
      }
      outfile << "## MLE estimate for Ve in the null model: " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j < cPar.n_ph; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << cPar.Ve_mle_null[c];
        }
        outfile << endl;
      }
      outfile << "## se(Ve): " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j <= i; j++) {
          c = (2 * cPar.n_ph - min(i, j) + 1) * min(i, j) / 2 + max(i, j) -
              min(i, j);
          outfile << tab(j) << safe_sqrt(cPar.VVe_mle_null[c]);
        }
        outfile << endl;
      }
      outfile << "## estimate for B (d by c) in the null model (columns "
                 "correspond to the covariates provided in the file): "
              << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j < cPar.n_cvt; j++) {
          c = i * cPar.n_cvt + j;
          outfile << tab(j) << cPar.beta_remle_null[c];
        }
        outfile << endl;
      }
      outfile << "## se(B): " << endl;
      for (size_t i = 0; i < cPar.n_ph; i++) {
        for (size_t j = 0; j < cPar.n_cvt; j++) {
          c = i * cPar.n_cvt + j;
          outfile << tab(j) << cPar.se_beta_remle_null[c];
        }
        outfile << endl;
      }
    }
  }

  if (cPar.a_mode == 11 || cPar.a_mode == 12 || cPar.a_mode == 13 ||
      cPar.a_mode == 14 || cPar.a_mode == 16) {
    outfile << "## estimated mean = " << cPar.pheno_mean << endl;
  }

  if (cPar.a_mode == 11 || cPar.a_mode == 13) {
    outfile << "##" << endl;
    outfile << "## MCMC related:" << endl;
    outfile << "## initial value of h = " << cPar.cHyp_initial.h << endl;
    outfile << "## initial value of rho = " << cPar.cHyp_initial.rho << endl;
    outfile << "## initial value of pi = " << exp(cPar.cHyp_initial.logp)
            << endl;
    outfile << "## initial value of |gamma| = " << cPar.cHyp_initial.n_gamma
            << endl;
    outfile << "## random seed = " << cPar.randseed << endl;
    outfile << "## acceptance ratio = "
            << (double)cPar.n_accept /
                   (double)((cPar.w_step + cPar.s_step) * cPar.n_mh)
            << endl;
  }

  if (failed_snp_count() > 0 || gsl_snp_error_count() > 0) {
    // no "=" in these lines, so log readers that parse "key = value" skip them
    std::ostringstream msg;
    msg << failed_snp_count() << " SNP(s) with a failed numerical fit, written as nan";
    if (gsl_snp_error_count() > 0)
      msg << "; " << gsl_snp_error_count() << " GSL error(s) in SNP tests, first "
          << gsl_snp_first_error();
    msg << " (#275)";
    warning_msg(msg.str()); // written to the log by the summary below
  }

  if (safe_sqrt_negative_count() > 0) {
    // no "=" in this line, so log readers that parse "key = value" skip it
    std::ostringstream msg;
    msg << "square root of a negative value (below -" << SAFE_SQRT_ROUNDOFF
        << ") in " << safe_sqrt_negative_count()
        << " place(s): written as nan, e.g. a standard error whose variance"
        << " estimate is negative (#309)";
    warning_msg(msg.str()); // written to the log by the summary below
  }

  for (const auto &s : cPar.vcf_log) // -vcf (v09)
    outfile << "## " << s << endl;
  write_checks_summary(outfile); // output checks (v09)

  if (warning_count() > 0) {
    outfile << "##" << endl;
    write_warning_summary(outfile, true);
  }

  outfile << "##" << endl;
  outfile << "## Computation Time:" << endl;
  outfile << "## total computation time = " << cPar.time_total << " min "
          << endl;
  outfile << "## total wall-clock time = " << cPar.time_total.wall << " min" << endl;
  outfile << "## computation time break down: " << endl;
  if (cPar.a_mode == M_KIN || cPar.a_mode == M_KIN2 || cPar.a_mode == 11 ||
      cPar.a_mode == 13 || cPar.a_mode == 14 || cPar.a_mode == 16) {
    log_time(outfile, "calculating relatedness matrix", cPar.time_G);
  }
  if (cPar.a_mode == M_EIGEN) {
    log_time(outfile, "eigen-decomposition", cPar.time_eigen);
  }
  if (cPar.a_mode == M_LMM1 || cPar.a_mode == M_LMM2 || cPar.a_mode == M_LMM3 ||
      cPar.a_mode == M_LMM4 || cPar.a_mode == M_LMM5 || cPar.a_mode == 11 ||
      cPar.a_mode == 12 || cPar.a_mode == 13 || cPar.a_mode == 14 ||
      cPar.a_mode == 16) {
    log_time(outfile, "eigen-decomposition", cPar.time_eigen);
    log_time(outfile, "calculating UtX", cPar.time_UtX);
  }
  if ((cPar.a_mode >= 1 && cPar.a_mode <= 4) || cPar.a_mode == 9 ||
      (cPar.a_mode >= 51 && cPar.a_mode <= 54)) {
    log_time(outfile, "optimization", cPar.time_opt);
  }
  if (cPar.a_mode == 11 || cPar.a_mode == 13) {
    log_time(outfile, "proposal", cPar.time_Proposal);
    log_time(outfile, "mcmc", cPar.time_opt);
    log_time(outfile, "Omega", cPar.time_Omega);
  }
  if (cPar.a_mode == 41 || cPar.a_mode == 42) {
    log_time(outfile, "eigen-decomposition", cPar.time_eigen);
  }
  if (cPar.a_mode == 43) {
    log_time(outfile, "eigen-decomposition", cPar.time_eigen);
    log_time(outfile, "predicting phenotypes", cPar.time_opt);
  }
  outfile << "##" << endl;

  outfile.close();
  outfile.clear();

  info_msg("Done");
  return;
}
