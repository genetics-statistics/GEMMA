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

// VCF/BCF input (v09; optional: make WITH_HTSLIB=1). Design: vcf_design_v08.md with
// Xiang's decisions of 2026-12-22.
//
// -vcf FILE is read once with htslib (VCF, bgzipped VCF or BCF) and written as a BIMBAM
// mean genotype file and annotation file in the output directory
// (prefix.vcf_geno.tmp.txt, prefix.vcf_anno.tmp.txt; removed when GEMMA exits). GEMMA
// then runs as with -g/-a on these files, so every mode that reads BIMBAM genotypes
// works, and GT or integer DS values give exactly the results of the same genotypes in a
// BIMBAM file.
//
//   samples   -ids FILE: one VCF sample ID per row of -p (and -c, -gxe, -widv); each row
//             reads that sample's column. -ids vcf: the rows of -p are the VCF samples in
//             header order. A row whose phenotypes are missing may be absent from the VCF.
//   values    FORMAT/DS (expected ALT count) if the header defines it, else GT (number of
//             ALT alleles; phase ignored); -vcf-field DS|GT forces one. allele1 = ALT.
//             Missing or half-missing calls -> NA (mean-imputed as in BIMBAM).
//   records   multi-allelic, symbolic (<DEL>, *) and monomorphic (ALT .) records are
//             skipped and counted; -vcf-pass skips FILTER other than PASS or '.'.
//   haploid   calls give 0/1 ALT copies; -vcf-haploid 2 doubles them (0/2).
//   ids/pos   SNP id = ID, or CHROM:POS:REF:ALT when ID is '.'; CHROM and POS from the
//             record (-a with -vcf is an error); POS 0 is an unknown position (ps -9,
//             as NA in a BIMBAM annotation and -9 in a .bim file).

#ifndef __VCF_H__
#define __VCF_H__

#include <string>
#include <vector>

class PARAM;

// true if this GEMMA was built with htslib; version string ("" if not)
bool vcf_supported();
std::string htslib_version_string();

// Converts cPar.file_vcf to the temporary BIMBAM/annotation files and points
// cPar.file_geno/file_anno at them; checks the VCF options first. Errors stop GEMMA with
// a message. Summary lines for the log are added to cPar.vcf_log.
void vcf_to_bimbam(PARAM &cPar);

#endif
