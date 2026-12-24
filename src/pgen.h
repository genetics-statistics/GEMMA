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

// PLINK 2 input (v10b B4; optional: make WITH_PGEN=1, vendored pgenlib in contrib/pgenlib).
// Design: pgen_bgen_design_v10b.md.
//
// -pfile PREFIX reads PREFIX.pgen with pgenlib, the variants from PREFIX.pvar (or
// PREFIX.bim) and the samples from PREFIX.psam (or PREFIX.fam), and writes a BIMBAM mean
// genotype file and annotation file in the output directory (prefix.pgen_geno.tmp.txt,
// prefix.pgen_anno.tmp.txt; removed when GEMMA exits). GEMMA then runs as with -g/-a on
// these files, so every mode that reads BIMBAM genotypes works, and results are identical
// to those of the same values in a BIMBAM file.
//
//   samples   the rows of -p (and -c, -gxe, -widv) are the .psam samples in file order;
//             the phenotype file must have one row per sample.
//   values    the ALT dosage where the .pgen stores one, else the hard call (number of
//             ALT alleles); missing -> NA (mean-imputed as in BIMBAM). allele1 = ALT,
//             allele0 = REF.
//   records   multi-allelic records are skipped and counted (split them first with
//             plink2 --max-alleles 2 or --make-pgen multiallelics=-); records with ALT
//             '.' are skipped and counted.
//   ids/pos   SNP id = ID, or CHROM:POS:REF:ALT when ID is '.'; CHROM and POS from the
//             .pvar (-a with -pfile is an error).
//   files     a compressed .pvar.zst is not read: decompress it first
//             (plink2 --pfile PREFIX vzs --make-just-pvar).

#ifndef __PGEN_H__
#define __PGEN_H__

#include <string>

class PARAM;

// true if this GEMMA was built with pgenlib; version string ("" if not)
bool pgen_supported();
std::string pgenlib_version_string();

// Converts cPar.file_pfile to the temporary BIMBAM/annotation files and points
// cPar.file_geno/file_anno at them. Errors stop GEMMA with a message. Summary lines for
// the log are added to cPar.vcf_log.
void pgen_to_bimbam(PARAM &cPar);

#endif
