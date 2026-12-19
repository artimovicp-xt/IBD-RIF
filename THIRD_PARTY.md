# Sources, attribution and reuse

This repository separates the study authors' analysis from upstream resources. It is not a blanket grant of rights to any data, assay or software. No general reuse licence for the authors' original work has been granted in this checkout. Contact the authors for permissions beyond applicable law and platform terms. The applicable terms for independently installed software remain those of its distributors.

## Gene Expression Omnibus

All six series below are public. The [NCBI molecular database policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) encourages reuse but does not confer unconditional permission to redistribute every submission. Cite the original studies and accessions when using these data. Do not attempt to identify participants. The repository includes selected sample labels, identifier mappings, statistical estimates and study-specific audit tables. These are not a mirror of the full deposits. No new licence is asserted for underlying records.

| Study | Upstream files used locally | Processing |
|---|---|---|
| [GSE165512](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165512) | NCBI GRCh38.p13 raw counts and TPM | Colon sample selection and symbol annotation |
| [GSE106602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106602) | NCBI GRCh38.p13 raw counts and TPM | LH+7 sample selection and fixed GeneID-to-symbol crosswalk |
| [GSE158958](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158958) | GSE158958_counts_exp2.txt.gz | Selected fertile pairs and ART samples |
| [GSE111974](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111974) | GSE111974_series_matrix.txt.gz | Probe IDs and symbols from [GPL17077](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17077) |
| [GSE103465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103465) | GSE103465_series_matrix.txt.gz | Probe IDs and symbols from [GPL16043](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL16043) |
| [GSE305811](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305811) | GSE305811_RAW.tar | Read only the 28 selected count members |

The four NCBI filenames follow the pattern `GSE<number>_raw_counts_GRCh38.p13_NCBI.tsv.gz` or `GSE<number>_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz`. The two additional upstream files are listed below. See [fetch.py](fetch.py) for exact URLs, selection and verification.

## xCell

Dvir Aran, Zicheng Hu and Atul J. Butte. [xCell: digitally portraying the tissue cellular heterogeneity landscape](https://doi.org/10.1186/s13059-017-1349-1). Genome Biology (2017).

The [pinned package DESCRIPTION](https://github.com/dviraran/xCell/blob/20e2919eefd37e15af35f29f4944e30697098a28/DESCRIPTION) identifies xCell 1.1.0 as GPL-3. [GNU GPL version 3](https://www.gnu.org/licenses/gpl-3.0.html). The upstream files `R/xCell.R` and `data/xCell.data.rda` are downloaded unchanged from that commit directly to the user's checkout, checked before use and excluded from Git. The local wrapper sources the original R implementation. No separate permissive grant for calibration data is assumed. Do not package the restored directory as an archive for redistribution without reviewing applicable obligations.

## Gene lists and pathway resources

* [Díaz-Gimeno et al. (2011), Table 1](https://doi.org/10.1016/j.fertnstert.2010.04.063) is the source of the 238-symbol prior. The analytical input retains symbol order to reproduce seeded sampling. The comparison records positions, historical symbols and source symbols. No article PDF, table artwork, narrative, footnotes or published effect sizes are supplied. No right to any commercial assay is implied.
* Gene Ontology Consortium, [GO citation policy](https://geneontology.org/docs/go-citation-policy/), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). GO identifiers and labels are used in derived enrichment tables. The authors selected backgrounds and terms and calculated statistics. GO.db 3.20.0 was used. The Consortium does not endorse this analysis.
* [Reactome](https://reactome.org/license), data under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). Derived pathway tables use reactome.db 1.89.0. No Reactome illustrations, branding or viewer software are distributed.
* See [R-packages.tsv](R-packages.tsv), [renv.lock](renv.lock) and [requirements.txt](requirements.txt) for the computational environment. Package installations, caches, original expression matrices and generated working files are excluded from the release.
