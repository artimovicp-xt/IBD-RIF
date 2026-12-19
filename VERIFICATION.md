# Provenance and numerical verification

## Recorded replay

The [verification table](verification.tsv) records 46 checks: 40 exact and six passing within tolerance. The eight differential-expression tables, three external expression cohorts, three uterine-fluid contrasts, two xCell PC tables and 103,919 pathway rows had zero maximum differences in the reported statistics. Of 24 displayed terms, seven of 12 colonic and all 12 RIF terms retained significance. Bootstrap intervals and model predictions passed the independent regression checks.

The Windows test used a new Python virtual environment and an isolated R library provisioned with version-matched packages. Independent modules ran concurrently in a local clone, with a corrected invocation for one contrast in the temporary parallel harness. The repository entry point passed both preflight and final verification. The default serial order is provided for lower memory use. No generated results were used to seed the clone.

An additional restore into an empty project library used renv, network downloads and the local package cache. Windows cli 3.6.3 came from a dated Posit snapshot. The restored library required Rcpp 1.1.1 because RcppArmadillo 15.2.6-1 declares that minimum, whereas the numerical replay library contained Rcpp 1.1.0. The distributed pins reflect the consistent restored environment. All 177 version checks, loading the main namespaces and rechecking the existing outputs with --verify succeeded there. The complete model fits were not repeated with the changed Rcpp build. No cache-free or cross-platform execution is claimed.

## Public checkout

The full numerical replay described above predates the public packaging step. A separate clean checkout restored all 37 external inputs from a cache of independently downloaded upstream files. The 35-column LH+7 counts matched the historical CSV byte for byte. The two GEO series matrices matched the expression values in the former R objects. Both limma fits were repeated from the new inputs. Candidate, sample and subtype checks were rerun with the reduced metadata. The remaining fitted outputs were reused for regression checks, not refitted for this packaging test. The complete checkout passed preflight on 114 files.

## Inputs

[inputs.tsv](inputs.tsv) is the authoritative inventory of frozen files under `data`, with byte counts, SHA-256 digests and series links where known. "Unknown" does not imply a verified original download date. The role field records the original distribution group, not whether an item is an observation or a checkpoint.

* GSE165512: colon only to keep the tissue site comparable across CD, UC and controls. The 108 retained samples comprise 31 controls, 40 UC and 37 CD. Each contrast uses only its two groups.
* GSE106602: supplied LH+7 counts for 16 fertile and 19 RIF samples. This is the only cohort used for internal discrimination. The fixed panel is available at the outset and independently checked against the newly fitted colon contrasts.
* GSE158958: selected exp2 count matrix, 11 fertile pairs and 42 ART samples. The R code fits the paired transition and both ART contrasts.
* GSE111974 and GSE103465: processed expression sets with platform annotations, 48 and 6 samples. GSE305811: 28 selected count files (25 RIF, 3 controls). P+5 and other sampling schedules are kept distinct from LH+7.

This replay begins at deposited expression matrices and frozen sample/feature mappings. It does not retrieve or realign reads, repeat original depositor preprocessing or recreate proprietary assays. The external role in the manifest identifies locally restored inputs. Source contact fields and protocol strings are not required. See [sources and terms](THIRD_PARTY.md).

## Reading the checks

1. Run `python -I check_tree.py` in a Git clone (Python 3.12, standard library only). This checks the tracked inventory, content hashes, Python syntax, path patterns and lock agreement. It is not a scientific replay.
2. Run `run.py --check` as described in the README to check the actual environment. `run.py` without a mode refits all models. Use the same library for verification.
3. Inspect `data/out/R2_reproducibility_verification.tsv` and `R1_bridge.tsv`. Differential-expression comparisons use gene keys, missingness, log fold changes and adjusted P values. Principal components permit a global sign flip per axis. Pathway checks include term keys, ratios, contributing genes and raw and adjusted P values. Absolute deviations must be below 1e-8 for these tables. Candidate-level workbook comparisons use relative 1e-9 and absolute 1e-12 tolerances. ML probability and interval discrepancies must be below 1e-12.
4. `data/expected` contains R2 regression targets. `data/reference/prior_sensitivity` contains the corrected-prior benchmark targets under its historical folder name. The parent reference folder contains historical results. R1 workbooks provide audit values, table layouts and labels, not new independent evidence. Outputs named historical_* and the S3, performance and paired extracts are archival copies. R1_size21 and R1_size23 are recalculations. Figure 4 term selection is frozen from the original tables, not selected after adjustment.

## Manuscript checkpoints

* Díaz-Gimeno et al. (2011), Table 1: use 238 symbols exactly as transcribed. The crosswalk records nine discrepancies. 209 are represented (historical: 206). No remapping of the prior before matching. Entrez conversion is a separate enrichment step.
* The filtered signature has 3,320 genes and 21 candidates; removing the subtype exclusion gives 3,483 and 23. Non-significance of CD versus UC is not equivalence.
* In RIF, 13 candidates meet FDR < 0.05 and absolute log2 fold change > 1. Randomisation P is 0.022598 for size alone and 0.080892 after matching control expression mean and variability. Ten of the 13 retain both thresholds after xCell adjustment.
* Internal logistic ROC-AUC 0.927632, random forest 0.881579, RBF SVM 0.842105. The logistic comparison against random panels gives P = 0.150849. These checks do not establish clinical utility or external ML validation.
* For external expression, a replication flag requires strict discovery evidence, strict whole-universe external evidence and concordant direction. Directional agreement alone is not replication. Candidate-only pathway tests are distinct from genome-wide enrichment.
