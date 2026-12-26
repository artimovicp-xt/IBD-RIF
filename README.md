# IBD–RIF | Cross-tissue transcriptomics

**Can colonic gene expression in inflammatory bowel disease help prioritise receptivity genes altered in recurrent implantation failure?** This R and Python workflow evaluates that question across six independent GEO studies.

[Run the workflow](#run) · [Analysis map](#what-is-recomputed) · [Numerical verification](VERIFICATION.md) · [Cite the software](CITATION.cff) · [Release history](CHANGELOG.md)

The workflow accompanies *Cross-tissue convergence of inflammatory bowel disease signatures and endometrial receptivity genes in recurrent implantation failure*. The [manuscript snapshot](https://github.com/artimovicp-xt/IBD-RIF/tree/804ee6983a03d65c3ca88354787f73fbbe36bdff) remains accessible.

| Study | Material and retained samples | Question |
|---|---|---|
| [GSE165512](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165512) | Colon: 40 ulcerative colitis, 37 Crohn’s disease, 31 controls | Which changes are shared across disease subtypes? |
| [GSE106602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106602) | LH+7 endometrium: 19 RIF, 16 fertile | How often are the selected genes altered relative to random receptivity panels? |
| [GSE158958](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158958) | Uterine-fluid vesicles: 11 fertile pairs and 42 ART samples | Which transcripts vary with cycle timing and ART status? |
| [GSE111974](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111974) · [GSE103465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103465) · [GSE305811](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305811) | Independent endometrial cohorts: 48, 6 and 28 samples | Which associations replicate across settings? |

The 21 candidates are defined before RIF testing. The intestinal and reproductive samples are not paired across patients. The external cohorts test expression associations, not classifier performance. ART status is not a RIF diagnosis.

### Find the analysis behind a supplementary dataset

| Datasets | Main scripts in [src](src) |
|---|---|
| S1–S3, S10 · Selection, enrichment and subtype sensitivity | de.R, panel.py, bench.py, fisher.R, final_prior.py |
| S4 · Internal classification | ml.py, models.py, validate_models.py |
| S5, S8, S9 · Pathways and composition sensitivity | candidate.R, xcell.R, de.R, pathways.R |
| S6, S7 · Sample selection and external replication | external.R, verify.py, contrasts.py, audit.py |

The [input inventory](inputs.tsv) distinguishes archived inputs from external downloads. Under `data/`, `cohort_inputs/` holds sample annotations and comparison files, `validation/` contains cohort and sensitivity references, and `pathway_reference/` defines the pathway comparisons. The seven `baseline_workbooks/` are historical checks, **not** the final ten supplementary datasets.

## License and citation

Original software author: **Peter Artimovič**. The project scripts are licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`). Keep the original author attribution when redistributing the code, including modified versions. Mark your changes and their dates. See [NOTICE](NOTICE) for the attribution term and [THIRD_PARTY.md](THIRD_PARTY.md) for exclusions.

Please cite the software using [CITATION.cff](CITATION.cff). The associated manuscript is listed separately with its four authors. Academic citation is requested, not a condition of running the software or publishing results.

## Run

Clone the repository or extract the source archive into a new directory. No Git LFS or credentials are required. The first run downloads public GEO files and pinned xCell resources. See [sources and terms](THIRD_PARTY.md) before use. Use 64-bit Python 3.12 (tested with 3.12.14) and R 4.4.2 with Bioconductor 3.20. Run the following in the project root. Activate the virtual environment before installing Python packages.

```sh
python -m venv .venv
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
# Optional integrity check for Git clones only (skip for extracted archives)
python -I check_tree.py
python -I fetch.py
python -m pip install -r requirements.txt
Rscript --vanilla restore.R
python -I run.py --r-library .r-lib --check
python -I run.py --r-library .r-lib
```

The checkout contains 77 data files. `fetch.py` restores 37 more from 10 original downloads, checks each SHA-256 digest and never overwrites a mismatched file. Rerun after an interrupted download. For offline restoration use `python -I fetch.py --cache DIRECTORY` with the original downloads under their original filenames. Keep that directory outside the checkout. Do not upload the working directory via drag and drop: publish only the Git commit.

If Rscript is not on PATH, pass its executable path via `--rscript`. The installation step needs network access and may require Rtools or a compiler and development libraries when archived binaries are unavailable. The lock describes package versions, not a binary system image. Alternatively point `--r-library` at an already provisioned library. The preflight checks 177 R packages including base dependencies, the Python pins, and the complete SHA-256 inventory.

A full run starts only if `data/out` does not exist. Move previous results outside `data` before rerunning. The default workflow is sequential to limit peak memory. Use `python -I run.py --r-library .r-lib --verify` to recheck existing outputs without refitting. A nonzero exit is a failure, even if partial tables exist. Do not use Python optimisation flags: scientific checks use assertions.

## What is recomputed?

| Module in src | Source and calculation | Key files under data/out |
|---|---|---|
| xcell.R, de.R | GSE165512 colon and GSE106602 LH+7 endometrium. TPM for xCell with the 21 genes withheld, raw counts for DESeq2 with and without two score PCs | xCell/, DE/, design and diagnostic tables |
| panel.py, bench.py, fisher.R, final_prior.py | Original Table 1 symbols, 10,000 random sets per design, exact tests and removal of the CD–UC exclusion | ERA_source.tsv, benchmark.tsv, exact.tsv, subtype.tsv, R2_size23.tsv |
| external.R | GSE111974 and GSE103465 arrays by limma, GSE305811 P+5 counts by DESeq2, GSE158958 paired maturation and two ART contrasts | GSE111974.tsv, GSE103465.tsv, P5.tsv, Fertile_* and ART_* |
| verify.py, audit.py, contrasts.py | Candidate effects, directional agreement and strict replication using whole-universe FDR, sample eligibility | external.tsv, evidence.tsv, retention.tsv, R2_GEO_sample_manifest.tsv, contrasts.tsv |
| ml.py, models.py, validate_models.py | Nested repeated cross-validation, 1,000 random logistic panels, SVM and random forest, 5,000 stratified bootstrap draws | folds.tsv, ml_summary.tsv, model_predictions.tsv, oof.tsv, model_QC.tsv |
| candidate.R, pathways.R | Candidate ORA against represented ERA genes, genome-wide GO BP and Reactome analyses with model-specific and common universes | candidate_ORA.tsv, pathways/all_ORA_results.tsv, pathways/DEG_counts.tsv |
| figure.R | Benchmark distributions | R2_benchmarks.pdf |
| qc.py, reconcile.py, compare.py | Checkpoints, workbook agreement, numerical comparisons | R1_bridge.tsv, R2_reproducibility_verification.tsv |

See [provenance and verification](VERIFICATION.md) for frozen inputs, reference values, and the scope of the tests. This is a numerical research workflow, not a clinical predictor or a manuscript typesetting tool.
