# IBD-associated transcription and endometrial receptivity

Reproduce the numerical analyses for revision 2 from six frozen GEO datasets. The study compares independent colonic and endometrial cohorts. The external cohorts test expression associations, not classifier performance. The uterine-fluid comparison is ART versus fertile controls, not a RIF case–control study.

## License and citation

Original software author: **Peter Artimovič**. The project scripts are licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`). Keep the original author attribution when redistributing the code, including modified versions. Mark your changes and their dates. See [NOTICE](NOTICE) for the attribution term and [THIRD_PARTY.md](THIRD_PARTY.md) for exclusions.

Please cite the software using [CITATION.cff](CITATION.cff). The associated manuscript is listed separately with its four authors. Academic citation is requested, not a condition of running the software or publishing results.

## Run

Clone the repository with Git. No submission ZIP files, Git LFS or credentials are required. The first run downloads public GEO files and pinned xCell resources. See [sources and terms](THIRD_PARTY.md) before use. Use 64-bit Python 3.12 (tested with 3.12.14) and R 4.4.2 with Bioconductor 3.20. Run the following in the checkout root. Activate the virtual environment before installing Python packages.

```sh
python -m venv .venv
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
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
