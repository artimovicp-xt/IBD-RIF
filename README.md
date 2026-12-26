# IBD–RIF: Cross-tissue transcriptomic analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25668284.svg)](https://doi.org/10.5281/zenodo.25668284)

This R and Python workflow tests whether genes dysregulated in both Crohn’s disease and ulcerative colitis are overrepresented among endometrial receptivity genes altered in recurrent implantation failure (RIF).

[Run the workflow](#run) · [Analysis map](#analysis-map) · [Supplementary datasets](#supplementary-datasets) · [Verification](VERIFICATION.md) · [Citation](CITATION.cff)

## Associated manuscript

*Cross-tissue convergence of inflammatory bowel disease signatures and endometrial receptivity genes in recurrent implantation failure.*

The [code cited in the manuscript](https://github.com/artimovicp-xt/IBD-RIF/tree/804ee6983a03d65c3ca88354787f73fbbe36bdff) is preserved at `804ee69`. See the [release history](CHANGELOG.md) for subsequent changes.

## Study cohorts

| Study | Material and retained samples | Question |
|---|---|---|
| [GSE165512](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165512) | Colon: 40 ulcerative colitis, 37 Crohn’s disease, 31 controls | Which changes are shared across disease subtypes? |
| [GSE106602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106602) | LH+7 endometrium: 19 RIF, 16 fertile | How often are the selected genes altered relative to random receptivity panels? |
| [GSE158958](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158958) | Uterine-fluid vesicles: 11 fertile pairs and 42 ART samples | Which transcripts vary with cycle timing and ART status? |
| [GSE111974](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111974) · [GSE103465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103465) · [GSE305811](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305811) | Independent endometrial cohorts: 48, 6 and 28 samples | Which associations replicate across settings? |

The 21 candidates are selected before testing for RIF-associated expression changes. Colon and endometrium come from separate cohorts. External cohorts assess expression replication. The uterine-fluid comparison uses assisted reproductive treatment (ART) status, which does not establish a diagnosis of RIF.

## Run

Use a fresh clone or extracted source archive. The tested environment used 64-bit Python 3.12.14 and R 4.4.2 with Bioconductor 3.20. Run these commands from the project root. Uncomment the activation command for your shell.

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

The repository includes 77 data files. `fetch.py` restores 37 more from 10 public downloads, including GEO data and pinned xCell resources. It checks SHA-256 digests and stops on mismatches. To reuse downloaded files, run `python -I fetch.py --cache DIRECTORY` with the original filenames in a directory outside the repository.

If Rscript is outside your PATH, use `--rscript` with its full path when invoking `run.py`. R package installation may require a compiler and development libraries. The preflight checks 177 R package versions, Python dependencies and input checksums.

Results are written to `data/out/`. Move this directory outside the project before rerunning, or verify existing results with `python -I run.py --r-library .r-lib --verify`. Keep Python assertions enabled for all checks.

## Analysis map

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

## Supplementary datasets

| Datasets | Main scripts in [src](src) |
|---|---|
| S1–S3, S10 · Selection, enrichment and subtype sensitivity | de.R, panel.py, bench.py, fisher.R, final_prior.py |
| S4 · Internal classification | ml.py, models.py, validate_models.py |
| S5, S8, S9 · Pathways and composition sensitivity | candidate.R, xcell.R, de.R, pathways.R |
| S6, S7 · Sample selection and external replication | external.R, verify.py, contrasts.py, audit.py |

The seven workbooks in `data/baseline_workbooks/` serve as historical checks. The final ten supplementary datasets accompany the manuscript.

## Reproducibility

See the [input inventory](inputs.tsv) for file sources and checksums, and [numerical verification](VERIFICATION.md) for the recorded results, test environment and limitations. The workflow is intended for research use.

## Citation

Artimovič, P. (2026). *IBD-associated transcription and endometrial receptivity: analysis workflow* (Version 1.0.0) [Software]. Zenodo. [10.5281/zenodo.25668284](https://doi.org/10.5281/zenodo.25668284)

See [CITATION.cff](CITATION.cff) for machine-readable metadata. When discussing the findings, please also cite the associated manuscript.

## License

The project scripts are licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`). Keep the original author attribution when redistributing the code, including modified versions. Mark your changes and their dates. See [NOTICE](NOTICE) for the attribution term and [THIRD_PARTY.md](THIRD_PARTY.md) for exclusions.
