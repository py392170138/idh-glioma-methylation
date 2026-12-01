# IDH-associated DNA methylation in historical grade 3–4 diffuse gliomas

This repository contains the R and Python source for a retrospective analysis of IDH-associated methylation, hypoxia-responsive and immune expression programs, and a 15-CpG tissue panel. TCGA-LGG and TCGA-GBM form the discovery cohort. GSE123678, GSE58218 and CGGA methylation-159 provide three external tissue cohorts.

Tag `r2-20261120` identifies the scripts, tests, configuration, input checksums and package lockfile from the 20 November 2026 R2 manuscript companion archive. Its filename is `JoVE_IDH_analysis_R2_20261120.zip` and its SHA-256 digest is `ab606f675a6bee6759b2c8e4172e7bfc37ba597ec70d811b5c420d5a3632067e`. The companion also contains manuscript figures, result tables, the historical test and run logs, and an inventory.

## Prepare the environment

Run the commands below from the repository root. The manuscript analysis used R 4.6.1, Bioconductor 3.23, Cairo graphics, Python 3.9.6 with requests 2.32.5, and the command-line `gzip` utility on macOS with Apple silicon. Input acquisition and the first retrieval of ExperimentHub records EH3129 and EH3130 require internet access. The original run used an installed R library matching the lockfile.

The following shell commands restore dependencies into a directory shared by the workflow and its child R processes. Use the same shell for the remaining steps.

```sh
mkdir -p .r-library
export R_LIBS_USER="$PWD/.r-library"
Rscript -e 'if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org"); renv::restore(project = ".", library = Sys.getenv("R_LIBS_USER"), prompt = FALSE)'
```

Use a Python 3 environment with `requests` installed. The downloader verifies the expected byte counts and SHA-256 digests of 14 inputs listed in [the source manifest](config/data_sources.tsv). This includes data from UCSC Xena, cBioPortal, GEO and CGGA, plus MSigDB and MCP-counter reference files.

```sh
python3 scripts/download_public_data.py --source all --max-priority 2
```

## Supply the frozen KEGG reference

The archived R2 workflow requires the exact human KEGG pathway-to-gene snapshot used on 11 November 2026. The manuscript companion contains it at `analysis_release/data/ref/kegg_frozen_2026-11-11.rds`. Obtain the snapshot through authorized access to the companion and place it at `data/ref/kegg_frozen_2026-11-11.rds` in your analysis directory, subject to the terms applicable to your use. Git contains its [recorded checksum](data/metadata/SHA256SUMS.txt). The expected SHA-256 digest is `0bf8997a04270398e51a8f9e8d44a2fb03051eae360a21df0c1cb6fd30a3e3a6`.

```sh
Rscript -e 'p <- "data/ref/kegg_frozen_2026-11-11.rds"; stopifnot(file.exists(p), unname(tools::sha256sum(p)) == "0bf8997a04270398e51a8f9e8d44a2fb03051eae360a21df0c1cb6fd30a3e3a6")'
```

The downloader does not provide this snapshot. The optional maintenance script compares it with a subsequent online collection and cannot recreate the historical file for an exact rerun.

## Run the analysis

```sh
Rscript scripts/run_full_public_analysis.R
```

The driver runs cohort assembly, probe filtering, differential methylation, enrichment, RNA integration, feature selection, external evaluation and survival modeling. It then regenerates figures and tables and runs the [integrity tests](tests/testthat/test_integrity.R) on the outputs. See `logs/stage_times.tsv` for stage status and timing, `logs/testthat.log` for test results, and `results/qc/run_environment.txt` for the environment. Data, outputs and local libraries are excluded from Git.

## Verify the companion archive

To check the distributed files, extract a fresh copy of the manuscript companion, change into its `analysis_release` directory and run `Rscript scripts/verify_inventory.R` before downloading data or running the workflow there. This checks the full companion against `results/qc/artifact_inventory.tsv`. A source checkout and a directory containing regenerated data have different file sets from that archive.
