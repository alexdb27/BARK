<p align="center">
  <img src="assets/BARK_logo.webp" alt="BARK project logo" width="240">
</p>

# BARK: Background-Aware Compositional Bias Detection in Protein Sequences

**Project stabilization and testing date:** 21 December 2026.

The BARK logo was created from a photograph of Snoopy, our wire-haired dachshund. Follow Snoopy on [Instagram](https://www.instagram.com/snoopy_le_teckel).

BARK is a command-line tool for analysing low-complexity regions and amino acid compositional bias in protein sequences. It provides a SEG mode and a background-aware BARK mode based on Kullback-Leibler (KL) divergence. The accompanying analysis workflow compares SEG-related outputs and analyses sequence windows across a non-redundant Swiss-Prot dataset.

> **Status:** The author tested the pipeline on a cloned repository. A rerun produced the same cleaned protein sequences as the historical dataset, although their order differed. Window-score tables agreed per sequence; the external SEG comparison reproduced the historical summary. Both R scripts were reported to reproduce the expected figures and results. Details and limits are given below.

## Repository contents

Run commands from the `BARK/` repository root unless otherwise indicated. The historical notes and example guide are included at the repository root.

| File or directory | Purpose |
| --- | --- |
| `BARK_1.4.py` | Main Python program for SEG and BARK analyses. |
| `BARK_initial.py` | Earlier version retained for reference and reproducibility. |
| `additional_scripts/run_seg_per_sequence.py` | Runs an external SEG executable for individual sequences. |
| `additional_scripts/compare_SEG_outputs.py` | Compares output files produced by two SEG workflows. |
| `additional_scripts/script_clean_fasta.py` | Cleans a FASTA dataset and writes accepted and rejected sequences. |
| `additional_scripts/script_aa.py` | Calculates amino acid frequencies and sequence lengths. |
| `Script_BARK_part_1.R`, `Script_BARK_part_2.R` | R analysis scripts for reproducing the project results and figures. |
| [BARK_README.txt](BARK_README.txt) | Historical record of the 2026 data preparation and analysis workflow, with paths adapted to the repository. |
| [BARK_examples_interest_guide.docx](BARK_examples_interest_guide.docx) | Example commands and output descriptions for `BARK_1.4.py`. |
| `DATA/` | Input and clustering data, frequency tables, SEG comparison files and window scores. The two large FASTA files are split into three parts each under `DATA/cut_data/`; see reconstruction below. |
| `RESULTS/` | Statistical summaries, confusion tables and amino-acid analysis tables. |
| `FIGURES/` | Figures generated during the R analyses. |

The large per-window table is distributed separately on Zenodo, as described below.

## Requirements

- Python 3. The supplied Python scripts import standard-library modules only. `BARK_1.4.py` uses `dataclasses` and postponed annotations; Python 3.7 or later is required, but the full supported version range has not been tested.
- MMseqs2 for clustering the sequence dataset.
- An external SEG executable for the reference SEG analysis. SEG source is available from the [NCBI SEG distribution](https://ftp.ncbi.nlm.nih.gov/pub/seg/seg/); obtain or compile an executable appropriate for your platform and specify its local path. BARK does not include that executable.
- R and the packages `data.table`, `ggplot2`, `ggh4x`, `patchwork`, `hexbin` and `scales` for downstream analyses and figures; `grid` is part of base R. The versions used for the reproduction test are listed below.
- `curl` for downloading the input dataset.

Record the versions used for any subsequent analysis. If a `requirements.txt` or R environment file is added, verify that it reflects the actual dependencies. Python's `argparse` module is part of the standard library.

## Quick start

From the repository root, inspect the available command-line options:

```bash
python BARK_1.4.py --help
```

The historical workflow calls BARK with the FASTA path as a positional argument. For example:

```bash
mkdir -p test_BARK_v4
python BARK_1.4.py DATA/03-swissprot30_rep_seq_clean.fasta \
  --mode seg \
  --output-format window-table \
  --output test_BARK_v4/windows_v4.tsv
```

This command requires the prepared FASTA file. The output table is described in the workflow notes as containing global and window-level entropy, complexity and BARK KL scores. Check the actual header and script behaviour for the version being distributed. A small input FASTA and expected output should be added for a standalone demonstration.

### Detection modes and thresholds

Arguments follow `fasta [W] [K1] [K2]`; they are positional, not `--W`, `--K1` or `--K2` options. The tested script uses `W=12` by default. In SEG mode, the default trigger and extension cutoffs are `2.2` and `2.5`; a window triggers at entropy <= K1 and extension continues while entropy <= K2. In BARK mode, the defaults are `1.0` and `0.7`; a window triggers at KL >= K1 and extension continues while KL >= K2. The code silently adjusts K2 to K1 if SEG K2 < K1 or BARK K2 > K1. Report the effective settings and calibrate BARK thresholds for the dataset.

The two comparison formats use separate options `--seg-k1`, `--seg-k2`, `--bark-k1` and `--bark-k2`. Their defaults are SEG 2.2/2.5 and BARK 1.7/1.7. In particular, BARK comparison defaults (1.7/1.7) differ from single-mode defaults (1.0/0.7). The `seg-bark-residue-scores` format prints positional scores and threshold metadata; the scores themselves are not thresholded assignments.

```bash
python BARK_1.4.py input.fasta 12 \
  --output-format seg-bark-simple \
  --seg-k1 2.2 --seg-k2 2.5 --bark-k1 1.7 --bark-k2 1.7 \
  --output comparison.txt
```

For example, to explicitly choose BARK thresholds of 1.7 and 1.4 (an example, not the script defaults):

```bash
python BARK_1.4.py input.fasta 12 1.7 1.4 --mode bark \
  --output-format report --output bark_report.txt \
  --segments-out bark_segments.tsv --background-out bark_background.tsv
```

Supported primary formats are `report`, `masked`, `window-table`, `seg-classic`, `seg-bark-simple` and `seg-bark-residue-scores`. Window tables contain both entropy and KL values in either mode, whereas `window_active_score` depends on the selected mode. `seg-classic` emulates the historical text layout. The full-file comparison of the external SEG executable with `BARK_initial.py` is described below; it does not establish equivalence for all options or for `BARK_1.4.py` segmentation.

The built-in background consists of fixed Swiss-Prot-like frequencies; their precise source and release are not documented in the code. `--background-out` records the normalized values used. A custom TSV may be supplied using `--background-tsv`, with an amino-acid column such as `aa` and a frequency column such as `normalized_frequency`; all 20 standard amino acids must be present. Supply strictly positive, finite frequencies: the code does not fully validate positivity and zero values may cause a division error.

By default, non-standard characters are excluded from composition counts; use `--strict-aa` to reject sequences containing them. For the historical dataset, `script_clean_fasta.py` rejects sequences containing anything other than the 20 standard amino acids and rejects headers that do not match its UniProt-like format. Output window and segment coordinates are 1-based and inclusive. Inspect the script before using sequences with ambiguous residues or unusual headers.

## Reconstructing the FASTA files

The reviewed Swiss-Prot FASTA and the clustered all-sequences FASTA are distributed as three byte-level parts each under `DATA/cut_data/`. These are fragments of the original files, not necessarily independently valid FASTA files. Concatenate each set in numeric order before using the complete file.

From the repository root, enter the data directory:

```bash
cd DATA
```

First check that all six input parts exist and that the two output files do not already exist. The following commands create files in `DATA/`; shell redirection would overwrite existing files with these names. Stop if either output already exists, or run the commands in a separate working copy.

```bash
cat cut_data/01-swissprot_reviewed_2026_04_04.fasta_part1 \
    cut_data/01-swissprot_reviewed_2026_04_04.fasta_part2 \
    cut_data/01-swissprot_reviewed_2026_04_04.fasta_part3 \
    > 01-swissprot_reviewed_2026_04_04.fasta
```

```bash
cat cut_data/02-swissprot30_all_seqs.fasta_part1 \
    cut_data/02-swissprot30_all_seqs.fasta_part2 \
    cut_data/02-swissprot30_all_seqs.fasta_part3 \
    > 02-swissprot30_all_seqs.fasta
```

If available, compare the SHA-256 checksums of the reassembled FASTA files with those of the original files:

```bash
shasum -a 256 01-swissprot_reviewed_2026_04_04.fasta \
              02-swissprot30_all_seqs.fasta
```

Checksums of the original files must be provided separately to confirm byte-for-byte identity. Return to the repository root with `cd ..` before running the workflows below.

## Figure file formats

To reduce repository size, the original high-volume PDF outputs `FIGURES/Plot_01.pdf` (259 MB), `FIGURES/Plot_02.pdf` (272 MB) and `FIGURES/Plot_06.pdf` (256 MB) have been replaced in the distributed figures by PNG versions. The original size figures are approximate, as shown in the project listing. PNG is a raster format and does not preserve the vector representation of the original PDFs. The R scripts may still generate PDF files under the original names when rerun; these are new outputs and may be large.

## Analysis workflow used in 2026

The commands below are adapted from the original historical notes in [BARK_README.txt](BARK_README.txt): auxiliary script paths reflect the present `additional_scripts/` directory. The original notes call `BARK.py`, now renamed `BARK_initial.py`; the commands below use the current names. The notes describe a workflow rather than a verified automated pipeline. **Commands in this section write to the original DATA paths and can overwrite existing files; run only in a separate working copy.** Commands for the R scripts below can likewise overwrite RESULTS and FIGURES. Adjust paths and executables to your environment.

### 1. Download reviewed UniProtKB/Swiss-Prot sequences

The workflow records a download on 4 April 2026:

```bash
mkdir -p DATA
curl -L 'https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=false&query=(reviewed:true)' \
  -o DATA/01-swissprot_reviewed_2026_04_04.fasta
```

This URL returns the database content available **at the time of download**, not necessarily the 4 April 2026 snapshot. Exact reproduction requires the original FASTA or the corresponding archived UniProt release, together with its version and checksum. The workflow describes the input as reviewed canonical proteins; confirm the actual downloaded file and isoform policy.

### 2. Cluster sequences

```bash
mmseqs easy-cluster DATA/01-swissprot_reviewed_2026_04_04.fasta \
  DATA/02-swissprot30 tmp --min-seq-id 0.30 -c 0.80 --cov-mode 1 \
  > DATA/02-follow.txt
```

The recorded representative sequences are in `DATA/02-swissprot30_rep_seq.fasta`. Clustering behaviour also depends on the MMseqs2 version and settings; retain the clustering outputs and version. Do not interpret the threshold alone as a guarantee that every pair of representatives is below 30% identity under every alignment definition.

### 3. Clean the representative sequences

```bash
python additional_scripts/script_clean_fasta.py \
  -i DATA/02-swissprot30_rep_seq.fasta \
  -o DATA/03-swissprot30_rep_seq_clean.fasta \
  -r DATA/03-swissprot30_rep_seq_rejected.fasta \
  > DATA/03-summary.txt
```

Consult the script for its exact filtering rules. The recorded workflow also mentions a separate optional `script_clean_fasta_2.py`, which was not present in the supplied top-level listing and is not required by the command above.

### 4. Calculate amino acid frequencies

```bash
python additional_scripts/script_aa.py -i DATA/03-swissprot30_rep_seq_clean.fasta \
  --aa-out DATA/04-swissprot30_rep_seq_clean_aa_freq.tsv \
  --len-out DATA/04-swissprot30_rep_seq_clean_lengths.tsv \
  > DATA/04-follow.txt
```

## additional analysis: SP30nr amino-acid frequencies and AAindex1 analysis

The [`freqaa/`](freqaa/README.md) directory provides a supplementary analysis of the amino-acid background used in the BARK study. It first compares the amino-acid frequencies of the full reviewed Swiss-Prot dataset with those of **SP30nr**, the representative set obtained at a 30% sequence-identity threshold. It then compares the SP30nr frequencies with published amino-acid scales in AAindex1.

The analysis reports Pearson and Spearman correlations across the 20 standard amino-acid types and groups the scales according to AAontology and the historical Tomii and Kanehisa classification. It generates tables and figures; the [directory README](freqaa/README.md) provides the requirements, input data, execution instructions and interpretation limits.


### 5. Run the external SEG program

```bash
python additional_scripts/run_seg_per_sequence.py \
  -i DATA/03-swissprot30_rep_seq_clean.fasta \
  -o DATA/05_seg_outputs \
  --seg-bin /path/to/seg
```

Download SEG source from the [NCBI SEG distribution](https://ftp.ncbi.nlm.nih.gov/pub/seg/seg/) and obtain or compile an executable compatible with your operating system. Replace `/path/to/seg` with its local path. Record the source, version and parameters. The reproduction test used a macOS executable outside the repository; that local path is not portable. The external SEG executable is required for the reference comparison, not for running BARK alone.

### 6. Run BARK's SEG mode

```bash
python BARK_initial.py DATA/03-swissprot30_rep_seq_clean.fasta \
  --mode seg --output-format seg-classic \
  --per-sequence-dir DATA/06_SEG_classical_outputs
```

This is the project's SEG mode. Agreement with the external SEG implementation, including segment boundaries, should be established from the comparison output rather than assumed.

### 7. Compare SEG outputs

```bash
python additional_scripts/compare_SEG_outputs.py \
  --ref-dir DATA/05_seg_outputs \
  --new-dir DATA/06_SEG_classical_outputs \
  --ref-suffix .seg.out --new-suffix .seg.out \
  --summary-out DATA/07_compare_full_summary.tsv \
  --details-out DATA/07_compare_full_details.txt \
  --diff-out DATA/07_compare_full_diff.txt \
  > DATA/07-summary.txt
```

In the reproduction test, the external SEG and `BARK_initial.py` outputs were compared as complete files for 67,788 sequences: 67,176 were identical, 612 differed, and none were missing. The new comparison summary table was byte-identical to the historical summary table. Inspection of selected differences showed actual changes in segment boundaries; the 612 cases have not all been characterized. Full-file differences may also include formatting differences. This test concerns `BARK_initial.py`, not full segmentation equivalence for `BARK_1.4.py`. The per-sequence output directories are supplied as `05_seg_outputs.zip` and `06_SEG_classical_outputs.zip`; extract them in a working copy before comparing without recomputation.

### 8. Calculate window scores

```bash
python BARK_initial.py DATA/03-swissprot30_rep_seq_clean.fasta \
  --mode seg --output-format window-table \
  --output DATA/08_all_windows_scores.tsv
```

The table contains `global_entropy`, `global_complexity`, `global_bark_kl`, `window_entropy`, `window_complexity`, `window_bark_kl`, `score_mode` and `window_active_score`. The code computes both entropy and KL in SEG mode, as confirmed on a synthetic FASTA; the active score in this command is entropy.

### 9. R analyses and figures

The historical notes refer to `Script_BARK.R`; the supplied files are `Script_BARK_part_1.R` and `Script_BARK_part_2.R`. Both read `DATA/08_all_windows_scores.tsv` and write results under `RESULTS/` and figures under `FIGURES/`. The first covers correlations, distributions, threshold calibration and a window-level confusion table; the second includes amino-acid composition, observed/expected profiles, correlations and clustering. It contains multiple successive analysis variants.

Create the output directories before running either script. The first script computes `thr_kl` from the proportion of windows with entropy <= 2.5. The second initially sets `thr_kl <- 1.684211` and later recalculates it in some blocks. These values apply to window classifications in the R analysis and should not be confused with the trigger and extension cutoffs used by `BARK_1.4.py` for segment detection. A window satisfying entropy <= 2.5 alone is not necessarily a residue in a final SEG segment.

```r
# From the project root, after installing the required packages:
dir.create("RESULTS", showWarnings = FALSE, recursive = TRUE)
dir.create("FIGURES", showWarnings = FALSE, recursive = TRUE)
source("Script_BARK_part_1.R")
source("Script_BARK_part_2.R")
```

The project author reports that both scripts were executed on the full window-level dataset and reproduced the expected figures and results. The exact comparison criteria and byte-level identity were not established here. Output values can depend on the input file, script version, R and package versions, and selected thresholds. These scripts overwrite files in `RESULTS/` and `FIGURES/`; run them in a separate working copy.

### R environment used for the reproduction test

| Software | Version |
| --- | --- |
| R | 4.5.2 (2025-10-31) |
| data.table | 1.18.2.1 |
| ggplot2 | 4.0.4 |
| ggh4x | 0.3.1 |
| patchwork | 1.3.2 |
| hexbin | 1.28.5 |
| scales | 1.4.0 |

These are the versions reported for the successful reproduction test, not necessarily minimum supported versions.

## Methodological notes

For amino acid frequencies $p_i$ in a sequence window, Shannon entropy can be written as:

$$
H(P) = -\sum_i p_i \log_2 p_i.
$$

For a window distribution $P$ and background distribution $Q$, the KL divergence can be written as:

$$
D_{KL}(P\|Q) = \sum_i p_i \log_2 \frac{p_i}{q_i}.
$$

Lower entropy reflects a less diverse amino acid composition. A larger KL divergence indicates a stronger compositional departure from the chosen background; it does not by itself establish equivalence to SEG low-complexity detection. These frequency-based measures alone do not describe the order of residues within a window.

The supplied code uses logarithms in base 2. Its normalized complexity is entropy divided by log2(min(20, number of standard residues)), with a zero result when at most one standard residue is present. Document the provenance of the built-in background and the exact code version and parameters used for each reported result. The historical workflow omits explicit W, K1 and K2 values, so confirm that the supplied script matches the version used originally.

## Data, results and reproducibility

The two large FASTA files are supplied as parts in `DATA/cut_data/`; reconstruction is described above. The per-window score table `DATA/08_all_windows_scores.tsv` (approximately 2.6 GB) exceeds GitHub's ordinary per-file limit and has a Zenodo DOI.

**Dataset DOI: [10.5281/zenodo.25394912](https://doi.org/10.5281/zenodo.25394912)**.

Download `08_all_windows_scores.tsv` from the Zenodo record and place it in the repository's `DATA/` directory. The R analysis scripts expect the exact path `DATA/08_all_windows_scores.tsv`.

For each input dataset, report its source, release or download date, number of sequences, filtering steps, and checksum. For each result, identify the input, code version, parameters and script that generated it. Include a small example and expected outputs, and provide access to the full input data, tables and figures in the repository or a versioned archive as appropriate.

Archive the original input snapshot rather than relying solely on a live database query. Check redistribution conditions for third-party inputs and software. Include versioned links or a DOI if an external archive is used.

### Reproducibility checks

The project was stabilized and the tests described below were completed on 19 December 2026.

The cleaned historical and rerun FASTA files contained the same 67,788 unique identifiers and identical sequences for each identifier, although their sequence order differed. The rerun used MMseqs2 `18-8cc5c`; the historical MMseqs2 version has not been established.

For a window size of 12, 1,042 proteins are shorter than the window and do not produce rows in `window-table`. The remaining 66,746 proteins produced 28,034,103 windows. The historical and rerun tables had identical headers and row counts. A SHA-256 comparison of each contiguous protein group found matching window rows for all 66,746 identifiers, with no missing or repeated groups; the ordering of protein groups differed. This is a per-protein comparison rather than byte identity of the complete files.

Both R scripts were run against the full table and the project author reported that they reproduced the expected figures and results; exact bytewise equivalence of the R outputs was not established. The external SEG versus `BARK_initial.py` comparison is described in step 7. These checks do not establish that the segment outputs from `BARK_1.4.py` are identical to the external SEG outputs.

## Author and affiliation

**Alexandre G. de Brevern**  
Université Paris Cité and Université de la Réunion, INSERM, EFS, BIGR U1134, DSIMB Bioinformatics team, F-75015 Paris, France.  
ORCID: [0000-0001-7112-5626](https://orcid.org/0000-0001-7112-5626)

## SEG provenance and acknowledgement

The SEG mode includes a Python adaptation of the SEG C implementation by John C. Wootton and Scott Federhen. The original source files were downloaded from the [NCBI SEG distribution](https://ftp.ncbi.nlm.nih.gov/pub/seg/seg/) in April 2026. The original SEG source files are not included in this repository. BARK adds background-aware compositional bias detection and additional analysis and output functions.

Please cite the original method when using SEG:

Wootton JC, Federhen S. Statistics of local complexity in amino acid sequences and sequence databases. *Computers & Chemistry*. 1993;17:149-163.

## Citation

For the software, please use the citation metadata in [CITATION.cff](CITATION.cff). The first planned repository release is version 1.0.0; the main script is named `BARK_1.4.py`. The filename and repository release version are separate identifiers. The repository is [alexdb27/BARK](https://github.com/alexdb27/BARK); a separate software DOI can be added if available.

The associated manuscript, *BARK: a background-aware framework for detecting low-complexity compositionally biased regions in proteins*, is in preparation. Its citation will be added when available. The dataset DOI for `DATA/08_all_windows_scores.tsv` is [10.5281/zenodo.25394912](https://doi.org/10.5281/zenodo.25394912).

## Licensing

The project author has selected **CeCILL 2.1** for the BARK contributions, subject to confirmation of the provenance and conditions applicable to the SEG-derived implementation and any other third-party material. The original SEG source has its own provenance and is not included in this repository. A full CeCILL 2.1 `LICENSE` file and appropriate third-party notices are to be added after confirmation of the applicable conditions. This planned licence does not by itself resolve the rights of third-party code or data.

Project-generated data and results are intended to be made available under **CC BY 4.0**, subject to applicable third-party rights. Third-party datasets, including UniProt/Swiss-Prot sequences, and external software remain subject to their own terms. Identify the applicable conditions and notices before redistribution.

## Contact

Alexandre G. de Brevern  
Email: [alexandre.debrevern@u-pariscite.fr](mailto:alexandre.debrevern@u-pariscite.fr)

The repository is [alexdb27/BARK](https://github.com/alexdb27/BARK), with a link from [DSIMB](https://github.com/DSIMB) planned.


## FAIR principles

BARK is developed and shared with the aim of following the FAIR principles: **Findable, Accessible, Interoperable and Reusable**. The project applies these principles to the dataset and, where appropriate, to the research software in line with FAIR4RS.

- **Findable:** The BARK repository provides a project description and citation metadata. The per-window dataset has the persistent identifier [10.5281/zenodo.25394912](https://doi.org/10.5281/zenodo.25394912).
- **Accessible:** The code, documentation and results are distributed through the GitHub repository, and the large window-score table is made available through the Zenodo record, subject to the visibility and access settings of each resource. This README describes how to retrieve and reconstruct the input files.
- **Interoperable:** Protein sequences and tabular data use widely used formats such as FASTA and TSV. The analysis uses documented Python and R workflows; external tools and environment requirements are described above.
- **Reusable:** The repository provides the analysis scripts, provenance, parameters, tested software versions, reproduction checks and citation information. CeCILL 2.1 is planned for the BARK contributions and CC BY 4.0 for project-generated data, subject to confirmation of applicable rights and third-party conditions as described in the Licensing section.

These measures support FAIRness, but do not constitute an independent assessment or certification. Final licence notices and the conditions for third-party materials remain to be confirmed.

### References

1. Wilkinson MD, Dumontier M, Aalbersberg IJJ, et al. The FAIR Guiding Principles for scientific data management and stewardship. *Scientific Data*. 2016;3:160018. [https://doi.org/10.1038/sdata.2016.18](https://doi.org/10.1038/sdata.2016.18)
2. Barker M, Chue Hong NP, Katz DS, et al. Introducing the FAIR Principles for research software. *Scientific Data*. 2022;9:622. [https://doi.org/10.1038/s41597-022-01710-x](https://doi.org/10.1038/s41597-022-01710-x)
