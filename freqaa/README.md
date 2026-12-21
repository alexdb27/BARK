# SP30nr amino-acid frequencies and AAindex1

This directory contains a supplementary analysis for BARK. First, it compares global amino-acid frequencies in the complete Swiss-Prot reviewed dataset with those in **SP30nr**, the non-redundant representative set generated at a 30% sequence-identity threshold. It then compares the SP30nr background with amino-acid scales from AAindex1.

Each AAindex1 scale contains a value for each of the 20 standard amino acids. Correlations are calculated across these 20 amino-acid types. The AAindex1 analysis uses SP30nr frequencies only. The first step describes the impact of the sequence-set selection on global composition; the analysis does not evaluate BARK's low-complexity detection performance.

## Contents

```text
freqaa/
├── analyse_SP30nr_aaindex1.py
├── requirements.txt
├── DATA/
│   └── 04-SP30nr_rep_seq_clean_aa_freq.tsv
└── classifications/
    ├── AAontology_553_analysis.tsv
    └── Tomii_Kanehisa_classification.tsv
```

The frequency table contains the 20 amino-acid counts and the corresponding normalized frequencies from SP30nr. The script normalizes the frequency column to sum to one before analysis. These frequencies are pooled over residues: longer proteins contribute more residues.

The AAontology table included here contains the classification assignments for the **553 AAindex1 entries in this analysis**. It is an analysis-specific extract of the AAontology classification, not a complete replacement for the official classification. The historical table contains 402 assignments extracted from the [Tomii and Kanehisa appendix](https://www.genome.jp/aaindex/AAindex/Appendix). Entries without a matching identifier remain unclassified and are listed in the output.

## Requirements

- Python 3
- NumPy
- pandas
- SciPy
- Matplotlib
- The original AAindex1 flat file, downloaded separately as described below

From this directory, install the Python dependencies in your chosen environment:

```bash
python -m pip install -r requirements.txt
```

## Run the analysis

From the repository root:

```bash
cd freqaa
curl -L https://www.genome.jp/ftp/db/community/aaindex/aaindex1 -o aaindex1
python analyse_SP30nr_aaindex1.py --reviewed-fasta /path/to/01-swissprot_reviewed_2026_04_04.fasta --aaindex aaindex1
```

The AAindex1 file is downloaded from GenomeNet and is not included in this directory. The downloaded file and generated results are ignored by this directory's `.gitignore`.

Alternatively, use an existing AAindex1 file:

```bash
python analyse_SP30nr_aaindex1.py --reviewed-fasta /path/to/swissprot_reviewed.fasta --aaindex /path/to/aaindex1
```

The reviewed FASTA may be gzip-compressed (`.gz`). FASTA files are read sequentially. The standard AA20 residues are counted regardless of letter case; other symbols such as `X`, `U`, `O`, `*` and gaps are excluded from the frequency denominator and reported in `provenance.json`. The FASTA sequence count and the number of empty sequences are also reported. Use the same Swiss-Prot release and preprocessing rules as those used to produce SP30nr.

Alternatively, supply an existing reviewed-frequency TSV with `aa` and `normalized_frequency` (or `frequency`, `freq`, `probability` or `p`) columns:

```bash
python analyse_SP30nr_aaindex1.py --reviewed-frequencies /path/to/reviewed_aa_freq.tsv --aaindex aaindex1
```

The bundled SP30nr frequency table is used by default. To calculate SP30nr frequencies from its FASTA and report its sequence count, add `--sp30nr-fasta /path/to/03-swissprot30_rep_seq_clean.fasta`. Alternatively, use `--frequencies /path/to/SP30nr_aa_freq.tsv` to select another SP30nr frequency table. A frequency table alone does not provide a sequence count; the corresponding output is left empty.

To display available input and output options:

```bash
python analyse_SP30nr_aaindex1.py --help
```

## Outputs

Results are written directly to `Results/`, relative to the directory from which the command is run. Existing files with the same names in that directory are overwritten. Use `--output /path/to/another_directory` to change the destination.

| Output | Description |
|---|---|
| `00_SwissProt_reviewed_vs_SP30nr_frequencies.tsv` | Counts when available, normalized frequencies, differences in percentage points and SP30nr/reviewed ratios for the 20 amino acids |
| `00_SwissProt_reviewed_vs_SP30nr_datasets.tsv` | Sequence and residue counts when available, and input type |
| `00_SwissProt_reviewed_vs_SP30nr_summary.tsv` | Pearson and Spearman coefficients, total variation distance and Jensen-Shannon divergence in bits |
| `00_SwissProt_reviewed_vs_SP30nr.pdf` and `.png` | Frequency and percentage-point difference plots |
| `AAindex1_correlations_classifications.tsv` | Pearson and Spearman correlations, exploratory p-values, BH adjustments, leave-one-amino-acid-out sensitivity and both classifications |
| `AAindex1_echelles_exclues.tsv` | Entries excluded and reasons for exclusion |
| `AAindex1_valeurs_20_aa.tsv` | The 20 SP30nr frequencies and scale values used for each analyzed entry |
| `classification_coverage.tsv` and `*_non_appariees.tsv` | Numbers of matched and unmatched entries and lists of unmatched entries |
| `*_resume.tsv` and `classification_croisee.tsv` | Descriptive summaries and cross-tabulation of the classifications |
| `01_correlations_all.*` | Distribution of Pearson and Spearman correlations across the analyzed scales |
| `02_histogrammes_*.*` and `03_boxplots_*.*` | Distributions by classification category |
| `04_top20_pearson.*` and `05_top6_scatterplots.*` | Largest absolute Pearson correlations and corresponding scatterplots |
| `provenance.json` | Input paths and SHA-256 digests, package versions, and numbers of analyzed and excluded entries |

Figures are saved as PDF and PNG. Labels of the selected scales display their AAindex accession and, when available in the AAindex1 description, the author-year reference. The complete descriptions remain in the result tables.

## Interpretation

The 20 amino-acid frequencies are compositional, and SP30nr is derived from the reviewed dataset. The differences and global distances are descriptive, not independent-sample significance tests. A 30% clustering threshold does not guarantee that all pairs of representative sequences have less than 30% identity.

AAindex1 includes composition-derived scales as well as physicochemical and conformational scales. A high correlation with a composition-derived scale can reflect similarity between reference sequence collections. Scale values may use different orientations, and scales within a category can be correlated with each other. Category summaries and p-values are therefore exploratory and do not provide independent validation of low-complexity regions. Each correlation uses 20 amino-acid types, not individual protein residues.

## References and data sources

1. Kawashima S, Pokarowski P, Pokarowska M, Kolinski A, Katayama T, Kanehisa M. AAindex: amino acid index database, progress report 2008. *Nucleic Acids Research*. 2008;36:D202-D205. https://doi.org/10.1093/nar/gkm998
2. Tomii K, Kanehisa M. Analysis of amino acid indices and mutation matrices for sequence comparison and structure prediction of proteins. *Protein Engineering*. 1996;9:27-36. https://doi.org/10.1093/protein/9.1.27
3. Breimann S, Kamp F, Steiner H, Frishman D. AAontology: An Ontology of Amino Acid Scales for Interpretable Machine Learning. *Journal of Molecular Biology*. 2024;436:168717. https://doi.org/10.1016/j.jmb.2024.168717
4. [AAindex1 database and download](https://www.genome.jp/aaindex/); [AAontology classification in AAanalysis](https://aaanalysis.readthedocs.io/en/stable/generated/aaanalysis.load_scales.html).

## Author

Alexandre G. de Brevern  
Université Paris Cité and Université de la Réunion, INSERM, EFS, BIGR U1134, DSIMB Bioinformatics team, F-75015 Paris, France  
Contact: alexandre.debrevern@u-pariscite.fr  
ORCID: https://orcid.org/0000-0001-7112-5626
