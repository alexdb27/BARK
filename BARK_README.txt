# Historical workflow: updated filenames and paths for this repository.
# Original BARK.py is now BARK_initial.py; commands retain their historical settings.

######################################
#
#	BARK - pipeline DSIMB 2026
#
######################################

# 1) Download reviewed Swiss-Prot canonical proteins
####################################################
# DONE 2026-04-04
####################################################

curl -L 'https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=false&query=(reviewed:true)' -o DATA/01-swissprot_reviewed_2026_04_04.fasta

# 2) Cluster to 30% identity with coverage control
####################################################
# DONE 2026-04-04
####################################################

mmseqs easy-cluster DATA/01-swissprot_reviewed_2026_04_04.fasta DATA/02-swissprot30 tmp --min-seq-id 0.30 -c 0.80 --cov-mode 1 > DATA/02-follow.txt

# Representative sequences will be in: DATA/02-swissprot30_rep_seq.fasta

# 3) process the swissport dataset
####################################################
# DONE 2026-04-04
####################################################

python additional_scripts/script_clean_fasta.py -i DATA/02-swissprot30_rep_seq.fasta  -o DATA/03-swissprot30_rep_seq_clean.fasta  -r DATA/03-swissprot30_rep_seq_rejected.fasta > DATA/03-summary.txt

# python script_clean_fasta_2.py -i DATA/02-swissprot30_rep_seq.fasta -o DATA/03-swissprot30_rep_seq_clean.fasta -r DATA/03-swissprot30_rep_seq_rejected.fasta -t DATA/03-swissprot30_rep_seq_report.tsv --reject-only-x  > DATA/03-summary.txt

# Representative sequences will be in: DATA/03-swissprot30_rep_seq_clean.fasta

# 4) Analysis of amino acid frequencies
####################################################
# DONE 2026-04-04
####################################################

python additional_scripts/script_aa.py -i DATA/03-swissprot30_rep_seq_clean.fasta --aa-out DATA/04-swissprot30_rep_seq_clean_aa_freq.tsv --len-out DATA/04-swissprot30_rep_seq_clean_lengths.tsv > DATA/04-follow.txt

# 5) classical SEG
####################################################
# DONE 2026-04-04
####################################################

python additional_scripts/run_seg_per_sequence.py -i DATA/03-swissprot30_rep_seq_clean.fasta -o DATA/05_seg_outputs --seg-bin ../seg-seg/seg_mac/seg

# SEG was installed in ../seg-seg/seg_mac/seg [03-2026]

# 6) BARK code
####################################################
# DONE 2026-04-04
####################################################
#
# It is with SEG: classical low-complexity detection by compositional entropy 
# and BARK: Background-Aware compositional bias detection using Relative entropy / KL divergence against a protein background
######################################################

python BARK_initial.py DATA/03-swissprot30_rep_seq_clean.fasta --mode seg --output-format seg-classic --per-sequence-dir DATA/06_SEG_classical_outputs

# 7) check if SEG computations are identical
####################################################
# DONE 2026-04-04
####################################################

# python compare_SEG.py --ref-dir ./DATA/05_seg_outputs --new-dir ./DATA/06_SEG_classical_outputs --ref-suffix .seg.out --new-suffix .seg.out --summary-out DATA/07_compare_seg_summary.tsv --details-out DATA/07_compare_seg_details.txt

python additional_scripts/compare_SEG_outputs.py --ref-dir DATA/05_seg_outputs --new-dir DATA/06_SEG_classical_outputs --ref-suffix .seg.out --new-suffix .seg.out --summary-out DATA/07_compare_full_summary.tsv --details-out DATA/07_compare_full_details.txt --diff-out DATA/07_compare_full_diff.txt > DATA/07-summary.txt

# 8) generate SEG and BARK scores for every fragment
####################################################
# DONE 2026-04-04
####################################################

python BARK_initial.py  DATA/03-swissprot30_rep_seq_clean.fasta --mode seg --output-format window-table --output DATA/08_all_windows_scores.tsv

# Representative sequences will be in: DATA/08_all_windows_scores.tsv
# a per-window table containing:
# global_entropy
# global_complexity
# global_bark_kl
# window_entropy
# window_complexity
# window_bark_kl
# window_active_score

# 9) R analysis and generation of Figures
####################################################
# DONE 2026-04-08
####################################################

R --no-save
source("Script_BARK_part_1.R")
source("Script_BARK_part_2.R")

# Historical note adapted to the two current R scripts; full execution requires verification.
# create RESULTS and FIGURES folders (final data used is supposed to still be DATA/08_all_windows_scores.tsv)

