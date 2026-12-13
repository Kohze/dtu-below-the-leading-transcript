# Transfer of transcript lists

The article compares the deposited ENCODE forebrain estimates with the GSE252922 telencephalon series, first as originally analysed and then under common settings. This directory contains the analysis-ready matrix, the sample axis, the transcript axis and source manifests. No raw read downloads are needed to reproduce the results from estimates.

Use Python 3.11 or later with NumPy, pandas and Matplotlib. The plot uses Arial. Run from this directory in the following order.

1. python catalogues.py
2. python validate_cross.py
3. python transfer.py
4. python full_effect.py
5. python strand_test.py
6. python selection_plot.py

The plot is selection.pdf. The abundance arrays are TPM and estimated counts with rows in matrix_samples.tsv order and columns in matched_axis.tsv.gz order. Matrix samples use E for ENCODE and T for GSE252922. For E original, abundance_digest is the MD5 of the deposited RSEM file. All kallisto entries instead use SHA-256 of abundance.tsv. Scoring uses two pools per age in E and three animals per sex and age in T. The primary unfiltered comparison uses ENCODE E11.5 and E15.5 for classification. The separate list-transfer comparison uses E10.5 and E15.5 so E11.5 and E14.5 remain available for scoring.

## Tables

- selection_contrasts.tsv uses selection source first and scoring cohort second. EE, ET, TE and TT are percentages of aggregate adjusted distance attributable to the remainder. The contrast in points is EE minus ET minus TE plus TT. All four cells in each row use the same genes and leaders. Gene sets can differ between rows. Reported denotes the deposited ENCODE RSEM and paired-end GSE252922 workflow. Common software replaces only the ENCODE estimates with single-end kallisto. T_single_only changes only GSE252922. Matched_single uses single-end kallisto in both studies. Fixed analyses retain the original lists, leaders and common nonzero scoring denominators. Intersection analyses restrict to genes passing both workflows with the same leader. Same_count requires equal numbers of retained models. Identical also requires the same identities.
- gene_components.tsv.gz gives the denominator and remainder components per gene at the 10% cutoff. Negative per-gene components after replicate adjustment are retained. The independent calculation in validate_cross.py checks the indicated comparisons by multiplying replicate differences, using only distinct replicates within each age. The test verifies arithmetic and model membership under the saved design.
- full_catalogue.tsv reports the sensitivity of the unfiltered transfer. mode_change.tsv compares first mates and pairs on the original gene set. mode_by_gene.tsv.gz records its components. equal_selection.tsv repeats the 10% comparison after omitting one GSE252922 selection animal per age when computing means, keeping the original leader and depth eligibility rules. These omissions overlap.
- strand_test.py uses the first mates in reverse-stranded single-end mode with the same assumed fragment length. It independently checks both endpoints of the paired to single-end comparison via cross-products. The differences in strand_effect.tsv are sequential and depend on the order of the changes.
- Resampling intervals condition on the observed libraries. The splits share ENCODE pools and reuse GSE animals in different roles. Neither sex contrasts nor biological effects of dissection or strain can be isolated.

## Optional reconstruction from reads

Use a separate working copy. A complete run requires large downloads and a kallisto 0.48.0 installation. Prepare raw/kallisto_M21.idx with kallisto index from GENCODE mouse M21 gencode.vM21.transcripts.fa.gz, SHA-256 3f7aa079838118a84c31465ebff6934bb6517dc0c5136ed2f0fb34ef74c87ff4, using the default k of 31. The original Windows release archive SHA-256 was 2590d87e507c9b48a5b76e17c0c788ba9054a2fa3c4c3ed96ce06e8cfc2370b0. The installed binary can be set via the KALLISTO environment variable. Index and output hashes may be platform dependent.

Save each FASTQ in raw/ using the file column in the two sources tables, appending .fastq.gz only for ENCODE. The table derivation.tsv traces each RSEM file through its ENCODE metadata to the sequencing inputs. Run python rerun_reads.py followed by python prep_shared.py, then python prep_strand.py and the six commands above. Matrix assembly reads the deposited ENCODE data from ../sensitivity/inputs. The single-end model assumes a fragment mean of 200 and standard deviation of 30 nucleotides for both cohorts. It discards mate two for GSE252922. The common workflow ignores strand. The separate strand sensitivity retains the reverse-stranded setting. These choices test sensitivity and are not estimates of actual fragment distributions.

Optional independent check. Run python validate_pool.py after catalogues.py. This implementation sums the excluded TPMs directly and evaluates the partition by replicate cross-products. It checks all four percentages for each of the two common-workflow pooling comparisons.
