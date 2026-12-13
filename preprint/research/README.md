# Paired and separate transcript quantification

Run **python -B reproduce.py** in a working copy of this directory with Python 3.11+, NumPy, pandas and Matplotlib. The plot uses Arial. No raw downloads are needed for this step. The script recomputes the additional analyses and fragment.pdf from the included abundance estimates. Vector metadata and gzip timestamps may vary.

## Input and analysis

The matrix in length_data.npz has four arrays. In each, rows index 12 GSE252922 libraries in length_sources.tsv order within mode. The second dimension indexes 53,372 M21 transcripts in length_axis.tsv.gz. The last dimension contains estimated counts, effective length and TPM. The 8,600 ENCODE leaders are fixed. The fit, first and second settings use a standard deviation of 30 nt.

| Mode | Input and strand | Fragment length |
|---|---|---|
| pair | Paired, reverse-stranded | Inferred by kallisto |
| first | First mate, reverse-stranded | Mean 200 nt |
| fit | First mate, reverse-stranded | Mean implied by paired effective lengths |
| second | Second mate, forward-stranded | Mean 200 nt |

length_test.py calculates adjusted distances by contrasting within-age and between-age replicate pairs in each sex. The sex-specific components are averaged before division. Three genes fail the positive total rule under fit and are listed in excluded.tsv. The 8,597 common genes also pass the second-mate filter. A leader can change rank in a scoring sample.

- mode_components.tsv and length_genes.tsv.gz contain the aggregate and gene-level partitions. Total minus minor gives leader-versus-remainder displacement.
- length_contrasts.tsv and balanced_omissions.tsv compare first-mate settings. The row first-fit uses the opposite sign from the article's fitted minus fixed comparison. The article reverses both endpoints accordingly.
- mate_controls.tsv also considers second mates, averaging separate TPMs and summing separate counts with the common effective length. Each row uses within-sample combinations followed by gene normalization. Single-end counts are never interpreted as numbers of distinct fragments after summing.
- counterfactual.tsv holds estimated counts fixed while swapping the effective lengths used for final normalization. These combinations need not be internal solutions of the quantifier.
- verify_lengths.py computes the same components using means and sample variances. It checks every gene component in the three primary settings and all alternate aggregate estimates. See length_check.tsv.
- strata.py repeats the calculation by minimum retained model length and transcript count. These exploratory sets can overlap. The point estimates use identical sex weighting. Intervals use 2,000 paired gene resamples conditional on the animals. The additional stratified analysis uses a separate random stream from length_contrasts.tsv. The 81 balanced omission subsets reuse animals.

## Optional reconstruction from reads

The adjacent extension directory supplies the matched transcript axis, selected leaders, prior source digests, kallisto index digest and telencephalon_fastq_sources.tsv. In a separate copy, place the 24 FASTQs and kallisto_M21.idx in raw/ here. Follow the index instructions in ../extension/README.md. Use kallisto 0.48.0, single-threaded, and set KALLISTO to its executable path if needed. Run python rerun_fragment.py. The optional script checks the exact original hashes and calls length_prepare.py on the rebuilt abundance tables. Binary and output hashes can depend on the platform. This raw wrapper is provided for reconstruction. The numerical reproduction test starts at the packaged estimates.

The mean for fit is the median of length minus effective length plus one over targets of length 1,400–7,999 nt, rounded to 0.01 nt. This empirical calibration uses the [kallisto 0.48.0 implementation](https://github.com/pachterlab/kallisto/blob/v0.48.0/src/weights.cpp). It cannot reconstruct the full insert distribution. The simple correction in counterfactual.tsv concerns the final denominator only.
