# seqcheck Results plan

Status: active
Date: August 31, 2026

This plan follows the four Results claims in the manuscript. A paper result is
final only when its inputs, seqspec and seqcheck revisions, commands, and output
files are fixed in a run manifest.

## Shared assay set

Use one verified assay set for the simulated-error and downsampling analyses.
The set must include the Parse Biosciences WT Mega v2 example because one read
contains random, onlist, and fixed regions. Add assays until every reported
check is represented by at least six independent assays in the final evaluation.

Split assays into calibration and evaluation sets before choosing assessment
thresholds. Do not use evaluation results to change a check or threshold. If a
change is required, start a new complete run.

## Result 1: seqcheck performs assay-aware QC

### Goal

Show how seqcheck compares FASTQ data with the assay design in a seqspec file.

### Analysis

Run seqcheck on verified Parse Biosciences reads. Report the expected and
observed values for its UMI, three cell barcodes, two fixed linkers, and the
quality scores in all six regions. Retain the downloaded seqspec as one
condition. The Parse read is declared on the negative strand, but its fixed
motifs and barcode lists are stored in FASTQ orientation. Apply a named,
content-addressed correction that expresses these resources in library
orientation, and retain both reports. Confirm that every result names the
correct FASTQ, read, and region and that the JSON and HTML reports contain the
same results.

### Expected result

The UMI receives a random-region QC metric, each barcode receives an onlist QC
metric using its declared list, and each linker receives a fixed-sequence QC
metric. Every region receives a quality metric. The downloaded and corrected
specifications differ only in the sequence orientation expected for the
negative-strand read.

### Figure 1

Show the Parse read structure, the expectation for each region, and the
corresponding seqcheck result. Show the orientation correction explicitly.
Contrast these checks with the generic FastQC metrics calculated from the same
FASTQ.

## Result 2: Simulated errors demonstrate seqcheck QC checks

### Goal

Measure whether seqcheck finds errors whose type and location are known.

### Analysis

Create unchanged controls and the following simulated errors:

1. Shorten a read across a region boundary.
2. Shift a region boundary.
3. Change or move a fixed sequence.
4. Replace an onlist barcode with an offlist sequence.
5. Change or move a primer.
6. Assign FASTQ content to the wrong declared read.

For each error, record whether seqcheck finds the expected change and names the
correct FASTQ, read, and region. Measure false positives on unchanged controls.

Run FastQC on the same files. Add quality-score errors that both tools should
find. seqcheck should assign them to declared regions, while FastQC should
report whole-read quality modules. This comparison tests the scope of each tool
rather than treating either tool as ground truth for the other.

### Primary measurements

- Detection: fraction of simulated errors that change the expected QC metric.
- Correct location: fraction of detected errors assigned to the expected FASTQ,
  read, and region.
- False-positive rate: fraction of unchanged controls called as errors.
- FastQC comparison: fraction found by seqcheck, FastQC, both, or neither.

Calculate each rate within an assay, then average across assays. Resample assays,
not individual reads or simulated errors, for 95% confidence intervals.

### Figure 2

Show detection and correct location by error type. Add a small comparison of
seqcheck and FastQC on assay errors and quality-score errors.

## Result 3: Downsampled reads reproduce full-data QC

### Goal

Find how many reads are needed to reproduce each QC metric from the full FASTQ.

### Analysis

Run seqcheck on all reads in each FASTQ. Repeat the same checks using 100, 1,000,
10,000, and 100,000 reads per FASTQ, stopping at the full read count. Compare
prefix and seeded random samples at each size.

For every QC metric, calculate the absolute difference between the downsampled
and full-data value. Report the smallest sample that has:

- median absolute error no greater than 0.01; and
- 95th-percentile absolute error no greater than 0.05.

Report checks that do not meet these limits separately. Rare errors may require
more reads than common length or coverage measurements.

Record wall time, peak memory, and bytes read. Use records per FASTQ as the main
sample-size unit and also report the corresponding fraction of each full file.

### Figure 3

Show error relative to full-data QC for each sample size and check. Show runtime
and data read on a second panel.

## Result 4: seqspec ontologies enable cross-assay QC at IGVF scale

### Goal

Show that seqspec ontology terms allow the same QC metric to be compared across
assays that use different region names.

### Analysis

Upgrade the eligible IGVF seqspec files to version 0.5.0. For each region,
record its original region type, ontology terms, sequence type, assay, and QC
metrics.

Compare grouping by original region type with grouping by ontology term. Report:

- the number of original labels and ontology terms;
- the number and fraction of mapped, multi-term, and unmapped regions;
- how many assays and regions can be compared for each ontology term; and
- examples where ontology terms combine synonyms or separate different barcode
  roles.

Run seqcheck on every eligible public IGVF configuration using the sample size
supported by Result 3. Retain QC metrics separately from their assessments.
Review a fixed sample of errors and passes and report whether each reviewed error
leads to a correction in a seqspec file, barcode list, FASTQ assignment, or
analysis.

### Figure 4

Show original region labels mapped to ontology terms, one QC metric compared
across assays by ontology term, and two or three reviewed IGVF examples.

## Required software fixes

Complete these before generating final paper runs:

1. Do not report a pass when no reads or no covered regions were observed.
2. Do not report valid ghost primer anchors as input warnings.
3. Correct fixed-sequence orientation summaries.
4. Define a diversity metric that accounts for sample size and region length.
5. Separate QC metrics from versioned assessment thresholds.
6. Record tool versions, input identities, sampling, and assessment versions in
   the JSON report.

Every fix requires Rust tests and command-line tests using empty, short,
negative-strand, and multi-region examples where applicable.
