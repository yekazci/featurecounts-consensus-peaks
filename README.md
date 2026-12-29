# featureCounts over a consensus peak set

A bash wrapper that converts a consensus peak BED file into SAF format and runs `featureCounts`
against a set of sample BAM files, producing one count matrix. `featureCounts` is part of the
third-party Subread package and is not modified here.

The wrapper is standalone. It does not call the ArchR consensus peak generator, it consumes
whatever consensus BED it is pointed at, typically an `All_Samples.fwp.filter.non_overlapping.bed`
from that pipeline.

It reproduces the lab's Snakemake `featureCounts` rule exactly:

```
awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}
     {print "peak"NR, $1, $2, $3, "."}' <peaks.bed> > <peaks.saf>

featureCounts -F SAF -a <peaks.saf> -o <counts.txt> -T <threads> \
  --read2pos 5 -p <bam1> <bam2> ...
```

## Running it

```bash
bash run_featurecounts.sh
```

The script reads its settings from the configuration block at the top of the file. Every setting
can also be given on the command line, where it overrides the default:

```bash
bash run_featurecounts.sh \
  -b all_groups/All_Samples.fwp.filter.non_overlapping.bed \
  -m all_groups_metadata.txt \
  -o featurecounts_output
```

Flags are optional. An unrecognised flag, or one missing its value, stops the script immediately.

Two defaults ship as `/path/to/...` placeholders: the BAM directory and the `featureCounts` binary.
The script does not run until these are replaced.

## Inputs

One consensus peak BED per invocation, given by `-b`. Where a run of the consensus peak generator
produced several sets, such as `all_groups/`, `13h_0h/` and `13h_2h/`, each one needs its own call
to this script.

The metadata file given by `-m` uses the same format as the consensus peak generator, but only its
first column is read here. The sample names in that column build the list of BAM files. Any `Group`
or `Subgroups` column is read and ignored.

```
Sample	Group
D43	13h_0h_control
D19	13h_0h_control
```

Each BAM path is assembled as `${bam_dir}${sample}${bam_suffix}`, for example
`/path/to/bams/D43.final_s.bam`. The directory must end in `/`. Every BAM is checked to exist
before `featureCounts` is called, so a missing file fails early rather than halfway through a long
count.

## Output and how it is named

Output filenames combine the BED file's own basename with the name of its parent directory. Several
consensus runs commonly produce files all literally called
`All_Samples.fwp.filter.non_overlapping.bed`, and carrying the parent directory into the name keeps
them from colliding or silently overwriting one another even when they share one `out_dir`.

```
<out_dir>/
├── <bed_basename>_<bed_parent_dir>.saf
├── <bed_basename>_<bed_parent_dir>_counts.txt
└── <bed_basename>_<bed_parent_dir>_featureCounts.log
```

So a BED at `my_consensus_peaks_minsamples2/All_Samples.fwp.filter.non_overlapping.bed` produces
`All_Samples.fwp.filter.non_overlapping_my_consensus_peaks_minsamples2_counts.txt` and its two
companions. The names are long and unambiguous.

## Flags

| Flag | Variable | Meaning |
|---|---|---|
| `-b <path>` | `peaks_bed` | Consensus peak BED to convert and count against |
| `-m <path>` | `metadata` | Metadata TSV; the Sample column builds the BAM list |
| `-d <path>` | `bam_dir` | Directory of sample BAM files, must end in `/` |
| `-x <string>` | `bam_suffix` | BAM filename suffix, default `.final_s.bam` |
| `-f <path>` | `featurecounts_bin` | Full path to the `featureCounts` binary |
| `-o <path>` | `out_dir` | Output directory for this run |
| `-t <integer>` | `threads` | Thread count passed to `featureCounts -T` |

## Three settings that are deliberately fixed

`-F SAF`, `--read2pos 5` and `-p` are hardcoded in the script with no corresponding flag. No letter
is reserved for them, so anything resembling an override is rejected as an unrecognised flag. This
is intentional rather than an omission.

`-F SAF` is the annotation format, fixed because the script always generates the SAF file itself
and there is no alternative format to switch to.

`--read2pos 5` counts each read at its 5′ position only, which is the Tn5 insertion-site convention
for ATAC-seq rather than a setting that should vary between runs.

`-p` puts `featureCounts` in paired-end mode so it counts fragments rather than individual mates.

Leaving these three unconfigurable prevents a later invocation from quietly changing the counting
convention and producing a matrix that cannot be compared with earlier ones.

## The SAF conversion

```bash
awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}
     {print "peak"NR, $1, $2, $3, "."}' "${peaks_bed}" > "${saf_file}"
```

`GeneID` is assigned sequentially as `peak1`, `peak2` and so on, following the BED file's own row
order through awk's `NR` counter. It encodes nothing about genomic position; tracing a GeneID back
to its locus means looking it up in the `Chr`, `Start` and `End` columns of the SAF file. `Strand`
is always `.`, since ATAC-seq peaks have no strand.

This matches the original Snakemake rule and is not exposed as a parameter.

## Requirements

`featureCounts` from the Subread package, reachable at the path given by `-f`.

A consensus peak BED with at least three columns, chromosome, start and end.

Paired-end BAM files, one per sample named in the metadata file.

## Failures

`ERROR: expected BAM file not found: ...` means a path assembled from
`${bam_dir}${sample}${bam_suffix}` does not exist. The usual causes are a mismatch between the
metadata Sample column and the BAM filename prefixes, or a `bam_dir` that does not end in `/`.

`ERROR: unrecognized flag: -F` and anything similar for `--read2pos` or `-p` is the intended
behaviour described above, not a bug.

Any failure stops the whole script, by design: `set -Eeuo pipefail` with an ERR trap. When
`featureCounts` itself fails, its own error output is in
`${out_dir}/<output_stem>_featureCounts.log`; the wrapper's log only records that the command was
launched and whether the matrix appeared.

Two runs can be compared directly:

```bash
diff -q run_a_counts.txt run_b_counts.txt
```

No output and exit code 0 means the two matrices are identical. The first two lines of a count
matrix are a `featureCounts` comment recording the exact command, and a column header. The script
subtracts both before reporting its peak count, so the figure in its log is the true number of
peaks rather than a raw line count.
