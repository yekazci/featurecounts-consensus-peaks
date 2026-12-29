#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

set -Eeuo pipefail
# set -E  : cause the ERR trap to be inherited by functions, command
#           substitutions, and subshells. Without -E, a failure inside
#           a function or $(...) subshell does not fire the ERR trap —
#           the error propagates silently. -E closes this gap.
# set -e  : exit immediately if any command returns a non-zero exit code.
#           This is what makes "abort the whole script if anything fails"
#           happen automatically — no extra logic needed.
# set -u  : treat unset variables as errors and exit.
#           Without this, a typo in a variable name silently expands to empty string.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.
#           Without this, "failing_command | tee output.txt" reports success
#           because tee succeeded even though the upstream command did not.
# Together these four settings make bash behave safely by default.

trap 'echo "ERROR: command \"${BASH_COMMAND}\" failed at line ${LINENO} with exit code $?" >&2' ERR
# We register a trap that runs automatically whenever any command exits
# with a non-zero status. Because we use set -E, this trap fires inside
# functions and subshells as well as at the top level — no failure goes
# unreported regardless of where it occurs in the script.
# trap             : a bash built-in that registers a handler for a signal or condition.
# ERR              : the condition — fires whenever a command exits non-zero.
# ${BASH_COMMAND}  : expands to the exact command string that triggered the ERR signal.
# ${LINENO}        : line number in the script where the failure occurred.
# $?               : exit code of the command that just failed.
# >&2              : write to stderr so it appears in error logs.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : run_featurecounts.sh
# PURPOSE: thin wrapper that (1) converts a consensus peak BED file into SAF
#          format, then (2) runs featureCounts against a set of sample BAM
#          files to produce a count matrix. Standalone — does not call
#          run_consensus_peaks.sh or createIterativeOverlapPeakSet.R itself;
#          it consumes whatever consensus BED you point it at.
#
#          This reproduces, exactly, the logic of the lab's own Snakemake
#          featureCounts rule:
#
#            awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}
#                 {print "peak"NR, $1, $2, $3, "."}' <peaks.bed> > <peaks.saf>
#            featureCounts -F SAF -a <peaks.saf> -o <counts.txt> -T <threads> \
#              --read2pos 5 -p <bam1> <bam2> ...
#
#          The awk SAF-conversion logic and the featureCounts flags
#          "-F SAF", "--read2pos 5", and "-p" are HARDCODED and intentionally
#          NOT exposed as overridable flags — these encode a fixed
#          methodological choice (5' Tn5 insertion-site counting, paired-end)
#          and must not vary between runs.
#
# INPUTS :
#   - consensus peak BED   : ${peaks_bed}                          (-p)
#   - metadata TSV          : ${metadata} (Sample column only used) (-m)
#   - sample BAM files      : ${bam_dir}/<sample>${bam_suffix}      (-d / -x)
#
# OUTPUTS:
#   - SAF file              : ${out_dir}/<bed_basename>_<parent_dir>.saf
#   - count matrix          : ${out_dir}/<bed_basename>_<parent_dir>_counts.txt
#   - featureCounts own log : ${out_dir}/<bed_basename>_<parent_dir>_featureCounts.log
#
# TOOLS  :
#   - featureCounts (Subread package, conda env: atac_env_subread)
#
# USAGE  :
#   bash run_featurecounts.sh
#     # runs with all defaults from the configuration block below.
#
#   bash run_featurecounts.sh -b all_groups/All_Samples.fwp.filter.non_overlapping.bed -o fc_output
#     # overrides only the peaks BED and out_dir; every other flag keeps its default.
#
# FLAGS  :
#   -b <path>    peaks_bed         — path to the consensus peak BED file to convert.
#   -m <path>    metadata          — path to the metadata TSV (Sample column used
#                                    to build the BAM file list; Group/Subgroups
#                                    columns, if present, are ignored here).
#   -d <path>    bam_dir           — directory containing sample BAM files.
#   -x <string>  bam_suffix        — BAM filename suffix (e.g. ".final_s.bam").
#   -f <path>    featurecounts_bin — full path to the featureCounts binary.
#   -o <path>    out_dir           — output directory for this run.
#   -t <integer> threads           — thread count passed to featureCounts -T.
#
# NOTES  :
#   - "-F SAF", "--read2pos 5", and "-p" are hardcoded inside this script and
#     have NO corresponding flag — they cannot be overridden by design.
#   - Any flag not supplied keeps its hardcoded default from the configuration
#     block — flags are optional overrides, not required arguments.
#   - An unrecognized flag causes the script to error and exit immediately.
# ══════════════════════════════════════════════════════════════════════════════

# ── CONFIGURATION (DEFAULTS) ──────────────────────────────────────────────────
# All paths and parameters are declared here as defaults. Each one may be
# overridden by its corresponding getopts flag, parsed further below.
# To change a default permanently, edit this block. To override for a single
# run, pass the matching -<letter> flag instead.

peaks_bed="all_groups/All_Samples.fwp.filter.non_overlapping.bed"
# Path to the consensus peak BED file to convert to SAF and count against.
# This is whatever All_Samples.bed a prior run_consensus_peaks.sh run produced
# (single-run mode output, or one of the four-run-mode subdirectories).

metadata="example_metadata.txt"
# Path to the metadata TSV file. Only the first column (Sample) is used here,
# to build the list of BAM files to pass to featureCounts. Any Group or
# Subgroups columns present are ignored by this script.

bam_dir="/path/to/bamfiles/"
# Directory containing the sample BAM files. Must end in "/".

bam_suffix=".final_s.bam"
# BAM filename suffix. Combined with each sample prefix from the metadata
# file's Sample column to build each full BAM file path.

featurecounts_bin="/path/to/conda/env/bin/featureCounts"
# Full absolute path to the featureCounts binary. Never called by bare name —
# always the full path, per lab convention.

out_dir="featurecounts_output"
# Output directory for the derived SAF file, count matrix, and featureCounts log.

threads=16
# Thread count passed to featureCounts -T. Matches the Snakemake rule's
# original "threads: 16" default; configurable here since hardware availability
# varies by run.

# ── END CONFIGURATION (DEFAULTS) ──────────────────────────────────────────────

# ── ARGUMENT PARSING (getopts) ────────────────────────────────────────────────
# We parse command-line flags using getopts, the POSIX-standard bash builtin
# for short-flag option parsing. Each flag below overrides its matching default
# from the configuration block above. Any flag the user does not supply leaves
# the default untouched, since the variable was already assigned above.
#
# Deliberately absent from this option-string: any flag for "-F SAF",
# "--read2pos 5", or "-p". These are fixed methodological choices and are
# hardcoded directly in the featureCounts invocation further below — there is
# no letter reserved for them and no case branch that could set them.

while getopts ":b:m:d:x:f:o:t:" opt; do
  # getopts : bash builtin that parses one option per call from the script's
  #           own positional parameters ($1, $2, ...).
  # ":b:m:d:x:f:o:t:" : the option-string. Each letter is one valid flag. A
  #           colon immediately AFTER a letter means that flag requires a
  #           value (e.g. "-b file.bed"), which getopts stores in ${OPTARG}.
  # leading ":" (before the first letter) : switches getopts into "silent
  #           error mode" — on an unrecognized flag or a flag missing its
  #           required value, getopts does NOT print its own message;
  #           instead it sets opt to "?" (unknown flag) or ":" (missing
  #           value) so we can handle both cases explicitly below with our
  #           own clear error message.
  # opt     : the matched option letter for this iteration, without the dash.

  case "${opt}" in
    b) peaks_bed="${OPTARG}" ;;
       # -b : override the consensus peak BED file path.
    m) metadata="${OPTARG}" ;;
       # -m : override the metadata TSV file path.
    d) bam_dir="${OPTARG}" ;;
       # -d : override the BAM file directory.
    x) bam_suffix="${OPTARG}" ;;
       # -x : override the BAM filename suffix.
    f) featurecounts_bin="${OPTARG}" ;;
       # -f : override the path to the featureCounts binary.
    o) out_dir="${OPTARG}" ;;
       # -o : override the output directory.
    t) threads="${OPTARG}" ;;
       # -t : override the thread count.
    \?)
      # \? : matched when getopts encounters a flag not listed in the option
      #      string above — i.e. a typo or an unsupported flag letter.
      echo "ERROR: unrecognized flag: -${OPTARG}" >&2
      # ${OPTARG} : in this specific error case, getopts stores the offending
      #             flag letter itself here (not a value), so this names it.
      exit 1
      # We exit immediately on any unrecognized flag — strict by design, so a
      # typo in a flag name is caught here rather than silently using defaults.
      ;;
    :)
      # : : matched when a flag that requires a value (every flag here does,
      #     since every letter above is followed by a colon) was given with
      #     no value following it — e.g. "-b" with nothing after it.
      echo "ERROR: flag -${OPTARG} requires a value but none was given." >&2
      exit 1
      ;;
  esac
done
# done : closes the while loop. After this point, all flags supplied by the
# user have overridden their matching defaults; everything else still holds
# its hardcoded default value from the configuration block above.

shift $((OPTIND - 1))
# OPTIND : maintained internally by getopts — the index of the next unparsed
#          positional parameter after the loop finishes.
# shift $((OPTIND - 1)) : removes all parsed flags (and their values) from the
#          script's positional parameters, leaving only any unflagged trailing
#          arguments. Not strictly required here since this script takes no
#          positional arguments, but included as standard practice so a stray
#          trailing argument is not silently swallowed elsewhere.

# ── END ARGUMENT PARSING ──────────────────────────────────────────────────────

# ── HELPER FUNCTIONS ──────────────────────────────────────────────────────────

log_progress() {
  # function contract ──────────────────────────────────────────────────────────
  #   name    : log_progress
  #   purpose : print a timestamped progress message to stdout.
  #   param 1 : message — string — the message to print.
  #   returns : nothing. Side effect: prints one line to stdout.
  # ────────────────────────────────────────────────────────────────────────────

  local message="${1}"
  # local: declares this variable as local to the function, not visible outside it.
  # ${1}: the first argument passed to the function.

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
  # date '+%Y-%m-%d %H:%M:%S' prints the current date and time in a readable format.
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

log_progress "SCRIPT STARTED: run_featurecounts.sh."

log_progress "Effective configuration for this run:"
# We print every effective value (default or overridden) so a re-entrant
# reader can see exactly what ran without having to diff flags against
# the configuration block by hand.

cat <<EOF
  peaks_bed         = ${peaks_bed}
  metadata          = ${metadata}
  bam_dir           = ${bam_dir}
  bam_suffix        = ${bam_suffix}
  featurecounts_bin = ${featurecounts_bin}
  out_dir           = ${out_dir}
  threads           = ${threads}
  (hardcoded, not overridable: -F SAF, --read2pos 5, -p)
EOF
# cat <<EOF ... EOF : a here-document — prints the enclosed block verbatim,
# with ${variable} expansions resolved, so the user sees the actual values used.
# The hardcoded-flags line is printed as a fixed reminder, not a variable, so
# it is always visible in the log even though it can never change.

# ── BLOCK 1: verify required inputs exist before doing anything ──────────────
# We check every required file/directory/binary up front so a missing input
# fails loudly here, rather than deep inside awk or featureCounts.

if [[ ! -f "${peaks_bed}" ]]; then
  # -f : true if the path exists and is a regular file.
  echo "ERROR: consensus peak BED file not found: ${peaks_bed}" >&2
  exit 1
fi

if [[ ! -s "${peaks_bed}" ]]; then
  # -s : true if the file exists AND has size greater than zero.
  echo "ERROR: consensus peak BED file exists but is empty: ${peaks_bed}" >&2
  exit 1
fi

if [[ ! -f "${metadata}" ]]; then
  echo "ERROR: metadata file not found: ${metadata}" >&2
  exit 1
fi

if [[ ! -d "${bam_dir}" ]]; then
  # -d : true if the path exists and is a directory.
  echo "ERROR: BAM directory not found: ${bam_dir}" >&2
  exit 1
fi

if [[ ! -x "${featurecounts_bin}" ]]; then
  # -x : true if the path exists and is executable.
  echo "ERROR: featureCounts binary not found or not executable: ${featurecounts_bin}" >&2
  exit 1
fi

log_progress "OK: all required inputs verified."

# ── BLOCK 2: build the BAM file list from the metadata Sample column ─────────
# We read every sample prefix from the metadata file's first column (skipping
# the header row) and build its full BAM path, then verify each one exists
# before handing the list to featureCounts.

mapfile -t sample_names < <(awk -F'\t' 'NR>1{print $1}' "${metadata}")
# mapfile -t : reads lines into an array, stripping trailing newlines.
# < <(...) : process substitution — feeds awk's output to mapfile without
#            needing a temporary file on disk.
# awk -F'\t' 'NR>1{print $1}' : reads the metadata as tab-delimited fields,
#            skips the header row (NR>1), and prints only the first field
#            (the Sample column) of every data row.
# sample_names : array of sample prefixes, one per metadata row.

if [[ "${#sample_names[@]}" -eq 0 ]]; then
  # ${#sample_names[@]} : number of elements in the sample_names array.
  # -eq 0 : true if the metadata file produced zero usable sample rows.
  echo "ERROR: no sample rows found in metadata file: ${metadata}" >&2
  exit 1
fi

bam_paths=()
# bam_paths : initialise an empty array to collect verified full BAM paths.

for sample in "${sample_names[@]}"; do
  # for ... in "${sample_names[@]}" : iterate over every sample prefix found above.

  bam_path="${bam_dir}${sample}${bam_suffix}"
  # Builds the full BAM path by concatenating the directory, sample prefix,
  # and suffix — bam_dir is required to already end in "/" per its own
  # configuration comment, matching the convention used in run_consensus_peaks.sh.

  if [[ ! -f "${bam_path}" ]]; then
    echo "ERROR: expected BAM file not found: ${bam_path}" >&2
    exit 1
  fi

  bam_paths+=("${bam_path}")
  # += : appends this verified path to the bam_paths array.
done

log_progress "OK: ${#bam_paths[@]} BAM file(s) verified from metadata Sample column."

# ── BLOCK 3: create the output directory ─────────────────────────────────────

mkdir -p "${out_dir}"
# mkdir -p : create the directory and any missing parent directories;
# does not fail if the directory already exists.

log_progress "OK: output directory ready — ${out_dir}."

# ── BLOCK 4: derive disambiguated output filenames from the BED path ─────────
# We name every output after both the BED file's own basename and its parent
# directory name, so running this script against, say,
# all_groups/All_Samples.fwp.filter.non_overlapping.bed and
# 13h_0h/All_Samples.fwp.filter.non_overlapping.bed into the same out_dir
# never silently overwrites one run's outputs with another's, even though
# both BED files share the identical basename "All_Samples...".

bed_basename=$(basename "${peaks_bed}")
# basename : strips the directory path, leaving just the filename, e.g.
#            "All_Samples.fwp.filter.non_overlapping.bed".

bed_basename_noext="${bed_basename%.bed}"
# ${bed_basename%.bed} : strips a trailing ".bed" suffix if present, so we
#            do not end up with a name like "All_Samples...bed_all_groups.saf".

bed_parent_dir=$(basename "$(dirname "${peaks_bed}")")
# dirname "${peaks_bed}" : the parent directory path of the BED file, e.g.
#            "all_groups" from "all_groups/All_Samples....bed".
# basename "$(dirname ...)" : strips any further path, leaving just the
#            immediate parent directory's own name — the disambiguating part.

output_stem="${bed_basename_noext}_${bed_parent_dir}"
# output_stem : combines the BED's own name and its parent directory name
#            into one disambiguated stem used for every output file below,
#            e.g. "All_Samples.fwp.filter.non_overlapping_all_groups".

saf_file="${out_dir}/${output_stem}.saf"
# Path to the derived SAF file for this run.

counts_file="${out_dir}/${output_stem}_counts.txt"
# Path to the featureCounts output count matrix for this run.

fc_log_file="${out_dir}/${output_stem}_featureCounts.log"
# Path to featureCounts' own combined stdout/stderr log for this run.

log_progress "Derived output stem for this run: ${output_stem}."

# ── BLOCK 5: convert the consensus BED to SAF format ──────────────────────────
# This reproduces the Snakemake rule's awk line exactly: a fixed header row,
# then one row per BED line with GeneID assigned sequentially as "peak"NR,
# strand hardcoded to ".", and chr/start/end taken directly from the BED's
# first three columns. This logic is intentionally NOT configurable.

log_progress "STEP STARTED: converting ${peaks_bed} to SAF format."

awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"} {print "peak"NR, $1, $2, $3, "."}' \
  "${peaks_bed}" > "${saf_file}"
# BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"} : before reading
#            any input line, set the OUTPUT field separator to tab and print
#            the fixed SAF header row exactly once.
# {print "peak"NR, $1, $2, $3, "."} : for every line of the BED file, print a
#            new SAF row: a sequential GeneID ("peak1", "peak2", ...; NR is
#            awk's built-in current-line-number counter), the chromosome
#            ($1), start ($2), and end ($3) columns taken directly from the
#            BED file, and a hardcoded "." for Strand, since the BED has no
#            strand information to carry over.
# > "${saf_file}" : write the result to the derived SAF output path.

if [[ ! -s "${saf_file}" ]]; then
  echo "ERROR: SAF file was not created or is empty: ${saf_file}" >&2
  exit 1
fi

n_saf_peaks=$(( $(wc -l < "${saf_file}") - 1 ))
# wc -l < "${saf_file}" : counts the number of lines in the SAF file.
# - 1 : subtracts the header row, leaving the actual peak count.

log_progress "STEP COMPLETE: SAF file written — ${saf_file} (${n_saf_peaks} peaks)."

# ── BLOCK 6: run featureCounts ────────────────────────────────────────────────
# "-F SAF", "--read2pos 5", and "-p" are hardcoded here and have no
# corresponding getopts flag anywhere above — they cannot be overridden.

log_progress "STEP STARTED: running featureCounts on ${#bam_paths[@]} BAM file(s)."

"${featurecounts_bin}" \
  -F SAF \
  -a "${saf_file}" \
  -o "${counts_file}" \
  -T "${threads}" \
  --read2pos 5 \
  -p \
  "${bam_paths[@]}" > "${fc_log_file}" 2>&1
# "${featurecounts_bin}" : full absolute path to featureCounts — never called
#            by bare name.
# -F SAF : input annotation format is SAF (Simplified Annotation Format),
#            matching the file we just generated in Block 5. Hardcoded —
#            not configurable.
# -a "${saf_file}" : the annotation file — our derived SAF peak set.
# -o "${counts_file}" : path for the resulting count matrix.
# -T "${threads}" : thread count, configurable via -t.
# --read2pos 5 : assigns each read to its 5' position only, rather than
#            counting full read overlap — the correct convention for ATAC-seq
#            Tn5 insertion-site counting. Hardcoded — not configurable.
# -p : reads are paired-end; featureCounts counts fragments, not individual
#            mates, when this is set. Hardcoded — not configurable.
# "${bam_paths[@]}" : every verified BAM path from Block 2, expanded as
#            separate, correctly-quoted positional arguments.
# > "${fc_log_file}" 2>&1 : redirect both stdout and stderr to the derived
#            log file, matching the Snakemake rule's own log redirection.

log_progress "STEP COMPLETE: featureCounts finished."

# ── BLOCK 7: verify expected outputs were produced ────────────────────────────
# featureCounts can exit 0 even after a partial failure for some BAMs, so we
# check the count matrix directly rather than trusting the exit code alone.

if [[ ! -f "${counts_file}" ]]; then
  echo "ERROR: expected count matrix not found: ${counts_file}" >&2
  exit 1
fi

if [[ ! -s "${counts_file}" ]]; then
  # -s : true if the file exists AND has size greater than zero.
  echo "ERROR: count matrix exists but is empty: ${counts_file}" >&2
  exit 1
fi

n_count_rows=$(( $(wc -l < "${counts_file}") - 2 ))
# featureCounts' own count matrix has 2 header lines (a comment line with the
# command used, then the column-name header row) before the actual peak rows.
# wc -l < ... : total line count. - 2 : subtracts both header lines.

log_progress "OK: count matrix verified — ${counts_file} (${n_count_rows} peak rows)."

log_progress "SCRIPT COMPLETE: featureCounts run finished for ${peaks_bed}."

# ── RE-ENTRY STATE SUMMARY ───────────────────────────────────────────────────
# If you are returning to this script after an interruption, read this block.
#
# What this script produced:
#   - SAF file        : ${saf_file}
#   - count matrix     : ${counts_file}
#   - featureCounts log: ${fc_log_file}
#
# To reuse this wrapper against a different consensus BED:
#   - either edit "peaks_bed", "metadata", and "out_dir" in the configuration
#     block above,
#   - or pass overrides directly, e.g.:
#       bash run_featurecounts.sh -b 13h_0h/All_Samples.fwp.filter.non_overlapping.bed \
#         -m 13h_0h_metadata.txt -o test_featurecounts_output
#   - "-F SAF", "--read2pos 5", and "-p" can never be changed — there is no
#     flag for them by design.
# ─────────────────────────────────────────────────────────────────────────────
