#!/usr/bin/env python3
"""
Wrapper for the MATAM --filter_only step (16S read extraction).

Passes forward and reverse reads to MATAM as separate files, runs
matam_assembly.py --filter_only, and copies the selected read pairs that MATAM
publishes as separate R1/R2 files to predictable outputs, checking that the
two files stay in step. MATAM's alignments of those reads are kept too: every
subsample's assembly takes its read mapping from them (--read_alignments)
instead of mapping its reads again.

Called by the MATAM_FILTER Nextflow process.
"""

import os
import sys
import gzip
import shutil
import argparse
import subprocess


def exit_status(returncode):
    """The status to exit with for MATAM's return code: killed by signal N
    (subprocess gives -N) is 128 + N, as the shell reports it (137: SIGKILL,
    e.g. out of memory), so Nextflow retries the task with more memory."""
    if returncode < 0:
        return 128 - returncode
    return returncode or 1


def sequence_suffix(path):
    name = os.fspath(path).lower()
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.endswith(suffix):
            return suffix
    raise ValueError(f"MATAM paired reads must be FASTQ: {path}")


# matam_assembly.py publishes the read pairs selected by its mapping step as
# <out_dir>/marker_reads_R1.fq[.gz] and <out_dir>/marker_reads_R2.fq[.gz].
MATAM_SELECTED_PAIR = ("marker_reads_R1", "marker_reads_R2")


def find_filtered_pair(workdir):
    """Return MATAM's selected (R1, R2) read files from its output directory."""
    pair = []
    for name in MATAM_SELECTED_PAIR:
        candidates = [os.path.join(workdir, name + suffix) for suffix in (".fq.gz", ".fq")]
        matches = [path for path in candidates if os.path.isfile(path)]
        if len(matches) != 1:
            raise RuntimeError(
                f"Expected exactly one MATAM {name}.fq[.gz] in {workdir}; found "
                f"{matches}. MATAM must publish its selected paired reads as "
                "marker_reads_R1/R2.")
        pair.append(matches[0])
    return tuple(pair)


# ... and the SortMeRNA alignments of those reads as
# <out_dir>/marker_alignments.sam[.gz], usable as --read_alignments.
MATAM_SELECTED_ALIGNMENTS = "marker_alignments"


def find_filtered_alignments(workdir):
    """Return MATAM's alignments of the selected reads from its output directory."""
    candidates = [os.path.join(workdir, MATAM_SELECTED_ALIGNMENTS + suffix)
                  for suffix in (".sam.gz", ".sam")]
    matches = [path for path in candidates if os.path.isfile(path)]
    if len(matches) != 1:
        raise RuntimeError(
            f"Expected exactly one MATAM {MATAM_SELECTED_ALIGNMENTS}.sam[.gz] in {workdir}; "
            f"found {matches}. The MATAM fork must publish the alignments of its selected "
            "reads (needed for --read_alignments).")
    return matches[0]


def open_fastq(path, mode):
    path = os.fspath(path)
    return gzip.open(path, mode) if path.lower().endswith(".gz") else open(path, mode)


def read_fastq_record(handle, source):
    """Read one FASTQ record, rejecting truncated or malformed input."""
    record = [handle.readline() for _ in range(4)]
    if not record[0]:
        if any(record[1:]):
            raise ValueError(f"Truncated FASTQ record in {source}")
        return None
    if any(not line for line in record):
        raise ValueError(f"Truncated FASTQ record in {source}")
    if not record[0].startswith("@") or not record[2].startswith("+"):
        raise ValueError(f"Malformed FASTQ record in {source}")
    return record


_MATE_SEPARATORS = "/._:"


def is_same_pair(id1, id2):
    """True if R1 and R2 read IDs (first header tokens) name the same pair.

    Mates share the ID (CASAVA 1.8+, SRA), or the IDs differ only by a trailing
    mate number 1/2 after the same separator: r/1 r/2, r.1 r.2 (MarkerMAG's
    naming, fastq-dump --readids), r_1 r_2, r:1 r:2. Same rule as MATAM's
    fastq_utils.is_same_pair, which checks the input of every MATAM run.
    """
    return id1 == id2 or (len(id1) == len(id2) > 2 and id1[:-1] == id2[:-1]
                          and id1[-2] in _MATE_SEPARATORS and id1[-1] == "1" and id2[-1] == "2")


def header_id(header_line):
    """First token of a FASTQ header line, without the '@'."""
    return header_line[1:].split()[0]


def copy_fastq_pair(forward_input, reverse_input, forward_output, reverse_output):
    """Copy an R1/R2 FASTQ pair, checking that both files stay in step."""
    pairs = 0
    with open_fastq(forward_input, "rt") as forward_source, \
            open_fastq(reverse_input, "rt") as reverse_source, \
            open_fastq(forward_output, "wt") as forward, \
            open_fastq(reverse_output, "wt") as reverse:
        while True:
            forward_record = read_fastq_record(forward_source, forward_input)
            reverse_record = read_fastq_record(reverse_source, reverse_input)
            if forward_record is None and reverse_record is None:
                return pairs
            if forward_record is None or reverse_record is None:
                raise ValueError(
                    "Paired FASTQ files have different record counts: "
                    f"{forward_input}, {reverse_input}")
            if not is_same_pair(header_id(forward_record[0]), header_id(reverse_record[0])):
                raise ValueError(
                    "Paired FASTQ records are out of step: "
                    f"{forward_record[0].strip()} vs {reverse_record[0].strip()}")
            forward.writelines(forward_record)
            reverse.writelines(reverse_record)
            pairs += 1


def check_outputs_are_not_inputs(outputs, inputs):
    """Refuse to write over an input, e.g. through the link Nextflow stages it as."""
    sources = {os.path.realpath(path) for path in inputs}
    for output in outputs:
        if os.path.realpath(output) in sources:
            raise ValueError(f"Output {output} would overwrite the input of the same name")


def run_filter(args):
    sequence_suffix(args.r1)
    sequence_suffix(args.r2)
    wd = f"{args.prefix}_filter_wd"
    alignments_output = f"{args.prefix}_16S.sam.gz"
    outputs = [alignments_output, alignments_output[:-3]]
    if not args.alignments_only:
        outputs += [f"{args.prefix}_16S_R{mate}{suffix}"
                    for mate in (1, 2) for suffix in (".fq.gz", ".fq")]
    check_outputs_are_not_inputs(outputs, [args.r1, args.r2])
    command = [
        args.matam,
        "--forward", args.r1,
        "--reverse", args.r2,
        "-o", wd,
        "--cpu", str(args.cpu),
        "--max_memory", str(args.mem_mb),
        "-v", "--filter_only",
        # No --no_require_index: MATAM must use the database's prebuilt
        # SortMeRNA index, not have every task index the database (hours for SILVA).
        "-d", args.matam_db,
    ]
    subprocess.run(command, check=True)

    # The alignments are only moved: MATAM's run directory is not kept.
    alignments = find_filtered_alignments(wd)
    if not alignments.endswith(".gz"):
        alignments_output = alignments_output[:-3]
    shutil.move(os.path.realpath(alignments), alignments_output)
    if args.alignments_only:
        return None, None, alignments_output

    filtered_forward, filtered_reverse = find_filtered_pair(wd)
    suffix = sequence_suffix(filtered_forward)
    forward_output = f"{args.prefix}_16S_R1{suffix}"
    reverse_output = f"{args.prefix}_16S_R2{suffix}"
    copy_fastq_pair(
        filtered_forward, filtered_reverse, forward_output, reverse_output)
    return forward_output, reverse_output, alignments_output


def main():
    parser = argparse.ArgumentParser(
        description='Run MATAM filter-only step for 16S read extraction')
    parser.add_argument('--r1',       required=True,
                        help='Forward reads (fastq or fastq.gz)')
    parser.add_argument('--r2',       required=True,
                        help='Reverse reads (fastq or fastq.gz)')
    parser.add_argument('--prefix',   required=True,
                        help='Sample / output prefix')
    parser.add_argument('--matam_db', required=True,
                        help='Full path prefix to MATAM reference DB')
    parser.add_argument('--cpu',      required=True, type=int,
                        help='CPU threads to allocate to MATAM')
    parser.add_argument('--mem_mb',   required=True, type=int,
                        help='Maximum memory for MATAM (MB)')
    parser.add_argument('--matam',    default='matam_assembly.py',
                        help='Path to matam_assembly.py (default: matam_assembly.py)')
    parser.add_argument('--alignments_only', action='store_true',
                        help='Write only the alignments, not the selected read pair '
                             '(reads that were extracted already, mapped once for '
                             'all their subsamples)')
    args = parser.parse_args()

    try:
        forward_output, reverse_output, alignments_output = run_filter(args)
    except FileNotFoundError:
        print(f"ERROR: MATAM executable not found: {args.matam}",
              file=sys.stderr)
        sys.exit(127)
    except (subprocess.CalledProcessError, RuntimeError, ValueError) as error:
        print(f"ERROR: MATAM filtering failed: {error}", file=sys.stderr)
        if isinstance(error, subprocess.CalledProcessError):
            sys.exit(exit_status(error.returncode))
        sys.exit(1)

    if forward_output:
        print(f"16S read pair written to: {forward_output}, {reverse_output}")
    print(f"Alignments of the 16S reads written to: {alignments_output}")


if __name__ == '__main__':
    main()
