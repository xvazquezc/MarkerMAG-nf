import gzip
import io
import importlib
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from Bio import SeqIO


REPOSITORY = Path(__file__).resolve().parents[2]


def load_script(name):
    path = REPOSITORY / "nextflow" / "bin" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ASSEMBLE = load_script("markermag_matam_assemble_pct")
FILTER = load_script("markermag_matam_filter")
sys.path.insert(0, str(REPOSITORY))
PAIRING = importlib.import_module("MarkerMAG.read_pairing")
MATAM_16S = importlib.import_module("MarkerMAG.matam_16s")


@contextmanager
def working_directory(path):
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def write_fastq(path, ids):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as handle:
        for record_id in ids:
            handle.write(
                f"@{record_id}\n"
                "ACGTACGT\n"
                "+\n"
                "IIIIIIII\n"
            )


def read_ids(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        return [record.id for record in SeqIO.parse(handle, "fastq")]


class PairedSubsamplingTests(unittest.TestCase):
    def test_gzip_pair_is_kept_in_separate_files_and_by_position(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            forward = directory / "reads_R1.fastq.gz"
            reverse = directory / "reads_R2.fastq.gz"
            forward_output = directory / "subset_R1.fastq.gz"
            reverse_output = directory / "subset_R2.fastq.gz"
            forward_ids = ["forward-A", "forward-B", "forward-C"]
            reverse_ids = ["reverse-X", "reverse-Y", "reverse-Z"]
            write_fastq(forward, forward_ids)
            write_fastq(reverse, reverse_ids)

            total, written = ASSEMBLE.subsample_paired_reads(
                str(forward), str(reverse),
                str(forward_output), str(reverse_output), 100)

            self.assertEqual((total, written), (3, 3))
            self.assertEqual(read_ids(forward_output), forward_ids)
            self.assertEqual(read_ids(reverse_output), reverse_ids)

    def test_seed_reproduces_a_subsample_and_can_select_a_different_one(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            forward = directory / "reads_R1.fastq"
            reverse = directory / "reads_R2.fastq"
            forward_ids = [f"f{index}" for index in range(20)]
            reverse_ids = [f"r{index}" for index in range(20)]
            write_fastq(forward, forward_ids)
            write_fastq(reverse, reverse_ids)

            def subsample(seed, tag):
                forward_output = directory / f"{tag}_R1.fastq"
                reverse_output = directory / f"{tag}_R2.fastq"
                ASSEMBLE.subsample_paired_reads(
                    str(forward), str(reverse), str(forward_output),
                    str(reverse_output), 50, seed=seed)
                return read_ids(forward_output), read_ids(reverse_output)

            first = subsample(17, "first")
            repeated = subsample(17, "repeated")
            different = subsample(18, "different")

            self.assertEqual(first, repeated)
            self.assertNotEqual(first, different)
            self.assertEqual(
                [identifier.replace("f", "r", 1) for identifier in first[0]],
                first[1])

    def test_pair_with_different_record_counts_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            forward = directory / "reads_R1.fastq"
            reverse = directory / "reads_R2.fastq"
            write_fastq(forward, ["f1", "f2"])
            write_fastq(reverse, ["r1"])

            with self.assertRaisesRegex(
                    ValueError, "different numbers of reads"):
                ASSEMBLE.subsample_paired_reads(
                    str(forward), str(reverse),
                    str(directory / "out_R1.fastq"),
                    str(directory / "out_R2.fastq"), 100)

def write_matam_selected_pair(directory, forward_ids, reverse_ids, suffix=".fq.gz"):
    """Write the selected read pair as matam_assembly.py publishes it."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    forward = directory / f"marker_reads_R1{suffix}"
    reverse = directory / f"marker_reads_R2{suffix}"
    write_fastq(forward, forward_ids)
    write_fastq(reverse, reverse_ids)
    return forward, reverse


def write_matam_alignments(directory, text="@HD\tVN:1.0\n"):
    """Write the selected reads' alignments as matam_assembly.py publishes them:
    marker_alignments.sam.gz, a link into its workdir."""
    directory = Path(directory)
    target = directory / "workdir" / "reads.sortmerna_vs_SILVA_b10_m10.sam.gz"
    target.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(target, "wt") as handle:
        handle.write(text)
    link = directory / "marker_alignments.sam.gz"
    link.symlink_to("workdir/" + target.name)
    return link


CASAVA_IDS = ["A00123:8:FC:1:1101:1000:1", "A00123:8:FC:1:1101:1000:2"]
CASAVA_R1 = [f"{read_id} 1:N:0:ACGT" for read_id in CASAVA_IDS]
CASAVA_R2 = [f"{read_id} 2:N:0:ACGT" for read_id in CASAVA_IDS]


class MatamExitStatusTests(unittest.TestCase):
    """A MATAM killed for memory must make the task exit 137, which Nextflow
    retries with more memory; MATAM_FILTER exited 1 instead (2026-12-18)."""

    def run_wrapper(self, script, fake_body, extra):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            fake = directory / "fake_matam.sh"
            fake.write_text("#!/bin/sh\n" + fake_body + "\n")
            fake.chmod(0o755)
            for mate in (1, 2):
                write_fastq(directory / f"r{mate}.fastq", [f"a/{mate}"])
            command = [sys.executable, str(REPOSITORY / "nextflow" / "bin" / script),
                       "--prefix", "S", "--matam_db", "/db/SILVA", "--cpu", "1",
                       "--mem_mb", "1000", "--matam", str(fake), *extra]
            return subprocess.run(command, cwd=directory, capture_output=True).returncode

    def test_killed_matam_exits_137_other_failures_keep_their_status(self):
        wrappers = {
            "markermag_matam_filter.py": ["--r1", "r1.fastq", "--r2", "r2.fastq"],
            "markermag_matam_assemble_pct.py": ["--forward", "r1.fastq", "--reverse", "r2.fastq",
                                                "--pct", "100"],
        }
        for script, extra in wrappers.items():
            for body, status in (("kill -9 $$", 137),     # MATAM itself killed
                                 ("exit 137", 137),       # MATAM passing on a killed tool
                                 ("exit 2", 2)):
                with self.subTest(script=script, body=body):
                    self.assertEqual(self.run_wrapper(script, body, extra), status)


class FilterOutputTests(unittest.TestCase):
    def test_finds_matam_selected_read_pair(self):
        for find in (FILTER.find_filtered_pair, MATAM_16S.find_filtered_pair):
            with self.subTest(find=find.__module__), \
                    tempfile.TemporaryDirectory() as directory:
                forward, reverse = write_matam_selected_pair(directory, ["f1"], ["f1"])

                self.assertEqual(find(directory), (str(forward), str(reverse)))

    def test_rejects_missing_selected_read_pair(self):
        for find in (FILTER.find_filtered_pair, MATAM_16S.find_filtered_pair):
            with self.subTest(find=find.__module__), \
                    tempfile.TemporaryDirectory() as directory:
                # An interleaved file is not a valid MATAM output any more.
                legacy = Path(directory) / "workdir" / "raw_R1.sortmerna_vs_SILVA_b10_m10.fq.gz"
                legacy.parent.mkdir()
                write_fastq(legacy, ["f1", "f1"])

                with self.assertRaisesRegex(RuntimeError, "marker_reads_R1"):
                    find(directory)

    def test_finds_matam_selected_alignments(self):
        for find in (FILTER.find_filtered_alignments, MATAM_16S.find_filtered_alignments):
            with self.subTest(find=find.__module__), \
                    tempfile.TemporaryDirectory() as directory:
                link = write_matam_alignments(directory)

                self.assertEqual(find(directory), str(link))

    def test_rejects_missing_selected_alignments(self):
        # A MATAM without --read_alignments does not publish them.
        for find in (FILTER.find_filtered_alignments, MATAM_16S.find_filtered_alignments):
            with self.subTest(find=find.__module__), \
                    tempfile.TemporaryDirectory() as directory:
                write_matam_selected_pair(directory, ["f1"], ["f1"])

                with self.assertRaisesRegex(RuntimeError, "marker_alignments"):
                    find(directory)

    def test_copies_casava_named_pair_in_step(self):
        for copy in (FILTER.copy_fastq_pair, PAIRING.copy_fastq_pair):
            with self.subTest(copy=copy.__module__), \
                    tempfile.TemporaryDirectory() as directory:
                forward, reverse = write_matam_selected_pair(directory, CASAVA_R1, CASAVA_R2)
                out_forward = Path(directory) / "sample_16S_R1.fq.gz"
                out_reverse = Path(directory) / "sample_16S_R2.fq.gz"

                pairs = copy(forward, reverse, out_forward, out_reverse)

                self.assertEqual(pairs, 2)
                self.assertEqual(read_ids(out_forward), CASAVA_IDS)
                self.assertEqual(read_ids(out_reverse), CASAVA_IDS)

    def test_accepts_every_mate_suffix_matam_accepts(self):
        # .1/.2 is MarkerMAG's own read naming: it used to stop MATAM_FILTER
        # with "Paired FASTQ records are out of step".
        for copy in (FILTER.copy_fastq_pair, PAIRING.copy_fastq_pair):
            for r1, r2 in (("p1/1", "p1/2"), ("Heavy_1691.1", "Heavy_1691.2"),
                           ("p1_1", "p1_2"), ("p1:1", "p1:2"), ("SRR1.7", "SRR1.7")):
                with self.subTest(copy=copy.__module__, r1=r1), \
                        tempfile.TemporaryDirectory() as directory:
                    forward, reverse = write_matam_selected_pair(directory, [r1], [r2])
                    directory = Path(directory)

                    self.assertEqual(
                        copy(forward, reverse, directory / "o1.fq", directory / "o2.fq"), 1)

    def test_pair_rule_matches_matam(self):
        for module in (FILTER, PAIRING):
            for id1, id2, same in (("r", "r", True), ("r/1", "r/2", True), ("r.1", "r.2", True),
                                   ("r.1", "r/2", False), ("r.2", "r.1", False), ("r1.1", "r2.2", False),
                                   ("a.1", "a.1", True), ("x1", "x2", False)):
                with self.subTest(module=module.__name__, ids=(id1, id2)):
                    self.assertIs(module.is_same_pair(id1, id2), same)

    def test_rejects_pairs_out_of_step_or_with_different_counts(self):
        cases = (
            (["p1", "p2"], ["p1", "p3"], "out of step"),
            (["p1.1"], ["p2.2"], "out of step"),
            (["p1", "p2"], ["p1"], "different record counts"),
        )
        for copy in (FILTER.copy_fastq_pair, PAIRING.copy_fastq_pair):
            for forward_ids, reverse_ids, message in cases:
                with self.subTest(copy=copy.__module__, message=message), \
                        tempfile.TemporaryDirectory() as directory:
                    forward, reverse = write_matam_selected_pair(
                        directory, forward_ids, reverse_ids)
                    directory = Path(directory)

                    with self.assertRaisesRegex(ValueError, message):
                        copy(forward, reverse, directory / "o1.fq", directory / "o2.fq")

    def filter_args(self, forward, reverse, alignments_only=False):
        return SimpleNamespace(
            matam="/opt/matam/matam_assembly.py",
            r1=str(forward), r2=str(reverse), prefix="sample",
            cpu=8, mem_mb=30000, matam_db="/db/SILVA", alignments_only=alignments_only,
        )

    def test_mapping_extracted_reads_writes_only_their_alignments(self):
        """MATAM_MAP_16S: the inputs may carry the names MATAM_FILTER publishes."""
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            forward = directory / "sample_16S_R1.fq.gz"
            reverse = directory / "sample_16S_R2.fq.gz"
            write_fastq(forward, CASAVA_R1)
            write_fastq(reverse, CASAVA_R2)

            def fake_matam(command, check):
                write_matam_selected_pair(
                    directory / "sample_filter_wd", CASAVA_R1[:1], CASAVA_R2[:1])
                write_matam_alignments(directory / "sample_filter_wd")

            with working_directory(directory), mock.patch.object(
                    FILTER.subprocess, "run", side_effect=fake_matam):
                outputs = FILTER.run_filter(self.filter_args(forward, reverse, True))
            self.assertEqual(outputs, (None, None, "sample_16S.sam.gz"))
            self.assertEqual(read_ids(forward), CASAVA_IDS)
            self.assertEqual(read_ids(reverse), CASAVA_IDS)

    def test_filter_refuses_to_write_over_its_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            forward = directory / "sample_16S_R1.fq.gz"
            reverse = directory / "raw_R2.fq.gz"
            write_fastq(forward, CASAVA_R1)
            write_fastq(reverse, CASAVA_R2)
            with working_directory(directory), mock.patch.object(
                    FILTER.subprocess, "run") as run, \
                    self.assertRaisesRegex(ValueError, "would overwrite the input"):
                FILTER.run_filter(self.filter_args(forward, reverse))
            run.assert_not_called()
            self.assertEqual(read_ids(forward), CASAVA_IDS)

    def test_filter_invokes_matam_with_two_input_files(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            forward = directory / "raw_R1.fastq.gz"
            reverse = directory / "raw_R2.fastq.gz"
            write_fastq(forward, CASAVA_R1[:1])
            write_fastq(reverse, CASAVA_R2[:1])
            args = self.filter_args(forward, reverse)

            def fake_matam(command, check):
                self.assertTrue(check)
                self.assertIn("--forward", command)
                self.assertIn("--reverse", command)
                self.assertIn("--filter_only", command)
                self.assertNotIn("--no_require_index", command)  # prebuilt index only
                self.assertNotIn("-i", command)
                write_matam_selected_pair(
                    directory / "sample_filter_wd", CASAVA_R1[:1], CASAVA_R2[:1])
                write_matam_alignments(directory / "sample_filter_wd", "@HD\tVN:1.0\nrecord\n")

            with working_directory(directory), mock.patch.object(
                    FILTER.subprocess, "run", side_effect=fake_matam):
                outputs = FILTER.run_filter(args)
            self.assertEqual(outputs, ("sample_16S_R1.fq.gz", "sample_16S_R2.fq.gz",
                                       "sample_16S.sam.gz"))
            self.assertEqual(read_ids(directory / outputs[0]), CASAVA_IDS[:1])
            self.assertEqual(read_ids(directory / outputs[1]), CASAVA_IDS[:1])
            # The alignments file itself, not the link MATAM publishes.
            self.assertFalse((directory / outputs[2]).is_symlink())
            with gzip.open(directory / outputs[2], "rt") as handle:
                self.assertEqual(handle.read(), "@HD\tVN:1.0\nrecord\n")

    def run_assembly(self, directory, scaffolds=None, extra_argv=()):
        """Run the per-depth wrapper with a fake MATAM; return (command, output, stderr)."""
        forward = directory / "16S_R1.fq.gz"
        reverse = directory / "16S_R2.fq.gz"
        write_fastq(forward, CASAVA_R1[:1])
        write_fastq(reverse, CASAVA_R2[:1])
        commands = []

        def fake_matam(command, check):
            self.assertTrue(check)
            commands.append(command)
            if scaffolds is not None:
                # As MATAM: the scaffolds in workdir/, under a name that
                # depends on its options, and final_assembly.fa linking to them.
                out_dir = directory / "sample_matam_pct100_wd"
                (out_dir / "workdir").mkdir(parents=True)
                (out_dir / "workdir" / "scaffolds.NR.min_800bp.fa").write_text(scaffolds)
                (out_dir / "final_assembly.fa").symlink_to("workdir/scaffolds.NR.min_800bp.fa")

        argv = ["markermag_matam_assemble_pct.py", "--forward", str(forward),
                "--reverse", str(reverse), "--pct", "100", "--prefix", "sample",
                "--matam_db", "/db/SILVA", "--cpu", "8", "--mem_mb", "30000",
                "--matam", "/opt/matam/matam_assembly.py", *extra_argv]
        stderr = io.StringIO()
        with working_directory(directory), \
                mock.patch.object(sys, "argv", argv), \
                mock.patch.object(ASSEMBLE.subprocess, "run", side_effect=fake_matam), \
                mock.patch("sys.stderr", stderr), mock.patch("sys.stdout", io.StringIO()):
            ASSEMBLE.main()
        self.assertEqual(len(commands), 1)
        output = (directory / "sample_subsample_100_scaffolds.fasta").read_text()
        return commands[0], output, stderr.getvalue()

    def test_tmp_dir_goes_to_matam_one_subfolder_per_depth(self):
        with tempfile.TemporaryDirectory() as directory:
            command, _, _ = self.run_assembly(Path(directory), ">1\nACGT\n")
            self.assertNotIn("--tmp_dir", command)  # MATAM's default
            (Path(directory) / "with_tmp").mkdir()
            command, _, _ = self.run_assembly(Path(directory) / "with_tmp", ">1\nACGT\n",
                                              extra_argv=("--tmp_dir", "/jobfs/123"))
        self.assertEqual(command[command.index("--tmp_dir") + 1], "/jobfs/123/sample_matam_pct100_wd_tmp")

    def test_assembly_runs_matam_up_to_scaffolding_with_prebuilt_indexes_only(self):
        with tempfile.TemporaryDirectory() as directory:
            command, output, _ = self.run_assembly(
                Path(directory), ">1 count=3\nACGT\n")
        # Only the scaffolds are used: no abundance calculation.
        self.assertEqual(command[command.index("--stop_after") + 1], "scaffolding")
        self.assertNotIn("--no_require_index", command)  # prebuilt indexes only
        self.assertEqual(command[command.index("-d") + 1], "/db/SILVA")
        self.assertEqual(output, ">sample_subsample_100_1\nACGT\n")
        # MATAM's graph compaction is seeded (it seeds from the clock otherwise).
        self.assertEqual(command[command.index("--seed") + 1], "42")

    def test_assembly_passes_the_matam_seed(self):
        with tempfile.TemporaryDirectory() as directory:
            command, _, _ = self.run_assembly(
                Path(directory), ">1\nACGT\n", ("--seed", "5", "--matam_seed", "7"))
        # --seed is the subsampling seed; MATAM gets --matam_seed.
        self.assertEqual(command[command.index("--seed") + 1], "7")
        self.assertEqual(command.count("--seed"), 1)

    def test_assembly_passes_the_edge_filter(self):
        with tempfile.TemporaryDirectory() as directory:
            command, _, _ = self.run_assembly(Path(directory), ">1\nACGT\n")
        self.assertEqual(command[command.index("-E") + 1], "1")  # MATAM's default
        with tempfile.TemporaryDirectory() as directory:
            command, _, _ = self.run_assembly(
                Path(directory), ">1\nACGT\n", ("--min_overlap_edge", "0"))
        self.assertEqual(command[command.index("-E") + 1], "0")
        self.assertEqual(command.count("-E"), 1)

    def test_assembly_rejects_a_negative_edge_filter(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(SystemExit):
                self.run_assembly(Path(directory), ">1\nACGT\n", ("--min_overlap_edge", "-1"))
        with self.assertRaisesRegex(Exception, "must be >= 0"):
            ASSEMBLE.non_negative_int("-1")
        self.assertEqual(ASSEMBLE.non_negative_int("0"), 0)

    def test_assembly_takes_the_read_mapping_from_the_given_alignments(self):
        with tempfile.TemporaryDirectory() as directory:
            command, _, _ = self.run_assembly(
                Path(directory), ">1\nACGT\n", ("--sam", "sample_16S.sam.gz"))
            self.assertEqual(command[command.index("--read_alignments") + 1],
                             "sample_16S.sam.gz")
        with tempfile.TemporaryDirectory() as directory:
            command, _, _ = self.run_assembly(Path(directory), ">1\nACGT\n")
            self.assertNotIn("--read_alignments", command)

    def test_assembly_without_matam_output_is_an_empty_depth(self):
        with tempfile.TemporaryDirectory() as directory:
            _, output, stderr = self.run_assembly(Path(directory))
        self.assertEqual(output, "")
        self.assertIn("produced no scaffolds at pct=100", stderr)

    def test_assembly_without_scaffolds_is_an_empty_depth(self):
        # With --stop_after scaffolding MATAM ends normally with no scaffold.
        with tempfile.TemporaryDirectory() as directory:
            _, output, stderr = self.run_assembly(Path(directory), "")
        self.assertEqual(output, "")
        self.assertIn("assembled no scaffolds at pct=100", stderr)


def make_matam_db(directory, indexes=("record", "record")):
    """A MATAM db prefix with fasta files and the given clustered/complete indexes:
    "record" (MATAM index record), "stats" (legacy index statistics) or None."""
    prefix = Path(directory) / "db" / "SILVA"
    prefix.parent.mkdir()
    for kind, index in zip(("clustered", "complete"), indexes):
        Path(f"{prefix}.{kind}.fasta").write_text(">r\nACGT\n")
        idx_dir = Path(f"{prefix}.{kind}.smr") / "idx"
        idx_dir.mkdir(parents=True)
        if index == "record":
            (idx_dir / "matam_index.json").write_text("{}")
        elif index == "stats":
            (idx_dir / "123.idx_stats.yaml").write_text("")
    return str(prefix)


class StandaloneMatam16STests(unittest.TestCase):
    def test_unindexed_database_is_rejected_before_running(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = make_matam_db(directory, (None, None))
            with self.assertRaisesRegex(RuntimeError, "index_ref_db.py -i " + prefix):
                MATAM_16S.check_matam_db_indexed(prefix)

    def test_each_index_is_checked_and_legacy_indexes_are_accepted(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = make_matam_db(directory, ("stats", None))
            with self.assertRaises(RuntimeError) as error:
                MATAM_16S.check_matam_db_indexed(prefix)
            self.assertIn("complete.smr", str(error.exception))
            self.assertNotIn("clustered.smr", str(error.exception))
        with tempfile.TemporaryDirectory() as directory:
            MATAM_16S.check_matam_db_indexed(make_matam_db(directory, ("stats", "record")))

    def run_standalone(self, directory, **extra_args):
        """Run matam_16s on extracted reads with fake tools; return MATAM commands and output."""
        forward, reverse = directory / "16S_R1.fq", directory / "16S_R2.fq"
        write_fastq(forward, CASAVA_R1)
        write_fastq(reverse, CASAVA_R2)
        args = {"p": "s", "r1": None, "r2": None, "r16s1": str(forward),
                "r16s2": str(reverse), "pct": "50,100", "d": make_matam_db(directory),
                "i": 0.999, "t": 2, "mem": 1000, "force": False, "quiet": True,
                "matam": "matam_assembly.py", "subsample_seed": 1, "matam_seed": 7,
                **extra_args}
        matam_commands = []

        def fake_run(command, check):
            if command[0] == "vsearch":
                uc = command[command.index("--uc") + 1]
                Path(uc).write_text("S\t0\t4\t*\t*\t*\t*\t*\tx\t*\n")
                Path(command[command.index("--centroids") + 1]).write_text(">x\nACGT\n")
                return
            matam_commands.append(command)
            out_dir = Path(command[command.index("-o") + 1])
            if "--filter_only" in command:
                write_matam_alignments(out_dir)
                return
            (out_dir / "workdir").mkdir(parents=True)
            (out_dir / "workdir" / "scaffolds.NR.min_800bp.fa").write_text(">1\nACGT\n")
            (out_dir / "final_assembly.fa").symlink_to("workdir/scaffolds.NR.min_800bp.fa")

        with working_directory(directory), \
                mock.patch.object(MATAM_16S, "which", return_value="/bin/true"), \
                mock.patch.object(MATAM_16S.subprocess, "run", side_effect=fake_run):
            MATAM_16S.matam_16s(args)
            combined = Path("s_Matam16S_wd/s_assembled_16S_unclustered.fasta").read_text()
        return matam_commands, combined

    def test_extracted_reads_are_mapped_once_for_all_subsamples(self):
        with tempfile.TemporaryDirectory() as directory:
            commands, _ = self.run_standalone(Path(directory))
        mapping, *assemblies = commands
        self.assertIn("--filter_only", mapping)
        self.assertEqual(len(assemblies), 2)
        alignments = "s_Matam16S_wd/s_map_16S_reads_wd/marker_alignments.sam.gz"
        for command in assemblies:
            self.assertEqual(command[command.index("--read_alignments") + 1], alignments)

    def test_map_each_subsample_maps_every_subsample_again(self):
        with tempfile.TemporaryDirectory() as directory:
            commands, _ = self.run_standalone(Path(directory), map_each_subsample=True)
        self.assertEqual(len(commands), 2)
        for command in commands:
            self.assertNotIn("--filter_only", command)
            self.assertNotIn("--read_alignments", command)

    def test_assembly_runs_stop_after_scaffolding_seeded_and_read_final_assembly(self):
        with tempfile.TemporaryDirectory() as directory:
            commands, combined = self.run_standalone(Path(directory))
        assemblies = [command for command in commands if "--filter_only" not in command]
        self.assertTrue(assemblies)
        for command in assemblies:
            self.assertEqual(command[command.index("--stop_after") + 1], "scaffolding")
            self.assertEqual(command[command.index("--seed") + 1], "7")
        self.assertIn(">s_subsample_100_1\nACGT\n", combined)

    def test_subsampling_seed_is_used(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            ids = [f"r{i}" for i in range(200)]
            forward, reverse = directory / "R1.fq", directory / "R2.fq"
            write_fastq(forward, ids)
            write_fastq(reverse, ids)
            subsets = {}
            for seed in (1, 1, 2):
                out1, out2 = directory / f"o{seed}_1.fq", directory / f"o{seed}_2.fq"
                MATAM_16S.subsample_pair(str(forward), str(reverse), str(out1), str(out2), 50, seed)
                subsets.setdefault(seed, []).append(read_ids(out1))
            self.assertEqual(subsets[1][0], subsets[1][1])
            self.assertNotEqual(subsets[1][0], subsets[2][0])


class PythonCompatibilityTests(unittest.TestCase):
    def test_all_package_modules_import(self):
        sys.path.insert(0, str(REPOSITORY))
        try:
            for module_name in (
                    "MarkerMAG.MarkerMAG_config",
                    "MarkerMAG.barrnap_16s",
                    "MarkerMAG.get_cp_num",
                    "MarkerMAG.link_16s",
                    "MarkerMAG.matam_16s",
                    "MarkerMAG.polish_16s",
                    "MarkerMAG.uclust_16s"):
                with self.subTest(module=module_name):
                    importlib.import_module(module_name)
        finally:
            sys.path.remove(str(REPOSITORY))

    def test_sam_flags_identify_mates_without_name_suffixes(self):
        r1_id, r1_mate = PAIRING.sam_read_id_and_mate(
            ["A00123:42:H7L2YDSX7:1:1101:1000:1000", "65"])
        r2_id, r2_mate = PAIRING.sam_read_id_and_mate(
            ["A00123:42:H7L2YDSX7:1:1101:1000:1000", "129"])
        self.assertEqual(r1_id, r2_id)
        self.assertEqual((r1_mate, r2_mate), ("1", "2"))

    def test_sam_record_without_one_mate_flag_is_rejected(self):
        for flag in ("0", "192"):
            with self.subTest(flag=flag), self.assertRaisesRegex(
                    ValueError, "FLAG 0x40/0x80"):
                PAIRING.sam_read_id_and_mate(["read", flag])

    def test_streaming_extraction_preserves_original_gzip_read_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            source = directory / "input_R1.fastq.gz"
            output = directory / "selected_R1.fastq.gz"
            write_fastq(source, ["instrument/1", "another/1"])

            written = PAIRING.extract_reads_by_pair_id(
                source, {"instrument"}, output)

            self.assertEqual(written, 1)
            self.assertEqual(read_ids(output), ["instrument/1"])
            self.assertEqual(PAIRING.canonical_read_id("sample.1"), "sample.1")


class MateNamingTests(unittest.TestCase):
    """MarkerMAG matches mates by the naming each sample uses, detected from
    its reads; the read IDs themselves are never changed."""

    NAMINGS = (
        ("shared", ["p1", "p2"], ["p1", "p2"], None),
        ("slash", ["p1/1", "p2/1"], ["p1/2", "p2/2"], "/"),
        ("dot", ["Heavy_1.1", "Heavy_2.1"], ["Heavy_1.2", "Heavy_2.2"], "."),
        ("underscore", ["p1_1", "p2_1"], ["p1_2", "p2_2"], "_"),
        ("colon", ["p1:1", "p2:1"], ["p1:2", "p2:2"], ":"),
        ("sra spots", ["SRR1.1", "SRR1.2"], ["SRR1.1", "SRR1.2"], None),
    )

    def test_detects_each_naming_in_fastq_fasta_and_gzip(self):
        for label, r1, r2, separator in self.NAMINGS:
            for suffix in (".fq.gz", ".fq", ".fasta", ".reads"):
                with self.subTest(naming=label, suffix=suffix), \
                        tempfile.TemporaryDirectory() as directory:
                    directory = Path(directory)
                    paths = []
                    for mate, ids in (("R1", r1), ("R2", r2)):
                        path = directory / f"s_{mate}{suffix}"
                        if suffix in (".fasta",):
                            path.write_text("".join(f">{i}\nACGT\n" for i in ids))
                        else:
                            write_fastq(path, ids)
                        paths.append(path)
                    self.assertEqual(PAIRING.detect_mate_separator(*paths), separator)

    def test_mixed_or_out_of_step_naming_is_an_error(self):
        for r1, r2, message in ((["p1.1", "p2"], ["p1.2", "p2"], "Mixed mate naming"),
                                (["p1.1"], ["p2.2"], "out of step"),
                                (["p1", "p2"], ["p1"], "Cannot detect")):
            with self.subTest(message=message), tempfile.TemporaryDirectory() as directory:
                directory = Path(directory)
                write_fastq(directory / "r1.fq", r1)
                write_fastq(directory / "r2.fq", r2)
                with self.assertRaisesRegex(ValueError, message):
                    PAIRING.detect_mate_separator(directory / "r1.fq", directory / "r2.fq")

    def test_pair_id_strips_only_the_detected_suffix(self):
        cases = (("Heavy_1691.1", ".", "Heavy_1691"), ("Heavy_1691.2 desc", ".", "Heavy_1691"),
                 ("SRR1.1", None, "SRR1.1"), ("p1/2", "/", "p1"), ("p1_1", "/", "p1_1"),
                 ("p1_1", "_", "p1"), ("p1.3", ".", "p1.3"), ("sample.1", "/", "sample.1"))
        for read_id, separator, expected in cases:
            with self.subTest(read_id=read_id, separator=separator):
                self.assertEqual(PAIRING.canonical_read_id(read_id, separator), expected)

    def test_sam_mates_of_dot_named_pair_share_the_pair_id(self):
        # bowtie2 keeps .1/.2 in QNAME (it trims only /1 /2).
        self.assertEqual(PAIRING.sam_read_id_and_mate(["Heavy_1691.1", "99"], "."),
                         ("Heavy_1691", "1"))
        self.assertEqual(PAIRING.sam_read_id_and_mate(["Heavy_1691.2", "147"], "."),
                         ("Heavy_1691", "2"))

    def test_reads_extracted_by_pair_id_keep_their_names(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            source = directory / "r1.fasta"
            source.write_text(">Heavy_1.1\nACGT\n>Heavy_2.1\nACGT\n")
            output = directory / "out.fasta"
            written = PAIRING.extract_reads_by_pair_id(
                source, {"Heavy_2"}, output, sequence_format="fasta", mate_separator=".")
            self.assertEqual(written, 1)
            self.assertEqual(output.read_text(), ">Heavy_2.1\nACGT\n")

    @staticmethod
    def pair_records(name1, name2, pos, seq="A" * 150):
        return [[name1, "99", "r16s", str(pos), "42", "150=", "=", str(pos + 200), "350", seq, "*"],
                [name2, "147", "r16s", str(pos + 200), "42", "150=", "=", str(pos), "-350", seq, "*"]]

    @staticmethod
    def write_sam(path, records):
        Path(path).write_text("@HD\tVN:1.0\tSO:queryname\n"
                              + "".join("\t".join(r) + "\n" for r in records))

    def parse_16s(self, sam, out, separator):
        link_16s = importlib.import_module("MarkerMAG.link_16s")
        link_16s.parse_sam16s_worker([str(sam), str(out), 50, 2, {"r16s": 1500}, separator])
        return Path(out).read_text().splitlines()

    def test_linking_sees_both_mates_of_each_naming(self):
        """link_16s.parse_sam16s_worker on one pair named three ways: the same
        record once the mates are matched by the detected naming. Under the
        old /1-/2-only rule, .1/.2 mates were parsed as separate reads."""
        both_mapped = ["p1", "1", "0", "0", "1", "r16s:::101:150=", "r16s:::301:150=",
                       "na", "na", "r16s:150=,150="]
        for label, names, separator, expected in (
                ("shared", ("p1", "p1"), None, 1), ("slash", ("p1/1", "p1/2"), "/", 1),
                ("dot", ("p1.1", "p1.2"), ".", 1), ("dot, old rule", ("p1.1", "p1.2"), "/", 2)):
            with self.subTest(naming=label), tempfile.TemporaryDirectory() as directory:
                sam = Path(directory) / "reads.sam"
                self.write_sam(sam, self.pair_records(*names, 101))
                lines = self.parse_16s(sam, Path(directory) / "out.mp", separator)
                # The only (so also the last) pair is written: it used to be lost.
                self.assertEqual(len(lines), expected)
                if expected == 1:
                    self.assertEqual(lines[0].split("\t"), both_mapped)

    def test_sam_is_split_between_pairs_only(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            records = []
            for number in range(1, 8):
                records += self.pair_records(f"Heavy_{number}.1", f"Heavy_{number}.2", 101)
                records.append(records[-1][:])  # a second alignment of mate 2
            self.write_sam(directory / "reads.sam", records)
            for lines_per_piece in (1, 2, 3, 4, 100):
                with self.subTest(lines_per_piece=lines_per_piece):
                    folder = directory / f"split_{lines_per_piece}"
                    folder.mkdir()
                    pieces = PAIRING.split_sam_by_pair(directory / "reads.sam", folder,
                                                       lines_per_piece, ".")
                    pairs_by_piece = []
                    body = []
                    for piece in pieces:
                        lines = Path(piece).read_text().splitlines()
                        body += lines
                        pairs_by_piece.append({PAIRING.canonical_read_id(l.split("\t")[0], ".")
                                               for l in lines})
                    self.assertEqual(body, ["\t".join(r) for r in records])  # no header, in order
                    for a, b in zip(pairs_by_piece, pairs_by_piece[1:]):
                        self.assertFalse(a & b)  # no pair in two pieces
                    if lines_per_piece == 3:  # 3 records per pair: one pair per piece
                        self.assertEqual([len(p) for p in pairs_by_piece], [1] * 7)

    def test_linking_records_do_not_depend_on_the_number_of_pieces(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            records = []
            for number in range(1, 12):
                records += self.pair_records(f"Heavy_{number}.1", f"Heavy_{number}.2", 100 + 7 * number)
            self.write_sam(directory / "reads.sam", records)
            whole = self.parse_16s(directory / "reads.sam", directory / "whole.mp", ".")
            self.assertEqual(len(whole), 11)  # every pair, the last one included
            for lines_per_piece in (1, 3, 5, 8):
                with self.subTest(lines_per_piece=lines_per_piece):
                    folder = directory / f"split_{lines_per_piece}"
                    folder.mkdir()
                    merged = []
                    for number, piece in enumerate(PAIRING.split_sam_by_pair(
                            directory / "reads.sam", folder, lines_per_piece, ".")):
                        merged += self.parse_16s(piece, folder / f"{number}.mp", ".")
                    self.assertEqual(merged, whole)


class CopyNumberSubsamplingTests(unittest.TestCase):
    """get_cp_num subsamples reads for MAG coverage by fraction: given a
    count, seqtk holds every sampled read in memory (~190 M reads per mate
    for 25% of a full sample)."""

    def test_command_uses_a_fraction(self):
        get_cp_num = importlib.import_module("MarkerMAG.get_cp_num")
        self.assertEqual(get_cp_num.subsample_command("in.fq", 25, "out.fq"),
                         "seqtk sample -s42 in.fq 0.25 > out.fq")
        self.assertEqual(get_cp_num.subsample_command("in.fq", 25, "out.fq", 7),
                         "seqtk sample -s7 in.fq 0.25 > out.fq")

    @unittest.skipUnless(__import__("shutil").which("seqtk"), "seqtk not installed")
    def test_mates_stay_paired(self):
        get_cp_num = importlib.import_module("MarkerMAG.get_cp_num")
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            for mate in (1, 2):
                write_fastq(directory / f"R{mate}.fq", [f"Heavy_{n}.{mate}" for n in range(2000)])
            get_cp_num.subsample_paired_reads(
                str(directory / "R1.fq"), str(directory / "R2.fq"), 25,
                str(directory / "R1_subset.fa"), str(directory / "R2_subset.fa"), 16)
            kept = [[r.id.rsplit(".", 1)[0] for r in SeqIO.parse(str(directory / f"R{mate}_subset.fa"), "fastq")]
                    for mate in (1, 2)]
            self.assertEqual(kept[0], kept[1])
            self.assertTrue(400 < len(kept[0]) < 600, len(kept[0]))


def sam_record(name, flag, contig, pos, cigar):
    return "\t".join([name, str(flag), contig, str(pos), "42", cigar, "=", "1", "0", "*", "*"]) + "\n"


# Reads mapped to MAGs, mates next to each other as bowtie2 writes them;
# MAGs 164 (linked) and 9 (not linked).
MAG_SAM = (
    "@HD\tVN:1.0\tSO:unsorted\n"
    "@SQ\tSN:164___C___c1\tLN:1000\n"
    "@SQ\tSN:164___C___c2\tLN:500\n"
    "@SQ\tSN:9___C___c3\tLN:1000\n"
    "@PG\tID:bowtie2\tPN:bowtie2\n"
    # kept
    + sam_record("p1.1", 99, "164___C___c1", 100, "150=")
    + sam_record("p1.2", 147, "164___C___c1", 300, "150=")
    # mate 2 has 10 mismatches (6.7% > 2%): pair dropped
    + sam_record("p2.1", 99, "164___C___c1", 120, "150=")
    + sam_record("p2.2", 147, "164___C___c1", 320, "70=10X70=")
    # both on the unlinked MAG: kept as a pair, not written
    + sam_record("p3.1", 99, "9___C___c3", 100, "150=")
    + sam_record("p3.2", 147, "9___C___c3", 300, "150=")
    # mates on different MAGs: pair kept, only the linked MAG's mate written
    + sam_record("p4.1", 97, "164___C___c2", 50, "150=")
    + sam_record("p4.2", 145, "9___C___c3", 500, "150=")
    # mate 1 aligned over 20 bp only (< 45): pair dropped
    + sam_record("p5.1", 99, "164___C___c1", 10, "130S20=")
    + sam_record("p5.2", 147, "164___C___c1", 300, "150=")
    # mate 1 clipped inside the contig: pair dropped
    + sam_record("p6.1", 99, "164___C___c1", 200, "10S140=")
    + sam_record("p6.2", 147, "164___C___c1", 400, "150=")
    # mate 1 clipped at the contig start: kept
    + sam_record("p7.1", 99, "164___C___c1", 1, "10S140=")
    + sam_record("p7.2", 147, "164___C___c1", 400, "150=")
    # mate 2 clipped at the contig end: kept
    + sam_record("p8.1", 99, "164___C___c2", 200, "150=")
    + sam_record("p8.2", 147, "164___C___c2", 361, "140=10S")
)


class StreamMagDepthTests(unittest.TestCase):
    """get_cp_num streams the reads-to-MAG alignments (filters, then samtools
    sort and depth for the MAGs with linked 16S) instead of writing SAM files
    and holding every read name: the same depths, far less memory and disk."""

    def setUp(self):
        self.cn = importlib.import_module("MarkerMAG.get_cp_num")
        self.directory = Path(tempfile.mkdtemp())
        self.sam = self.directory / "reads_to_mags.sam"
        self.sam.write_text(MAG_SAM)

    def tearDown(self):
        import shutil
        shutil.rmtree(self.directory)

    def file_path(self):
        """get_cp_num's former steps: remove_high_mismatch, then
        keep_only_both_mapped_reads; alignments of linked MAGs only."""
        filtered, both = self.directory / "filtered.sam", self.directory / "both.sam"
        self.cn.remove_high_mismatch(str(self.sam), 45, 2, str(filtered))
        self.cn.keep_only_both_mapped_reads(str(filtered), str(both), ".")
        return both

    def test_filter_matches_the_file_path(self):
        out = io.StringIO()
        counts = self.cn.filter_mag_alignments(io.StringIO(MAG_SAM), out, 45, 2, ".", {"164"}, "___C___")
        expected = [line for line in self.file_path().read_text().splitlines(keepends=True)
                    if line.startswith("@") or line.split("\t")[2].startswith("164___C___")]
        self.assertEqual(out.getvalue().splitlines(keepends=True), expected)
        names = [line.split("\t")[0] for line in out.getvalue().splitlines() if not line.startswith("@")]
        self.assertEqual(names, ["p1.1", "p1.2", "p4.1", "p7.1", "p7.2", "p8.1", "p8.2"])
        self.assertEqual(counts, {"alignments": 16, "pairs": 8, "pairs_kept": 5, "written": 7})

    def test_linked_mags_from_the_linkages(self):
        linkages = self.directory / "linkages.txt"
        linkages.write_text("MarkerGene\tGenomicSeq\tLinkage\tRound\n16S_a\t164\t84\tRd1\n16S_b\t164\t9\tRd1\n16S_c\t821\t12\tRd2\n")
        self.assertEqual(self.cn.read_linked_mags(str(linkages)), {"164", "821"})

    def fake_bowtie2(self, body):
        bin_dir = self.directory / "bin"
        bin_dir.mkdir(exist_ok=True)
        fake = bin_dir / "fake_bowtie2"
        fake.write_text("#!/bin/sh\n" + body)
        fake.chmod(0o755)
        return [str(fake)]

    def samtools_env(self):
        # samtools from the test's environment
        return mock.patch.dict(os.environ, {"PATH": os.pathsep.join(
            [os.path.dirname(sys.executable), os.environ["PATH"]])})

    def test_stream_gives_samtools_depth_of_the_file_path(self):
        with self.samtools_env():
            if not __import__("shutil").which("samtools"):
                self.skipTest("samtools not installed")
            depth = self.directory / "stream_depth.txt"
            counts = self.cn.stream_mag_depth(self.fake_bowtie2('cat "%s"\n' % self.sam), str(depth),
                                              45, 2, ".", {"164"}, "___C___", str(self.directory / "sort"), 2)
            sorted_sam = self.directory / "sorted.sam"
            subprocess.run(["samtools", "sort", "-O", "sam", "-o", str(sorted_sam), str(self.file_path())], check=True)
            all_depth = subprocess.run(["samtools", "depth", "-a", str(sorted_sam)], check=True,
                                       capture_output=True, text=True).stdout
        expected = [line for line in all_depth.splitlines(keepends=True) if line.startswith("164___C___")]
        self.assertEqual(depth.read_text().splitlines(keepends=True), expected)
        self.assertEqual(len(expected), 1500)  # both contigs of MAG 164, every position
        self.assertEqual(counts["written"], 7)

    def test_stream_failure_stops_the_run(self):
        with self.samtools_env():
            if not __import__("shutil").which("samtools"):
                self.skipTest("samtools not installed")
            with self.assertRaises(SystemExit) as stop:
                self.cn.stream_mag_depth(self.fake_bowtie2("echo index missing >&2; exit 1\n"),
                                         str(self.directory / "depth.txt"), 45, 2, ".", {"164"},
                                         "___C___", str(self.directory / "sort"), 2)
        self.assertIn("bowtie2 (exit status 1)", str(stop.exception))


class SeededReadAssignmentTests(unittest.TestCase):
    """get_cp_num gives each read that maps to several 16S to one of them at
    random. Unseeded, and from a set (whose order changes with each Python
    process), copy numbers changed between runs (Heavy MAG 164: 1.96 or 8.9)."""

    REFS = {"Heavy_subsample_100_274", "Heavy_subsample_100_806", "Heavy_subsample_50_110", "Heavy_subsample_100_897"}

    def setUp(self):
        self.cn = importlib.import_module("MarkerMAG.get_cp_num")

    def test_same_read_same_seed_same_choice_whatever_the_order(self):
        for read in ("Heavy_1.1", "Heavy_2.2", "r3"):
            choices = {self.cn.pick_one_ref(read, refs, 42)
                       for refs in (self.REFS, sorted(self.REFS), sorted(self.REFS, reverse=True))}
            self.assertEqual(len(choices), 1)
            self.assertIn(choices.pop(), self.REFS)

    def test_same_choices_in_separate_processes(self):
        # A new process hashes strings differently (set order changes).
        code = ("from MarkerMAG.get_cp_num import pick_one_ref; "
                "refs = set(%r); print([pick_one_ref('Heavy_%%d.1' %% n, refs, 42) for n in range(200)])" % sorted(self.REFS))
        outputs = {subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True,
                                  cwd=str(REPOSITORY), env={**os.environ, "PYTHONHASHSEED": str(hash_seed)}).stdout
                   for hash_seed in (0, 1, 12345)}
        self.assertEqual(len(outputs), 1)

    def test_seed_changes_the_choices_and_every_16s_is_used(self):
        reads = ["Heavy_%d.1" % n for n in range(400)]
        with_42 = [self.cn.pick_one_ref(r, self.REFS, 42) for r in reads]
        with_7 = [self.cn.pick_one_ref(r, self.REFS, 7) for r in reads]
        self.assertNotEqual(with_42, with_7)
        self.assertEqual(set(with_42), self.REFS)
        self.assertEqual(self.cn.pick_one_ref("r", {"only_one"}, 42), "only_one")


class TmpDirTests(unittest.TestCase):
    """link and get_cp_num put their large working files in -tmp_dir (default
    tmp in their working directory), e.g. node-local disk on a cluster."""

    def setUp(self):
        self.utils = importlib.import_module("MarkerMAG.tmp_utils")

    def test_default_and_given_folder(self):
        with tempfile.TemporaryDirectory() as directory:
            default = self.utils.working_tmp_dir(None, directory)
            self.assertEqual(default, os.path.join(os.path.abspath(directory), "tmp"))
            given = self.utils.working_tmp_dir(os.path.join(directory, "jobfs"), directory)
            self.assertTrue(os.path.isdir(default) and os.path.isdir(given))
            self.assertEqual(self.utils.sort_tmp_prefix(given, "/wd/x/reads_sorted.sam"),
                             os.path.join(given, "reads_sorted.sam.sort_tmp"))
            Path(given, "left").write_text("x")
            self.utils.remove_if_empty(default)
            self.utils.remove_if_empty(given)
            self.assertFalse(os.path.exists(default))
            self.assertTrue(os.path.exists(given))   # not empty: kept

    def test_large_files_and_every_sort_use_the_folder(self):
        for module in ("link_16s.py", "get_cp_num.py"):
            source = (REPOSITORY / "MarkerMAG" / module).read_text()
            sorts = [line for line in source.splitlines()
                     if "'samtools sort" in line and "%" in line]
            self.assertTrue(sorts, module)
            for line in sorts:
                self.assertIn("-T %s", line, module)
                self.assertIn("sort_tmp_prefix(tmp_dir,", line, module)
        link = (REPOSITORY / "MarkerMAG" / "link_16s.py").read_text()
        self.assertIn("reads_file_r1_fasta = '%s/%s.fasta' % (tmp_dir, reads_basename(reads_file_r1))", link)
        self.assertIn("arg_for_cn['tmp_dir']                = tmp_dir", link)


class ReadFormatTests(unittest.TestCase):
    """The copy-number step ran bowtie2 -f on FASTQ reads (link passed the
    original reads, and the seqtk subset of a FASTQ is FASTQ even when named
    .fa): bowtie2 aborted and the run ended in a KeyError much later."""

    def test_format_comes_from_the_content_not_the_name(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            fastq_named_fa = directory / "Heavy_R1_subset.fa"
            write_fastq(fastq_named_fa, ["r1.1"])
            fasta_named_fq = directory / "reads.fq"
            fasta_named_fq.write_text(">r1.1\nACGT\n")
            gzipped = directory / "reads.fastq.gz"
            write_fastq(gzipped, ["r1.1"])
            self.assertEqual(PAIRING.sequence_format_of(fastq_named_fa), "fastq")
            self.assertEqual(PAIRING.bowtie2_reads_option(fastq_named_fa), "-q")
            self.assertEqual(PAIRING.sequence_format_of(fasta_named_fq), "fasta")
            self.assertEqual(PAIRING.bowtie2_reads_option(fasta_named_fq), "-f")
            self.assertEqual(PAIRING.bowtie2_reads_option(gzipped), "-q")

    def test_neither_fasta_nor_fastq_is_an_error(self):
        with tempfile.TemporaryDirectory() as directory:
            for content in ("", "ACGT\n"):
                with self.subTest(content=content):
                    path = Path(directory) / "reads.fa"
                    path.write_text(content)
                    with self.assertRaises(ValueError):
                        PAIRING.bowtie2_reads_option(path)

    def test_copy_number_maps_reads_in_their_own_format(self):
        get_cp_num = (REPOSITORY / "MarkerMAG" / "get_cp_num.py").read_text()
        # reads to 16S: a command string; reads to MAGs: a list (streamed)
        bowtie2_on_reads = [line for line in get_cp_num.splitlines()
                            if "'bowtie2 -x" in line and "-1 %s -2 %s" in line]
        self.assertEqual(len(bowtie2_on_reads), 1)
        self.assertNotIn(" -f ", bowtie2_on_reads[0])
        self.assertIn("reads_option", bowtie2_on_reads[0])
        self.assertIn("'-p', str(num_threads), reads_option", get_cp_num)
        self.assertIn("getting MAG depth failed", get_cp_num)
        self.assertIn("mapping reads to 16S failed", get_cp_num)

    def test_copy_number_reads_depth_of_linked_mags_only(self):
        # samtools depth -a gives a line per base of every MAG (~35 GB for
        # 289 MAGs); loading it all was killed at 64 GB.
        get_cp_num = importlib.import_module("MarkerMAG.get_cp_num")
        with tempfile.TemporaryDirectory() as directory:
            depth_file = Path(directory) / "depth.txt"
            depth_file.write_text(
                "1___C___ctgA\t1\t0\n"
                "1___C___ctgA\t2\t3\n"
                "1___C___ctgB\t1\t5\n"
                "10___C___ctgC\t1\t7\n"   # MAG 10, not MAG 1
                "2___C___ctgD\t1\t9\n")
            self.assertEqual(
                get_cp_num.read_mag_depth(depth_file, {"1"}, "___C___", 100),
                {"1": {"1___C___ctgA": {"1": 0, "2": 3}, "1___C___ctgB": {"1": 5}}})
            # Reads subsampled to 25%: depths are scaled back up.
            self.assertEqual(
                get_cp_num.read_mag_depth(depth_file, {"10", "2"}, "___C___", 25),
                {"10": {"10___C___ctgC": {"1": 28}}, "2": {"2___C___ctgD": {"1": 36}}})
            self.assertEqual(get_cp_num.read_mag_depth(depth_file, set(), "___C___", 25), {})

    def test_link_hands_its_fasta_reads_to_copy_number(self):
        link = (REPOSITORY / "MarkerMAG" / "link_16s.py").read_text()
        self.assertIn("arg_for_cn['r1']                     = reads_file_r1_fasta", link)
        self.assertIn("arg_for_cn['r2']                     = reads_file_r2_fasta", link)

    def test_link_converts_gzipped_reads_to_plain_fasta(self):
        # link went by the extension: Heavy-R1.trim.fastq.gz ends in .gz, so
        # the gzipped FASTQ went to bowtie2 -f and link's FASTA parsers.
        link_16s = importlib.import_module("MarkerMAG.link_16s")
        self.assertEqual(link_16s.reads_basename("/x/Heavy-R1.trim.fastq.gz"), "Heavy-R1.trim")
        self.assertEqual(link_16s.reads_basename("Heavy_R1.fastq"), "Heavy_R1")
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            for name, fmt in (("reads.fastq.gz", "fastq"), ("reads.fa.gz", "fasta")):
                with self.subTest(name=name):
                    reads = directory / name
                    with gzip.open(reads, "wt") as handle:
                        if fmt == "fastq":
                            handle.write("@LH00196:371:8:1101:43425:1048 1:N:0:AACC+AACA\nACGT\n+\nIIII\n")
                        else:
                            handle.write(">LH00196:371:8:1101:43425:1048 1:N:0:AACC+AACA\nACGT\n")
                    out = directory / "out.fasta"
                    link_16s.SeqIO_convert_worker([str(reads), PAIRING.sequence_format_of(reads),
                                                   str(out), "fasta-2line"])
                    # read ID unchanged; the comment is left out of the copy
                    self.assertEqual(out.read_text(), ">LH00196:371:8:1101:43425:1048\nACGT\n")
        link = (REPOSITORY / "MarkerMAG" / "link_16s.py").read_text()
        self.assertIn("r1_format = sequence_format_of(reads_file_r1)", link)
        self.assertIn("if r1_format == 'fastq' or gzipped:", link)


FAKE_BARRNAP ="""#!/usr/bin/env python3
# Like barrnap/nhmmer: the alphabet is guessed from the first sequence, and a
# sequence without all four bases can't be told from protein. Every other
# sequence is reported as a full-length 16S; with FAKE_BARRNAP_SPLIT=<kingdom>,
# that model finds it in two pieces instead. Each call is logged (input, kingdom).
import os, sys
args = sys.argv[1:]
ffn = None
if "-o" in args:
    ffn = args[args.index("-o") + 1]
kingdom = args[args.index("--kingdom") + 1] if "--kingdom" in args else "bac"
fasta = args[-1]
with open(os.environ["FAKE_BARRNAP_CALLS"], "a") as calls:
    calls.write(fasta + " " + kingdom + "\\n")
if os.environ.get("FAKE_BARRNAP_FAIL"):
    sys.stderr.write("[barrnap] ERROR: " + os.environ["FAKE_BARRNAP_FAIL"] + "\\n")
    sys.exit(2)
records, name = [], None
for line in open(fasta):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]
        records.append([name, ""])
    elif line:
        records[-1][1] += line
if not set("ACGT") <= set(records[0][1].upper()):
    sys.stderr.write("[barrnap] ERROR: nhmmer failed to run - Error: Unable to guess alphabet "
                     "for target sequence database file " + fasta + "\\n")
    sys.exit(1)
print("##gff-version 3")
out = open(ffn, "w") if ffn else None
for name, seq in records:
    if set("ACGT") <= set(seq.upper()):
        pieces = [(1, len(seq))]
        if os.environ.get("FAKE_BARRNAP_SPLIT") == kingdom:
            pieces = [(1, len(seq) // 2 - 10), (len(seq) // 2 + 10, len(seq))]
        for start, end in pieces:
            print("\\t".join([name, "barrnap:0.9", "rRNA", str(start), str(end), "0", "+", ".",
                              "Name=16S_rRNA;product=16S ribosomal RNA"]))
            if out:
                out.write(">16S_rRNA::%s:%d-%d(+)\\n%s\\n" % (name, start - 1, end, seq[start - 1:end]))
"""

TELOMERE = "CCCTAA" * 50


class BarrnapTests(unittest.TestCase):
    """A barrnap failure must stop the run, not leave an empty "no 16S" file;
    nhmmer's alphabet guess on a first sequence like (CCCTAA)n is worked around."""

    def setUp(self):
        self.directory = Path(tempfile.mkdtemp())
        bin_dir = self.directory / "bin"
        bin_dir.mkdir()
        barrnap = bin_dir / "barrnap"
        barrnap.write_text(FAKE_BARRNAP)
        barrnap.chmod(0o755)
        self.calls = self.directory / "calls.txt"
        self.env = mock.patch.dict(os.environ, {
            "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
            "FAKE_BARRNAP_CALLS": str(self.calls)})
        self.env.start()
        self.utils = importlib.import_module("MarkerMAG.barrnap_utils")
        self.polish = importlib.import_module("MarkerMAG.polish_16s")

    def tearDown(self):
        self.env.stop()
        import shutil
        shutil.rmtree(self.directory)

    def write(self, name, records):
        path = self.directory / name
        path.write_text("".join(f">{n}\n{s}\n" for n, s in records))
        return path

    def calls_made(self):
        return self.calls.read_text().splitlines() if self.calls.exists() else []

    def test_alphabet_error_is_worked_around_with_ids_unchanged(self):
        fasta = self.write("in.fasta", [("Bulk_1_6", TELOMERE), ("Bulk_5_12", "ACGT" * 100),
                                        ("Bulk_5_239", "AACCGGTT" * 100)])
        gff = self.directory / "out.gff"
        self.utils.run_barrnap(str(fasta), str(gff), str(self.directory / "out.log"))
        names = [l.split("\t")[0] for l in gff.read_text().splitlines() if not l.startswith("#")]
        self.assertEqual(sorted(names), ["Bulk_5_12", "Bulk_5_239"])
        # each model: failed, then the reordered copy
        self.assertEqual([c.split()[1] for c in self.calls_made()], ["bac", "bac", "arc", "arc"])
        self.assertEqual(sorted(p.name for p in self.directory.iterdir()),
                         ["bin", "calls.txt", "in.fasta", "out.gff", "out.log"])  # no leftovers

    def test_input_barrnap_reads_is_not_rewritten_when_it_works(self):
        fasta = self.write("in.fasta", [("a", "ACGT" * 100), ("b", TELOMERE)])
        self.utils.run_barrnap(str(fasta), str(self.directory / "o.gff"), str(self.directory / "o.log"))
        self.assertEqual(self.calls_made(), [f"{fasta} bac", f"{fasta} arc"])

    def test_other_barrnap_failures_are_errors(self):
        fasta = self.write("in.fasta", [("a", "ACGT" * 100)])
        with mock.patch.dict(os.environ, {"FAKE_BARRNAP_FAIL": "something broke"}):
            with self.assertRaisesRegex(RuntimeError, "barrnap failed on .*exit status 2.*something broke"):
                self.utils.run_barrnap(str(fasta), str(self.directory / "o.gff"),
                                       str(self.directory / "o.log"))
            error = self.utils.barrnap_worker((str(fasta), str(self.directory / "o.gff"),
                                               str(self.directory / "o.log"), None))
            self.assertIn("something broke", error)

    def test_only_unusable_sequences_is_still_an_error(self):
        fasta = self.write("in.fasta", [("t", TELOMERE)])
        with self.assertRaisesRegex(RuntimeError, "Unable to guess alphabet"):
            self.utils.run_barrnap(str(fasta), str(self.directory / "o.gff"), str(self.directory / "o.log"))

    def test_both_models_and_the_whole_gene_is_kept_over_its_pieces(self):
        seq = "ACGT" * 375  # 1500 bp
        fasta = self.write("in.fasta", [("b", seq), ("a", "TGCA" * 300)])
        gff, ffn = self.directory / "o.gff", self.directory / "o.ffn"
        for split, kingdom in (("bac", "arc"), ("arc", "bac")):
            with self.subTest(split=split), mock.patch.dict(os.environ, {"FAKE_BARRNAP_SPLIT": split}):
                self.utils.run_barrnap(str(fasta), str(gff), str(self.directory / "o.log"), ffn_out=str(ffn))
                lines = [l.split("\t") for l in gff.read_text().splitlines() if not l.startswith("#")]
                # one call per sequence, the whole gene, in the input's order
                self.assertEqual([(l[0], l[3], l[4], l[8].split(";")[-1]) for l in lines],
                                 [("b", "1", "1500", "kingdom=" + kingdom),
                                  ("a", "1", "1200", "kingdom=" + kingdom)])
                self.assertEqual([(r.id, str(r.seq)) for r in SeqIO.parse(str(ffn), "fasta")],
                                 [("16S_rRNA::b:0-1500(+)", seq), ("16S_rRNA::a:0-1200(+)", "TGCA" * 300)])
                log = (self.directory / "o.log").read_text()
                self.assertIn("## barrnap --kingdom bac", log)
                self.assertIn("## barrnap --kingdom arc", log)
        # no per-model files left
        self.assertEqual(sorted(p.name for p in self.directory.iterdir() if p.name.startswith("o.")),
                         ["o.ffn", "o.gff", "o.log"])

    def test_on_a_tie_the_bacterial_call(self):
        fasta = self.write("in.fasta", [("a", "ACGT" * 300)])
        gff = self.directory / "o.gff"
        self.utils.run_barrnap(str(fasta), str(gff), str(self.directory / "o.log"))
        lines = [l for l in gff.read_text().splitlines() if not l.startswith("#")]
        self.assertEqual(len(lines), 1)
        self.assertTrue(lines[0].endswith(";kingdom=bac"))

    def test_longest_calls(self):
        def call(seq, start, end, name="16S_rRNA", strand="+"):
            return [seq, "barrnap:0.9", "rRNA", str(start), str(end), "0", strand, ".",
                    "Name=%s;product=x" % name]
        bac = [call("s", 1, 700), call("s", 800, 1500), call("s", 3000, 5900, "23S_rRNA"),
               call("t", 100, 1600), call("u", 1, 900),
               call("v", 2, 664), call("v", 665, 1307),          # all_sel Heavy_subsample_25_342
               call("w", 1, 1440), call("x", 1, 700), call("x", 701, 1400)]
        arc = [call("s", 1, 1500), call("s", 3000, 5000, "23S_rRNA"),
               call("t", 100, 1600, strand="-"), call("u", 2000, 3500),
               call("v", 2, 666), call("w", 1, 700), call("w", 690, 1450),
               call("x", 1, 1400), call("s", 5800, 5898, "5_8S_rRNA")]
        kept = sorted((k, c[0], c[3], c[4], c[8].split(";")[0]) for k, c in
                      self.utils.longest_calls([("bac", bac), ("arc", arc)]))
        self.assertEqual(kept, [
            ("arc", "s", "1", "1500", "Name=16S_rRNA"),     # one call over two pieces
            ("arc", "u", "2000", "3500", "Name=16S_rRNA"),  # apart: both kept
            ("arc", "w", "1", "700", "Name=16S_rRNA"),      # two pieces covering more (1450 bp)
            ("arc", "w", "690", "1450", "Name=16S_rRNA"),   #   than one call (1440 bp)
            ("arc", "x", "1", "1400", "Name=16S_rRNA"),     # same cover: fewer calls
            ("bac", "s", "3000", "5900", "Name=23S_rRNA"),  # each rRNA on its own; no 5.8S
            ("bac", "t", "100", "1600", "Name=16S_rRNA"),   # tie: bac
            ("bac", "u", "1", "900", "Name=16S_rRNA"),
            ("bac", "v", "2", "664", "Name=16S_rRNA"),      # pieces covering 1306 bp, not
            ("bac", "v", "665", "1307", "Name=16S_rRNA"),   #   the other model's 665 bp
        ])
        self.assertEqual(self.utils.covered([(1, 700), (690, 1450), (2000, 2009)]), 1460)

    @unittest.skipUnless(shutil.which("barrnap"), "barrnap not installed")
    def test_real_barrnap_on_an_archaeal_16s(self):
        # Archaeal 16S (SILVA AB364919, 1642 bp) that the bacterial model finds
        # only about half of (849 bp); the archaeal model, 1638 bp.
        self.env.stop()
        try:
            silva = Path(importlib.import_module("MarkerMAG").__file__).parent / "SILVA_16S_order.fasta"
            record = next(r for r in SeqIO.parse(str(silva), "fasta") if r.id == "AB364919.1.1642")
            fasta = self.write("arc.fasta", [(record.id, str(record.seq).upper().replace("U", "T"))])
            gff = self.directory / "arc.gff"
            self.utils.run_barrnap(str(fasta), str(gff), str(self.directory / "arc.log"))
            calls = [l.split("\t") for l in gff.read_text().splitlines()
                     if not l.startswith("#") and "Name=16S_rRNA" in l]
            self.assertEqual(len(calls), 1)
            self.assertGreater(int(calls[0][4]) - int(calls[0][3]) + 1, 1500)
            self.assertTrue(calls[0][8].endswith("kingdom=arc"))
        finally:
            self.env.start()

    def test_polish_16s_keeps_the_16s_behind_a_telomeric_scaffold(self):
        fasta = self.write("Bulk_16S_clustered.fasta",
                           [("Bulk_subsample_1_6", TELOMERE), ("Bulk_subsample_5_12", "ACGT" * 100)])
        out = self.directory / "Bulk_16S_polished.fasta"
        with mock.patch("sys.stdout", io.StringIO()):
            self.polish.polish_16s({"in": str(fasta), "out": str(out)})
        self.assertEqual(out.read_text(), ">Bulk_subsample_5_12\n" + "ACGT" * 100 + "\n")

    def test_polish_16s_stops_when_barrnap_fails(self):
        fasta = self.write("in.fasta", [("a", "ACGT" * 100)])
        with mock.patch.dict(os.environ, {"FAKE_BARRNAP_FAIL": "something broke"}):
            with self.assertRaises(SystemExit) as stop:
                self.polish.polish_16s({"in": str(fasta), "out": str(self.directory / "o.fasta")})
        self.assertIn("something broke", str(stop.exception))

    # link's 16S quality control: every sequence is saved before the length
    # filter, then the filtered set is written as before.
    def qc(self, records, no_polish, min_len=1200):
        link_16s = importlib.import_module("MarkerMAG.link_16s")
        fasta = self.write("in.fasta", records)
        kept, every = self.directory / "kept.fasta", self.directory / "all.fasta"
        link_16s.qc_16s(str(fasta), str(kept), None, None, None, no_polish, min_len, True, 99,
                        file_out_all=str(every))
        read = lambda path: [(r.id, str(r.seq)) for r in SeqIO.parse(str(path), "fasta")]
        return read(kept), read(every)

    def test_qc_saves_every_sequence_then_the_filtered_ones(self):
        records = [("long1", "ACGT" * 350), ("short", "ACGT" * 200), ("long2", "TGCA" * 310)]
        kept, every = self.qc(records, no_polish=True)
        self.assertEqual(every, records)
        self.assertEqual(kept, [records[0], records[2]])

    def test_qc_with_polishing_saves_every_16s_barrnap_found(self):
        records = [("long1", "ACGT" * 350), ("short", "ACGT" * 200), ("telomere", TELOMERE)]
        kept, every = self.qc(records, no_polish=False)
        self.assertEqual(every, records[:2])  # the fake barrnap finds no 16S in the telomere
        self.assertEqual(kept, records[:1])

    def test_qc_with_nothing_long_enough_is_an_error(self):
        with self.assertRaises(SystemExit) as stop:
            self.qc([("short", "ACGT" * 200)], no_polish=True)
        self.assertIn("at least 1200 bp", str(stop.exception))
        self.assertTrue((self.directory / "all.fasta").exists())


class GcBiasRrnaWindowsTests(unittest.TestCase):
    """MAG depth and GC bias leave out the windows on rRNA genes (MarkerMAG
    compared str positions with int ones, so it kept them)."""

    def setUp(self):
        import random
        self.cn = importlib.import_module("MarkerMAG.get_cp_num")
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary.name)
        rng = random.Random(3)
        self.contig = "m1___C___c1"
        self.seq = "".join(rng.choice("ACGT") for _ in range(2000))
        # 10x everywhere but the rRNA gene (801-1200), at 1000x
        self.depth = {self.contig: {str(pos): (1000 if 801 <= pos <= 1200 else 10) for pos in range(1, 2001)}}
        self.gff = self.directory / "combined_barrnap.gff"
        self.gff.write_text(
            "##gff-version 3\n"
            f"{self.contig}\tbarrnap:0.9\trRNA\t801\t1200\t0\t+\t.\tName=16S_rRNA;product=16S ribosomal RNA\n")

    def tearDown(self):
        self.temporary.cleanup()

    def gc_bias(self, regions_to_ignore):
        """(MAG depth, {GC: coverage}) from get_mag_gc_bias_worker."""
        txt = self.directory / "m1_GC_bias.txt"
        depth_gc = self.directory / "m1_depth_GC.txt"
        with mock.patch.object(self.cn, "plot_gc_bias"):
            self.cn.get_mag_gc_bias_worker([
                "m1", {self.contig}, self.depth, {self.contig: self.seq}, {self.contig: len(self.seq)},
                0, regions_to_ignore, 0, 100, {"m1": 50.0}, {"m1": [55.0]},
                str(txt), str(self.directory / "m1_GC_bias.png"), str(depth_gc)])
        mag_depth = float(depth_gc.read_text().split("\t")[1])
        coverage = {int(line.split("\t")[0]): float(line.split("\t")[1])
                    for line in txt.read_text().splitlines()[1:]}
        return mag_depth, coverage

    def test_regions_from_barrnap(self):
        regions = self.cn.read_regions_to_ignore(str(self.gff), "___C___", 100)
        self.assertEqual(regions, {"m1": {self.contig: set(range(701, 1201))}})

    def test_windows_on_rrna_genes_are_left_out(self):
        regions = self.cn.read_regions_to_ignore(str(self.gff), "___C___", 100)["m1"]
        mag_depth, coverage = self.gc_bias(regions)
        self.assertEqual(mag_depth, 10.0)
        self.assertEqual(set(coverage.values()), {10.0})
        # with nothing left out, the rRNA gene's depth gets in
        mag_depth_all, coverage_all = self.gc_bias({})
        self.assertGreater(mag_depth_all, 100)
        self.assertGreater(max(coverage_all.values()), 10.0)


class Round2VisualizationTests(unittest.TestCase):
    """link drew a read folder (~6 files) for every round-2 candidate and then
    copied the final linkages' ones to <p>_linkage_visualization_rd2; on the
    all_sel data that went past scratch's inode quota. Now only the final
    linkages' candidates are drawn: the published folders are unchanged."""

    CONN = "___Mini___"

    def setUp(self):
        self.link = importlib.import_module("MarkerMAG.link_16s")
        # mini-assemblies and the MAG each is assigned to (and its contig)
        self.mini_to_ctg = {"n1": "bin_1___C___c1_l", "n2": "bin_1___C___c2_r",
                            "n3": "bin_17___C___c9_l", "n4": "bin_2___C___c5_r"}
        self.mini_to_mag = {m: c.split("___C___")[0] for m, c in self.mini_to_ctg.items()}
        # mini-to-contig candidates with >= 3 reads: n1 also to a contig it
        # is not assigned to (never drawn)
        self.min3 = {f"n1{self.CONN}bin_1___C___c1_l", f"n1{self.CONN}bin_1___C___c3_r",
                     f"n2{self.CONN}bin_1___C___c2_r", f"n3{self.CONN}bin_17___C___c9_l",
                     f"n4{self.CONN}bin_2___C___c5_r"}
        # mini-to-16S links past the read checks
        self.passed = {f"n1{self.CONN}s1", f"n1{self.CONN}s2",   # n1: two 16S, both final to bin_1
                       f"n2{self.CONN}s3",                       # s3 is not final
                       f"n3{self.CONN}s4",                       # bin_17: a name bin_1 prefixes
                       f"n4{self.CONN}s1"}                       # s1 is final to bin_1, n4 is bin_2's
        self.final = {"s1": "bin_1", "s2": "bin_1", "s4": "bin_17"}

    def draw(self, wd, keys_16s=None, minis=None):
        """Draw as link's two loops do (all candidates when no selection)."""
        to_16s, to_ctg = Path(wd, "vis_folder_mini_to_16S"), Path(wd, "vis_folder_mini_to_ctg")
        to_16s.mkdir(parents=True)
        to_ctg.mkdir()
        for key in sorted(self.min3):
            mini, ctg = key.split(self.CONN)
            if minis is not None and mini not in minis:
                continue
            if self.mini_to_ctg.get(mini) == ctg:
                folder = to_ctg / key.replace(self.CONN, "___").replace("___C___", "___")
                folder.mkdir()
                (folder / (folder.name + "_cbd.fa")).write_text(f">{key}\n")
        for key in sorted(self.passed):
            if keys_16s is not None and key not in keys_16s:
                continue
            mini = key.split(self.CONN)[0]
            if self.mini_to_mag.get(mini) is not None:
                folder = to_16s / key.replace(self.CONN, "___")
                folder.mkdir()
                (folder / (folder.name + "_R1.fa")).write_text(f">{key}\n")
        return str(to_16s), str(to_ctg)

    def tree(self, root):
        return sorted((str(p.relative_to(root)), p.read_text() if p.is_file() else None)
                      for p in Path(root).rglob("*"))

    def test_selection_is_the_final_linkages_candidates(self):
        keys, minis = self.link.rd2_vis_selection(self.final, self.mini_to_mag, self.passed, self.CONN)
        self.assertEqual(keys, {f"n1{self.CONN}s1", f"n1{self.CONN}s2", f"n3{self.CONN}s4"})
        self.assertEqual(minis, {"n1", "n3"})

    def test_published_folders_unchanged(self):
        with tempfile.TemporaryDirectory() as tmp:
            old = Path(tmp, "old")
            self.link.organize_rd2_vis(str(old / "vis_rd2"), *self.draw(old), self.final, self.mini_to_mag)
            keys, minis = self.link.rd2_vis_selection(self.final, self.mini_to_mag, self.passed, self.CONN)
            new = Path(tmp, "new")
            drawn_16s, drawn_ctg = self.draw(new, keys, minis)
            self.link.organize_rd2_vis(str(new / "vis_rd2"), drawn_16s, drawn_ctg, self.final, self.mini_to_mag)
            self.assertEqual(self.tree(new / "vis_rd2"), self.tree(old / "vis_rd2"))
            self.assertIn(("s1___bin_1/n1___bin_1___c1_l/n1___bin_1___c1_l_cbd.fa",
                           f">n1{self.CONN}bin_1___C___c1_l\n"), self.tree(new / "vis_rd2"))
            self.assertIn(("s4___bin_17/n3___bin_17___c9_l", None), self.tree(new / "vis_rd2"))
            # 3 of the 5 mini-to-16S and 2 of the 4 mini-to-contig candidates
            self.assertEqual(len(os.listdir(drawn_16s)), 3)
            self.assertEqual(len(os.listdir(drawn_ctg)), 2)
            self.assertEqual(len(os.listdir(Path(old, "vis_folder_mini_to_16S"))), 5)
            self.assertEqual(len(os.listdir(Path(old, "vis_folder_mini_to_ctg"))), 4)

    def test_final_linkages_read_from_the_filtered_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp, "stats_GapFilling_gnm_filtered.txt")
            table.write_text("MarkerGene,GenomicSeq,Number\n"
                             "MarkerGene__s1,GenomicSeq__bin_1,12\nMarkerGene__s4,GenomicSeq__bin_17,9\n")
            self.assertEqual(self.link.read_rd2_final_linkages(str(table)), {"s1": "bin_1", "s4": "bin_17"})

    def test_link_draws_the_selection_and_removes_the_drawing_folders(self):
        source = (REPOSITORY / "MarkerMAG" / "link_16s.py").read_text()
        self.assertIn("if vis_all is False and mini_id not in rd2_vis_minis:", source)
        self.assertIn("if vis_all is False and marker_to_mini not in rd2_vis_keys_mini_to_16s:", source)
        self.assertIn("if keep_tmp is False and vis_all is False:\n"
                      "                shutil.rmtree(mafft_seq_folder_mini_to_ctg, ignore_errors=True)\n"
                      "                shutil.rmtree(mafft_seq_folder_mini_to_16s, ignore_errors=True)", source)
        organize = source[source.index("def organize_rd2_vis"):source.index("def linkage_vis_worker")]
        self.assertNotIn("cp -r", organize)


class LinkCandidatesTests(unittest.TestCase):
    """markermag_link_candidates.py: what became of every candidate linkage."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary.name)
        wd = self.directory / "S_MarkerMAG_wd"
        (wd / "S_rd1_wd").mkdir(parents=True)
        (wd / "S_rd2_wd").mkdir()
        import random
        self.random = random.Random(7)
        seqs = {n: self.random_seq(1300) for n in "abcde"}
        self.seqs = seqs
        (wd / "S_unpolished_min1200bp.fasta").write_text(
            "".join(f">{n}\n{s}\n" for n, s in seqs.items()))
        (wd / "S_unpolished_all.fasta").write_text(
            "".join(f">{n}\n{s}\n" for n, s in seqs.items()) + ">short\nACGT\n")
        (wd / "S_linkages_by_genome.txt").write_text(
            "MarkerGene\tGenomicSeq\tLinkage\tRound\na\tm1\t50\tRd1\nd\tm4\t12\tRd2\n")
        (wd / "S_rd1_wd" / "S_stats_combined.txt").write_text(
            "MarkerGene,GenomicSeq,Number\n"
            "MarkerGene__a,GenomicSeq__m1,50\n"
            "MarkerGene__a,GenomicSeq__m2,30\n"   # the 16S went to m1
            "MarkerGene__b,GenomicSeq__m1,20\n"   # m1 took another 16S
            "MarkerGene__b,GenomicSeq__m3,5\n")   # below -min_link 9
        (wd / "S_rd1_wd" / "S_linkages_QC.txt").write_text(
            "Marker\tContig\tLinkages\n"
            "a\tm1___C___c1\t30\na\tm1___C___c2\t20\n"
            "c\tm5___C___c7\t4\nc\tm5___C___c8\t3\n")  # c: read checks failed
        (wd / "S_rd2_wd" / "stats_GapFilling_gnm.txt").write_text(
            "MarkerGene,GenomicSeq,Number\nMarkerGene__d,GenomicSeq__m4,12\n")
        self.wd = wd
        self.script = load_script("markermag_link_candidates")

    def tearDown(self):
        self.temporary.cleanup()

    def random_seq(self, length):
        return "".join(self.random.choice("ACGT") for _ in range(length))

    def mutate(self, seq, every):
        """seq with one substitution every `every` bp."""
        other = {"A": "C", "C": "G", "G": "T", "T": "A"}
        return "".join(other[b] if i % every == 0 else b for i, b in enumerate(seq))

    def write_mags(self, own_a, own_d, m1_contig_len=12000, m4_contig_len=6000):
        """m1 carries own_a (+ strand), m4 own_d (- strand); link's barrnap gff."""
        mags = self.directory / "mags"
        mags.mkdir(exist_ok=True)
        c1 = self.random_seq(2000) + own_a
        c1 += self.random_seq(m1_contig_len - len(c1))
        rc = own_d[::-1].translate(str.maketrans("ACGT", "TGCA"))
        c5 = self.random_seq(1000) + rc
        c5 += self.random_seq(m4_contig_len - len(c5))
        (mags / "m1.fa").write_text(f">c0\n{self.random_seq(500)}\n>c1\n{c1}\n")
        (mags / "m4.fa").write_text(f">c5\n{c5}\n")
        gff = self.directory / "combined_barrnap.gff"
        gff.write_text(
            "##gff-version 3\n"
            f"m1___C___c1\tbarrnap\trRNA\t2001\t{2000 + len(own_a)}\t0\t+\t.\tName=16S_rRNA;product=16S\n"
            f"m4___C___c5\tbarrnap\trRNA\t1001\t{1000 + len(own_d)}\t0\t-\t.\tName=16S_rRNA;product=16S\n"
            "m1___C___c0\tbarrnap\trRNA\t1\t100\t0\t+\t.\tName=5S_rRNA;product=5S\n")
        return ["--mag_gff", str(gff), "--mag_dir", str(mags), "--mag_ext", "fa"]

    def run_script(self, *extra):
        with working_directory(self.directory), mock.patch("sys.stdout", io.StringIO()):
            self.script.main(["--prefix", "S", "--min_link", "9", *extra])

    def table(self, name):
        lines = (self.directory / name).read_text().splitlines()
        header = lines[0].split("\t")
        return [dict(zip(header, line.split("\t"))) for line in lines[1:]]

    def test_status_of_every_candidate(self):
        self.run_script("--wd", str(self.wd))
        status = {(r["16S"], r["MAG"], r["Round"]): (r["Reads"], r["Status"])
                  for r in self.table("S_linkage_candidates.tsv")}
        self.assertEqual(status, {
            ("a", "m1", "Rd1"): ("50", "linked"),
            ("a", "m2", "Rd1"): ("30", "16S_linked_to_other_MAG"),
            ("b", "m1", "Rd1"): ("20", "MAG_linked_to_other_16S"),
            ("b", "m3", "Rd1"): ("5", "below_min_link"),
            ("c", "m5", "Rd1"): ("7", "failed_QC"),   # summed over its contigs
            ("d", "m4", "Rd2"): ("12", "linked"),
        })

    def test_status_and_sequences_of_every_16s(self):
        self.run_script("--wd", str(self.wd))
        status = {r["16S"]: r["Status"] for r in self.table("S_16S_status.tsv")}
        self.assertEqual(status, {"a": "linked", "b": "near_miss", "c": "failed_QC_only",
                                  "d": "linked", "e": "no_candidate", "short": "below_min_len"})
        best_b = next(r for r in self.table("S_16S_status.tsv") if r["16S"] == "b")
        self.assertEqual((best_b["Best_candidate_MAG"], best_b["Best_candidate_reads"]), ("m1", "20"))
        near = list(SeqIO.parse(self.directory / "S_16S_near_miss.fasta", "fasta"))
        self.assertEqual([r.id for r in near], ["b", "c"])
        self.assertEqual(str(near[0].seq), self.seqs["b"])
        self.assertIn("status=near_miss best=m1(20,Rd1,MAG_linked_to_other_16S)", near[0].description)
        linked = list(SeqIO.parse(self.directory / "S_16S_linked.fasta", "fasta"))
        self.assertEqual([(r.id, r.description.split(" ", 1)[1]) for r in linked],
                         [("a", "MAG=m1(50,Rd1)"), ("d", "MAG=m4(12,Rd2)")])

    def test_explicit_files_without_round_2_or_all_16s(self):
        rd1 = self.wd / "S_rd1_wd"
        self.run_script("--linkages", str(self.wd / "S_linkages_by_genome.txt"),
                        "--qc_16s", str(self.wd / "S_unpolished_min1200bp.fasta"),
                        "--stats_combined", str(rd1 / "S_stats_combined.txt"),
                        "--linkages_qc", str(rd1 / "S_linkages_QC.txt"))
        rounds = {r["Round"] for r in self.table("S_linkage_candidates.tsv")}
        self.assertEqual(rounds, {"Rd1"})
        status = {r["16S"]: r["Status"] for r in self.table("S_16S_status.tsv")}
        self.assertNotIn("short", status)
        self.assertEqual(status["d"], "linked")

    def test_multi_mag_warning_for_any_16s(self):
        self.run_script("--wd", str(self.wd))
        warnings = {r["16S"]: (r["MAGs_matching"], r["Warnings"]) for r in self.table("S_16S_status.tsv")}
        # a: m1 and m2; b: m1 and m3 (below -min_link, but past the read
        # checks); c: only failed the read checks; d: m4 only.
        self.assertEqual(warnings["a"], ("2", "multi_MAG(2)"))
        self.assertEqual(warnings["b"], ("2", "multi_MAG(2)"))
        self.assertEqual(warnings["c"], ("0", "-"))
        self.assertEqual(warnings["d"], ("1", "-"))
        linkage = {r["16S"]: r for r in self.table("S_linkage_warnings.tsv")}
        self.assertEqual(linkage["a"]["Warnings"], "multi_MAG(2)")
        self.assertEqual(linkage["a"]["Other_MAGs(reads,round,status)"], "m2(30,Rd1,16S_linked_to_other_MAG)")
        self.assertEqual(linkage["a"]["MAG_own_16S"], "-")   # no --mag_gff

    @unittest.skipUnless(subprocess.run(["sh", "-c", "command -v blastn"], capture_output=True).returncode == 0,
                         "blastn not installed")
    def test_divergent_from_mags_own_16s_on_long_contig(self):
        # m1's own 16S is 1 substitution in 12 bp (~92%) from the linked a, on a
        # 12 kb contig: warning. m4's is as divergent from d, on a 6 kb contig:
        # a note only.
        options = self.write_mags(self.mutate(self.seqs["a"], 12), self.mutate(self.seqs["d"], 12))
        self.run_script("--wd", str(self.wd), *options)
        linkage = {r["16S"]: r for r in self.table("S_linkage_warnings.tsv")}
        self.assertEqual(linkage["a"]["Warnings"], "multi_MAG(2),divergent_from_MAG_16S")
        self.assertEqual(linkage["a"]["MAG_own_16S"], "c1:2001-3300")
        self.assertEqual(linkage["a"]["MAG_own_16S_contig_len"], "12000")
        self.assertTrue(linkage["a"]["Identity_to_MAG_own_16S(aligned_bp)"].startswith("91."))
        self.assertEqual(linkage["d"]["Warnings"], "-")
        self.assertIn("only on contigs under 10000 bp", linkage["d"]["Note"])
        status = {r["16S"]: r["Warnings"] for r in self.table("S_16S_status.tsv")}
        self.assertEqual(status["a"], "multi_MAG(2),divergent_from_MAG_16S")
        # a shorter contig threshold makes m4's 16S count
        self.run_script("--wd", str(self.wd), *options, "--own_16s_min_ctg_len", "5000")
        linkage = {r["16S"]: r for r in self.table("S_linkage_warnings.tsv")}
        self.assertEqual(linkage["d"]["Warnings"], "divergent_from_MAG_16S")

    @unittest.skipUnless(subprocess.run(["sh", "-c", "command -v blastn"], capture_output=True).returncode == 0,
                         "blastn not installed")
    def test_no_warning_when_linked_16s_is_the_mags_own(self):
        # m1 carries a (one difference: 99.9%); m4 carries d on the - strand.
        options = self.write_mags(self.mutate(self.seqs["a"], 1300), self.seqs["d"], m4_contig_len=20000)
        self.run_script("--wd", str(self.wd), *options)
        linkage = {r["16S"]: r for r in self.table("S_linkage_warnings.tsv")}
        self.assertEqual(linkage["a"]["Warnings"], "multi_MAG(2)")
        self.assertEqual(linkage["d"]["Warnings"], "-")
        self.assertEqual(linkage["d"]["Identity_to_MAG_own_16S(aligned_bp)"], "100.0(1300)")

    def write_tablet(self, rnd, marker, mag, sub, cbd_header=None, cbd_seq="", reads=()):
        """A Tablet folder of link's for one contig (or mini-assembly) of a linkage."""
        folder = self.wd / f"S_linkage_visualization_{rnd}" / f"{marker}___{mag}" / sub
        folder.mkdir(parents=True)
        if cbd_header:
            (folder / f"{sub}_cbd.fa").write_text(f">{cbd_header}\n{cbd_seq}\n")
        (folder / f"{sub}_R1.fa").write_text("".join(f">r{i}.1\n{r1}\n" for i, (r1, _) in enumerate(reads)))
        (folder / f"{sub}_R2.fa").write_text("".join(f">r{i}.2\n{r2}\n" for i, (_, r2) in enumerate(reads)))

    def test_16s_joined_to_its_contig_and_mags_with_16s(self):
        # a (round 1) joins m1's c1, whose right end holds a's first 60 bp; d
        # (round 2) has no Tablet folder: not placed, added to m4 as a record.
        flank = self.random_seq(3000)
        mags = self.directory / "mags"
        mags.mkdir()
        (mags / "m1.fa").write_text(f">c0 first\n{self.random_seq(500)}\n>c1\n{flank + self.seqs['a'][:60]}\n")
        (mags / "m4.fa").write_text(f">c5\n{self.random_seq(800)}\n")
        self.write_tablet("rd1", "a", "m1", "a___m1___c1", "MAG_NNN_Marker", "ACGT")
        self.run_script("--wd", str(self.wd), "--mag_dir", str(mags), "--mag_ext", "fa")
        rows = {r["16S"]: r for r in self.table("S_16S_scaffolds.tsv")}
        self.assertEqual((rows["a"]["Placement"], rows["a"]["Scaffold"], rows["a"]["Layout"]),
                         ("scaffolded", "c1_with_a", "c1(+)|16S(+)"))
        self.assertEqual(rows["a"]["Joins"], "overlap 60 bp (100.0%)")
        self.assertEqual(rows["a"]["Trusted"], "no")          # multi_MAG(2)
        self.assertEqual(rows["d"]["Placement"], "unplaced")
        m1 = {r.id: (r.description, str(r.seq)) for r in
              SeqIO.parse(self.directory / "S_MAGs_with_16S" / "all" / "m1.fa", "fasta")}
        self.assertEqual(set(m1), {"c0", "c1_with_a"})
        self.assertEqual(m1["c0"][0], "c0 first")              # other records as they were
        self.assertEqual(m1["c1_with_a"][1], flank + self.seqs["a"])
        m4 = [r.id for r in SeqIO.parse(self.directory / "S_MAGs_with_16S" / "all" / "m4.fa", "fasta")]
        self.assertEqual(m4, ["c5", "d"])
        self.assertEqual(os.listdir(self.directory / "S_MAGs_with_16S" / "trusted"), [])
        linkage = {r["16S"]: r for r in self.table("S_linkage_warnings.tsv")}
        self.assertEqual((linkage["a"]["Placement"], linkage["a"]["Scaffolds"], linkage["a"]["Trusted"]),
                         ("scaffolded", "c1_with_a", "no"))
        status = {r["16S"]: r for r in self.table("S_16S_status.tsv")}
        self.assertEqual((status["a"]["Placement"], status["a"]["Trusted"]), ("m1:scaffolded", "m1:no"))
        self.assertEqual(status["b"]["Placement"], "-")

    @unittest.skipUnless(subprocess.run(["sh", "-c", "command -v blastn"], capture_output=True).returncode == 0,
                         "blastn not installed")
    def test_internal_link_on_a_contig_without_16s(self):
        # m1 carries a (99.9%) on c1; c0 has only a 5S. link's Tablet folder
        # for a has no joined (cbd) file: nothing to join.
        options = self.write_mags(self.mutate(self.seqs["a"], 1300), self.seqs["d"], m4_contig_len=20000)
        qc = self.wd / "S_rd1_wd" / "S_linkages_QC.txt"
        header = ("Marker\tContig\tLinkages\tLinked_to_16s_end(num pct)\tLinked_to_ctg_end(num pct)\t"
                  "short_cigar_pct_16s\tshort_cigar_pct_ctg\tmatched_len_marker\tmatched_len_contig\n")
        for contig, ctg_end, warned in (("c0", "False(0 0.0)", True),    # reads only inside, no 16S
                                         ("c0", "True(20 40.0)", False),  # reads at the end (short contig)
                                         ("c1", "False(0 0.0)", False)):  # inside the contig's own 16S
            with self.subTest(contig=contig, ctg_end=ctg_end):
                qc.write_text(header + f"a\tm1___C___{contig}\t50\tTrue(10 20.0)\t{ctg_end}\t"
                                       "5.0\t5.0\t1200bp\t1300bp\n")
                vis = self.wd / "S_linkage_visualization_rd1"
                if vis.exists():
                    shutil.rmtree(vis)
                self.write_tablet("rd1", "a", "m1", f"a___m1___{contig}")
                self.run_script("--wd", str(self.wd), *options)
                rows = {r["16S"]: r for r in self.table("S_16S_scaffolds.tsv")}
                self.assertEqual(rows["a"]["Placement"], "already_in_MAG")
                expected = "multi_MAG(2)" + (",internal_link_without_16S" if warned else "")
                self.assertEqual(rows["a"]["Warnings"], expected)
                linkage = {r["16S"]: r for r in self.table("S_linkage_warnings.tsv")}
                self.assertEqual(linkage["a"]["Warnings"], expected)

    def test_qc_contig_ends(self):
        qc = self.directory / "qc.txt"
        qc.write_text("Marker\tContig\tLinkages\tLinked_to_16s_end(num pct)\tLinked_to_ctg_end(num pct)\n"
                      "a\tm1___C___c0\t50\tTrue(1 2.0)\tFalse(0 0.0)\n"
                      "a\tm1___C___c1\t50\tFalse(0 0.0)\tTrue(9 30.0)\n")
        self.assertEqual(self.script.read_qc_contig_ends(str(qc)),
                         {("a", "m1", "c0"): False, ("a", "m1", "c1"): True})
        # the 3-column table (no end columns) gives nothing
        self.assertEqual(self.script.read_qc_contig_ends(str(self.wd / "S_rd1_wd" / "S_linkages_QC.txt")), {})

    def test_internal_without_16s_only_round_1_without_scaffold(self):
        f = self.script.internal_without_16s
        genes = [("c1", 1, 1500, "+")]
        inside = {"scaffolds": [], "contigs": {"c0": None}}
        self.assertTrue(f("Rd1", inside, genes, {"c0": False}))
        self.assertTrue(f("Rd1", inside, [], {"c0": False}))                 # MAG without 16S
        self.assertFalse(f("Rd1", inside, genes, {"c0": True}))              # reads at the end
        self.assertFalse(f("Rd1", inside, genes, {"c0": None}))              # not in the QC table
        self.assertFalse(f("Rd1", {"scaffolds": [], "contigs": {"c1": None}}, genes, {"c1": False}))
        self.assertFalse(f("Rd1", {"scaffolds": [], "contigs": {"c0": None, "c1": None}}, genes,
                           {"c0": False, "c1": False}))
        self.assertFalse(f("Rd1", {"scaffolds": [], "contigs": {"c0": None, "c2": None}}, genes,
                           {"c0": False, "c2": True}))
        self.assertFalse(f("Rd2", inside, genes, {"c0": False}))
        self.assertFalse(f("Rd1", {"scaffolds": [{}], "contigs": {"c0": None}}, genes, {"c0": False}))
        self.assertFalse(f("Rd1", {"scaffolds": [], "contigs": {}}, genes, {}))


BOWTIE2 = subprocess.run(["sh", "-c", "command -v bowtie2"], capture_output=True).returncode == 0
BLASTN = subprocess.run(["sh", "-c", "command -v blastn"], capture_output=True).returncode == 0


class ScaffoldTests(unittest.TestCase):
    """markermag_scaffold_16s.py: each linked 16S joined to its contig(s)."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary.name)
        import random
        self.random = random.Random(11)
        self.S = load_script("markermag_scaffold_16s")
        self.s16 = self.seq(1500)

    def tearDown(self):
        self.temporary.cleanup()

    def seq(self, length):
        return "".join(self.random.choice("ACGT") for _ in range(length))

    def tablet(self, folder, sub, cbd=None, reads=()):
        path = self.directory / folder / sub
        path.mkdir(parents=True)
        if cbd:
            (path / f"{sub}_cbd.fa").write_text(f">{cbd[0]}\n{cbd[1]}\n")
        (path / f"{sub}_R1.fa").write_text("".join(f">p{i}.1\n{a}\n" for i, (a, _) in enumerate(reads)))
        (path / f"{sub}_R2.fa").write_text("".join(f">p{i}.2\n{b}\n" for i, (_, b) in enumerate(reads)))
        return path

    def pairs(self, genome, start, end, insert=300, length=150, step=5):
        """FR read pairs of genome, fragments starting from start to end."""
        S = self.S
        return [(genome[i:i + length], S.revcomp(genome[i + insert - length:i + insert]))
                for i in range(start, min(end, len(genome) - insert), step)]

    def place(self, rnd, mag, contigs, calls=None, **kw):
        return self.S.place("a", mag, rnd, self.s16, contigs, calls or {}, str(self.directory / "rd1"),
                            str(self.directory / "rd2"), 300, str(self.directory / "work"), **kw)

    def test_ends_link_recorded(self):
        ends = self.S.cbd_ends
        self.assertEqual(ends("Marker_NNN_MAG"), {"Marker": "R", "MAG": "L"})
        self.assertEqual(ends("MAG_NNN_Marker"), {"MAG": "R", "Marker": "L"})
        self.assertEqual(ends("Marker_RC_NNN_MAG"), {"Marker": "L", "MAG": "L"})
        self.assertEqual(ends("MAG_NNN_Marker_RC"), {"MAG": "R", "Marker": "R"})
        self.assertIsNone(ends("Marker"))

    def test_contig_as_link_uses_it(self):
        contig = self.seq(1000)
        # a 16S call within 100 bp of the right end: link keeps 1..start
        self.assertEqual(self.S.link_contig(contig, [(951, 1000)]), (contig[:951], "", contig[951:]))
        self.assertEqual(self.S.link_contig(contig, [(30, 200)]), (contig[200:], contig[:200], ""))
        self.assertEqual(self.S.link_contig(contig, [(400, 600)]), (contig, "", ""))

    def test_overlap_with_a_few_differences(self):
        left, right = self.seq(500), self.seq(500)
        tail = list(right[:128])
        for i in (10, 50, 90):    # 3 differences in 128 bp: 97.7%
            tail[i] = "A" if tail[i] != "A" else "C"
        found = self.S.best_overlap(left + "".join(tail), right, 1000)
        self.assertEqual((found[0], round(found[1], 3)), (128, 0.977))
        self.assertIsNone(self.S.best_overlap(left, right, 1000))

    def test_contig_16s_and_contig_at_either_end(self):
        # c1's right end overlaps the 16S's start, c2's left end its end;
        # c3 holds the start of the 16S, reverse-complemented, at its left end.
        x, y, z = self.seq(2000), self.seq(2000), self.seq(2000)
        S = self.S
        contigs = {"c1": x + self.s16[:40], "c2": self.s16[-50:] + y, "c3": S.revcomp(z + self.s16[:45])}
        self.tablet("rd1/a___m2", "a___m2___c1", ("MAG_NNN_Marker", "N"))
        self.tablet("rd1/a___m2", "a___m2___c2", ("Marker_NNN_MAG", "N"))
        result = self.place("Rd1", "m2", contigs)
        (scaffold,) = result["scaffolds"]
        self.assertEqual(scaffold["contigs"], ["c1", "c2"])
        self.assertEqual(scaffold["seq"], x + self.s16 + y)
        self.assertEqual(scaffold["layout"], "c1(+)|16S(+)|c2(+)")
        self.assertEqual(S.scaffold_id(scaffold["contigs"], "a"), "c1_with_a_with_c2")
        self.tablet("rd1/a___m3", "a___m3___c3", ("Marker_RC_NNN_MAG", "N"))
        (scaffold,) = self.place("Rd1", "m3", contigs)["scaffolds"]
        self.assertEqual(scaffold["layout"], "16S(-)|c3(+)")       # the contig keeps its strand
        self.assertEqual(scaffold["seq"], S.revcomp(z + self.s16))

    def test_several_contigs_at_one_end_each_get_the_16s(self):
        x, y = self.seq(1500), self.seq(1500)
        contigs = {"c1": x + self.s16[:40], "c2": y + self.s16[:70]}
        self.tablet("rd1/a___m1", "a___m1___c1", ("MAG_NNN_Marker", "N"))
        self.tablet("rd1/a___m1", "a___m1___c2", ("MAG_NNN_Marker", "N"))
        scaffolds = self.place("Rd1", "m1", contigs)["scaffolds"]
        self.assertEqual([(s["contigs"], s["seq"]) for s in scaffolds],
                         [(["c1"], x + self.s16), (["c2"], y + self.s16)])

    def test_reads_in_the_middle_no_join(self):
        self.tablet("rd1/a___m1", "a___m1___c1")       # no _cbd.fa
        result = self.place("Rd1", "m1", {"c1": self.seq(3000)})
        self.assertEqual((result["scaffolds"], result["contigs"]), ([], {"c1": None}))
        place = self.S.placement
        self.assertEqual(place(result, 99.5, 99), "already_in_MAG")
        self.assertEqual(place(result, 91.0, 99), "conflict_with_MAG_16S")
        self.assertEqual(place(result, None, 99), "unplaced")

    def test_16s_link_removed_from_the_contig_end_put_back(self):
        x = self.seq(3000)
        contig = x + self.s16[:300]
        self.tablet("rd1/a___m1", "a___m1___c1", ("MAG_NNN_Marker", "N"))
        calls = {"m1___C___c1": [(3001, 3300)]}      # link keeps 1..3001
        (scaffold,) = self.place("Rd1", "m1", {"c1": contig}, calls)["scaffolds"]
        self.assertEqual(scaffold["seq"], x + self.s16)
        self.assertEqual(scaffold["warnings"], [])
        self.assertIn("put back", scaffold["notes"][0])

    def test_round_2_mini_assembly_between_contig_and_16s(self):
        # The mini-assembly holds the 16S's first 400 bp; link found no ends for
        # it (reads in the middle): they come from the overlap.
        z, w = self.seq(500), self.seq(2000)
        mini = z + self.s16[:400]
        name = "NODE_1_length_900_cov_1.0"
        contigs = {"c6": w + z[:80]}
        self.tablet("rd2/a___m6", f"{name}___a")
        self.tablet("rd2/a___m6", f"{name}___m6___c6_r", ("Mini_NNN_MAG", mini + "N" * 50 + w[-600:]))
        (scaffold,) = self.place("Rd2", "m6", contigs)["scaffolds"]
        self.assertEqual(scaffold["layout"], "c6(+)|mini(+)|16S(+)")
        self.assertEqual(scaffold["seq"], w + z + self.s16)

    @unittest.skipUnless(BOWTIE2 and BLASTN, "bowtie2 or blastn not installed")
    def test_gap_closed_by_reads_across_it(self):
        genome = self.seq(3000)
        left, right = genome[:1400], genome[1600:]
        self.tablet("rd1", "j", reads=self.pairs(genome, 1000, 1700))
        files = ([str(self.directory / "rd1/j/j_R1.fa")], [str(self.directory / "rd1/j/j_R2.fa")])
        seq, desc, confirmed, warnings = self.S.join(left, right, files, 300, str(self.directory / "w"),
                                                     "bowtie2", 1)
        self.assertEqual(seq, genome)
        self.assertTrue(desc.startswith("closed by reads"), desc)
        self.assertEqual((confirmed, warnings), (True, []))

    @unittest.skipUnless(BOWTIE2 and BLASTN, "bowtie2 or blastn not installed")
    def test_gap_sized_from_pairs(self):
        genome = self.seq(4000)
        left, right = genome[:1500], genome[2300:]       # 800 bp gap
        self.tablet("rd1", "j", reads=self.pairs(genome, 300, 2400, insert=1000))
        files = ([str(self.directory / "rd1/j/j_R1.fa")], [str(self.directory / "rd1/j/j_R2.fa")])
        seq, desc, confirmed, warnings = self.S.join(left, right, files, 1000, str(self.directory / "w"),
                                                     "bowtie2", 1)
        self.assertTrue(seq.startswith(left) and seq.endswith(right))
        self.assertLessEqual(abs(len(seq) - len(genome)), 20)
        self.assertIn("gap estimate", desc)
        self.assertTrue(confirmed)
        self.assertEqual(warnings, [])
        # no reads at all: 100 N, not confirmed
        self.tablet("rd1", "none")
        none = ([str(self.directory / "rd1/none/none_R1.fa")], [str(self.directory / "rd1/none/none_R2.fa")])
        seq, desc, confirmed, _ = self.S.join(left, right, none, 1000, str(self.directory / "w2"), "bowtie2", 1)
        self.assertEqual((seq, confirmed), (left + "N" * 100 + right, False))

    @unittest.skipUnless(BOWTIE2 and BLASTN, "bowtie2 or blastn not installed")
    def test_pairs_put_the_ends_overlapping_but_they_do_not(self):
        # right should start where left ends (genome[2000:]), but begins with
        # junk: the pairs across put the ends overlapping by the junk's
        # length, and the sequences do not overlap.
        genome = self.seq(4000)
        left = genome[:2000]
        for junk, expected in ((200, ["expected_overlap_not_found"]), (30, [])):
            with self.subTest(junk=junk):
                right = self.seq(junk) + genome[2000:]
                name = "j%d" % junk
                self.tablet("rd1", name, reads=self.pairs(genome, 1500, 2300))
                files = ([str(self.directory / f"rd1/{name}/{name}_R1.fa")],
                         [str(self.directory / f"rd1/{name}/{name}_R2.fa")])
                seq, desc, confirmed, warnings = self.S.join(left, right, files, 300,
                                                             str(self.directory / ("w" + name)), "bowtie2", 1)
                self.assertIn("10 N (gap estimate -%d from" % junk, desc)
                self.assertTrue(confirmed)                  # the pairs do size it
                self.assertEqual(warnings, expected)

    @unittest.skipUnless(BOWTIE2 and BLASTN, "bowtie2 or blastn not installed")
    def test_contig_end_with_a_different_16s(self):
        # The contig ends in the 16S's first 350 bp at ~87%, differences in
        # clusters (as between copies of the gene): the ends are alike but do
        # not overlap.
        other = {"A": "C", "C": "G", "G": "T", "T": "A"}
        diverged = "".join(other[b] if (i // 25) % 2 == 0 and i % 4 == 0 else b
                           for i, b in enumerate(self.s16[:350]))
        self.tablet("rd1/a___m1", "a___m1___c1", ("MAG_NNN_Marker", "N"))
        (scaffold,) = self.place("Rd1", "m1", {"c1": self.seq(2000) + diverged}, blastn="blastn")["scaffolds"]
        self.assertEqual(scaffold["warnings"], ["contig_end_16S_differs", "join_not_confirmed"])

    def test_mag_written_with_its_scaffolds(self):
        out = self.directory / "m1.fa"
        records = [("c0", "c0 note", "AAAA"), ("c1", "c1", "CCCC")]
        scaffolds = [{"id": "c1_with_a", "marker": "a", "round": "Rd1", "layout": "c1(+)|16S(+)",
                      "contigs": ["c1"], "seq": "CCCCGGGG"}]
        self.S.write_mag(out, records, scaffolds, [("b", "TTTT", "unplaced")])
        self.assertEqual(out.read_text(),
                         ">c0 note\nAAAA\n>c1_with_a 16S=a round=Rd1 layout=c1(+)|16S(+)\nCCCCGGGG\n"
                         ">b placement=unplaced\nTTTT\n")


class Reconstructed16STests(unittest.TestCase):
    """markermag_16s_summary.py: the reconstructed 16S, linked or not."""

    def test_all_long_and_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "in.fasta").write_text(">s1 x\n" + "A" * 1300 + "\n>s2\n" + "C" * 700 + "\n>s3\nGGGG\n")
            (d / "in.gff").write_text(
                "##gff-version 3\n"
                "s1\tbarrnap:0.9\trRNA\t1\t1300\t0\t+\t.\tName=16S_rRNA;product=16S ribosomal RNA\n"
                "s2\tbarrnap:0.9\trRNA\t2\t700\t0\t-\t.\tName=16S_rRNA;product=16S ribosomal RNA (partial);"
                "note=aligned only 45 percent of the 16S ribosomal RNA\n")
            script = load_script("markermag_16s_summary")
            with working_directory(d), mock.patch("sys.stdout", io.StringIO()):
                script.main(["--prefix", "S", "--fasta", "in.fasta", "--gff", "in.gff", "--min_len", "1200"])
            self.assertEqual((d / "S_16S.fasta").read_text().count(">"), 3)
            self.assertEqual([r.id for r in SeqIO.parse(d / "S_16S_min1200bp.fasta", "fasta")], ["s1"])
            rows = [line.split("\t") for line in (d / "S_16S.tsv").read_text().splitlines()]
            self.assertEqual(rows[1], ["s1", "1300", "yes", "1-1300(+)", "16S ribosomal RNA", "-"])
            self.assertEqual(rows[2][:4], ["s2", "700", "no", "2-700(-)"])
            self.assertEqual(rows[3][3], "none")


if __name__ == "__main__":
    unittest.main()
