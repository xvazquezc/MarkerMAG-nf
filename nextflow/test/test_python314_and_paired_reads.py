import gzip
import io
import importlib
import importlib.util
import os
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
        self.assertIn("reads_file_r1_fasta = '%s/%s.fasta' % (tmp_dir, r1_basename)", link)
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


FAKE_BARRNAP ="""#!/usr/bin/env python3
# Like barrnap/nhmmer: the alphabet is guessed from the first sequence, and a
# sequence without all four bases can't be told from protein. Every other
# sequence is reported as a full-length 16S. Each call is logged.
import os, sys
args = sys.argv[1:]
ffn = None
if "-o" in args:
    ffn = args[args.index("-o") + 1]
fasta = args[-1]
with open(os.environ["FAKE_BARRNAP_CALLS"], "a") as calls:
    calls.write(fasta + "\\n")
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
        print("\\t".join([name, "barrnap:0.9", "rRNA", "1", str(len(seq)), "0", "+", ".",
                          "Name=16S_rRNA;product=16S ribosomal RNA"]))
        if out:
            out.write(">16S_rRNA::%s:0-%d(+)\\n%s\\n" % (name, len(seq), seq))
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
        self.assertEqual(len(self.calls_made()), 2)  # failed, then the reordered copy
        self.assertEqual(sorted(p.name for p in self.directory.iterdir()),
                         ["bin", "calls.txt", "in.fasta", "out.gff", "out.log"])  # no leftovers

    def test_input_barrnap_reads_is_not_rewritten_when_it_works(self):
        fasta = self.write("in.fasta", [("a", "ACGT" * 100), ("b", TELOMERE)])
        self.utils.run_barrnap(str(fasta), str(self.directory / "o.gff"), str(self.directory / "o.log"))
        self.assertEqual(self.calls_made(), [str(fasta)])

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


if __name__ == "__main__":
    unittest.main()
