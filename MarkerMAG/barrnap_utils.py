"""Running barrnap so that its failures are seen, with both prokaryotic models.

barrnap runs nhmmer, which guesses the alphabet from the first sequence of
the FASTA and stops when it can't tell DNA from protein, e.g. on a scaffold of
telomeric repeats (CCCTAA)n with no G. Its outputs were then empty and read as
"no 16S found". Here a failed barrnap is an error; on that alphabet error it
is first run again with a DNA-like sequence first (IDs and sequences unchanged).

barrnap is run with the bacterial and the archaeal models (--kingdom bac and
arc). Each model can find the other domain's rRNA genes, but often only part
of one, or a gene in separate pieces. Of the calls of one rRNA (same Name)
on one sequence that overlap, directly or through other calls, those of the
model that covers the most bases are kept (on a tie, the model with fewer
calls, then the bacterial one); the model is added to the GFF attributes
(kingdom=bac or kingdom=arc). The archaeal database's 5.8S model (a
eukaryotic gene) is ignored: it hits inside archaeal 23S. The FASTA of the
calls (-o) is barrnap's own, from the model of each kept call.
"""

import os
import subprocess
from collections import defaultdict

from Bio import SeqIO


ALPHABET_ERROR = 'Unable to guess alphabet'
KINGDOMS = ('bac', 'arc')
EUKARYOTIC = {'5_8S_rRNA'}


def write_with_dna_like_first(file_in, file_out):
    """Copy a FASTA with its longest sequence that has all four bases first.

    Returns False when no sequence has all four bases.
    """
    records = list(SeqIO.parse(file_in, 'fasta'))
    candidates = [r for r in records if set('ACGT') <= set(str(r.seq).upper())]
    if not candidates:
        return False
    first = max(candidates, key=lambda r: len(r.seq))
    with open(file_out, 'w') as handle:
        for record in [first] + [r for r in records if r is not first]:
            handle.write('>%s\n%s\n' % (record.description, str(record.seq)))
    return True


def _barrnap(file_in, gff_out, log_path, ffn_out, kingdom):
    command = (['barrnap', '--quiet', '--kingdom', kingdom] + (['-o', ffn_out] if ffn_out else [])
               + [file_in])
    with open(gff_out, 'w') as gff, open(log_path, 'w') as log:
        status = subprocess.run(command, stdout=gff, stderr=log).returncode
    with open(log_path) as log:
        return status, log.read()


def _barrnap_one(file_in, gff_out, log_path, ffn_out, kingdom):
    """One model; on nhmmer's alphabet error, once more on a copy of the
    input with a DNA-like sequence first. Returns None or what went wrong."""
    status, errors = _barrnap(file_in, gff_out, log_path, ffn_out, kingdom)
    if status != 0 and ALPHABET_ERROR in errors:
        reordered = '%s.barrnap_input.fasta' % gff_out
        if write_with_dna_like_first(file_in, reordered):
            status, errors = _barrnap(reordered, gff_out, log_path, ffn_out, kingdom)
        for leftover in (reordered, reordered + '.fai'):
            if os.path.isfile(leftover):
                os.remove(leftover)
    if status != 0:
        return 'barrnap failed on %s (--kingdom %s, exit status %s): %s' % (
            file_in, kingdom, status, errors.strip() or 'no message')
    return None


def read_gff_calls(path):
    """The feature lines of a barrnap GFF, split into columns."""
    calls = []
    with open(path) as handle:
        for line in handle:
            cols = line.rstrip('\n').split('\t')
            if not line.startswith('#') and len(cols) >= 9:
                calls.append(cols)
    return calls


def call_name(cols):
    for attribute in cols[8].split(';'):
        if attribute.startswith('Name='):
            return attribute[len('Name='):]
    return cols[8]


def covered(intervals):
    """Bases covered by [(start, end)] (1-based, inclusive)."""
    total, last = 0, 0
    for start, end in sorted(intervals):
        if end > last:
            total += end - max(start, last + 1) + 1
            last = end
    return total


def longest_calls(calls_by_kingdom):
    """[(kingdom, cols)]: of the calls of one rRNA on one sequence that
    overlap, directly or through others, those of the model that covers the
    most of them: a whole gene over the other model's pieces, and one model's
    pieces over the other's call on part of them. On a tie, the model with
    fewer calls, then the kingdom given first. Calls without a
    prokaryotic counterpart (5_8S_rRNA, which barrnap's archaeal database
    has) are left out.

    calls_by_kingdom: [(kingdom, [cols])], in order of preference.
    """
    groups = defaultdict(list)
    for rank, (kingdom, calls) in enumerate(calls_by_kingdom):
        for cols in calls:
            if call_name(cols) in EUKARYOTIC:
                continue
            groups[(cols[0], call_name(cols))].append((int(cols[3]), int(cols[4]), rank, kingdom, cols))
    kept = []
    for items in groups.values():
        items.sort(key=lambda item: (item[0], item[1], item[2]))
        cluster, cluster_end = [], 0
        for item in items + [None]:
            if cluster and (item is None or item[0] > cluster_end):
                by_model = defaultdict(list)
                for c in cluster:
                    by_model[(c[2], c[3])].append(c)
                rank, kingdom = max(by_model, key=lambda m: (covered([(c[0], c[1]) for c in by_model[m]]),
                                                             -len(by_model[m]), -m[0]))
                kept.extend((kingdom, c[4]) for c in by_model[(rank, kingdom)])
                cluster, cluster_end = [], 0
            if item is not None:
                cluster.append(item)
                cluster_end = max(cluster_end, item[1])
    return kept


def ffn_key(cols):
    """The ID barrnap (bedtools getfasta -s -name) gives a call in its -o FASTA."""
    return '%s::%s:%d-%s(%s)' % (call_name(cols), cols[0], int(cols[3]) - 1, cols[4], cols[6])


def sequence_order(file_in):
    order = {}
    with open(file_in) as handle:
        for line in handle:
            if line.startswith('>'):
                name = line[1:].split()[0] if line[1:].split() else ''
                order.setdefault(name, len(order))
    return order


def barrnap_error(file_in, gff_out, log_path, ffn_out=None, kingdoms=KINGDOMS):
    """Run barrnap on *file_in* with each kingdom's models and keep the
    longest of overlapping calls; return None on success, else what went wrong.

    The GFF (and the -o FASTA, with ffn_out) are written as one barrnap run
    would; the log has each model's messages.
    """
    runs, logs, error = [], [], None
    try:
        for kingdom in kingdoms:
            gff = '%s.%s.gff' % (gff_out, kingdom)
            log = '%s.%s.log' % (gff_out, kingdom)
            ffn = '%s.%s.ffn' % (gff_out, kingdom) if ffn_out else None
            runs.append((kingdom, gff, log, ffn))
            error = _barrnap_one(file_in, gff, log, ffn, kingdom)
            with open(log) as handle:
                logs.append('## barrnap --kingdom %s\n%s' % (kingdom, handle.read()))
            if error:
                break
        with open(log_path, 'w') as handle:
            handle.write(''.join(text if text.endswith('\n') else text + '\n' for text in logs))
        if error:
            with open(gff_out, 'w'):
                pass
            return error

        kept = longest_calls([(kingdom, read_gff_calls(gff)) for kingdom, gff, _, _ in runs])
        order = sequence_order(file_in)
        kept.sort(key=lambda k: (order.get(k[1][0], len(order)), k[1][0], int(k[1][3]), int(k[1][4])))
        with open(gff_out, 'w') as handle:
            handle.write('##gff-version 3\n')
            for kingdom, cols in kept:
                attributes = '%s;kingdom=%s' % (cols[8], kingdom)
                handle.write('\t'.join(cols[:8] + [attributes] + cols[9:]) + '\n')
        if ffn_out:
            sequences = {}
            for kingdom, _, _, ffn in runs:
                if os.path.isfile(ffn):
                    for record in SeqIO.parse(ffn, 'fasta'):
                        sequences[(kingdom, record.id)] = str(record.seq)
            with open(ffn_out, 'w') as handle:
                for kingdom, cols in kept:
                    key = ffn_key(cols)
                    if (kingdom, key) not in sequences:
                        return 'barrnap --kingdom %s on %s: no sequence %s in its -o FASTA' % (
                            kingdom, file_in, key)
                    handle.write('>%s\n%s\n' % (key, sequences[(kingdom, key)]))
        return None
    finally:
        for _, gff, log, ffn in runs:
            for leftover in (gff, log, ffn):
                if leftover and os.path.isfile(leftover):
                    os.remove(leftover)


def run_barrnap(file_in, gff_out, log_path, ffn_out=None):
    """barrnap_error, raising RuntimeError when barrnap fails."""
    error = barrnap_error(file_in, gff_out, log_path, ffn_out)
    if error:
        raise RuntimeError(error)


def barrnap_worker(arguments):
    """For multiprocessing pools: (file_in, gff_out, log_path, ffn_out) -> error or None.

    Returns the error instead of raising it (an exception in a pool worker
    can hang the pool).
    """
    return barrnap_error(*arguments)
