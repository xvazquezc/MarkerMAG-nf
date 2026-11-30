"""Running barrnap so that its failures are seen.

barrnap runs nhmmer, which guesses the alphabet from the first sequence of
the FASTA and stops when it can't tell DNA from protein, e.g. on a scaffold of
telomeric repeats (CCCTAA)n with no G. Its outputs were then empty and read as
"no 16S found". Here a failed barrnap is an error; on that alphabet error it
is first run again with a DNA-like sequence first (IDs and sequences unchanged).
"""

import os
import subprocess

from Bio import SeqIO


ALPHABET_ERROR = 'Unable to guess alphabet'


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


def _barrnap(file_in, gff_out, log_path, ffn_out):
    command = ['barrnap', '--quiet'] + (['-o', ffn_out] if ffn_out else []) + [file_in]
    with open(gff_out, 'w') as gff, open(log_path, 'w') as log:
        status = subprocess.run(command, stdout=gff, stderr=log).returncode
    with open(log_path) as log:
        return status, log.read()


def barrnap_error(file_in, gff_out, log_path, ffn_out=None):
    """Run barrnap on *file_in*; return None on success, else what went wrong.

    On nhmmer's alphabet error, barrnap is run once more on a copy of the
    input with a DNA-like sequence first.
    """
    status, errors = _barrnap(file_in, gff_out, log_path, ffn_out)
    if status != 0 and ALPHABET_ERROR in errors:
        reordered = '%s.barrnap_input.fasta' % gff_out
        if write_with_dna_like_first(file_in, reordered):
            status, errors = _barrnap(reordered, gff_out, log_path, ffn_out)
        for leftover in (reordered, reordered + '.fai'):
            if os.path.isfile(leftover):
                os.remove(leftover)
    if status != 0:
        return 'barrnap failed on %s (exit status %s): %s' % (
            file_in, status, errors.strip() or 'no message')
    return None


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
