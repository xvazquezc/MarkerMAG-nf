#!/usr/bin/env python3
"""Join each linked 16S to the MAG contig(s) its linking reads reach.

Used by markermag_link_candidates.py. For every linkage MarkerMAG link kept,
link saved the linking reads and its view of the join for Tablet
(<prefix>_linkage_visualization_rd1/2, one folder per contig):

  <...>_cbd.fa   the 16S and the contig end concatenated, which records the
                 ends link found the reads on: header <A>_NNN_<B> (A's right
                 end to B's left end), with _RC for a reverse-complemented
                 sequence; no such file when the reads are in the middle of
                 the 16S or of the contig (the contig then already carries a
                 16S: no join)
  <...>_R1/R2.fa the linking read pairs: a mate on each sequence, or reads
                 across the join (clipped where the other sequence starts)

The ends to join are link's. Each join is made with, in this order:

  overlap   the end of one matches the start of the other (ungapped, at least
            MIN_OVERLAP and at most MAX_OVERLAP bp, at least
            OVERLAP_IDENTITY identical)
  reads     the linking reads mapped (bowtie2, local) to both sides: what the
            reads at an end have beyond it (clipped), where at least
            MIN_SPANNING agree (CONSENSUS of those covering a base), extends
            that end; extended ends that overlap close the join
  Ns        otherwise, the extended ends with Ns between: the gap from the
            pairs with a mate on each side (library insert size - each
            mate's distance to its end - the extensions), at least
            MIN_GAP_N; UNKNOWN_GAP_N when fewer than MIN_GAP_PAIRS pairs
            give it (warning join_not_confirmed)

A join with Ns whose two ends are still alike (blastn, at least
SIMILAR_MIN_PID % over SIMILAR_MIN_LEN bp, reaching both ends) joins a contig
end holding a different copy of the gene: warning contig_end_16S_differs.

A join with Ns where the pairs put the two ends overlapping by at least
EXPECTED_OVERLAP bp (gap estimate <= -EXPECTED_OVERLAP) though no overlap
was found, by sequence or by reads: the sequences contradict the pairs
(different sequence where they should agree, or the wrong end): warning
expected_overlap_not_found.

A contig end from which link removed a 16S (barrnap call within 100 bp of the
end) is joined with that 16S put back when it overlaps the sequence joined
there (the same 16S); otherwise without it, with the warning
contig_end_16S_differs.

Round 2 joins contig - mini-assembly - 16S. The contig end is link's (the
mini-to-contig folder name ends in _l or _r); the mini-assembly's 16S end
and the 16S's are link's when it found them, else those of their longest
overlap (the mini-assembly often holds part of the 16S); the mini-assembly's
other end goes to the contig.
"""

import os
import re
import statistics
import subprocess
from collections import Counter, defaultdict

GNM_TO_CTG = '___C___'
VIS_SEP = '___'
MAX_OVERLAP = 1000
MIN_OVERLAP = 25
OVERLAP_IDENTITY = 0.95
MIN_SPANNING = 2     # reads that must agree on a base past an end
CONSENSUS = 0.7      # ... and this share of the reads covering it
MIN_CLIP = 15
WINDOW = 2000        # bp of each side the reads are mapped to
MIN_GAP_N = 10
UNKNOWN_GAP_N = 100
MIN_GAP_PAIRS = 3
DEFAULT_INSERT = 300
CTG_END_16S = 100    # link removes a 16S called this close to a contig end
SIMILAR_MIN_LEN = 100   # ends this similar (blastn) but not overlapping: a
SIMILAR_MIN_PID = 75    # different copy of the same gene on the contig end
SIMILAR_END = 50
EXPECTED_OVERLAP = 50   # pairs putting the ends overlapping by this much, no
                        # overlap found: expected_overlap_not_found


def revcomp(seq):
    return seq[::-1].translate(str.maketrans('ACGTNacgtnRYKMSWrykmsw', 'TGCANtgcanYRMKSWyrmksw'))


def read_fasta(path):
    """[(id, header, sequence)]."""
    records, header, parts = [], None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if header is not None:
                    records.append((header.split()[0], header, ''.join(parts)))
                header, parts = line[1:], []
            elif line:
                parts.append(line)
    if header is not None:
        records.append((header.split()[0], header, ''.join(parts)))
    return records


def wrap(seq, width=80):
    return '\n'.join(seq[i:i + width] for i in range(0, len(seq), width))


# ── Library insert size ──────────────────────────────────────────────────────

def insert_size(sam, max_pairs=20000, max_lines=5000000):
    """(median, pairs): properly paired primary first mates of link's
    reads-to-16S alignment; None with fewer than 100 pairs."""
    sizes = []
    with open(sam) as handle:
        for n, line in enumerate(handle):
            if n >= max_lines or len(sizes) >= max_pairs:
                break
            if line.startswith('@'):
                continue
            cols = line.split('\t', 9)
            flag, tlen = int(cols[1]), int(cols[8])
            if flag & 0x2 and flag & 0x40 and not flag & 0x900 and tlen > 0:
                sizes.append(tlen)
    if len(sizes) < 100:
        return None
    return int(statistics.median(sizes)), len(sizes)


# ── Contigs as link used them ───────────────────────────────────────────────

def read_16s_calls(gff):
    """{<MAG>___C___<contig>: [(start, end)]}: barrnap 16S calls in file order."""
    calls = defaultdict(list)
    with open(gff) as handle:
        for line in handle:
            if line.startswith('#') or '16S_rRNA' not in line:
                continue
            cols = line.rstrip('\n').split('\t')
            calls[cols[0]].append((int(cols[3]), int(cols[4])))
    return calls


def link_contig(seq, calls):
    """(kept, removed from the left, removed from the right): the contig as
    `MarkerMAG link` uses it, without a 16S called within 100 bp of an end
    (link's rule: the last such call decides)."""
    keep = None
    for start, end in calls:
        if start - 1 <= CTG_END_16S:
            keep = (end + 1, len(seq))
        elif len(seq) - end - 1 <= CTG_END_16S:
            keep = (1, start)
    if keep is None:
        return seq, '', ''
    return seq[keep[0] - 1:keep[1]], seq[:keep[0] - 1], seq[keep[1]:]


# ── link's Tablet folders ───────────────────────────────────────────────────

def cbd_ends(header):
    """{name: end ('L'/'R')} of the two sequences link joined in a _cbd.fa
    header (<A>[_RC]_NNN_<B>[_RC]), or None."""
    parts = header.split('_NNN_')
    if len(parts) != 2:
        return None
    ends = {}
    for part, left_of_join in ((parts[0], True), (parts[1], False)):
        rc = part.endswith('_RC')
        name = part[:-3] if rc else part
        # Left of the join: its right end as written (its left end if
        # reverse-complemented); right of the join: the other way round.
        ends[name] = ('L' if rc else 'R') if left_of_join else ('R' if rc else 'L')
    return ends


def tablet_files(folder, sub):
    base = os.path.join(folder, sub, sub)
    return {'cbd': base + '_cbd.fa', 'r1': base + '_R1.fa', 'r2': base + '_R2.fa',
            '16s': base + '_16s.fa', 'ctg': base + '_ctg.fa'}


def link_ends(folder, sub):
    """{'Marker'/'MAG'/'Mini': end} link found, or None (reads in the middle)."""
    path = tablet_files(folder, sub)['cbd']
    if not os.path.isfile(path):
        return None
    return cbd_ends(read_fasta(path)[0][1])


def mini_sequence(folder, sub, mini):
    """The mini-assembly, from link's mini-to-contig Tablet files."""
    files = tablet_files(folder, sub)
    length = re.search(r'_length_(\d+)_', mini)
    length = int(length.group(1)) if length else None
    if os.path.isfile(files['cbd']):
        _, header, seq = read_fasta(files['cbd'])[0]
        first, second = header.split('_NNN_')
        if first.startswith('Mini'):
            part = seq[:length] if length else re.split('N{10,}', seq)[0]
            return revcomp(part) if first.endswith('_RC') else part
        part = seq[-length:] if length else re.split('N{10,}', seq)[-1]
        return revcomp(part) if second.endswith('_RC') else part
    for key in ('16s', 'ctg'):
        if os.path.isfile(files[key]):
            for _, header, seq in read_fasta(files[key]):
                if header == 'Mini':
                    return seq
    return None


# ── Joining ─────────────────────────────────────────────────────────────────

def best_overlap(left, right, max_overlap):
    """(length, identity) of the longest ungapped overlap of left's end with
    right's start at least OVERLAP_IDENTITY identical, or None."""
    top = min(max_overlap, len(left), len(right))
    for k in range(top, MIN_OVERLAP - 1, -1):
        a, b = left[-k:].upper(), right[:k].upper()
        same = sum(1 for x, y in zip(a, b) if x == y)
        if same >= OVERLAP_IDENTITY * k:
            return k, same / k
    return None


def map_reads(left, right, r1_files, r2_files, workdir, bowtie2, threads):
    """{read index: [(side, pos, cigar, seq, reverse)]} and the number of
    pairs: the reads (R1 then R2, pair i = R1 i and R2 i) mapped (bowtie2,
    local) to left's last and right's first WINDOW bp."""
    os.makedirs(workdir, exist_ok=True)
    ref = os.path.join(workdir, 'join.fa')
    with open(ref, 'w') as handle:
        handle.write('>L\n%s\n>R\n%s\n' % (left[-WINDOW:], right[:WINDOW]))
    # Reads keep their names; mates are paired by file order (R1 i, R2 i).
    n_pairs = sum(1 for path in r1_files for _ in read_fasta(path))
    if not n_pairs:
        return defaultdict(list), 0
    index = os.path.join(workdir, 'join')
    subprocess.run([bowtie2 + '-build', '--quiet', '-f', ref, index], check=True, stdout=subprocess.DEVNULL)
    sam = os.path.join(workdir, 'join.sam')
    subprocess.run([bowtie2, '--local', '--reorder', '--no-hd', '--quiet', '-f', '-p', str(threads),
                    '-x', index, '-U', ','.join(list(r1_files) + list(r2_files)), '-S', sam], check=True)
    # One line per read (no -k/-a), in input order: line n is read n.
    hits = defaultdict(list)
    with open(sam) as handle:
        for n, line in enumerate(handle):
            cols = line.split('\t', 11)
            flag = int(cols[1])
            if flag & 0x904:
                continue
            hits[n].append((cols[2], int(cols[3]), cols[5], cols[9], bool(flag & 0x10)))
    return hits, n_pairs


def ref_len(cigar):
    return sum(int(n) for n, op in re.findall(r'(\d+)([MDN=X])', cigar))


def clips(cigar):
    lead = re.match(r'^(\d+)S', cigar)
    trail = re.search(r'(\d+)S$', cigar)
    return int(lead.group(1)) if lead else 0, int(trail.group(1)) if trail else 0


def consensus(parts):
    """The bases at least MIN_SPANNING of parts (aligned at their start) agree
    on, column by column (at least CONSENSUS of those covering it), up to the
    first column that fails. (sequence, reads)."""
    out = []
    for i in range(max((len(p) for p in parts), default=0)):
        column = Counter(p[i] for p in parts if len(p) > i)
        base, n = column.most_common(1)[0]
        if n < MIN_SPANNING or n < CONSENSUS * sum(column.values()) or base == 'N':
            break
        out.append(base)
    return ''.join(out), len(parts)


def extensions(left_w, right_w, hits):
    """(left's extension, reads, right's extension, reads): the consensus of
    what reads aligned to the very end of left (start of right) have beyond
    it, clipped by the local alignment."""
    tails, heads = [], []
    for alns in hits.values():
        side, pos, cigar, seq, _ = alns[0]
        lead, trail = clips(cigar)
        if side == 'L' and trail >= MIN_CLIP and pos + ref_len(cigar) - 1 == len(left_w):
            tails.append(seq[len(seq) - trail:])
        elif side == 'R' and lead >= MIN_CLIP and pos == 1:
            heads.append(seq[:lead][::-1])
    ext_l, n_l = consensus(tails)
    ext_r, n_r = consensus(heads)
    return ext_l, n_l, ext_r[::-1], n_r


def pair_gap(left_w, right_w, hits, n_pairs, insert):
    """Median gap from pairs with a mate on each side, or None."""
    on = {}
    for n, alns in hits.items():
        side, pos, cigar, _, reverse = alns[0]
        on[n] = (side, pos, pos + ref_len(cigar) - 1, reverse)
    gaps = []
    for i in range(n_pairs):
        a, b = on.get(i), on.get(i + n_pairs)
        if not a or not b or a[0] == b[0]:
            continue
        lm, rm = (a, b) if a[0] == 'L' else (b, a)
        # Left mate points right (forward), right mate points left (reverse).
        if lm[3] or not rm[3]:
            continue
        gaps.append(insert - (len(left_w) - lm[1] + 1) - rm[2])
    if len(gaps) < MIN_GAP_PAIRS:
        return None, len(gaps)
    return int(round(statistics.median(gaps))), len(gaps)


def similar_ends(left, right, workdir, blastn):
    """(identity, length) of an alignment (blastn) of left's last and right's
    first 1000 bp that reaches both ends (within SIMILAR_END bp), or None."""
    os.makedirs(workdir, exist_ok=True)
    a, b = os.path.join(workdir, 'end.fa'), os.path.join(workdir, 'start.fa')
    with open(a, 'w') as handle:
        handle.write('>end\n%s\n' % left[-1000:])
    with open(b, 'w') as handle:
        handle.write('>start\n%s\n' % right[:1000])
    out = subprocess.run([blastn, '-task', 'blastn', '-strand', 'plus', '-query', a, '-subject', b,
                          '-outfmt', '6 pident length qend sstart'], check=True, capture_output=True,
                         text=True).stdout
    n = len(left[-1000:])
    best = None
    for line in out.splitlines():
        pid, length, qend, sstart = line.split('\t')
        pid, length, qend, sstart = float(pid), int(length), int(qend), int(sstart)
        if (length >= SIMILAR_MIN_LEN and pid >= SIMILAR_MIN_PID and qend >= n - SIMILAR_END
                and sstart <= SIMILAR_END and (best is None or length > best[1])):
            best = (pid, length)
    return best


def join(left, right, reads, insert, workdir, bowtie2, threads, max_overlap=MAX_OVERLAP, blastn='blastn'):
    """(sequence, description, confirmed, warnings) of left's end joined to
    right's start; confirmed: by an overlap, reads across it or MIN_GAP_PAIRS
    pairs. Ends that are similar but do not overlap (a different copy of the
    gene on one of them) give contig_end_16S_differs; pairs putting the ends
    overlapping by EXPECTED_OVERLAP bp or more, though they do not overlap,
    expected_overlap_not_found."""
    found = best_overlap(left, right, max_overlap)
    if found:
        k, identity = found
        return left + right[k:], 'overlap %d bp (%.1f%%)' % (k, 100 * identity), True, []
    r1_files, r2_files = reads
    hits, n_pairs = map_reads(left, right, r1_files, r2_files, workdir, bowtie2, threads)
    left_w, right_w = left[-WINDOW:], right[:WINDOW]
    ext_l, n_l, ext_r, n_r = extensions(left_w, right_w, hits)
    reads_desc = []
    if ext_l:
        reads_desc.append('%d bp from %d reads after the left end' % (len(ext_l), n_l))
    if ext_r:
        reads_desc.append('%d bp from %d reads before the right start' % (len(ext_r), n_r))
    if ext_l or ext_r:
        left2, right2 = left + ext_l, ext_r + right
        found = best_overlap(left2, right2, len(ext_l) + len(ext_r) + MAX_OVERLAP)
        if found:
            k, identity = found
            return (left2 + right2[k:], 'closed by reads: %s, overlapping %d bp (%.1f%%)' % (
                ', '.join(reads_desc), k, 100 * identity), True, [])
    gap, pairs = pair_gap(left_w, right_w, hits, n_pairs, insert)
    filled = left + ext_l, ext_r + right
    if gap is None:
        desc = '%d N (gap unknown)' % UNKNOWN_GAP_N
        n = UNKNOWN_GAP_N
    else:
        n = max(gap - len(ext_l) - len(ext_r), MIN_GAP_N)
        desc = '%d N (gap estimate %d from %d pairs)' % (n, gap, pairs)
    if reads_desc:
        desc += '; ' + ', '.join(reads_desc)
    warnings = []
    if gap is not None and gap <= -EXPECTED_OVERLAP:
        warnings.append('expected_overlap_not_found')
    similar = similar_ends(left, right, workdir, blastn)
    if similar:
        warnings.append('contig_end_16S_differs')
        desc += '; the ends are similar but different (%.1f%% over %d bp): a different copy' % similar
    return filled[0] + 'N' * n + filled[1], desc, gap is not None, warnings


def oriented(seq, end, side):
    """seq turned so that its end ('L'/'R') faces side: 'right' for the piece
    on the left of a join. (sequence, strand)."""
    if (side == 'right') != (end == 'R'):
        return revcomp(seq), '-'
    return seq, '+'


class Piece:
    def __init__(self, name, kind, seq, removed_left='', removed_right=''):
        self.name, self.kind, self.seq = name, kind, seq
        self.removed = {'L': removed_left, 'R': removed_right}

    def label(self):
        return {'16S': '16S', 'mini': 'mini'}.get(self.kind, self.name)


def chain(pieces, joins, insert, workdir, bowtie2, threads, blastn='blastn'):
    """pieces[0] - pieces[1] - ...; joins[i] = (end of pieces[i], end of
    pieces[i+1], (R1 files, R2 files)[, longest overlap looked for]). The
    first contig keeps its strand.
    (sequence, layout, join descriptions, warnings, notes)."""
    seqs = [p.seq for p in pieces]
    max_overlap = [j[3] if len(j) > 3 else MAX_OVERLAP for j in joins]
    warnings, notes = [], []
    # A 16S link removed from a joined contig end: put back when it overlaps
    # the sequence joined there (the same 16S); else left out.
    for i, (end_left, end_right, *_) in enumerate(joins):
        for idx, end, other, other_end in ((i, end_left, i + 1, end_right), (i + 1, end_right, i, end_left)):
            p = pieces[idx]
            if p.kind != 'contig' or not p.removed[end]:
                continue
            removed = len(p.removed[end])
            full = p.removed['L'] + p.seq if end == 'L' else p.seq + p.removed['R']
            other_seq = pieces[other].seq
            if idx == i:
                pair = oriented(full, end, 'right')[0], oriented(other_seq, other_end, 'left')[0]
            else:
                pair = oriented(other_seq, other_end, 'right')[0], oriented(full, end, 'left')[0]
            found = best_overlap(pair[0], pair[1], removed + MAX_OVERLAP)
            side = 'left' if end == 'L' else 'right'
            if found and found[0] > removed // 2:
                seqs[idx] = full
                max_overlap[i] = max(max_overlap[i], removed + MAX_OVERLAP)
                notes.append('%s: the 16S link removed from its %s end (%d bp) put back: it overlaps the '
                             '%s joined there' % (p.name, side, removed, pieces[other].label()))
            else:
                warnings.append('contig_end_16S_differs')
                notes.append('%s: the 16S link removed from its %s end (%d bp) left out: it does not overlap '
                             'the %s joined there' % (p.name, side, removed, pieces[other].label()))

    seq, strand = oriented(seqs[0], joins[0][0], 'right')
    layout, descs = ['%s(%s)' % (pieces[0].label(), strand)], []
    for i in range(1, len(pieces)):
        left_end = joins[i - 1][1]
        if i < len(joins) and joins[i][0] == left_end:
            raise ValueError('%s joined twice at its %s end' % (pieces[i].name, left_end))
        part, strand = oriented(seqs[i], left_end, 'left')
        seq, desc, confirmed, join_warnings = join(seq, part, joins[i - 1][2], insert,
                                                   os.path.join(workdir, 'join%d' % i), bowtie2, threads,
                                                   max_overlap[i - 1], blastn)
        descs.append(desc)
        warnings += join_warnings
        if not confirmed:
            warnings.append('join_not_confirmed')
        layout.append('%s(%s)' % (pieces[i].label(), strand))
    first_contig = next(i for i, p in enumerate(pieces) if p.kind == 'contig')
    if layout[first_contig].endswith('(-)'):
        seq = revcomp(seq)
        layout = [x[:-2] + ('-)' if x.endswith('(+)') else '+)') for x in reversed(layout)]
        descs = descs[::-1]
    return seq, '|'.join(layout), descs, sorted(set(warnings)), notes


# ── Per linkage ─────────────────────────────────────────────────────────────

def subfolders(vis_dir, marker, mag):
    folder = os.path.join(vis_dir, '%s%s%s' % (marker, VIS_SEP, mag)) if vis_dir else ''
    if not folder or not os.path.isdir(folder):
        return folder, []
    return folder, sorted(d for d in os.listdir(folder) if os.path.isdir(os.path.join(folder, d)))


def place(marker, mag, rnd, seq_16s, contig_seqs, calls, vis_rd1, vis_rd2, insert, workdir,
          bowtie2='bowtie2', threads=1, blastn='blastn'):
    """{'scaffolds': [...], 'contigs': {contig: link's ends or None}, 'note'}
    for one linkage. contig_seqs: {contig: sequence} of the MAG."""
    result = {'scaffolds': [], 'contigs': {}, 'note': ''}
    folder, subs = subfolders(vis_rd1 if rnd == 'Rd1' else vis_rd2, marker, mag)
    if not subs:
        result['note'] = 'no linking reads saved by link'
        return result

    def contig_piece(contig):
        if contig not in contig_seqs:
            raise KeyError('MAG %s has no contig %s' % (mag, contig))
        kept, left, right = link_contig(contig_seqs[contig], calls.get('%s%s%s' % (mag, GNM_TO_CTG, contig), []))
        return Piece(contig, 'contig', kept, left, right)

    s16 = Piece(marker, '16S', seq_16s)
    plans = []
    if rnd == 'Rd1':
        prefix = '%s%s%s%s' % (marker, VIS_SEP, mag, VIS_SEP)
        by_end = defaultdict(list)
        for sub in subs:
            if not sub.startswith(prefix):
                continue
            contig = sub[len(prefix):]
            ends = link_ends(folder, sub)
            result['contigs'][contig] = ends
            if ends and 'Marker' in ends and 'MAG' in ends:
                f = tablet_files(folder, sub)
                by_end[ends['Marker']].append((contig, ends['MAG'], ([f['r1']], [f['r2']])))
        if len(by_end.get('L', [])) == 1 and len(by_end.get('R', [])) == 1 \
                and by_end['L'][0][0] != by_end['R'][0][0]:
            (a, end_a, reads_a), = by_end['L']
            (b, end_b, reads_b), = by_end['R']
            plans.append(([contig_piece(a), s16, contig_piece(b)],
                          [(end_a, 'L', reads_a), ('R', end_b, reads_b)]))
        else:
            for end16 in ('L', 'R'):
                for contig, end_c, reads in by_end.get(end16, []):
                    plans.append(([contig_piece(contig), s16], [(end_c, end16, reads)]))
    else:
        to_16s = [s for s in subs if s.endswith(VIS_SEP + marker)]
        to_ctg = [s for s in subs if not s.endswith(VIS_SEP + marker)]
        if len(to_16s) != 1 or len(to_ctg) != 1:
            result['note'] = 'round 2 Tablet folders not as expected: %s' % ', '.join(subs)
            return result
        mini = to_16s[0][:-len(VIS_SEP + marker)]
        m = re.match(r'^%s%s%s%s(.+)_([lr])$' % (re.escape(mini), VIS_SEP, re.escape(mag), VIS_SEP), to_ctg[0])
        mini_seq = mini_sequence(folder, to_ctg[0], mini)
        ends = link_ends(folder, to_16s[0])
        if not m or not mini_seq:
            result['note'] = 'round 2 contig or mini-assembly not found (%s)' % to_ctg[0]
            return result
        contig, end_c = m.group(1), m.group(2).upper()
        long_overlap = max(len(mini_seq), MAX_OVERLAP)
        if not (ends and 'Marker' in ends and 'Mini' in ends):
            # Reads in the middle: the mini-assembly holds part of the 16S;
            # their ends are those of their longest overlap.
            best = None
            for end_mini in 'LR':
                for end16 in 'LR':
                    found = best_overlap(oriented(mini_seq, end_mini, 'right')[0],
                                         oriented(seq_16s, end16, 'left')[0], long_overlap)
                    if found and (best is None or found[0] > best[0]):
                        best = (found[0], {'Mini': end_mini, 'Marker': end16})
            ends = best[1] if best else None
        result['contigs'][contig] = ends
        if ends:
            mini_end_ctg = 'L' if ends['Mini'] == 'R' else 'R'
            f16, fctg = tablet_files(folder, to_16s[0]), tablet_files(folder, to_ctg[0])
            plans.append(([contig_piece(contig), Piece(mini, 'mini', mini_seq), s16],
                          [(end_c, mini_end_ctg, ([fctg['r1']], [fctg['r2']]), long_overlap),
                           (ends['Mini'], ends['Marker'], ([f16['r1']], [f16['r2']]), long_overlap)]))

    for n, (pieces, joins) in enumerate(plans):
        try:
            seq, layout, descs, warnings, notes = chain(pieces, joins, insert,
                                                        os.path.join(workdir, 'scaffold%d' % n), bowtie2, threads,
                                                        blastn)
        except ValueError as error:
            result['note'] = str(error)
            continue
        result['scaffolds'].append({'contigs': [p.name for p in pieces if p.kind == 'contig'],
                                    'seq': seq, 'layout': layout, 'joins': descs,
                                    'warnings': warnings, 'notes': notes})
    return result


def placement(result, own_pid, min_iden):
    """scaffolded, already_in_MAG (the MAG's own 16S is the linked one),
    conflict_with_MAG_16S (the MAG's own 16S differs) or unplaced."""
    if result['scaffolds']:
        return 'scaffolded'
    if own_pid is None:
        return 'unplaced'
    return 'already_in_MAG' if own_pid >= min_iden else 'conflict_with_MAG_16S'


def scaffold_id(contigs, marker):
    return '_with_'.join([contigs[0], marker] + contigs[1:])


def write_mag(path, records, scaffolds, unplaced):
    """The MAG with each scaffold in place of the contigs it holds, then the
    16S that could not be placed as records of their own."""
    used = {c for s in scaffolds for c in s['contigs']}
    with open(path, 'w') as handle:
        for name, header, seq in records:
            if name not in used:
                handle.write('>%s\n%s\n' % (header, wrap(seq)))
        for s in scaffolds:
            handle.write('>%s 16S=%s round=%s layout=%s\n%s\n' % (
                s['id'], s['marker'], s['round'], s['layout'], wrap(s['seq'])))
        for marker, seq, why in unplaced:
            handle.write('>%s placement=%s\n%s\n' % (marker, why, wrap(seq)))
