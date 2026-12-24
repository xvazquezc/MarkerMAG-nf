#!/usr/bin/env python3
"""Every candidate 16S-MAG linkage of a `MarkerMAG link` run, what became of it, and warnings.

MarkerMAG link reports only the linkages it keeps. This reads its working
directory and writes, next to them:

  <prefix>_linkage_candidates.tsv   every 16S-MAG pair with linking reads: the
                                    round, the number of read pairs and its
                                    status:
        linked                    kept (in <prefix>_linkages_by_genome.txt)
        failed_QC                 round 1: no contig of the MAG passed the
                                  read checks (linkages_QC.txt)
        below_min_link            fewer read pairs than -min_link
        16S_linked_to_other_MAG   the 16S was linked to another MAG
        MAG_linked_to_other_16S   the MAG was linked to another 16S
        not_selected              left out by link's other rules (16S
                                  similarity, ties)
  <prefix>_16S_status.tsv           every 16S given to link: its length, whether
                                    it passed the length filter, its status
                                    (linked, near_miss: a candidate that
                                    passed the read checks but was not kept,
                                    failed_QC_only, no_candidate,
                                    below_min_len), its best candidate, the
                                    MAGs it matches and its warnings
  <prefix>_linkage_warnings.tsv     every linkage, with the other MAGs its 16S
                                    matches, the MAG's own 16S (if any) and the
                                    linked 16S's identity to it, and warnings
  <prefix>_16S_linked.fasta         the linked 16S
  <prefix>_16S_near_miss.fasta      the 16S with candidates but no linkage
                                    (near_miss and failed_QC_only)
  <prefix>_16S_scaffolds.tsv        every linkage's placement: the scaffold(s)
                                    joining the 16S to the contig(s) its
                                    linking reads reach, how each join was
                                    made, and whether it is trusted
  <prefix>_MAGs_with_16S/all/       every linked MAG, each scaffold in place of
                                    the contig(s) it holds; a 16S that could
                                    not be placed is added as a record of its
                                    own (placement unplaced or
                                    conflict_with_MAG_16S)
  <prefix>_MAGs_with_16S/trusted/   the MAGs with a trusted linkage, with only
                                    those linkages' scaffolds

Placements (markermag_scaffold_16s.py; with --vis_rd1/--vis_rd2 and the MAGs):
  scaffolded               the 16S joined to the contig(s): one, one at each
                           16S end, or a copy of the 16S on each contig at the
                           same 16S end (several rRNA operons)
  already_in_MAG           link's reads are inside the 16S and a contig, and
                           the MAG's own 16S is the linked one (at least
                           100 - --max_16s_div % identical): no change
  conflict_with_MAG_16S    the same, but the MAG's own 16S is a different one
  unplaced                 no join, and the MAG has no 16S of its own
A linkage is trusted when it has no warning and is scaffolded or
already_in_MAG.

Warnings:
  multi_MAG(n)             the 16S matches n >= 2 MAGs: candidates that passed
                           the read checks (any round), whatever was linked
  contig_end_16S_differs   link removed a 16S from the end of the joined contig
                           that is not the linked 16S (left out of the
                           scaffold)
  join_not_confirmed       a join with no overlap, no reads across it and too
                           few read pairs to size the gap (100 N)
  expected_overlap_not_found
                           the read pairs put the 16S and contig ends
                           overlapping by 50 bp or more, but they do not
                           overlap (nor do the reads close the join): the
                           sequences contradict the pairs
  divergent_from_MAG_16S   the linked MAG has a 16S of its own (barrnap, at
                           least --own_16s_min_len bp) on a contig of at least
                           --own_16s_min_ctg_len bp, and the linked 16S is less
                           than 100 - --max_16s_div % identical to it (best of
                           the MAG's 16S; longest alignment, which must cover
                           half of the MAG's 16S). A MAG's 16S on a shorter
                           contig, which may be misbinned, gives only a note.
  internal_link_without_16S
                           round 1, no scaffold: link's reads reach none of
                           the contigs' ends (linkages_QC.txt; link took
                           >= 750 bp matched instead), but barrnap finds no 16S
                           of at least --own_16s_min_len bp on those contigs,
                           so there is no 16S there to check the linked one
                           against

Linkages are read as written by MarkerMAG (rd1: <prefix>_stats_combined.txt,
the genome-level counts after the read checks, and <prefix>_linkages_QC.txt,
the contig-level candidates; rd2: stats_GapFilling_gnm.txt). The MAGs' 16S are
from link's barrnap run on the MAGs (input_MAGs/combined_barrnap.gff, contigs
named <MAG>___C___<contig>).
"""

import argparse
import csv
import glob
import os
import subprocess
import sys
import tempfile
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import markermag_scaffold_16s as S  # noqa: E402

GNM_TO_CTG = '___C___'


def read_fasta(path, wanted=None):
    """[(id, header, sequence)]; only the ids in wanted, if given."""
    records, name, header, parts = [], None, None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if name is not None and (wanted is None or name in wanted):
                    records.append((name, header, ''.join(parts)))
                header = line[1:]
                name, parts = header.split()[0], []
            elif line:
                parts.append(line)
    if name is not None and (wanted is None or name in wanted):
        records.append((name, header, ''.join(parts)))
    return records


def read_link_counts(path):
    """MarkerMAG's MarkerGene__<16S>,GenomicSeq__<MAG>,<n> table."""
    counts = {}
    if not path or not os.path.isfile(path):
        return counts
    with open(path) as handle:
        for row in csv.reader(handle):
            if not row or row[0] == 'MarkerGene':
                continue
            marker = row[0][len('MarkerGene__'):] if row[0].startswith('MarkerGene__') else row[0]
            genome = row[1][len('GenomicSeq__'):] if row[1].startswith('GenomicSeq__') else row[1]
            counts[(marker, genome)] = int(row[2])
    return counts


def read_qc_candidates(path):
    """Round-1 contig-level candidates, summed per 16S-MAG pair."""
    counts = defaultdict(int)
    if not path or not os.path.isfile(path):
        return counts
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 3:
                continue
            counts[(cols[0], cols[1].split(GNM_TO_CTG)[0])] += int(cols[2])
    return counts


def read_linkages(path):
    linked = {}
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            cols = line.rstrip('\n').split('\t')
            if len(cols) >= 4:
                linked[(cols[0], cols[1])] = (int(cols[2]), cols[3])
    return linked


def read_mag_16s(gff, min_len):
    """{MAG: [(contig, start, end, strand)]}: barrnap 16S of at least min_len bp."""
    genes = defaultdict(list)
    with open(gff) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9 or 'Name=16S_rRNA' not in cols[8]:
                continue
            start, end = int(cols[3]), int(cols[4])
            if end - start + 1 >= min_len and GNM_TO_CTG in cols[0]:
                mag, contig = cols[0].split(GNM_TO_CTG, 1)
                genes[mag].append((contig, start, end, cols[6]))
    return genes


def revcomp(seq):
    return seq[::-1].translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))


def mag_contigs(wanted, mag_dir, mag_ext, mag_fasta):
    """{(MAG, contig): sequence} of the contigs in wanted ({MAG: {contig}})."""
    if mag_fasta:
        names = {'%s%s%s' % (mag, GNM_TO_CTG, c) for mag, contigs in wanted.items() for c in contigs}
        return {tuple(name.split(GNM_TO_CTG, 1)): seq for name, _, seq in read_fasta(mag_fasta, names)}
    found = {}
    for mag, contigs in wanted.items():
        path = os.path.join(mag_dir, '%s.%s' % (mag, mag_ext))
        for name, _, seq in read_fasta(path, set(contigs)):
            found[(mag, name)] = seq
    return found


def best_alignments(blastn, query, subject, workdir):
    """{(query, subject): (pident, aligned length)} of the longest HSP."""
    out = os.path.join(workdir, 'own_vs_linked.tab')
    # -task blastn (11 bp seeds): divergent 16S are aligned too.
    subprocess.run([blastn, '-task', 'blastn', '-query', query, '-subject', subject, '-outfmt',
                    '6 qseqid sseqid pident length', '-out', out], check=True)
    best = {}
    with open(out) as handle:
        for line in handle:
            q, s, pid, length = line.split('\t')
            key, value = (q, s), (float(pid), int(length))
            if key not in best or value[1] > best[key][1]:
                best[key] = value
    return best


def read_qc_contig_ends(path):
    """{(16S, MAG, contig): whether link's reads reach the contig end}, from
    linkages_QC.txt's Linked_to_ctg_end column (True(n pct) / False(n pct))."""
    ends = {}
    if not path or not os.path.isfile(path):
        return ends
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 5 or GNM_TO_CTG not in cols[1]:
                continue
            mag, contig = cols[1].split(GNM_TO_CTG, 1)
            ends[(cols[0], mag, contig)] = cols[4].startswith('True')
    return ends


def internal_without_16s(rnd, result, mag_genes, contig_ends):
    """A round-1 linkage with no scaffold whose contigs link's reads reach
    only inside (contig_ends False for every one: link took >= 750 bp
    matched instead of the end), none of them with a 16S in mag_genes.
    contig_ends: {contig: reads reach its end} for this linkage."""
    contigs = set(result['contigs'])
    with_16s = {gene[0] for gene in mag_genes}
    return bool(rnd == 'Rd1' and contigs and not result['scaffolds']
                and all(contig_ends.get(c) is False for c in contigs) and not contigs & with_16s)


def one_file(pattern, required=True):
    found = sorted(glob.glob(pattern))
    if not found:
        if required:
            sys.exit('ERROR: no file matches %s' % pattern)
        return None
    if len(found) > 1:
        sys.exit('ERROR: several files match %s: %s' % (pattern, ', '.join(found)))
    return found[0]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--prefix', required=True, help='MarkerMAG link output prefix (-p)')
    parser.add_argument('--min_link', type=int, required=True, help='link -min_link')
    parser.add_argument('--wd', default=None,
                        help='MarkerMAG link working directory (<prefix>_MarkerMAG_wd): '
                             'the files below are taken from it unless given')
    parser.add_argument('--linkages', help='<prefix>_linkages_by_genome.txt')
    parser.add_argument('--qc_16s', help='the 16S that passed the length filter (*_min<N>bp.fasta)')
    parser.add_argument('--all_16s', help='all the 16S given to link (*_all.fasta; optional)')
    parser.add_argument('--stats_combined', help='rd1: <prefix>_stats_combined.txt')
    parser.add_argument('--linkages_qc', help='rd1: <prefix>_linkages_QC.txt')
    parser.add_argument('--gapfilling', help='rd2: stats_GapFilling_gnm.txt (optional)')
    parser.add_argument('--mag_gff', help="link's barrnap calls on the MAGs "
                                          '(input_MAGs/combined_barrnap.gff; without it, '
                                          "no check against the MAGs' own 16S)")
    parser.add_argument('--mag_dir', help='the MAG folder given to link (-mag)')
    parser.add_argument('--mag_ext', default='fasta', help='the MAG file extension (-x; default: fasta)')
    parser.add_argument('--mag_fasta', help="link's combined MAGs (input_MAGs/*_combined.fa), "
                                            'instead of --mag_dir')
    parser.add_argument('--max_16s_div', type=float, default=1.0,
                        help='link -max_16s_div: a linked 16S less than 100 - this %% identical '
                             "to the MAG's own 16S is divergent (default: 1)")
    parser.add_argument('--own_16s_min_len', type=int, default=500,
                        help="shortest barrnap 16S of a MAG taken as the MAG's own (default: 500)")
    parser.add_argument('--own_16s_min_ctg_len', type=int, default=10000,
                        help="shortest contig whose 16S is taken as the MAG's own for the "
                             'divergence warning (default: 10000; a full rRNA operon is ~5 kb)')
    parser.add_argument('--blastn', default='blastn', help='blastn executable (default: blastn)')
    parser.add_argument('--vis_rd1', help="link's <prefix>_linkage_visualization_rd1 folder (the "
                                          'linking reads of each linkage): with the MAGs, the 16S '
                                          'are joined to their contigs')
    parser.add_argument('--vis_rd2', help="link's <prefix>_linkage_visualization_rd2 folder")
    parser.add_argument('--sam_16s', help="link's reads-to-16S alignment "
                                          '(<prefix>_rd1_wd/<prefix>_input_reads_to_16S_sorted.sam): '
                                          'the library insert size, to size gaps')
    parser.add_argument('--insert_size', type=int, default=0,
                        help='library insert size (bp) instead of the one from --sam_16s '
                             '(default: from --sam_16s, else %d)' % S.DEFAULT_INSERT)
    parser.add_argument('--bowtie2', default='bowtie2', help='bowtie2 executable (default: bowtie2; '
                                                             'bowtie2-build next to it)')
    parser.add_argument('--threads', type=int, default=1, help='bowtie2 threads (default: 1)')
    parser.add_argument('--out_prefix', default=None, help='output prefix (default: --prefix)')
    args = parser.parse_args(argv)
    p, wd = args.prefix, args.wd
    out = args.out_prefix or p

    if wd:
        rd1_wd = os.path.join(wd, '%s_rd1_wd' % p)
        args.linkages = args.linkages or os.path.join(wd, '%s_linkages_by_genome.txt' % p)
        args.qc_16s = args.qc_16s or one_file(os.path.join(wd, '*_min*bp.fasta'))
        args.all_16s = args.all_16s or one_file(os.path.join(wd, '*_all.fasta'), required=False)
        args.stats_combined = args.stats_combined or os.path.join(rd1_wd, '%s_stats_combined.txt' % p)
        args.linkages_qc = args.linkages_qc or os.path.join(rd1_wd, '%s_linkages_QC.txt' % p)
        args.gapfilling = args.gapfilling or os.path.join(wd, '%s_rd2_wd' % p, 'stats_GapFilling_gnm.txt')
        for rnd in ('rd1', 'rd2'):
            vis = os.path.join(wd, '%s_linkage_visualization_%s' % (p, rnd))
            if not getattr(args, 'vis_' + rnd) and os.path.isdir(vis):
                setattr(args, 'vis_' + rnd, vis)
        sam = os.path.join(rd1_wd, '%s_input_reads_to_16S_sorted.sam' % p)
        if not args.sam_16s and os.path.isfile(sam):
            args.sam_16s = sam
        input_mags = os.path.join(rd1_wd, 'input_MAGs')
        if not args.mag_gff and os.path.isfile(os.path.join(input_mags, 'combined_barrnap.gff')):
            args.mag_gff = os.path.join(input_mags, 'combined_barrnap.gff')
        if not args.mag_dir and not args.mag_fasta:
            args.mag_fasta = one_file(os.path.join(input_mags, '*_combined.fa'), required=False)
    for option in ('linkages', 'qc_16s', 'stats_combined', 'linkages_qc'):
        if not getattr(args, option):
            parser.error('--%s (or --wd) is required' % option)
    if args.mag_gff and not (args.mag_dir or args.mag_fasta):
        parser.error('--mag_gff needs --mag_dir or --mag_fasta')

    linked = read_linkages(args.linkages)
    rd1 = read_link_counts(args.stats_combined)
    rd1_qc = read_qc_candidates(args.linkages_qc)
    qc_ends = read_qc_contig_ends(args.linkages_qc)
    rd2 = read_link_counts(args.gapfilling)

    qc_16s = read_fasta(args.qc_16s)
    all_16s = read_fasta(args.all_16s) if args.all_16s else qc_16s
    passed_length = {name for name, _, _ in qc_16s}
    seq_16s = {name: seq for name, _, seq in all_16s}

    linked_mags_of_16s = defaultdict(set)
    linked_16s_of_mag = defaultdict(set)
    for (marker, mag) in linked:
        linked_mags_of_16s[marker].add(mag)
        linked_16s_of_mag[mag].add(marker)
    linked_mag_set = {mag for (_, mag) in linked}

    def status_of(marker, mag, reads, rnd):
        if linked.get((marker, mag), (None, None))[1] == rnd:
            return 'linked'
        if reads < args.min_link:
            return 'below_min_link'
        if linked_mags_of_16s[marker] - {mag}:
            return '16S_linked_to_other_MAG'
        if linked_16s_of_mag[mag] - {marker}:
            return 'MAG_linked_to_other_16S'
        return 'not_selected'

    candidates = []
    for (marker, mag), reads in rd1.items():
        candidates.append((marker, mag, 'Rd1', reads, status_of(marker, mag, reads, 'Rd1')))
    for (marker, mag), reads in rd1_qc.items():
        if (marker, mag) not in rd1:
            candidates.append((marker, mag, 'Rd1', reads, 'failed_QC'))
    for (marker, mag), reads in rd2.items():
        candidates.append((marker, mag, 'Rd2', reads, status_of(marker, mag, reads, 'Rd2')))
    candidates.sort(key=lambda c: (c[0], -c[3], c[1], c[2]))

    by_16s = defaultdict(list)
    for c in candidates:
        by_16s[c[0]].append(c)

    # The MAGs each 16S matches: candidates that passed the read checks.
    matching = {}
    for marker, cands in by_16s.items():
        best = {}
        for c in cands:
            if c[4] != 'failed_QC' and (c[1] not in best or c[3] > best[c[1]][3]):
                best[c[1]] = c
        matching[marker] = sorted(best.values(), key=lambda c: (-c[3], c[1]))

    def multi_mag_warning(marker):
        n = len(matching.get(marker, []))
        return 'multi_MAG(%d)' % n if n >= 2 else ''

    # The linked MAGs' own 16S, and the linked 16S's identity to them.
    min_iden = 100 - args.max_16s_div
    own = {}  # (16S, MAG) -> dict
    mag_genes = read_mag_16s(args.mag_gff, args.own_16s_min_len) if args.mag_gff else {}
    if args.mag_gff:
        with tempfile.TemporaryDirectory(dir='.') as workdir:
            own_fa = os.path.join(workdir, 'mag_16S.fasta')
            linked_fa = os.path.join(workdir, 'linked_16S.fasta')
            gene_info = {}
            wanted = {mag: {g[0] for g in mag_genes[mag]}
                      for mag in linked_mag_set if mag_genes.get(mag)}
            contigs = mag_contigs(wanted, args.mag_dir, args.mag_ext, args.mag_fasta)
            with open(own_fa, 'w') as handle:
                for mag in sorted(wanted):
                    for contig, start, end, strand in mag_genes[mag]:
                        if (mag, contig) not in contigs:
                            sys.exit('ERROR: contig %s of MAG %s (barrnap) not found' % (contig, mag))
                        contig_seq = contigs[(mag, contig)]
                        seq = contig_seq[start - 1:end]
                        if strand == '-':
                            seq = revcomp(seq)
                        gene_id = '%s%s%s:%d-%d' % (mag, GNM_TO_CTG, contig, start, end)
                        gene_info[gene_id] = (mag, contig, len(contig_seq), len(seq))
                        handle.write('>%s\n%s\n' % (gene_id, seq))
            with open(linked_fa, 'w') as handle:
                for marker in sorted(linked_mags_of_16s):
                    handle.write('>%s\n%s\n' % (marker, seq_16s[marker]))
            best = best_alignments(args.blastn, own_fa, linked_fa, workdir) if gene_info else {}
        for (marker, mag) in linked:
            rows = []
            for gene_id, (gene_mag, contig, ctg_len, gene_len) in gene_info.items():
                if gene_mag != mag:
                    continue
                pid, length = best.get((gene_id, marker), (0.0, 0))
                if length < gene_len / 2:
                    pid = 0.0  # no alignment over half of the MAG's 16S
                rows.append((ctg_len >= args.own_16s_min_ctg_len, pid, length, gene_id, ctg_len))
            if rows:
                long_rows = [r for r in rows if r[0]]
                use = max(long_rows or rows, key=lambda r: (r[1], r[2]))
                own[(marker, mag)] = {'gene': use[3].split(GNM_TO_CTG, 1)[1], 'ctg_len': use[4],
                                      'pid': use[1], 'aln': use[2], 'long': bool(long_rows),
                                      'n': len(rows)}

    def own_warning(marker, mag):
        info = own.get((marker, mag))
        if not info or info['pid'] >= min_iden:
            return '', ''
        if info['long']:
            return 'divergent_from_MAG_16S', ''
        return '', ("divergent from the MAG's 16S, which is only on contigs under %d bp "
                    '(may be misbinned)' % args.own_16s_min_ctg_len)

    # Each linkage's 16S joined to its contig(s), and the MAGs with them.
    placed = {}   # (16S, MAG) -> {'placement', 'scaffolds', 'note', 'warnings', 'trusted'}
    scaffolding = bool((args.vis_rd1 or args.vis_rd2) and (args.mag_dir or args.mag_fasta))
    mag_ext = args.mag_ext if args.mag_dir else 'fasta'
    if scaffolding:
        if args.insert_size:
            insert, insert_from = args.insert_size, 'given'
        else:
            found = S.insert_size(args.sam_16s) if args.sam_16s and os.path.isfile(args.sam_16s) else None
            insert, insert_from = (found[0], 'median of %d pairs' % found[1]) if found else (
                S.DEFAULT_INSERT, 'default: no reads-to-16S pairs')
        print('%s: library insert size %d bp (%s)' % (p, insert, insert_from))
        calls = S.read_16s_calls(args.mag_gff) if args.mag_gff else {}
        mag_records = {}
        for mag in sorted(linked_mag_set):
            if args.mag_dir:
                mag_records[mag] = S.read_fasta(os.path.join(args.mag_dir, '%s.%s' % (mag, args.mag_ext)))
        if args.mag_fasta:
            for name, header, seq in S.read_fasta(args.mag_fasta):
                mag, sep, contig = name.partition(GNM_TO_CTG)
                if sep and mag in linked_mag_set:
                    mag_records.setdefault(mag, []).append((contig, contig, seq))
        with tempfile.TemporaryDirectory(dir='.') as workdir:
            for n, ((marker, mag), (reads, rnd)) in enumerate(sorted(linked.items())):
                contig_seqs = {name: seq for name, _, seq in mag_records.get(mag, [])}
                try:
                    result = S.place(marker, mag, rnd, seq_16s[marker], contig_seqs, calls, args.vis_rd1,
                                     args.vis_rd2, insert, os.path.join(workdir, 'linkage%d' % n),
                                     args.bowtie2, args.threads, args.blastn)
                except KeyError as error:   # a contig link named is not in the MAG
                    result = {'scaffolds': [], 'contigs': {}, 'note': str(error).strip('"\'')}
                info = own.get((marker, mag))
                placement = S.placement(result, info['pid'] if info else None, min_iden)
                for i, sc in enumerate(result['scaffolds']):
                    sc.update(id=S.scaffold_id(sc['contigs'], marker), marker=marker, round=rnd)
                warnings = sorted({w for sc in result['scaffolds'] for w in sc['warnings']})
                ends = {c: qc_ends.get((marker, mag, c)) for c in result['contigs']}
                if args.mag_gff and internal_without_16s(rnd, result, mag_genes.get(mag, []), ends):
                    warnings.append('internal_link_without_16S')
                note = result['note']
                if placement in ('already_in_MAG', 'conflict_with_MAG_16S'):
                    note = "; ".join(x for x in (note, "MAG's own 16S %s (%.1f%% identical)" % (
                        info['gene'], info['pid'])) if x)
                placed[(marker, mag)] = {'placement': placement, 'scaffolds': result['scaffolds'],
                                         'note': note, 'warnings': warnings, 'contigs': result['contigs']}

    def linkage_warnings(marker, mag):
        warnings = [w for w in (multi_mag_warning(marker), own_warning(marker, mag)[0]) if w]
        return warnings + placed.get((marker, mag), {}).get('warnings', [])

    def trusted(marker, mag):
        info = placed.get((marker, mag))
        return bool(info and info['placement'] in ('scaffolded', 'already_in_MAG')
                    and not linkage_warnings(marker, mag))

    with open('%s_linkage_candidates.tsv' % out, 'w') as handle:
        handle.write('16S\tMAG\tRound\tReads\tStatus\tMAG(s)_linked_to_16S\t16S_linked_to_MAG\n')
        for marker, mag, rnd, reads, status in candidates:
            handle.write('%s\t%s\t%s\t%d\t%s\t%s\t%s\n' % (
                marker, mag, rnd, reads, status,
                ','.join(sorted(linked_mags_of_16s[marker])) or '-',
                ','.join(sorted(linked_16s_of_mag[mag])) or '-'))

    warned = defaultdict(int)
    with open('%s_linkage_warnings.tsv' % out, 'w') as handle:
        handle.write('16S\tMAG\tRound\tReads\tMAGs_matching_16S\tOther_MAGs(reads,round,status)\t'
                     'MAG_own_16S\tMAG_own_16S_contig_len\tIdentity_to_MAG_own_16S(aligned_bp)\t'
                     'Warnings\tPlacement\tScaffolds\tTrusted\tNote\n')
        for (marker, mag), (reads, rnd) in sorted(linked.items(), key=lambda x: (x[0][1], x[0][0])):
            others = [c for c in matching.get(marker, []) if c[1] != mag]
            info = own.get((marker, mag))
            note = own_warning(marker, mag)[1]
            warnings = linkage_warnings(marker, mag)
            for w in warnings:
                warned[w.split('(')[0]] += 1
            pl = placed.get((marker, mag))
            handle.write('%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' % (
                marker, mag, rnd, reads, len(matching.get(marker, [])),
                ','.join('%s(%d,%s,%s)' % (c[1], c[3], c[2], c[4]) for c in others) or '-',
                info['gene'] if info else '-', info['ctg_len'] if info else '-',
                ('%.1f(%d)' % (info['pid'], info['aln']) if info['pid'] else 'no_alignment') if info else '-',
                ','.join(warnings) or '-',
                pl['placement'] if pl else '-',
                ','.join(sc['id'] for sc in pl['scaffolds']) or '-' if pl else '-',
                ('yes' if trusted(marker, mag) else 'no') if pl else '-',
                '; '.join(x for x in (note, pl['note'] if pl else '') if x) or '-'))

    statuses = {}
    with open('%s_16S_status.tsv' % out, 'w') as handle:
        handle.write('16S\tLength\tPassed_length_filter\tStatus\tLinked_MAG\t'
                     'Best_candidate_MAG\tBest_candidate_reads\tBest_candidate_round\t'
                     'Best_candidate_status\tCandidate_MAGs\tMAGs_matching\tWarnings\tPlacement\tTrusted\n')
        for name, _, seq in all_16s:
            cands = by_16s.get(name, [])
            passed_qc = [c for c in cands if c[4] != 'failed_QC']
            if name not in passed_length:
                status = 'below_min_len'
            elif linked_mags_of_16s[name]:
                status = 'linked'
            elif passed_qc:
                status = 'near_miss'
            elif cands:
                status = 'failed_QC_only'
            else:
                status = 'no_candidate'
            statuses[name] = status
            best = (passed_qc or cands or [None])[0]
            warnings = [multi_mag_warning(name)] if multi_mag_warning(name) else []
            warnings += sorted({w for m in linked_mags_of_16s[name] for w in linkage_warnings(name, m)}
                               - set(warnings))
            mags = sorted(m for m in linked_mags_of_16s[name] if (name, m) in placed)
            handle.write('%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\n' % (
                name, len(seq), 'yes' if name in passed_length else 'no', status,
                ','.join(sorted(linked_mags_of_16s[name])) or '-',
                best[1] if best else '-', best[3] if best else '-',
                best[2] if best else '-', best[4] if best else '-',
                len({c[1] for c in cands}), len(matching.get(name, [])),
                ','.join(warnings) or '-',
                ','.join('%s:%s' % (m, placed[(name, m)]['placement']) for m in mags) or '-',
                ','.join('%s:%s' % (m, 'yes' if trusted(name, m) else 'no') for m in mags) or '-'))

    with open('%s_16S_linked.fasta' % out, 'w') as linked_out, \
            open('%s_16S_near_miss.fasta' % out, 'w') as near_out:
        for name, _, seq in qc_16s:
            status = statuses.get(name)
            if status == 'linked':
                mags = sorted(linked_mags_of_16s[name])
                detail = ','.join('%s(%d,%s)' % (m, linked[(name, m)][0], linked[(name, m)][1]) for m in mags)
                linked_out.write('>%s MAG=%s\n%s\n' % (name, detail, seq))
            elif status in ('near_miss', 'failed_QC_only'):
                cands = by_16s[name]
                passed_qc = [c for c in cands if c[4] != 'failed_QC']
                best = (passed_qc or cands)[0]
                near_out.write('>%s status=%s best=%s(%d,%s,%s) candidates=%d\n%s\n' % (
                    name, status, best[1], best[3], best[2], best[4], len({c[1] for c in cands}), seq))

    # The MAGs with their 16S: all linkages, and the trusted ones only.
    if scaffolding:
        rows = []
        for kind in ('all', 'trusted'):
            folder = '%s_MAGs_with_16S/%s' % (out, kind)
            os.makedirs(folder, exist_ok=True)
            for mag in sorted(linked_mag_set):
                keys = sorted(((m, mag) for m in linked_16s_of_mag[mag]),
                              key=lambda k: (-linked[k][0], k[0]))
                if kind == 'trusted':
                    keys = [k for k in keys if trusted(*k)]
                if not keys or mag not in mag_records:
                    continue
                scaffolds, unplaced, used = [], [], set()
                for key in keys:
                    pl = placed[key]
                    for sc in pl['scaffolds']:
                        clash = used & set(sc['contigs'])
                        sc.setdefault('written', '')
                        if clash:
                            sc['written'] = 'not written: %s already in a scaffold of a 16S with more reads' % (
                                ','.join(sorted(clash)))
                            continue
                        used.update(sc['contigs'])
                        scaffolds.append(sc)
                    if pl['placement'] in ('unplaced', 'conflict_with_MAG_16S'):
                        unplaced.append((key[0], seq_16s[key[0]], pl['placement']))
                S.write_mag(os.path.join(folder, '%s.%s' % (mag, mag_ext)), mag_records[mag], scaffolds, unplaced)
        with open('%s_16S_scaffolds.tsv' % out, 'w') as handle:
            handle.write('MAG\t16S\tRound\tReads\tPlacement\tScaffold\tScaffold_length\tContigs\t'
                         'Layout\tJoins\tWarnings\tTrusted\tNote\n')
            for (marker, mag), (reads, rnd) in sorted(linked.items(), key=lambda x: (x[0][1], x[0][0])):
                pl = placed[(marker, mag)]
                warnings = ','.join(linkage_warnings(marker, mag)) or '-'
                trust = 'yes' if trusted(marker, mag) else 'no'
                link_ends = ','.join('%s(%s)' % (c, 'reads in the middle' if not e else
                                                 '16S %s end, %s end' % (e.get('Marker', '?'),
                                                                         'contig' if 'MAG' in e else 'mini'))
                                     for c, e in sorted(pl['contigs'].items()))
                if not pl['scaffolds']:
                    handle.write('%s\t%s\t%s\t%d\t%s\t-\t-\t%s\t-\t-\t%s\t%s\t%s\n' % (
                        mag, marker, rnd, reads, pl['placement'], link_ends or '-', warnings, trust,
                        pl['note'] or '-'))
                for sc in pl['scaffolds']:
                    note = '; '.join(x for x in sc['notes'] + [sc.get('written', ''), pl['note']] if x)
                    handle.write('%s\t%s\t%s\t%d\t%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n' % (
                        mag, marker, rnd, reads, pl['placement'], sc['id'], len(sc['seq']),
                        ','.join(sc['contigs']), sc['layout'], ' | '.join(sc['joins']),
                        warnings, trust, note or '-'))
        n_place = defaultdict(int)
        for pl in placed.values():
            n_place[pl['placement']] += 1
        print('%s: placements: %s; trusted %d' % (p, ', '.join('%s %d' % (k, n_place[k]) for k in sorted(n_place)),
                                                 sum(1 for k in placed if trusted(*k))))

    counts = defaultdict(int)
    for s in statuses.values():
        counts[s] += 1
    print('%s: %d 16S; %s' % (p, len(statuses), ', '.join('%s %d' % (k, counts[k]) for k in sorted(counts))))
    print('%s: %d linkages; warnings: %s' % (p, len(linked), ', '.join(
        '%s %d' % (k, warned[k]) for k in sorted(warned)) or 'none'))


if __name__ == '__main__':
    main()
