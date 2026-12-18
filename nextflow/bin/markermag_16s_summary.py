#!/usr/bin/env python3
"""The reconstructed 16S of a sample, whether or not they are linked to a MAG.

Writes, from the 16S after clustering and polishing (POLISH_16S):

  <prefix>_16S.fasta               every reconstructed 16S, as polished
  <prefix>_16S_min<N>bp.fasta      those of at least --min_len bp (the ones
                                   linking uses)
  <prefix>_16S.tsv                 one line per 16S: its length, whether it
                                   passes --min_len, and barrnap's 16S call
                                   on it (start-end, strand, full or partial
                                   and barrnap's note)
"""

import argparse
import os
import sys


def read_fasta(path):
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


def read_barrnap(gff):
    """{sequence: [(start, end, strand, product, note)]} of the 16S calls."""
    calls = {}
    with open(gff) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9 or 'Name=16S_rRNA' not in cols[8]:
                continue
            attrs = dict(kv.split('=', 1) for kv in cols[8].split(';') if '=' in kv)
            calls.setdefault(cols[0], []).append((int(cols[3]), int(cols[4]), cols[6],
                                                  attrs.get('product', ''), attrs.get('note', '')))
    return calls


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--prefix', required=True, help='output prefix (the sample)')
    parser.add_argument('--fasta', required=True, help='the clustered, polished 16S')
    parser.add_argument('--gff', help="barrnap's calls on them (POLISH_16S; optional)")
    parser.add_argument('--min_len', type=int, required=True, help='--min_16s_len: shortest 16S used for linking')
    args = parser.parse_args(argv)

    records = read_fasta(args.fasta)
    calls = read_barrnap(args.gff) if args.gff and os.path.isfile(args.gff) else None
    p = args.prefix
    passed = 0
    with open('%s_16S.fasta' % p, 'w') as all_out, \
            open('%s_16S_min%dbp.fasta' % (p, args.min_len), 'w') as long_out, \
            open('%s_16S.tsv' % p, 'w') as table:
        table.write('16S\tLength\tPassed_length_filter\tBarrnap_16S\tBarrnap_product\tBarrnap_note\n')
        for name, header, seq in records:
            all_out.write('>%s\n%s\n' % (header, seq))
            ok = len(seq) >= args.min_len
            if ok:
                long_out.write('>%s\n%s\n' % (header, seq))
                passed += 1
            if calls is None:
                call = ('not run', '-', '-')
            elif name in calls:
                hits = calls[name]
                call = (','.join('%d-%d(%s)' % (h[0], h[1], h[2]) for h in hits),
                        ','.join(h[3] or '-' for h in hits), ','.join(h[4] or '-' for h in hits))
            else:
                call = ('none', '-', '-')
            table.write('%s\t%d\t%s\t%s\t%s\t%s\n' % ((name, len(seq), 'yes' if ok else 'no') + call))
    print('%s: %d reconstructed 16S, %d of at least %d bp' % (p, len(records), passed, args.min_len))
    return 0


if __name__ == '__main__':
    sys.exit(main())
