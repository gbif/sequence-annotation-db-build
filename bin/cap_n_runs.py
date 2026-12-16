#!/usr/bin/env python3
"""Shorten runs of N in a FASTA to at most --cap bases, and log every run shortened.

    python3 bin/cap_n_runs.py --cap 1 --manifest capped.tsv --dropped dropped.tsv \
        < in.fasta > out.fasta

vsearch scores N as a match for any base, so a reference that carries a GenBank
gap placeholder -- OR360811.1 has 510 Ns at 512..1021 -- matches any query that
lands in the gap at up to 100% identity. That false hit then outranks the real
one and can push it out of an identity window downstream. Capping the run keeps
every known base and the record's accession; only the placeholder shrinks.

Headers pass through untouched. Sequences are written on one line. The manifest
records each shortened run against the input: the record's first header field,
its source (field 14) and marker (field 15), the input length, the 1-based start
of the run and its original length, so any capped reference can be traced back
to the sequence its source published.

A record shorter than --min-length (default 32) after capping is not written
but listed in --dropped. vsearch --makeudb_usearch discards anything under 32
bases without failing, so without this step the index would silently hold fewer
records than the FASTA it was built from. In the 2026-09-30 index nine nbdl_12s
records were nothing but N, and capping left one base of each.

A summary goes to stderr; with --summary it is also written as key<TAB>value.
"""
import argparse
import re
import sys

NRUN = re.compile(rb'[Nn]+')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--cap', type=int, required=True,
                    help='longest run of N to keep, >= 1')
    ap.add_argument('--manifest', required=True,
                    help='TSV of every run shortened; /dev/null to discard')
    ap.add_argument('--dropped', required=True,
                    help='TSV of every record dropped as too short; /dev/null to discard')
    ap.add_argument('--min-length', type=int, default=32,
                    help="shortest record kept after capping (default 32, vsearch's own minimum)")
    ap.add_argument('--summary', help='optional key<TAB>value summary file')
    args = ap.parse_args()
    if args.cap < 1:
        ap.error('--cap must be >= 1; a cap of 0 would delete Ns and join the bases either side')

    cap = args.cap
    out = sys.stdout.buffer
    min_len = args.min_length
    seqs = changed = runs = removed = dropped = 0

    with open(args.manifest, 'w') as man, open(args.dropped, 'w') as drop:
        man.write('id\tdataset\ttargetGene\tseqLen\tstart\trunLen\tcappedTo\n')
        drop.write('id\tdataset\ttargetGene\tseqLen\tcappedLen\tnonNBases\n')

        def fields_of(header):
            f = header[1:].decode('utf-8', 'replace').split('|')
            return f[0], (f[13] if len(f) > 14 else ''), (f[14] if len(f) > 14 else '')

        def flush(header, chunks):
            nonlocal seqs, changed, runs, removed, dropped
            if header is None:
                return
            seq = b''.join(chunks)
            seqs += 1
            n_here = 0

            def shorten(m):
                nonlocal n_here
                run = m.end() - m.start()
                if run <= cap:
                    return m.group()
                n_here += 1
                if n_here == 1:
                    shorten.meta = fields_of(header)
                rid, ds, gene = shorten.meta
                man.write(f'{rid}\t{ds}\t{gene}\t{len(seq)}\t{m.start() + 1}\t{run}\t{cap}\n')
                shorten.removed += run - cap
                return m.group()[:cap]

            shorten.removed = 0
            new = NRUN.sub(shorten, seq)
            if n_here:
                changed += 1
                runs += n_here
                removed += shorten.removed
            if len(new) < min_len:
                dropped += 1
                rid, ds, gene = fields_of(header)
                known = len(new) - sum(len(m.group()) for m in NRUN.finditer(new))
                drop.write(f'{rid}\t{ds}\t{gene}\t{len(seq)}\t{len(new)}\t{known}\n')
                return
            out.write(header + b'\n' + new + b'\n')

        header, chunks = None, []
        for line in sys.stdin.buffer:
            line = line.rstrip(b'\r\n')
            if line.startswith(b'>'):
                flush(header, chunks)
                header, chunks = line, []
            elif line:
                chunks.append(line)
        flush(header, chunks)

    summary = {'cap': cap, 'sequences': seqs, 'sequencesCapped': changed,
               'runsCapped': runs, 'nBasesRemoved': removed,
               'droppedTooShort': dropped, 'written': seqs - dropped}
    print('  N runs: ' + ', '.join(f'{k}={v}' for k, v in summary.items()), file=sys.stderr)
    if args.summary:
        with open(args.summary, 'w') as s:
            for k, v in summary.items():
                s.write(f'{k}\t{v}\n')


if __name__ == '__main__':
    main()
