#!/usr/bin/env python3
"""Screen MAH_alpha candidates for general Rieske oxygenase alpha-subunit motifs.

IMPORTANT: motifs demonstrate RO-alpha architecture, not MAH substrate specificity.
PASS = both motifs, sensible domain order, full-length heuristic.
REVIEW = at least one motif, or atypical structure/length.
FAIL = neither motif detected (can still reflect highly divergent fragments).
"""
import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path

RIESKE = re.compile(r'C.H.{15,17}C..H')
IRON = re.compile(r'D..H.{3,5}H')
PS00570 = re.compile(r'C.HR[GAR].{7,8}[GEKVI][NERAQ].{4,5}C.[FY]H')
VALID = set('ACDEFGHIKLMNPQRSTVWYBXZJUO*')


def read_fasta(path):
    seq_id = None
    seq_lines = []
    seen = Counter()
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if seq_id is not None:
                    yield seq_id, ''.join(seq_lines).upper().replace(' ', '')
                original = line[1:].split()[0]
                if not original:
                    raise ValueError('Empty FASTA ID')
                seen[original] += 1
                seq_id = original if seen[original] == 1 else f'{original}__dup{seen[original]}'
                seq_lines = []
            else:
                if seq_id is None:
                    raise ValueError('Sequence line before FASTA header')
                seq_lines.append(line.replace(' ', ''))
    if seq_id is not None:
        yield seq_id, ''.join(seq_lines).upper().replace(' ', '')


def hits(pattern, seq):
    return list(pattern.finditer(seq))


def fmt_positions(matches):
    return ';'.join(str(x.start() + 1) for x in matches)


def fmt_matches(matches):
    return ';'.join(x.group(0) for x in matches)


def screen(seq, min_len, max_len, gap_min, gap_max):
    rm = hits(RIESKE, seq)
    fe = hits(IRON, seq)
    ps = hits(PS00570, seq)
    pairs = [(r, f, f.start() - r.end()) for r in rm for f in fe
             if gap_min <= (f.start() - r.end()) <= gap_max]
    pairs.sort(key=lambda p: (
        -int(any(x.start() == p[0].start() for x in ps)),
        p[2], p[0].start()))
    chosen = pairs[0] if pairs else None
    issues = []
    if not rm:
        issues.append('no_Rieske_CxHx15-17Cx2H')
    if not fe:
        issues.append('no_Fe_Dx2Hx3-5H')
    if rm and fe and not chosen:
        issues.append('no_plausibly_ordered_motif_pair')
    if not (min_len <= len(seq) <= max_len):
        issues.append('length_outside_full_length_heuristic')
    if any(x not in VALID for x in seq):
        issues.append('invalid_residues')
    if '*' in seq or 'X' in seq or 'B' in seq or 'Z' in seq or 'J' in seq or 'U' in seq or 'O' in seq:
        issues.append('ambiguous_or_stop_residue')
    if not rm and not fe:
        status = 'FAIL'
    elif chosen and not any(x in issues for x in
             ('length_outside_full_length_heuristic', 'invalid_residues', 'ambiguous_or_stop_residue')):
        status = 'PASS'
    else:
        status = 'REVIEW'
    return dict(length=len(seq), status=status, reasons=';'.join(issues) if issues else 'both_core_motifs_ordered',
                Rieske_n=len(rm), Rieske_positions=fmt_positions(rm), Rieske_matches=fmt_matches(rm),
                Fe_n=len(fe), Fe_positions=fmt_positions(fe), Fe_matches=fmt_matches(fe),
                PROSITE_PS00570_n=len(ps), PROSITE_positions=fmt_positions(ps),
                selected_Rieske_pos=chosen[0].start()+1 if chosen else '',
                selected_Fe_pos=chosen[1].start()+1 if chosen else '',
                inter_motif_gap_aa=chosen[2] if chosen else '',
                selected_Rieske=chosen[0].group(0) if chosen else '',
                selected_Fe=chosen[1].group(0) if chosen else '')


def write_fasta(fh, identifier, seq):
    fh.write('>' + identifier + '\n')
    for i in range(0, len(seq), 80):
        fh.write(seq[i:i+80] + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-i', '--input', required=True, type=Path, help='Candidate MAH_alpha.faa')
    ap.add_argument('-o', '--outdir', required=True, type=Path)
    ap.add_argument('--min-full-len', type=int, default=320, help='Heuristic only, not from a universal literature threshold')
    ap.add_argument('--max-full-len', type=int, default=600, help='Heuristic only')
    ap.add_argument('--gap-min', type=int, default=20, help='Min residues between two motifs (heuristic)')
    ap.add_argument('--gap-max', type=int, default=350, help='Max residues between two motifs (heuristic)')
    args = ap.parse_args()
    if not args.input.is_file():
        ap.error('Input file does not exist: ' + str(args.input))
    args.outdir.mkdir(parents=True, exist_ok=True)
    records = []
    count = Counter()
    out_prefix = args.outdir / 'MAH_alpha_motif'
    paths = {s: out_prefix.with_name(out_prefix.name + '_' + s + '.faa') for s in ('PASS','REVIEW','FAIL')}
    with open(paths['PASS'], 'w') as p, open(paths['REVIEW'], 'w') as r, \
         open(paths['FAIL'], 'w') as f, open(args.outdir / 'MAH_alpha_motif_PASS_REVIEW.faa', 'w') as pr:
        output = {'PASS': p, 'REVIEW': r, 'FAIL': f}
        for ident, seq in read_fasta(args.input):
            result = screen(seq, args.min_full_len, args.max_full_len, args.gap_min, args.gap_max)
            records.append({'protein_id': ident, **result})
            count[result['status']] += 1
            write_fasta(output[result['status']], ident, seq)
            if result['status'] != 'FAIL':
                write_fasta(pr, ident, seq)
    if not records:
        raise SystemExit('ERROR: No FASTA sequences found')
    tsv = args.outdir / 'MAH_alpha_motif_screen.tsv'
    with open(tsv, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(records[0]), delimiter='\t')
        w.writeheader()
        w.writerows(records)
    summary = {'total': len(records), **count,
        'motifs': {'Rieske': 'C-x-H-x(15,17)-C-x(2)-H',
                   'Fe': 'D-x(2)-H-x(3,5)-H',
                   'PROSITE_PS00570_support_only': 'C-x-H-R-[GAR]-x(7,8)-[GEKVI]-[NERAQ]-x(4,5)-C-x-[FY]-H'},
        'heuristics': {'min_full_length':args.min_full_len,'max_full_length':args.max_full_len,
                       'gap_min':args.gap_min,'gap_max':args.gap_max},
        'warning': 'Motifs indicate Rieske RO-alpha architecture, NOT MAH-specific or verified hydrocarbon degradation'}
    (args.outdir / 'MAH_alpha_motif_summary.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print('Results in', args.outdir)

if __name__ == '__main__':
    main()
