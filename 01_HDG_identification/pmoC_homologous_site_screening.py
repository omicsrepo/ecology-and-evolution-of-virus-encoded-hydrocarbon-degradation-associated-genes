#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Screen CuMMO-C candidate proteins against HOMOLOGOUS PmoC metal-site residues.

Scientific provenance:
  STRUCTURAL D156/H160/H173 of Methylococcus capsulatus (Bath) PmoC
  correspond to SEQUENCE D127/H131/H144 of Bath pmoC1 (UniProt Q603F1).
  These are NOT established coordinates in Nocardioides CF8 pBmoC.
  First anchor a Bath-PmoC <-> CF8-pBmoC MAFFT alignment, then use
  MAFFT --addfragments --keeplength to map candidates to those columns.

Operational categories (NOT published universal pBmoC criteria):
  PASS    : D/H/H at all three mapped homologous sites.
  REVIEW  : mapped, but noncanonical/unknown/gap at >=1 site.
  EXCLUDE : no analyzable residues across the anchored D156..H173 core interval,
            or invalid/unusable sequence; no arbitrary length cutoff.
  EQDASWH is recorded but NOT used for PASS/REVIEW/EXCLUDE.

Does NOT infer butane substrate specificity or viral origin.
Requires: Biopython and MAFFT.
"""
import argparse
import csv
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BATH = 'ANCHOR_BATH_PmoC'
CF8 = 'ANCHOR_CF8_pBmoC'
# (structural-site label, 1-based Bath full-length FASTA position, expected aa).
# The 29-residue numbering difference MUST NOT be applied to other proteins.
SITES = [('D156', 127, 'D'), ('H160', 131, 'H'), ('H173', 144, 'H')]
VALID_AA = set('ACDEFGHIKLMNPQRSTVWYBXZJUO')


def load_one(path, expected_accession=None):
    records = list(SeqIO.parse(str(path), 'fasta'))
    if not records:
        raise ValueError('No reference protein in ' + str(path))
    if expected_accession:
        matches = [r for r in records if expected_accession.split('.')[0] in r.id]
        if len(matches) != 1:
            raise ValueError(f'Expected exactly one record containing {expected_accession} in {path}; found {len(matches)}')
        record = matches[0]
    elif len(records) == 1:
        record = records[0]
    else:
        raise ValueError(f'{path} contains {len(records)} proteins; use --bath-accession or --cf8-accession to choose')
    return str(record.seq).upper().replace('-', '').rstrip('*')


def write_fasta(records, path):
    with open(path, 'w') as out:
        SeqIO.write(records, out, 'fasta')


def run_mafft(cmd, out, log):
    with open(log, 'w') as err, open(out, 'w') as stdout:
        err.write('$ ' + ' '.join(cmd) + '\n'); err.flush()
        p = subprocess.run(cmd, stdout=stdout, stderr=err, text=True)
    if p.returncode:
        raise RuntimeError(f'MAFFT failed (exit {p.returncode}). Read: {log}')


def aln_residue_to_column(aln_seq, residue_position):
    current = 0
    for col, aa in enumerate(aln_seq):
        if aa != '-':
            current += 1
            if current == residue_position:
                return col
    raise ValueError(f'Reference residue position {residue_position} not present in alignment')


def aln_to_raw_position(aln_seq, column):
    if aln_seq[column] == '-':
        return None
    return sum(x != '-' for x in aln_seq[:column+1])


def clean_record(record):
    seq = str(record.seq).upper().replace(' ', '').replace('\n', '')
    if seq.endswith('*'):
        seq = seq[:-1]
    # internal stop or raw gaps are flagged rather than silently shifted/deleted.
    invalid = sorted(set(seq) - VALID_AA)
    if not seq:
        return None, 'empty_sequence'
    if invalid:
        return None, 'invalid_amino_acids:' + ','.join(invalid)
    return SeqRecord(Seq(seq), id=record.id, name=record.id, description=record.description), None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument('-i', '--input', required=True, help='Original ALL candidate pBmoC.faa, not old PASS only')
    ap.add_argument('--bath-reference', required=True, help='M. capsulatus Bath PmoC FASTA from step 02')
    ap.add_argument('--cf8-reference', required=True, help='Nocardioides CF8 pBmoC FASTA from step 02')
    ap.add_argument('--bath-accession', default='AAU92181.1', help='Expected ID when FASTA has multiple records')
    ap.add_argument('--cf8-accession', default='ADW80612.1', help='Expected ID when FASTA has multiple records')
    ap.add_argument('-o', '--outdir', default='01_pBmoC_homologous_sites')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--mafft', default='mafft')
    args = ap.parse_args()
    if args.threads < 1:
        ap.error('--threads must be >= 1')
    mafft = shutil.which(args.mafft)
    if not mafft:
        ap.error('Cannot find MAFFT; activate your existing environment first')
    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    bath_seq = load_one(args.bath_reference, args.bath_accession)
    cf8_seq = load_one(args.cf8_reference, args.cf8_accession)
    for label, position, aa in SITES:
        got = bath_seq[position-1] if len(bath_seq) >= position else '<absent>'
        if got != aa:
            sys.exit(f'[STOP] Bath PmoC reference {args.bath_accession}: site {label} (FASTA position {position}) is {got}, expected {aa}. '
                     'Check the accession and whether sequence-versus-structure numbering matches; do not guess an offset.')

    anchor_raw = outdir / '01_anchor_unaligned.faa'
    write_fasta([SeqRecord(Seq(bath_seq), id=BATH, description=BATH),
                 SeqRecord(Seq(cf8_seq), id=CF8, description=CF8)], anchor_raw)
    anchor_aln = outdir / '02_Bath_CF8_anchor_mafft.faa'
    run_mafft([mafft, '--localpair', '--maxiterate', '1000', '--thread', str(args.threads), str(anchor_raw)],
              anchor_aln, outdir / '02_anchor_mafft.log')
    anchored = {r.id: str(r.seq).upper() for r in SeqIO.parse(anchor_aln, 'fasta')}
    if BATH not in anchored or CF8 not in anchored:
        raise RuntimeError('MAFFT anchor IDs not found')
    cols = [(label, aln_residue_to_column(anchored[BATH], pos), expect) for label,pos,expect in SITES]
    anchormap = []
    for (label, col, expect), (_, sequence_pos, _) in zip(cols, SITES):
        c_aa = anchored[CF8][col]
        c_pos = aln_to_raw_position(anchored[CF8], col)
        anchormap.append(dict(Bath_structural_site=label,
                              Bath_FASTA_position_1based=sequence_pos,
                              Bath_amino_acid=expect,
                              Alignment_column_1based=col+1,
                              CF8_position_1based=c_pos or '',
                              CF8_amino_acid=c_aa))
    with open(outdir / 'reference_site_mapping.tsv', 'w', newline='') as fo:
        w=csv.DictWriter(fo, fieldnames=list(anchormap[0]), delimiter='\t'); w.writeheader(); w.writerows(anchormap)
    # This is critical: mapping to CF8 should not silently pretend CF8 has PmoC's metal-site residues.
    if any(x['CF8_amino_acid'] != x['Bath_amino_acid'] for x in anchormap):
        sys.exit('[STOP] Bath D156/H160/H173 do not all align to D/H/H in CF8 pBmoC. '
                 'Inspect reference_site_mapping.tsv and 02_Bath_CF8_anchor_mafft.faa. '
                 'A common CF8 DHH filter would be scientifically unjustified without reevaluation.')

    originals = list(SeqIO.parse(args.input, 'fasta'))
    if not originals:
        sys.exit('[ERROR] No candidate proteins supplied')
    ids = [r.id for r in originals]
    if len(ids) != len(set(ids)) or set(ids).intersection({BATH, CF8}):
        sys.exit('[ERROR] Candidate FASTA has duplicate IDs or reserved anchor IDs. Fix IDs, do not silently merge.')

    valid = []
    invalid = {}
    for r in originals:
        clean, reason = clean_record(r)
        if reason:
            invalid[r.id] = reason
        else:
            valid.append(clean)

    candidate_aln = outdir / '04_candidates_added_to_anchor.faa'
    if valid:
        candidates_faa = outdir / '03_clean_candidates.faa'
        write_fasta(valid, candidates_faa)
        run_mafft([mafft, '--addfragments', str(candidates_faa), '--keeplength',
                   '--thread', str(args.threads), str(anchor_aln)],
                  candidate_aln, outdir / '04_addfragments.log')
        aligned = {r.id: str(r.seq).upper() for r in SeqIO.parse(candidate_aln, 'fasta')}
        if set(ids)-set(invalid)-set(aligned):
            raise RuntimeError('MAFFT output missing candidate ID(s)')
        for aid in (BATH, CF8):
            if aligned[aid] != anchored[aid]:
                raise RuntimeError('MAFFT reference columns shifted despite --keeplength: abort')
    else:
        aligned = anchored

    output = {'PASS': [], 'REVIEW': [], 'EXCLUDE': []}
    rows = []
    mincol, maxcol = min(col for _,col,_ in cols), max(col for _,col,_ in cols)
    for r in originals:
        original_seq = str(r.seq).upper().rstrip('*')
        eq = [m.start()+1 for m in re.finditer('(?=EQDASWH)', original_seq)]
        row = {'Protein_ID': r.id, 'Length_aa': len(original_seq),
               'EQDASWH_present': 'YES' if eq else 'NO',
               'EQDASWH_start_1based': ','.join(map(str,eq))}
        if r.id in invalid:
            status, reason = 'EXCLUDE', invalid[r.id]
            row.update({f'{label}_aa':'' for label,_,_ in cols})
            row.update({f'{label}_candidate_position_1based':'' for label,_,_ in cols})
            row['Mapped_core_residues'] = ''
        else:
            seq = aligned[r.id]
            if len(seq) != len(anchored[BATH]):
                raise RuntimeError(f'Alignment has unexpected length for {r.id}')
            got = [seq[col] for _,col,_ in cols]
            ncore = sum(aa != '-' for aa in seq[mincol:maxcol+1])
            for (label,col,expect), residue in zip(cols,got):
                row[f'{label}_aa'] = residue
                row[f'{label}_candidate_position_1based'] = aln_to_raw_position(seq, col) or ''
            row['Mapped_core_residues'] = ncore
            if ncore == 0:
                status, reason = 'EXCLUDE', 'no_aligned_residue_within_D156_H173_core'
            elif all(aa == expect for (_,_,expect), aa in zip(cols,got)):
                status, reason = 'PASS', 'three_homologous_sites_DHH_conserved'
            else:
                status, reason = 'REVIEW', 'homologous_site_substitution_gap_or_unknown'
        row['Status'] = status
        row['Reason'] = reason
        rows.append(row)
        output[status].append(r)
    for state in ('PASS','REVIEW','EXCLUDE'):
        write_fasta(output[state], outdir / f'pBmoC_{state}.faa')
    columns = list(rows[0])
    with open(outdir / 'pBmoC_site_audit.tsv', 'w', newline='') as fo:
        w=csv.DictWriter(fo,fieldnames=columns,delimiter='\t');w.writeheader();w.writerows(rows)
    report = '\n'.join([
        'Bath-PmoC structural labels D156/H160/H173; Bath FASTA positions D127/H131/H144; mapped by MAFFT onto CF8 pBmoC',
        'Reference identities/coordinates are checked before any candidate is PASS.',
        'EQDASWH is recorded only. No new length or identity cutoff is imposed.',
        'PASS means CuMMO-C metal-site conservation, NOT pBmoC-specific activity.',
        *[f"{x['Bath_structural_site']}: CF8 position {x['CF8_position_1based']} = {x['CF8_amino_acid']}" for x in anchormap],
        f'Total: {len(originals)}',
        *[f'{state}: {len(output[state])}' for state in ('PASS','REVIEW','EXCLUDE')],
        'Candidate interpretation requires competition phylogeny (script 03).',
    ]) + '\n'
    (outdir / 'SUMMARY.txt').write_text(report)
    print(report)

if __name__ == '__main__':
    main()
