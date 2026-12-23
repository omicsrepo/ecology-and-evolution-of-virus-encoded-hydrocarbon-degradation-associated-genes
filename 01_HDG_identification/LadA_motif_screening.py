#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""LadAalpha reference-position-aware functional site screen.

Based on G. thermodenitrificans NG80-2 LadA (PDB 3B9O, chain A, 440 aa).
The check is NOT a validated LadAalpha-specific diagnostic motif.
All residues are mapped by MAFFT alignment rather than raw query numbering.
Default PASS: all four catalytic residues H17/Y63/Q79/H311 and FMN S230.
All other alignable sequences remain REVIEW; invalid sequences are FAIL.
"""
import argparse
import collections
import csv
import re
import subprocess
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

SEED = (
    "MTKKIHINAFEMNCVGHIAHGLWRHPENQRHRYTDLNYWTELAQLLEKGKFDALFLADVVGIYDVYRQSRDTAVREAVQIPVNDPLMLISAMAYVTKHLAFAVTFSTTYEHPYGHARRMSTLDHLTKGRIAWNVVTSHLPSADKNFGIKKILEHDERYDLADEYLEVCYKLWEGSWEDNAVIRDIENNIYTDPSKVHEINHSGKYFEVPGPHLCEPSPQRTPVIYQAGMSERGREFAAKHAECVFLGGKDVETLKFFVDDIRKRAKKYGRNPDHIKMFAGICVIVGKTHDEAMEKLNSFQKYWSLEGHLAHYGGGTGYDLSKYSSNDYIGSISVGEIINNMSKLDGKWFKLSVGTPKKVADEMQYLVEEAGIDGFNLVQYVSPGTFVDFIELVVPELQKRGLYRVDYEEGTYREKLFGKGNYRLPDDHIAARYRNISSNV"
)
SEED_ID = "REF_LadA_NG80_3B9O"
CORE = {17: "H", 63: "Y", 79: "Q", 311: "H"}
SITES = {17: "H", 63: "Y", 79: "Q", 311: "H", 230: "S",
         57: "A", 59: "V", 138: "H", 347: "K", 348: "W", 349: "F"}
ALLOW = set("ACDEFGHIKLMNPQRSTVWYXBZJUO")


def write_fasta(recs, path):
    with open(path, "w") as out:
        SeqIO.write(recs, out, "fasta")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-i", "--input", required=True, type=Path, help="Input LadA_alpha candidate FASTA")
    ap.add_argument("-o", "--output", required=True, type=Path, help="Output directory")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--min-core", type=int, default=4, choices=range(0, 5), metavar="{0,1,2,3,4}",
                    help="Number of EXACT H17/Y63/Q79/H311 matches required for PASS (default 4)")
    ap.add_argument("--no-require-s230", action="store_true", help="Do not require FMN S230 for PASS")
    args = ap.parse_args()
    if not args.input.exists():
        ap.error(f"File not found: {args.input}")
    if args.threads < 1:
        ap.error("--threads must be >=1")
    assert len(SEED) == 440
    assert all(SEED[p - 1] == aa for p, aa in SITES.items())
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    temp = out / "_screen_work"
    temp.mkdir(exist_ok=True)
    write_fasta([SeqRecord(Seq(SEED), id=SEED_ID, description="")],
                out / "LadA_NG80_3B9O_reference.faa")

    entries, accepted, used = [], [], set()
    for idx, rec in enumerate(SeqIO.parse(str(args.input), "fasta"), start=1):
        original_id = rec.id
        base = re.sub(r"[^A-Za-z0-9_.-]", "_", original_id)
        if not base or base == SEED_ID:
            base = f"CAND_{idx:06d}"
        unique = base
        n = 2
        while unique in used:
            unique = f"{base}_dup{n}"
            n += 1
        used.add(unique)
        seq = str(rec.seq).upper().replace(" ", "").rstrip("*")
        bad = set(seq) - ALLOW
        reason = ""
        if not seq:
            reason = "empty_sequence"
        elif bad or "*" in seq or "-" in seq or "." in seq:
            reason = f"invalid_aa:{''.join(sorted(bad))}" if bad else "internal_stop_or_gap"
        clean = SeqRecord(Seq(seq), id=unique, description="")
        ent = dict(record=clean, original_id=original_id, original_header=rec.description,
                   invalid_reason=reason, original_length=len(seq))
        entries.append(ent)
        if not reason:
            accepted.append(clean)
    if not entries:
        sys.exit("ERROR: no FASTA records found")
    write_fasta([e["record"] for e in entries], out / "LadA_alpha_ALL_renamed.faa")
    write_fasta(accepted, temp / "candidate_valid.faa")

    aligned = {}
    if accepted:
        alignment_file = out / "LadA_alpha_reference_site_alignment.faa"
        stderr_file = out / "mafft_motif_alignment.log"
        cmd = ["mafft", "--auto", "--thread", str(args.threads), "--addfragments",
               str(temp / "candidate_valid.faa"), "--keeplength",
               str(out / "LadA_NG80_3B9O_reference.faa")]
        with alignment_file.open("w") as ah, stderr_file.open("w") as log:
            try:
                subprocess.run(cmd, stdout=ah, stderr=log, check=True)
            except FileNotFoundError:
                sys.exit("ERROR: MAFFT not found. Install it into current environment.")
            except subprocess.CalledProcessError as exc:
                sys.exit(f"ERROR: MAFFT failed (exit {exc.returncode}); see {stderr_file}")
        aligned = {r.id: str(r.seq).upper() for r in SeqIO.parse(alignment_file, "fasta")}
        if SEED_ID not in aligned:
            sys.exit("ERROR: reference missing from alignment")
        aligned_seed = aligned[SEED_ID]
        mapped_columns, seen = {}, 0
        for col, char in enumerate(aligned_seed):
            if char != "-":
                seen += 1
                mapped_columns[seen] = col
        if seen != len(SEED):
            sys.exit(f"ERROR: reference mapping has {seen} positions (expected {len(SEED)})")
    else:
        mapped_columns = {}

    fields = ["candidate_id", "original_id", "original_header", "length", "status", "reason",
              "catalytic_matches_4", "catalytic_evaluable_4", "FMN_S230_match",
              "A57_V59_matches_2", "K347_W348_F349_matches_3"]
    fields += [f"NG80_pos_{p}_{aa}" for p, aa in SITES.items()]
    rows, groups = [], collections.defaultdict(list)
    for ent in entries:
        rec = ent["record"]
        aln = aligned.get(rec.id, "")
        observed = {p: (aln[mapped_columns[p]] if aln and mapped_columns[p] < len(aln) else "-")
                    for p in SITES} if mapped_columns else {p: "-" for p in SITES}
        catalytic = sum(observed[p] == aa for p, aa in CORE.items())
        evaluable = sum(observed[p] not in ("-", "X", "?") for p in CORE)
        fmn = observed[230] == "S"
        pocket = sum(observed[p] == SITES[p] for p in (57, 59))
        binding = sum(observed[p] == SITES[p] for p in (347, 348, 349))
        if ent["invalid_reason"]:
            status, reason = "FAIL", ent["invalid_reason"]
        elif not aln or evaluable == 0:
            status, reason = "FAIL", "no_mapped_catalytic_positions"
        elif catalytic >= args.min_core and (fmn or args.no_require_s230):
            status, reason = "PASS", "core_criterion_satisfied"
        else:
            status = "REVIEW"
            reason = f"catalytic_{catalytic}/4;S230_{observed[230]}"
        row = dict(candidate_id=rec.id, original_id=ent["original_id"],
                   original_header=ent["original_header"], length=ent["original_length"],
                   status=status, reason=reason, catalytic_matches_4=catalytic,
                   catalytic_evaluable_4=evaluable, FMN_S230_match=int(fmn),
                   A57_V59_matches_2=pocket, K347_W348_F349_matches_3=binding)
        row.update({f"NG80_pos_{p}_{aa}": observed[p] for p, aa in SITES.items()})
        rows.append(row)
        groups[status].append(rec)
    with (out / "LadA_alpha_motif_ALL.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    for status in ("PASS", "REVIEW", "FAIL"):
        write_fasta(groups[status], out / f"LadA_alpha_motif_{status}.faa")
    with (out / "LadA_alpha_screen_summary.txt").open("w") as fh:
        fh.write("Reference: PDB 3B9O chain A, G. thermodenitrificans LadA, 440 aa\n")
        fh.write("Catalytic: H17 Y63 Q79 H311 (NG80/3B9O numbering)\n")
        fh.write("FMN: S230; optional context: A57 V59 H138 K347 W348 F349\n")
        fh.write("These are aligned functional residues, NOT a universal LadAalpha-specific motif.\n")
        fh.write(f"Default/selected PASS rule: >= {args.min_core}/4 catalytic exact matches; "
                 f"S230 required = {not args.no_require_s230}\n")
        fh.write("REVIEW: alignable sequences not meeting PASS; never silently discarded.\n")
        fh.write("FAIL: invalid sequence or no evaluable aligned catalytic position.\n")
        for status in ("PASS", "REVIEW", "FAIL"):
            fh.write(f"{status}: {len(groups[status])}\n")
        fh.write(f"TOTAL: {len(entries)}\n")
    print(f"TOTAL={len(entries)} PASS={len(groups['PASS'])} "
          f"REVIEW={len(groups['REVIEW'])} FAIL={len(groups['FAIL'])}")
    print(f"Results: {out}")
    if not groups["PASS"]:
        print("WARNING: PASS is empty; inspect REVIEW and aligned residues. Do not assume no LadAalpha exists.", file=sys.stderr)


if __name__ == "__main__":
    main()
