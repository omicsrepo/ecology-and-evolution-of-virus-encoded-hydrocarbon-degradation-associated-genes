#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
AlkB motif screening
- Detects the four classical AlkB signature motifs.
- PASS: all four motifs are detected in the expected order.
- REVIEW: two or three motifs detected, or all four detected but order is inconsistent.
- FAIL: fewer than two motifs detected.

No sequence-length cutoff is imposed.
"""

import argparse
import re
from pathlib import Path
from Bio import SeqIO


MOTIFS = {
    "Hist1": re.compile(r"HE..H[KR]"),
    "Hist2": re.compile(r"EH..GHH"),
    "HYG": re.compile(r"NY.EHY[GA][LM]?"),
    "Hist3": re.compile(r"LQRH[SA]DHH[AT]"),
}
EXPECTED_ORDER = ["Hist1", "Hist2", "HYG", "Hist3"]


def find_first_match(sequence, pattern):
    hits = list(pattern.finditer(sequence))
    if not hits:
        return None
    m = hits[0]
    return {
        "match": m.group(0),
        "start": m.start() + 1,
        "end": m.end(),
        "n_hits": len(hits),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Screen AlkB candidates using four conserved motifs."
    )
    parser.add_argument("-i", "--input", required=True, help="Input protein FASTA")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory")
    args = parser.parse_args()

    infile = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if not infile.is_file():
        raise SystemExit(f"ERROR: input FASTA not found: {infile}")

    records = list(SeqIO.parse(str(infile), "fasta"))
    if not records:
        raise SystemExit(f"ERROR: no FASTA records found in: {infile}")

    buckets = {"PASS": [], "REVIEW": [], "FAIL": []}
    table_rows = []

    for rec in records:
        seq = str(rec.seq).upper().replace("*", "")
        motif_info = {}
        detected = []

        for name in EXPECTED_ORDER:
            hit = find_first_match(seq, MOTIFS[name])
            motif_info[name] = hit
            if hit:
                detected.append(name)

        positions = [
            motif_info[name]["start"]
            for name in EXPECTED_ORDER
            if motif_info[name] is not None
        ]
        order_ok = positions == sorted(positions)

        if len(detected) == 4 and order_ok:
            status = "PASS"
            reason = "All four motifs detected in expected order"
        elif len(detected) >= 2:
            status = "REVIEW"
            if len(detected) == 4:
                reason = "All four motifs detected, but motif order is inconsistent"
            else:
                reason = f"{len(detected)}/4 motifs detected; manual review recommended"
        else:
            status = "FAIL"
            reason = f"Only {len(detected)}/4 motifs detected"

        buckets[status].append(rec)

        row = {
            "Protein_ID": rec.id,
            "Length_aa": len(seq),
            "Status": status,
            "Motifs_detected": ";".join(detected) if detected else "None",
            "Motif_order_ok": "YES" if order_ok and len(detected) == 4 else "NO",
            "Reason": reason,
        }
        for name in EXPECTED_ORDER:
            hit = motif_info[name]
            row[f"{name}_match"] = hit["match"] if hit else ""
            row[f"{name}_start"] = hit["start"] if hit else ""
            row[f"{name}_end"] = hit["end"] if hit else ""
            row[f"{name}_n_hits"] = hit["n_hits"] if hit else 0
        table_rows.append(row)

    for status, seqs in buckets.items():
        out_fasta = outdir / f"AlkB_motif_{status}.faa"
        SeqIO.write(seqs, str(out_fasta), "fasta")

    columns = [
        "Protein_ID", "Length_aa", "Status", "Motifs_detected",
        "Motif_order_ok", "Reason"
    ]
    for name in EXPECTED_ORDER:
        columns.extend([
            f"{name}_match", f"{name}_start", f"{name}_end", f"{name}_n_hits"
        ])

    report = outdir / "AlkB_motif_screen_results.tsv"
    with report.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in table_rows:
            handle.write("\t".join(str(row.get(c, "")) for c in columns) + "\n")

    summary = outdir / "AlkB_motif_screen_summary.txt"
    with summary.open("w", encoding="utf-8") as handle:
        handle.write("========== AlkB Motif Screening ==========\n")
        handle.write(f"Input: {infile}\n")
        handle.write(f"Total proteins: {len(records)}\n")
        for status in ["PASS", "REVIEW", "FAIL"]:
            handle.write(f"{status}: {len(buckets[status])}\n")
        handle.write("\nMotif definitions:\n")
        handle.write("Hist1: HE..H[KR]      (classical HEXXHK; allows reported HEXXHR variants)\n")
        handle.write("Hist2: EH..GHH        (classical EHXXGHH)\n")
        handle.write("HYG:   NY.EHY[GA][LM]? (classical NYXEHYG[L/M]; reported G/A variants)\n")
        handle.write("Hist3: LQRH[SA]DHH[AT] (classical LQRH[S/A]DHHA; terminal A/T allowed)\n")
        handle.write("\nPASS requires all four motifs in the order Hist1 -> Hist2 -> HYG -> Hist3.\n")
        handle.write("REVIEW sequences are retained and should not be discarded without inspection.\n")
        handle.write("No length cutoff was applied.\n")

    print("========== AlkB Motif Screening ==========")
    print(f"Total proteins : {len(records)}")
    print(f"PASS            : {len(buckets['PASS'])}")
    print(f"REVIEW          : {len(buckets['REVIEW'])}")
    print(f"FAIL            : {len(buckets['FAIL'])}")
    print(f"Report          : {report}")
    print(f"PASS FASTA      : {outdir / 'AlkB_motif_PASS.faa'}")
    print(f"REVIEW FASTA    : {outdir / 'AlkB_motif_REVIEW.faa'}")
    print(f"FAIL FASTA      : {outdir / 'AlkB_motif_FAIL.faa'}")


if __name__ == "__main__":
    main()
