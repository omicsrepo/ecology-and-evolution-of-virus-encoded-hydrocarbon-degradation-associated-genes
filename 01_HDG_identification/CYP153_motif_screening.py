#!/usr/bin/env python3

"""
CYP153 conserved motif filtering

Core motifs:
  1. I-helix:      GGNDT
  2. K-helix:      ExxR
  3. Heme-binding: FxxGxHRCxG

Filtering:
  PASS = all 3 core motifs detected.
  REVIEW = at least one core motif missing.

PERF/PREF is recorded but not used for filtering.

No length threshold, clustering, or HMM cutoff is applied.
"""

import argparse
import csv
import re
from pathlib import Path


MOTIFS = {
    "I_helix": re.compile(r"GGNDT"),
    "K_helix": re.compile(r"E..R"),
    "Heme_binding": re.compile(r"F..G.HRC.G"),
    "PERF_like": re.compile(r"PERF|PREF"),
}

CORE_MOTIFS = [
    "I_helix",
    "K_helix",
    "Heme_binding",
]


def read_fasta(path):
    header = None
    seq_parts = []

    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts).upper()

                header = line[1:]
                seq_parts = []

            elif header is None:
                raise ValueError(
                    "Invalid FASTA: sequence before header."
                )

            else:
                seq_parts.append("".join(line.split()))

    if header is not None:
        yield header, "".join(seq_parts).upper()


def write_fasta(handle, header, seq):
    handle.write(f">{header}\n")

    for i in range(0, len(seq), 80):
        handle.write(seq[i:i + 80] + "\n")


def scan_motif(seq, pattern):
    matches = list(pattern.finditer(seq))

    if not matches:
        return {
            "found": False,
            "sequence": "",
            "position": "",
            "count": 0,
        }

    return {
        "found": True,
        "sequence": ";".join(
            m.group(0) for m in matches
        ),
        "position": ";".join(
            f"{m.start() + 1}-{m.end()}"
            for m in matches
        ),
        "count": len(matches),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Filter CYP153 proteins by conserved motifs."
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input CYP153 candidate FASTA"
    )

    parser.add_argument(
        "-o", "--outdir",
        required=True,
        help="Output directory"
    )

    args = parser.parse_args()

    input_file = Path(args.input)
    outdir = Path(args.outdir)

    if not input_file.is_file():
        raise FileNotFoundError(input_file)

    outdir.mkdir(parents=True, exist_ok=True)

    pass_file = outdir / "CYP153_motif_PASS.faa"
    review_file = outdir / "CYP153_motif_REVIEW.faa"
    report_file = outdir / "CYP153_motif_report.tsv"
    summary_file = outdir / "CYP153_motif_summary.tsv"

    fields = [
        "ProteinID",
        "Length",
        "Status",
        "Core_motifs_found",
    ]

    for name in MOTIFS:
        fields.extend([
            f"{name}_found",
            f"{name}_sequence",
            f"{name}_position",
            f"{name}_count",
        ])

    total = 0
    passed = 0
    status_counts = {}
    motif_counts = {name: 0 for name in MOTIFS}
    seen_ids = set()

    with (
        open(pass_file, "w") as f_pass,
        open(review_file, "w") as f_review,
        open(report_file, "w", newline="") as f_report,
    ):
        writer = csv.DictWriter(
            f_report,
            fieldnames=fields,
            delimiter="\t"
        )
        writer.writeheader()

        for header, seq in read_fasta(input_file):
            protein_id = header.split()[0]

            if not seq:
                raise ValueError(
                    f"Empty protein sequence: {protein_id}"
                )

            if protein_id in seen_ids:
                raise ValueError(
                    f"Duplicate protein ID: {protein_id}"
                )

            seen_ids.add(protein_id)
            total += 1

            results = {
                name: scan_motif(seq, pattern)
                for name, pattern in MOTIFS.items()
            }

            for name, result in results.items():
                if result["found"]:
                    motif_counts[name] += 1

            core_found = sum(
                results[name]["found"]
                for name in CORE_MOTIFS
            )

            if core_found == 3:
                status = "PASS"
                passed += 1
                write_fasta(f_pass, header, seq)
            else:
                status = f"REVIEW_{core_found}_of_3"
                write_fasta(f_review, header, seq)

            status_counts[status] = (
                status_counts.get(status, 0) + 1
            )

            row = {
                "ProteinID": protein_id,
                "Length": len(seq),
                "Status": status,
                "Core_motifs_found": core_found,
            }

            for name, result in results.items():
                row[f"{name}_found"] = int(
                    result["found"]
                )
                row[f"{name}_sequence"] = (
                    result["sequence"]
                )
                row[f"{name}_position"] = (
                    result["position"]
                )
                row[f"{name}_count"] = (
                    result["count"]
                )

            writer.writerow(row)

    with open(summary_file, "w") as f:
        f.write("Metric\tCount\n")
        f.write(f"Total_proteins\t{total}\n")
        f.write(f"PASS\t{passed}\n")
        f.write(f"REVIEW\t{total - passed}\n")

        for status in [
            "REVIEW_2_of_3",
            "REVIEW_1_of_3",
            "REVIEW_0_of_3",
        ]:
            f.write(
                f"{status}\t"
                f"{status_counts.get(status, 0)}\n"
            )

        for name, count in motif_counts.items():
            f.write(f"{name}_detected\t{count}\n")

    print("\n========== CYP153 Motif Filtering ==========")
    print(f"Total proteins : {total}")
    print(f"PASS (3/3)     : {passed}")
    print(f"REVIEW         : {total - passed}")

    print("\nMotif detection:")
    for name, count in motif_counts.items():
        print(f"  {name:15s}: {count}")

    print("\nOutput files:")
    print(pass_file)
    print(review_file)
    print(report_file)
    print(summary_file)
    print("============================================")


if __name__ == "__main__":
    main()
