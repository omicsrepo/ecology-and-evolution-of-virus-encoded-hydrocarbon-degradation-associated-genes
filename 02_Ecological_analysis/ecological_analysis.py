#!/usr/bin/env python3
"""Reproduce the core matched-null and study-robustness analyses for viral HDG ecology."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


ECOSYSTEMS = [
    "Freshwater", "Marine", "Deep subsurface", "Soil",
    "Host-associated", "Engineered", "Other aquatic", "Other environmental",
]
MIN_CONTROLS = 20
DEFAULT_SEED = 20261206
DEFAULT_REPLICATES = 10000


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def write_tsv(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


def normalize(values):
    totals = values.sum(axis=-1, keepdims=True)
    return np.divide(
        values, totals, out=np.zeros_like(values, dtype=float), where=totals > 0
    )


def bh_adjust(p_values):
    p_values = np.asarray(p_values, dtype=float)
    adjusted = np.full(len(p_values), np.nan)
    valid = np.flatnonzero(np.isfinite(p_values))
    if len(valid):
        order = valid[np.argsort(p_values[valid])]
        ranked = p_values[order] * len(order) / np.arange(1, len(order) + 1)
        adjusted[order] = np.minimum(
            1, np.minimum.accumulate(ranked[::-1])[::-1]
        )
    return adjusted


def observed_expected_ratio(observed, expected):
    return observed / expected if expected > 0 else np.nan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("input"))
    parser.add_argument("--output-dir", type=Path, default=Path("output"))
    parser.add_argument("--replicates", type=int, default=DEFAULT_REPLICATES)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()

    if args.replicates < 100:
        parser.error("--replicates must be at least 100")

    input_dir = args.input_dir
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    controls = read_tsv(input_dir / "08_target_study_ecosystem_exact_controls.tsv")
    votu_controls = read_tsv(input_dir / "09_unique_vOTU_control_counts.tsv")
    targets = read_tsv(input_dir / "10_matched_targets.tsv")

    required = {
        "controls": {"target_id", "study_id", "broad", "n"},
        "vOTU controls": {"target_id", "broad", "unique_vOTU_ecosystem", "fractional_vOTUs"},
        "targets": {"target_id", "HDG", "votu", "broad", "study_id"},
    }
    for label, frame, columns in [
        ("controls", controls, required["controls"]),
        ("vOTU controls", votu_controls, required["vOTU controls"]),
        ("targets", targets, required["targets"]),
    ]:
        missing = columns.difference(frame.columns)
        if missing:
            raise SystemExit(f"{label}: missing columns: {sorted(missing)}")

    if targets.empty or targets["target_id"].duplicated().any():
        raise SystemExit("Target table must contain unique, non-empty target_id values.")
    if not set(targets["broad"]).issubset(ECOSYSTEMS):
        raise SystemExit("Target table contains an unknown ecosystem.")
    if not set(controls["broad"]).issubset(ECOSYSTEMS):
        raise SystemExit("Control table contains an unknown ecosystem.")
    if not set(votu_controls["broad"]).issubset(ECOSYSTEMS):
        raise SystemExit("vOTU control table contains an unknown ecosystem.")

    controls["n"] = pd.to_numeric(controls["n"], errors="raise").astype(int)
    votu_controls["unique_vOTU_ecosystem"] = pd.to_numeric(
        votu_controls["unique_vOTU_ecosystem"], errors="raise"
    )
    votu_controls["fractional_vOTUs"] = pd.to_numeric(
        votu_controls["fractional_vOTUs"], errors="raise"
    )
    if (controls["n"] <= 0).any():
        raise SystemExit("Control counts must be positive.")
    if not set(controls["target_id"]).issubset(set(targets["target_id"])):
        raise SystemExit("Control table contains target IDs absent from the target table.")
    if set(targets["target_id"]) - set(controls["target_id"]):
        raise SystemExit("Some targets have no matched controls.")

    genes = sorted(targets["HDG"].unique())
    ids = targets["target_id"].tolist()
    target_index = {value: i for i, value in enumerate(ids)}
    ecosystem_index = {value: i for i, value in enumerate(ECOSYSTEMS)}
    n_ecosystems = len(ECOSYSTEMS)
    n_replicates = args.replicates
    rng = np.random.default_rng(args.seed)

    observed = np.eye(n_ecosystems, dtype=int)[
        [ecosystem_index[value] for value in targets["broad"]]
    ]
    studies = sorted(set(controls["study_id"]) - {""})
    study_index = {value: i for i, value in enumerate(studies)}
    control_counts = np.zeros((len(targets), len(studies), n_ecosystems), dtype=np.int64)
    unresolved_counts = np.zeros((len(targets), n_ecosystems), dtype=np.int64)

    for row in controls.itertuples(index=False):
        i = target_index[row.target_id]
        j = ecosystem_index[row.broad]
        if row.study_id:
            control_counts[i, study_index[row.study_id], j] += int(row.n)
        else:
            unresolved_counts[i, j] += int(row.n)

    known_counts = control_counts.sum(axis=1)
    p_known = normalize(known_counts)
    p_all = normalize(known_counts + unresolved_counts)
    p_study_balanced = normalize(normalize(control_counts).sum(axis=1))

    p_votu_counts = np.zeros((len(targets), n_ecosystems), dtype=float)
    p_votu_fractional = np.zeros_like(p_votu_counts)
    for row in votu_controls.itertuples(index=False):
        i = target_index[row.target_id]
        j = ecosystem_index[row.broad]
        p_votu_counts[i, j] = row.unique_vOTU_ecosystem
        p_votu_fractional[i, j] = row.fractional_vOTUs
    p_votu = normalize(p_votu_counts)
    p_votu_fractional = normalize(p_votu_fractional)

    def monte_carlo(rows, probabilities, analysis_name, allow_tests=True):
        results = []
        for gene in genes:
            selected = [
                i for i in rows
                if targets.iloc[i]["HDG"] == gene and probabilities[i].sum() > 0
            ]
            if not selected:
                continue
            probability = probabilities[selected]
            observed_counts = observed[selected].sum(axis=0)
            expected_counts = probability.sum(axis=0)
            n_studies = targets.iloc[selected]["study_id"].replace("", np.nan).nunique()
            testable = allow_tests and len(selected) >= 5 and n_studies >= 3
            simulated = np.zeros((n_replicates, n_ecosystems), dtype=np.int32)
            if testable:
                for vector in probability:
                    simulated += rng.multinomial(
                        1, vector / vector.sum(), size=n_replicates
                    )
            for j, ecosystem in enumerate(ECOSYSTEMS):
                p_upper = (
                    (1 + int((simulated[:, j] >= observed_counts[j]).sum()))
                    / (n_replicates + 1)
                    if testable else np.nan
                )
                p_lower = (
                    (1 + int((simulated[:, j] <= observed_counts[j]).sum()))
                    / (n_replicates + 1)
                    if testable else np.nan
                )
                eligible = testable and expected_counts[j] > 0
                results.append({
                    "analysis": analysis_name,
                    "HDG": gene,
                    "ecosystem": ecosystem,
                    "n_targets": len(selected),
                    "n_target_vOTUs": targets.iloc[selected]["votu"].nunique(),
                    "n_target_studies": n_studies,
                    "observed": int(observed_counts[j]),
                    "expected": float(expected_counts[j]),
                    "fold_OE": observed_expected_ratio(observed_counts[j], expected_counts[j]),
                    "log2_OE_pc05": np.log2((observed_counts[j] + 0.5) / (expected_counts[j] + 0.5)),
                    "positive_studies": targets.iloc[selected].loc[
                        targets.iloc[selected]["broad"] == ecosystem, "study_id"
                    ].replace("", np.nan).nunique(),
                    "p_upper": p_upper if eligible else np.nan,
                    "p_lower": p_lower if eligible else np.nan,
                    "p_two_sided": min(1, 2 * min(p_upper, p_lower)) if eligible else np.nan,
                    "null_count_q025": np.quantile(simulated[:, j], 0.025) if eligible else np.nan,
                    "null_count_q975": np.quantile(simulated[:, j], 0.975) if eligible else np.nan,
                    "test_status": "exploratory_independent_draws" if eligible else "descriptive_or_no_null_support",
                })
        result = pd.DataFrame(results)
        result["FDR_BH"] = bh_adjust(result["p_two_sided"])
        result["n_BH_tests"] = int(result["p_two_sided"].notna().sum())
        return result

    all_rows = list(range(len(targets)))
    study_resolved = [
        i for i in all_rows
        if targets.iloc[i]["study_id"] and known_counts[i].sum() > 0
    ]

    def stable_order(rows):
        return sorted(
            rows,
            key=lambda i: hashlib.sha256(
                (str(args.seed) + "|" + ids[i]).encode()
            ).hexdigest(),
        )

    def reduce_rows(rows, fields):
        seen = set()
        selected = []
        for i in stable_order(rows):
            key = tuple(targets.iloc[i][field] for field in fields)
            if key not in seen:
                seen.add(key)
                selected.append(i)
        return selected

    unique_votu_ecosystem = reduce_rows(all_rows, ["HDG", "votu", "broad"])
    one_per_votu = reduce_rows(all_rows, ["HDG", "votu"])

    def study_votu_reduce(rows):
        seen_studies = set()
        seen_votus = set()
        selected = []
        for i in stable_order(rows):
            row = targets.iloc[i]
            study_key = (row["HDG"], row["study_id"])
            votu_key = (row["HDG"], row["votu"])
            if study_key in seen_studies or votu_key in seen_votus:
                continue
            seen_studies.add(study_key)
            seen_votus.add(votu_key)
            selected.append(i)
        return selected

    one_per_study_votu = study_votu_reduce(study_resolved)
    analyses = [
        ("occurrence_all_classified", all_rows, p_all),
        ("occurrence_study_resolved", study_resolved, p_known),
        ("occurrence_study_balanced", study_resolved, p_study_balanced),
        ("unique_vOTU_ecosystem", unique_votu_ecosystem, p_votu),
        ("one_per_vOTU", one_per_votu, p_votu_fractional),
        ("one_per_study_and_vOTU", one_per_study_votu, p_study_balanced),
    ]

    results = pd.concat(
        [monte_carlo(rows, probabilities, name) for name, rows, probabilities in analyses],
        ignore_index=True,
    )
    write_tsv(results, output_dir / "11_Fig5B_matched_null_and_sensitivity.tsv")
    membership = pd.DataFrame(
        [(name, ids[i]) for name, rows, _ in analyses for i in rows],
        columns=["analysis", "target_id"],
    )
    write_tsv(membership, output_dir / "12_sensitivity_target_membership.tsv")

    blocked_results = []
    block_audit = []
    for gene in genes:
        selected = [i for i in study_resolved if targets.iloc[i]["HDG"] == gene]
        study_names = sorted(targets.iloc[selected]["study_id"].unique())
        simulated = np.zeros((n_replicates, n_ecosystems), dtype=np.int32)
        expected = np.zeros(n_ecosystems)
        kept = []
        n_blocks = 0
        for study in study_names:
            members = [i for i in selected if targets.iloc[i]["study_id"] == study]
            eligible_studies = np.flatnonzero(
                (control_counts[members].sum(axis=2) > 0).all(axis=0)
            )
            use_block = len(eligible_studies) >= 2
            block_audit.append({
                "HDG": gene,
                "target_study": study,
                "n_targets": len(members),
                "n_joint_eligible_control_studies": len(eligible_studies),
                "used": use_block,
                "target_ids": ";".join(ids[i] for i in members),
            })
            if not use_block:
                continue
            n_blocks += 1
            kept.extend(members)
            draws = rng.choice(eligible_studies, size=n_replicates, replace=True)
            for i in members:
                probabilities = normalize(control_counts[i, eligible_studies, :])
                expected += probabilities.mean(axis=0)
                cumulative = np.cumsum(
                    normalize(control_counts[i, draws, :]), axis=1
                )
                cumulative[:, -1] = 1.0
                draw = (rng.random(n_replicates)[:, None] >= cumulative).sum(axis=1)
                simulated[np.arange(n_replicates), draw] += 1

        observed_counts = observed[kept].sum(axis=0)
        for j, ecosystem in enumerate(ECOSYSTEMS):
            obs_count = int(observed_counts[j])
            exp_count = float(expected[j])
            testable = n_blocks >= 3 and len(kept) >= 5 and exp_count > 0
            p_upper = (
                (1 + int((simulated[:, j] >= obs_count).sum())) / (n_replicates + 1)
                if testable else np.nan
            )
            p_lower = (
                (1 + int((simulated[:, j] <= obs_count).sum())) / (n_replicates + 1)
                if testable else np.nan
            )
            blocked_results.append({
                "HDG": gene,
                "ecosystem": ecosystem,
                "n_target_studies_total": len(study_names),
                "n_target_studies_used": n_blocks,
                "n_targets_total": len(selected),
                "n_targets_used": len(kept),
                "observed": obs_count,
                "expected": exp_count,
                "fold_OE": observed_expected_ratio(obs_count, exp_count),
                "log2_OE_pc05": np.log2((obs_count + 0.5) / (exp_count + 0.5)),
                "p_upper": p_upper,
                "p_lower": p_lower,
                "p_two_sided": min(1, 2 * min(p_upper, p_lower)) if testable else np.nan,
                "null_count_q025": np.quantile(simulated[:, j], 0.025) if testable else np.nan,
                "null_count_q975": np.quantile(simulated[:, j], 0.975) if testable else np.nan,
                "test_status": "study_block_matched_null" if testable else "descriptive_or_no_joint_support",
            })
    blocked = pd.DataFrame(blocked_results)
    blocked["FDR_BH"] = bh_adjust(blocked["p_two_sided"])
    blocked["n_BH_tests"] = int(blocked["p_two_sided"].notna().sum())
    write_tsv(blocked, output_dir / "17_study_blocked_matched_null.tsv")
    write_tsv(pd.DataFrame(block_audit), output_dir / "18_study_block_matching_audit.tsv")

    bootstrap_results = []
    loo_results = []
    loo_summary = []
    for gene in genes:
        selected = [i for i in study_resolved if targets.iloc[i]["HDG"] == gene]
        if not selected:
            continue
        subset = targets.iloc[selected]
        study_names = sorted(subset["study_id"].unique())
        n_studies = len(study_names)
        observed_by_study = np.stack([
            observed[[i for i in selected if targets.iloc[i]["study_id"] == study]].sum(axis=0)
            for study in study_names
        ])
        expected_by_study = np.stack([
            p_known[[i for i in selected if targets.iloc[i]["study_id"] == study]].sum(axis=0)
            for study in study_names
        ])
        if n_studies >= 3:
            weights = rng.multinomial(
                n_studies, np.full(n_studies, 1 / n_studies), size=n_replicates
            )
            observed_boot = weights @ observed_by_study
            expected_boot = weights @ expected_by_study
            ratios = np.divide(
                observed_boot, expected_boot,
                out=np.full(observed_boot.shape, np.nan, dtype=float),
                where=expected_boot > 0,
            )
        else:
            ratios = np.full((1, n_ecosystems), np.nan)

        for j, ecosystem in enumerate(ECOSYSTEMS):
            values = ratios[:, j]
            values = values[np.isfinite(values)]
            observed_count = int(observed_by_study[:, j].sum())
            expected_count = float(expected_by_study[:, j].sum())
            estimable = n_studies >= 3 and observed_count > 0 and len(values) >= 0.9 * n_replicates
            bootstrap_results.append({
                "HDG": gene,
                "ecosystem": ecosystem,
                "n_target_studies": n_studies,
                "positive_target_studies": int((observed_by_study[:, j] > 0).sum()),
                "observed": observed_count,
                "expected": expected_count,
                "fold_OE": observed_expected_ratio(observed_count, expected_count),
                "CI_low": np.quantile(values, 0.025) if estimable else np.nan,
                "CI_high": np.quantile(values, 0.975) if estimable else np.nan,
                "n_finite_bootstrap": len(values),
                "CI_status": "conditional_on_fixed_reference" if estimable else "not_estimable",
            })

        for excluded_study in sorted(set(studies) | set(study_names)):
            remaining = [
                i for i in selected
                if targets.iloc[i]["study_id"] != excluded_study
            ]
            counts = known_counts[remaining].copy()
            if excluded_study in study_index:
                counts -= control_counts[remaining, study_index[excluded_study], :]
            valid = counts.sum(axis=1) >= MIN_CONTROLS
            kept = [i for i, is_valid in zip(remaining, valid) if is_valid]
            observed_loo = observed[kept].sum(axis=0)
            expected_loo = normalize(counts[valid]).sum(axis=0)
            for j, ecosystem in enumerate(ECOSYSTEMS):
                loo_results.append({
                    "HDG": gene,
                    "ecosystem": ecosystem,
                    "excluded_study": excluded_study,
                    "study_contains_target": excluded_study in study_names,
                    "n_targets_remaining": len(kept),
                    "n_targets_lost_insufficient_controls": len(remaining) - len(kept),
                    "observed": int(observed_loo[j]),
                    "expected": float(expected_loo[j]),
                    "fold_OE": observed_expected_ratio(observed_loo[j], expected_loo[j]),
                    "log2_OE_pc05": np.log2((observed_loo[j] + 0.5) / (expected_loo[j] + 0.5)),
                })

    bootstrap = pd.DataFrame(bootstrap_results)
    loo = pd.DataFrame(loo_results)
    write_tsv(bootstrap, output_dir / "13_study_blocked_bootstrap.tsv")
    write_tsv(loo, output_dir / "14_leave_one_study_out.tsv")

    for (gene, ecosystem), frame in loo.groupby(["HDG", "ecosystem"]):
        base = bootstrap[
            (bootstrap["HDG"] == gene) & (bootstrap["ecosystem"] == ecosystem)
        ].iloc[0]
        target_deletions = frame[frame["study_contains_target"]]
        valid = target_deletions["fold_OE"].notna()
        direction = np.sign(base["fold_OE"] - 1) if np.isfinite(base["fold_OE"]) else np.nan
        loo_summary.append({
            "HDG": gene,
            "ecosystem": ecosystem,
            "n_target_study_deletions": len(target_deletions),
            "n_valid_deletions": int(valid.sum()),
            "n_same_direction": int(
                (np.sign(target_deletions.loc[valid, "fold_OE"] - 1) == direction).sum()
            ),
            "min_fold_target_study_LOO": target_deletions["fold_OE"].min(),
            "max_fold_target_study_LOO": target_deletions["fold_OE"].max(),
            "min_fold_all_study_LOO": frame["fold_OE"].min(),
            "max_fold_all_study_LOO": frame["fold_OE"].max(),
        })
    write_tsv(pd.DataFrame(loo_summary), output_dir / "15_LOO_summary.tsv")

    print(f"Completed: {len(targets)} matched targets; {len(genes)} HDG families.")
    print(f"Replicates: {n_replicates}; seed: {args.seed}")
    print(f"Results: {output_dir.resolve()}")


if __name__ == "__main__":
    main()
