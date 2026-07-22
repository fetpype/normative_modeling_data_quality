#!/usr/bin/env python3
"""Generate no-dHCP harmonized datasets for iterative normative modeling.

This script reproduces the harmonization logic from the notebook workflow,
explicitly excludes dHCP rows, and writes iterative files expected by
`scripts/4C_iterative.r`:
  - harmonized_data_0.csv
  - harmonized_data_10.csv
  - ...
  - harmonized_data_520.csv
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler


BRAIN_COLS = [
    "CSF.Volume",
    "cGrey.Matter.Volume",
    "Lateral.Ventricles.Volume",
    "Brainstem.Volume",
    "Cerebellum.Volume",
    "Basal.Ganglia.Volume",
    "Thalamus.Volume",
    "White.Matter.Volume",
    "CSF_total",
    "eCSF_Ventricles_total",
]


def _parse_args() -> argparse.Namespace:
    repo_root = Path(__file__).resolve().parents[1]  # .../QC_Subgroups_Project
    default_input = repo_root / "dataframes_to_use" / "finalized_df_qcglobal_and_z.csv"

    p = argparse.ArgumentParser(
        description="Harmonize cohort-filtered data and export iterative CSVs.",
    )
    p.add_argument("--input_csv", type=Path, default=default_input)
    p.add_argument(
        "--output_dir",
        type=Path,
        default=None,
        help=(
            "Output directory for iterative files. "
            "If omitted, generated from excluded cohorts."
        ),
    )

    p.add_argument("--idx_start", type=int, default=0)
    p.add_argument("--idx_stop", type=int, default=520)
    p.add_argument("--idx_step", type=int, default=10)
    p.add_argument("--ref_batch", type=str, default=None)
    p.add_argument(
        "--cohort_col",
        type=str,
        default="cohort",
        help="Column containing cohort/site labels.",
    )
    p.add_argument(
        "--exclude_cohorts",
        nargs="*",
        default=["dHCP"],
        help=(
            "Cohort names to exclude (case-insensitive). "
            "Examples: --exclude_cohorts dHCP MarsFet CHUV BCN"
        ),
    )

    return p.parse_args()


def _required_columns() -> list[str]:
    return ["cohort", "age_at_scan", "qcglobal"] + BRAIN_COLS


def _check_columns(df: pd.DataFrame, cols: Iterable[str]) -> None:
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")


def _normalize_exclusions(values: Iterable[str]) -> set[str]:
    return {str(v).strip().lower() for v in values if str(v).strip()}


def _sanitize_token(value: str) -> str:
    cleaned = "".join(ch if ch.isalnum() else "_" for ch in value.lower())
    cleaned = cleaned.strip("_")
    while "__" in cleaned:
        cleaned = cleaned.replace("__", "_")
    return cleaned




def _build_covars(df: pd.DataFrame) -> pd.DataFrame:
    # Match notebook behavior: SITE is categorical code as string.
    return pd.DataFrame(
        {
            "age": pd.to_numeric(df["age_at_scan"], errors="coerce"),
            "SITE": pd.Categorical(df["batch"]).codes.astype(str),
        }
    )


def _harmonize_subset(df_sub: pd.DataFrame, ref_batch: str | None = None) -> pd.DataFrame:
    out = df_sub.copy()
    out["age_at_scan"] = pd.to_numeric(out["age_at_scan"], errors="coerce")
    out["batch"] = out["cohort"]

    # Keep rows needed for harmonization to avoid model errors.
    valid_mask = out[["age_at_scan"] + BRAIN_COLS].notna().all(axis=1)
    valid = out.loc[valid_mask].copy()

    # Initialize harmonized columns in full output table.
    for col in BRAIN_COLS:
        out[f"{col}_harm"] = np.nan

    if len(valid) == 0:
        return out

    # If sample/site support is too small, pass through raw values.
    n_sites = valid["cohort"].nunique()
    if len(valid) < 20 or n_sites < 2:
        for col in BRAIN_COLS:
            out.loc[valid.index, f"{col}_harm"] = valid[col].to_numpy()
        return out

    scaler = StandardScaler()
    data_scaled = scaler.fit_transform(valid[BRAIN_COLS])
    covars = _build_covars(valid)

    kwargs = {"smooth_terms": ["age"], "eb": True}
    if ref_batch is not None:
        kwargs["ref_batch"] = ref_batch

    try:
        _, harmonized_scaled = harmonizationLearn(data_scaled, covars=covars, **kwargs)
        harmonized = scaler.inverse_transform(harmonized_scaled)
        harmonized_df = pd.DataFrame(
            harmonized,
            columns=[f"{c}_harm" for c in BRAIN_COLS],
            index=valid.index,
        )
        for col in harmonized_df.columns:
            out.loc[harmonized_df.index, col] = harmonized_df[col].to_numpy()
    except Exception:
        # Fallback for subsets that fail to harmonize.
        for col in BRAIN_COLS:
            out.loc[valid.index, f"{col}_harm"] = valid[col].to_numpy()

    return out


def main() -> None:
    try:
        from neuroHarmonize import harmonizationLearn  # type: ignore
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError(
            "neuroHarmonize is required. Activate the normative modeling environment "
            "where neuroHarmonize is installed, then rerun this script."
        ) from exc

    # Late-bind so helper can use the imported symbol.
    globals()["harmonizationLearn"] = harmonizationLearn

    args = _parse_args()

    df = pd.read_csv(args.input_csv)
    _check_columns(df, _required_columns())

    before_n = len(df)
    cohort_col = args.cohort_col
    if cohort_col not in df.columns:
        raise ValueError(f"Cohort column '{cohort_col}' not found in input CSV.")

    excluded_cohorts = _normalize_exclusions(args.exclude_cohorts)

    repo_root = Path(__file__).resolve().parents[1]
    if args.output_dir is None:
        args.output_dir = repo_root / "data" / f"harmonization" / "iterative"
    
    args.output_dir.mkdir(parents=True, exist_ok=True)


    cohort_values = df[cohort_col].astype(str).str.strip().str.lower()
    filtered_df = df[~cohort_values.isin(excluded_cohorts)].copy()

    filtered_df["age_rounded"] = np.round(
        pd.to_numeric(filtered_df["age_at_scan"], errors="coerce"), 2
    )
    # Match notebook QC flags used downstream by 4A.
    filtered_df["all"] = filtered_df["qcglobal"] >= 0
    filtered_df["poor_plus"] = filtered_df["qcglobal"] >= 0.95
    filtered_df["accept_plus"] = filtered_df["qcglobal"] >= 1.95
    filtered_df["ground_truth"] = filtered_df["qcglobal"] >= 2.7
    filtered_df = filtered_df.sort_values("qcglobal", ascending=True).reset_index(drop=True)

    # Full no-dHCP harmonized file.
    #harmonized_all = _harmonize_subset(filtered_df, ref_batch=args.ref_batch)
    #harmonized_all.to_csv(args.full_output_csv, index=False)

    # Also write subgroup files in harmonization_<tag> root.
    root_out = args.output_dir
    subgroup_defs = {
        "all": "all",
        "poor_plus": "poor_plus",
        "accept_plus": "accept_plus",
        "ground_truth": "ground_truth",
    }
    for out_name, flag_col in subgroup_defs.items():
        sub = filtered_df[filtered_df[flag_col]].copy()
        sub_h = _harmonize_subset(sub, ref_batch=args.ref_batch)
        out_path = root_out / f"harmonized_data_{out_name}.csv"
        out_path.parent.mkdir(
            parents=True, exist_ok=True
        )
        sub_h.to_csv(out_path, index=False)

    # Iterative files used by 4C_iterative.r
    idx_values = list(range(args.idx_start, args.idx_stop + 1, args.idx_step))
    written = 0
    for idx in idx_values:
        if idx < len(filtered_df):
            sub = filtered_df.iloc[idx:].copy()
        else:
            # Keep file contract expected by R script.
            sub = filtered_df.iloc[0:0].copy()
            for col in BRAIN_COLS:
                sub[f"{col}_harm"] = pd.Series(dtype="float64")
            sub["batch"] = pd.Series(dtype="object")

        out_df = _harmonize_subset(sub, ref_batch=args.ref_batch) if len(sub) > 0 else sub
        (args.output_dir / "iterative").mkdir(parents=True, exist_ok=True)
        out_path = args.output_dir / "iterative" /  f"harmonized_data_{idx}.csv"
        out_df.to_csv(out_path, index=False)
        written += 1

    print("Harmonization complete with cohort exclusion")
    print(f"Input rows: {before_n}")
    print(f"Excluded cohorts ({len(excluded_cohorts)}): {sorted(excluded_cohorts)}")
    print(f"Rows after exclusion: {len(filtered_df)}")
    print(f"Cohort counts (filtered): {filtered_df['cohort'].value_counts().to_dict()}")
    
    print(
        "Saved subgroup files: "
        f"{[str(root_out / f'harmonized_data_{k}.csv') for k in subgroup_defs]}"
    )
    print(f"Saved iterative CSVs: {written} files in {args.output_dir}")


if __name__ == "__main__":
    main()
