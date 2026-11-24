#!/usr/bin/env python3
"""
Summarize ColabFold results: one row per sequence, using the top-ranked (rank_001) model.

Columns: id, original_header, length, mean_pLDDT, pTM, max_PAE, confidence, best_model_file

Usage:
    python summarize_colabfold.py <run_dir>

<run_dir> is the output folder of run_pipeline.sh or run_local_colabfold.sh:
    <run_dir>/predicted_relaxed_structures/   relaxed top-ranked models
    <run_dir>/colabfold_raw/                  scores JSON files and the *_id_map.tsv
A plain colabfold_batch output folder (everything in one place) works too.

Writes <run_dir>/summary.tsv (and summary.xlsx if pandas + openpyxl are installed).
If an *_id_map.tsv from 01_prepare_fasta.py is found, original FASTA headers are added.
"""

import glob
import json
import os
import re
import sys

RAW_SUBDIR = "colabfold_raw"
STRUCT_SUBDIR = "predicted_relaxed_structures"


def confidence_label(plddt):
    # Standard AlphaFold pLDDT bands
    if plddt >= 90:
        return "very high"
    if plddt >= 70:
        return "confident"
    if plddt >= 50:
        return "low"
    return "very low"


def existing(*paths):
    return [p for p in paths if os.path.isdir(p)]


def load_id_map(folders):
    id_map = {}
    for folder in folders:
        for path in glob.glob(os.path.join(folder, "*_id_map.tsv")):
            with open(path) as handle:
                next(handle, None)
                for line in handle:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) >= 3:
                        id_map[parts[0]] = (parts[1], parts[2])
    return id_map


def find_model(seq_id, model_tag, struct_folders, run_dir):
    """Path of the top-ranked model, relative to run_dir; relaxed preferred over unrelaxed."""
    for kind in ("relaxed", "unrelaxed"):
        for folder in struct_folders:
            hits = sorted(glob.glob(os.path.join(folder, f"{seq_id}_{kind}_{model_tag}.pdb")))
            if hits:
                return os.path.relpath(hits[0], run_dir)
    return ""


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    run_dir = os.path.abspath(sys.argv[1])
    raw_folders = existing(os.path.join(run_dir, RAW_SUBDIR), run_dir)
    struct_folders = existing(os.path.join(run_dir, STRUCT_SUBDIR), *raw_folders)
    id_map = load_id_map(raw_folders + [os.path.dirname(run_dir)])

    rows = []
    score_files = sorted({f for folder in raw_folders
                          for f in glob.glob(os.path.join(folder, "*_scores_rank_001_*.json"))})
    for score_file in score_files:
        seq_id = re.sub(r"_scores_rank_001_.*$", "", os.path.basename(score_file))
        with open(score_file) as handle:
            scores = json.load(handle)

        plddt_values = scores.get("plddt", [])
        mean_plddt = sum(plddt_values) / len(plddt_values) if plddt_values else float("nan")
        ptm = scores.get("ptm", float("nan"))
        max_pae = scores.get("max_pae", float("nan"))

        # e.g. rank_001_alphafold2_ptm_model_3_seed_000
        model_tag = os.path.basename(score_file).split("_scores_")[1].replace(".json", "")

        header, length = id_map.get(seq_id, ("", str(len(plddt_values))))
        rows.append({
            "id": seq_id,
            "original_header": header,
            "length": int(length) if str(length).isdigit() else len(plddt_values),
            "mean_pLDDT": round(mean_plddt, 2),
            "pTM": round(ptm, 3) if isinstance(ptm, (int, float)) else ptm,
            "max_PAE": round(max_pae, 2) if isinstance(max_pae, (int, float)) else max_pae,
            "confidence": confidence_label(mean_plddt),
            "best_model_file": find_model(seq_id, model_tag, struct_folders, run_dir),
        })

    if not rows:
        print(f"No rank_001 score files found in {run_dir}. Did the prediction finish?")
        sys.exit(1)

    rows.sort(key=lambda r: r["mean_pLDDT"], reverse=True)
    columns = list(rows[0].keys())

    tsv_path = os.path.join(run_dir, "summary.tsv")
    with open(tsv_path, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in columns) + "\n")

    print(f"\nSummary of {len(rows)} predictions (sorted by mean pLDDT):")
    print(f"{'id':<30} {'len':>5} {'pLDDT':>7} {'pTM':>6}  confidence")
    for row in rows:
        print(f"{row['id'][:30]:<30} {row['length']:>5} {row['mean_pLDDT']:>7} {row['pTM']:>6}  {row['confidence']}")
    missing = [r["id"] for r in rows if not r["best_model_file"]]
    if missing:
        print(f"\nWARNING: no model file found for {len(missing)} proteins: {', '.join(missing[:10])}"
              + (" ..." if len(missing) > 10 else ""))
    print(f"\nWritten: {tsv_path}")

    try:
        import pandas as pd
        xlsx_path = os.path.join(run_dir, "summary.xlsx")
        pd.DataFrame(rows, columns=columns).to_excel(xlsx_path, index=False)
        print(f"Written: {xlsx_path}")
    except Exception:
        pass  # pandas/openpyxl not available in this env; the TSV opens in Excel too


if __name__ == "__main__":
    main()
