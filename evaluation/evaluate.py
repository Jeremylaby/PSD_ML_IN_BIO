"""Compare predicted structures with reference chains: RMSD, TM-score, GDT_TS, lDDT.

Usage:
    uv run python -m evaluation.evaluate outputs/run_<timestamp>/models data/chains/test -o results/random.csv

For every reference data/chains/test/<ID>.pdb looks for the prediction
<pred_dir>/<ID>.pdb and writes:
    results/random.csv          proteinID,RMSD,TM_score,GDT_TS,lDDT
    results/random_details.csv  the same + n_reference, n_common, coverage, error
    results/random.json         inputs, tool versions and mean/median of every metric

RMSD, TM-score and GDT_TS come from TMscore, lDDT (CA atoms only) from
OpenStructure. Proteins without a prediction or with an error get empty
metrics and the reason in the "error" column of the details file.
"""

import argparse
import csv
import json
import os
import statistics
import subprocess
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

from tqdm import tqdm

from evaluation.lddt import OST_IMAGE, run_lddt
from evaluation.tmscore import ROOT, TMSCORE_BIN, run_tmscore

METRICS = ("RMSD", "TM_score", "GDT_TS", "lDDT")
DETAIL_FIELDS = ("proteinID", *METRICS, "n_reference", "n_common", "coverage", "error")


def _tmscore_row(protein_id: str, pred_dir: Path, ref_dir: Path) -> dict:
    row = {"proteinID": protein_id}
    model = pred_dir / f"{protein_id}.pdb"
    if not model.is_file():
        return row | {"error": "no prediction"}
    try:
        scores = run_tmscore(model, ref_dir / f"{protein_id}.pdb")
    except (ValueError, subprocess.TimeoutExpired) as error:
        return row | {"error": f"TMscore: {error}"}
    # coverage = jaka część zaobserwowanych reszt referencji ma parę w predykcji
    return row | scores | {"coverage": round(scores["n_common"] / scores["n_reference"], 4)}


def evaluate(pred_dir: Path, ref_dir: Path, jobs: int = os.cpu_count() or 1, lddt: bool = True) -> list[dict]:
    protein_ids = sorted(p.stem for p in ref_dir.glob("*.pdb"))
    if not protein_ids:
        raise FileNotFoundError(f"no reference .pdb files in {ref_dir}")
    with ThreadPoolExecutor(jobs) as pool:
        rows = list(tqdm(pool.map(lambda pid: _tmscore_row(pid, pred_dir, ref_dir), protein_ids),
                         total=len(protein_ids), desc="TMscore", unit="pair"))
    if lddt:
        scored = [row["proteinID"] for row in rows if "error" not in row]
        lddt_scores = run_lddt(scored, pred_dir, ref_dir)
        for row in rows:
            value = lddt_scores.get(row["proteinID"])
            if isinstance(value, float):
                row["lDDT"] = round(value, 4)
            elif value is not None:
                row["error"] = f"lDDT: {value}"
    return rows


def summarize(rows: list[dict]) -> dict:
    summary = {}
    for metric in METRICS:
        values = [row[metric] for row in rows if isinstance(row.get(metric), (int, float))]
        summary[metric] = {
            "n": len(values),
            "mean": round(statistics.fmean(values), 4) if values else None,
            "median": round(statistics.median(values), 4) if values else None,
        }
    return summary


def write_results(rows: list[dict], output: Path, pred_dir: Path, ref_dir: Path) -> dict:
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=("proteinID", *METRICS), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    with output.with_name(f"{output.stem}_details.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=DETAIL_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    info = {
        "created": datetime.now().isoformat(timespec="seconds"),
        "predictions": str(pred_dir),
        "references": str(ref_dir),
        "tools": {"TMscore": str(TMSCORE_BIN.relative_to(ROOT)), "OpenStructure": OST_IMAGE},
        "n_proteins": len(rows),
        "n_failed": sum("error" in row for row in rows),
        "summary": summarize(rows),
    }
    output.with_suffix(".json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return info


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pred_dir", type=Path, help="predictions, one <ID>.pdb per protein")
    parser.add_argument("ref_dir", type=Path, help="reference chains from utils/extract_chains.py")
    parser.add_argument("-o", "--output", type=Path, required=True, help="output CSV file")
    parser.add_argument("-j", "--jobs", type=int, default=os.cpu_count(), help="parallel TMscore runs")
    parser.add_argument("--no-lddt", action="store_true", help="skip lDDT (no Docker needed)")
    args = parser.parse_args()

    rows = evaluate(args.pred_dir, args.ref_dir, args.jobs, lddt=not args.no_lddt)
    info = write_results(rows, args.output, args.pred_dir, args.ref_dir)
    print(f"{info['n_proteins']} proteins, {info['n_failed']} failed -> {args.output}")
    for metric, stats in info["summary"].items():
        print(f"  {metric:<9} mean {stats['mean']}  median {stats['median']}  (n={stats['n']})")


if __name__ == "__main__":
    main()
