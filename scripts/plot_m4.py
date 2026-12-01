"""Figures and summary tables for docs/m4_evaluation.md from results/m4/.

Usage:
    uv run python scripts/plot_m4.py

Writes docs/figures/m4_*.png and prints the Markdown tables used in the report.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "m4"
FIGURES = ROOT / "docs" / "figures"
METRICS = ["RMSD", "TM_score", "GDT_TS", "lDDT"]
TITLES = {"RMSD": "RMSD [Å] (lower = better)", "TM_score": "TM-score", "GDT_TS": "GDT_TS", "lDDT": "lDDT (CA only)"}
BLUE, ORANGE, GRAY, INK = "#2a78d6", "#eb6834", "#8a8984", "#52514e"

plt.rcParams.update({
    "figure.dpi": 130, "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e4e3df", "grid.linewidth": 0.8, "axes.axisbelow": True,
    "axes.edgecolor": GRAY, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.titlesize": 11, "axes.titleweight": "bold", "font.size": 9,
})


def load(name: str, details: bool = False) -> pd.DataFrame:
    return pd.read_csv(RESULTS / f"{name}{'_details' if details else ''}.csv")


def sigmas() -> list[float]:
    return sorted(float(p.stem.removeprefix("noise_")) for p in RESULTS.glob("noise_*.csv")
                  if not p.stem.endswith("_details"))


def plot_controls(random_mean: pd.Series) -> None:
    levels = sigmas()
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.2))
    for ax, metric in zip(axes, METRICS):
        means = [load(f"noise_{s:g}")[metric].mean() for s in levels]
        ax.plot(levels, means, color=BLUE, linewidth=2, marker="o", markersize=6, label="reference + noise")
        if metric == "RMSD":
            ax.plot(levels, [3 ** 0.5 * s for s in levels], color=ORANGE, linewidth=2, linestyle=":", label="theory √3·σ")
            ax.set_ylim(0, max(means) * 1.15)  # losowy predyktor (~26 Å) poza skalą - jest w tabeli
            ax.legend(frameon=False, loc="upper left")
        else:
            ax.axhline(random_mean[metric], color=GRAY, linewidth=1.5, linestyle="--", label="random predictor")
            ax.set_ylim(0, 1.05)
        ax.set(title=TITLES[metric], xlabel="noise σ [Å]", xticks=levels)
    axes[1].legend(frameon=False, loc="upper right")
    fig.savefig(FIGURES / "m4_controls.png")


def plot_random(details: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 4, figsize=(13, 3))
    for ax, metric in zip(axes, METRICS):
        ax.hist(details[metric].dropna(), bins=30, color=BLUE, edgecolor="white", linewidth=1)
        ax.set(title=TITLES[metric], ylabel="proteins" if metric == "RMSD" else None)
    fig.savefig(FIGURES / "m4_random_hist.png")

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
    for ax, metric, label in ((axes[0], "TM_score", "TM-score"), (axes[1], "RMSD", "RMSD [Å]")):
        ax.scatter(details["n_reference"], details[metric], s=14, color=BLUE, alpha=0.6, linewidths=0)
        ax.set(title=f"{label} vs reference length", xlabel="resolved reference residues", ylabel=label)
    axes[0].axhline(0.17, color=GRAY, linestyle="--", linewidth=1.5)
    axes[0].text(axes[0].get_xlim()[1], 0.173, "0.17 – random similarity threshold", ha="right", va="bottom", color=INK)
    fig.savefig(FIGURES / "m4_random_vs_length.png")


def plot_coverage(chains: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(6.5, 3))
    ax.hist(chains["observed_residues"] / chains["sequence_length"], bins=25, color=BLUE, edgecolor="white", linewidth=1.5)
    ax.set(title="Fraction of the sequence resolved in the reference",
           xlabel="resolved residues / sequence length", ylabel="proteins")
    fig.savefig(FIGURES / "m4_coverage.png")


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    # Kopia w results/m4/ (z run_m4.sh) albo oryginał z utils/extract_chains.py.
    chains_tsv = RESULTS / "test_chains.tsv"
    if not chains_tsv.is_file():
        chains_tsv = ROOT / "data" / "chains" / "test" / "chains.tsv"
    chains = pd.read_csv(chains_tsv, sep="\t")
    random_details = load("random", details=True)
    random_mean = random_details[METRICS].mean()

    plot_coverage(chains)
    plot_controls(random_mean)
    plot_random(random_details)

    table = pd.DataFrame({f"σ = {s:g} Å": load(f"noise_{s:g}")[METRICS].mean() for s in sigmas()}).T
    table.loc["losowy predyktor"] = random_mean
    table["RMSD teoria √3·σ"] = [f"{3 ** 0.5 * s:.3f}" for s in sigmas()] + ["–"]
    print(table.round(3).to_markdown())
    print()
    print(random_details[METRICS + ["coverage"]].describe().round(3).to_markdown())
    print()
    fraction = chains["observed_residues"] / chains["sequence_length"]
    print(f"chains: {len(chains)}, mismatches: {chains['sequence_mismatches'].sum()}, "
          f">1024: {(chains['sequence_length'] > 1024).sum()}, observed<50%: {(fraction < 0.5).sum()}, "
          f"homo-oligomers: {(chains['entity_chains'] > 1).sum()}, median observed: {fraction.median():.3f}")
    print(f"failed: {random_details['error'].notna().sum()}, "
          f"TM>0.17: {(random_details['TM_score'] > 0.17).sum()}, "
          f"corr(TM, length): {random_details['TM_score'].corr(random_details['n_reference']):.2f}, "
          f"corr(RMSD, length): {random_details['RMSD'].corr(random_details['n_reference']):.2f}")
    print(f"figures in {FIGURES}")


if __name__ == "__main__":
    main()
