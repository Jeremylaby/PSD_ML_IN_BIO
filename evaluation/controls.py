"""Control predictions with a known answer, to check that the metrics behave.

Usage:
    uv run python -m evaluation.controls data/chains/test outputs/controls --sigmas 0 1 2 4 8

For every reference chain writes <out>/noise_<sigma>/<ID>.pdb: its CA atoms
(same residue numbers) with Gaussian noise of ``sigma`` angstroms added to each
coordinate. sigma=0 is a perfect prediction (TM-score = GDT_TS = lDDT = 1,
RMSD = 0); the larger sigma, the worse all metrics should get.
"""

import argparse
from pathlib import Path

import numpy as np

from predictor.pdb_writer import format_ca_atom


def read_ca(path: str | Path) -> list[tuple[str, int, np.ndarray]]:
    """(residue name, residue number, xyz) of every CA atom in a PDB file."""
    atoms = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16] == " CA ":
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            atoms.append((line[17:20], int(line[22:26]), xyz))
    return atoms


def write_noisy_copy(reference: Path, output: Path, sigma: float, rng: np.random.Generator) -> None:
    lines = []
    for serial, (res_name, res_seq, xyz) in enumerate(read_ca(reference), start=1):
        x, y, z = xyz + rng.normal(0.0, sigma, 3)
        lines.append(format_ca_atom(serial, res_name, "A", res_seq, x, y, z))
    output.write_text("\n".join(lines + ["END"]) + "\n", encoding="ascii")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ref_dir", type=Path, help="folder with reference chains (<ID>.pdb)")
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--sigmas", type=float, nargs="+", default=[0, 1, 2, 4, 8])
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    references = sorted(args.ref_dir.glob("*.pdb"))
    for sigma in args.sigmas:
        rng = np.random.default_rng(args.seed)
        out = args.out_dir / f"noise_{sigma:g}"
        out.mkdir(parents=True, exist_ok=True)
        for reference in references:
            write_noisy_copy(reference, out / reference.name, sigma, rng)
        print(f"sigma={sigma:g}: {len(references)} models in {out}")


if __name__ == "__main__":
    main()
