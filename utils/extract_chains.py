"""Cut one reference chain per protein ID out of the downloaded mmCIF files.

Usage:
    uv run python utils/extract_chains.py              # all splits
    uv run python utils/extract_chains.py test -j 8    # one split, 8 processes

For every ID in splited_protein_ids/{split}.txt (e.g. 7ZX8_2 = entry 7ZX8, entity 2)
reads data/protein_data/{split}/{PDB}.cif and writes data/chains/{split}/{ID}.pdb
plus a summary data/chains/{split}/chains.tsv.

Based on extract_chain.py from the assignment, with these changes:
- residues are numbered by label_seq_id, i.e. residue i is the i-th letter of the
  sequence in data/fasta/{split}.fasta (and the i-th CA of our predictions); with the
  author numbering the reference would not line up with the predicted model;
- chains are matched by label_asym_id (the same IDs as _struct_asym.id); the original
  script compared them with author chain IDs, which differ in some entries;
- only one chain is kept: the chain of the entity with the most observed CA atoms
  (homo-oligomers have several identical chains, our model predicts one);
- only the first model (NMR entries have many), one alternative location per atom
  (the one Biopython selects, highest occupancy), no hydrogens;
- the chain is renamed to A and every residue is written as ATOM, also modified
  ones like MSE, because TMscore only reads ATOM records.
"""

import argparse
import csv
import os
import sys
from multiprocessing import Pool
from pathlib import Path

from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser
from tqdm import tqdm

ROOT = Path(__file__).resolve().parents[1]
SPLITS = ("train", "eval", "test")
TSV_FIELDS = ("protein_id", "pdb_id", "entity_id", "label_chain", "entity_chains",
              "sequence_length", "observed_residues", "first_residue", "last_residue",
              "sequence_mismatches")


def read_fasta(path: Path) -> dict[str, str]:
    sequences, current = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            current = line[1:].split()[0]
            sequences[current] = ""
        elif current is not None:
            sequences[current] += line.strip()
    return sequences


def format_atom(serial: int, name: str, res_name: str, res_seq: int,
                x: float, y: float, z: float, occupancy: float, b_factor: float,
                element: str, chain_id: str = "A") -> str:
    """One 80-column ATOM record (wwPDB v3.3)."""
    # Nazwy atomów z 1-literowym pierwiastkiem zaczynają się w kolumnie 14 (" CA ").
    atom_name = name if len(name) == 4 or len(element) == 2 else f" {name}"
    return (
        f"{'ATOM':<6}{serial % 100000:>5} {atom_name:<4} {res_name:>3} {chain_id:1}"
        f"{res_seq % 10000:>4}    {x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{b_factor:6.2f}"
        f"{'':10}{element:>2}{'':2}"
    )


def as_list(value: str | list[str]) -> list[str]:
    return value if isinstance(value, list) else [value]


def extract_chain(cif_path: Path, entity_id: str) -> tuple[str, int, list]:
    """Return (label chain ID, number of entity chains, residues of the chosen chain)."""
    parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    model = next(iter(parser.get_structure("x", cif_path)))
    # Parser i tak czyta cały plik; z jego słownika bierzemy mapowanie łańcuch -> encja.
    mmcif = parser._mmcif_dict
    asym_to_entity = dict(zip(as_list(mmcif["_struct_asym.id"]), as_list(mmcif["_struct_asym.entity_id"])))
    entity_chains = [chain for chain in model if asym_to_entity.get(chain.id) == entity_id]
    if not entity_chains:
        raise ValueError(f"no chain of entity {entity_id} in {cif_path.name}")
    best = max(entity_chains, key=lambda c: sum("CA" in res for res in c))  # przy remisie pierwszy
    return best.id, len(entity_chains), list(best)


def write_chain_pdb(path: Path, residues: list) -> None:
    lines, serial = [], 0
    for res in residues:
        for atom in res.get_list():  # DisorderedAtom zwraca tylko wybrany altloc
            element = (atom.element or atom.get_id()[0]).strip().upper()
            if element in ("H", "D"):
                continue
            serial += 1
            x, y, z = atom.coord
            lines.append(format_atom(serial, atom.get_id(), res.resname, res.id[1], x, y, z,
                                     atom.occupancy or 0.0, atom.bfactor or 0.0, element))
    if residues:
        lines.append(f"{'TER':<6}{serial + 1:>5}      {residues[-1].resname:>3} A{residues[-1].id[1]:>4}")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def process(job: tuple[str, Path, Path, str | None, bool]) -> dict | str:
    """Extract one protein; returns a chains.tsv row or an error message."""
    protein_id, structures_dir, output_dir, sequence, force = job
    pdb_id, entity_id = protein_id.rsplit("_", 1)
    try:
        label_chain, n_chains, residues = extract_chain(structures_dir / f"{pdb_id}.cif", entity_id)
        out = output_dir / f"{protein_id}.pdb"
        if force or not (out.is_file() and out.stat().st_size > 0):
            write_chain_pdb(out, residues)
        # Kontrola: litera reszty o numerze i musi zgadzać się z i-tą literą sekwencji z FASTA.
        mismatches = None
        if sequence is not None:
            mismatches = sum(
                1 for res in residues
                if res.id[1] > len(sequence)
                or (sequence[res.id[1] - 1] != "X"
                    and protein_letters_3to1_extended.get(res.resname, "X") not in ("X", sequence[res.id[1] - 1]))
            )
        return {
            "protein_id": protein_id, "pdb_id": pdb_id, "entity_id": entity_id,
            "label_chain": label_chain, "entity_chains": n_chains,
            "sequence_length": len(sequence) if sequence is not None else "",
            "observed_residues": len(residues),
            "first_residue": residues[0].id[1] if residues else "",
            "last_residue": residues[-1].id[1] if residues else "",
            "sequence_mismatches": "" if mismatches is None else mismatches,
        }
    except Exception as error:  # jeden zepsuty plik nie może zatrzymać całego splitu
        return f"{protein_id}: {type(error).__name__}: {error}"


def extract_split(split: str, structures_dir: Path, output_dir: Path, ids_dir: Path,
                  fasta_dir: Path, jobs: int, force: bool) -> int:
    """Write {output_dir}/{split}/*.pdb and chains.tsv. Returns the number of failures."""
    ids = [line.strip() for line in (ids_dir / f"{split}.txt").read_text().splitlines() if line.strip()]
    fasta_path = fasta_dir / f"{split}.fasta"
    sequences = read_fasta(fasta_path) if fasta_path.is_file() else {}
    out_dir = output_dir / split
    out_dir.mkdir(parents=True, exist_ok=True)
    work = [(pid, structures_dir / split, out_dir, sequences.get(pid), force) for pid in ids]

    rows, failed = [], 0
    with Pool(jobs) as pool:
        for result in tqdm(pool.imap_unordered(process, work, chunksize=4), total=len(work), desc=split, unit="id"):
            if isinstance(result, str):
                failed += 1
                tqdm.write(f"{split}/{result}")
            else:
                rows.append(result)
                if result["sequence_mismatches"] not in ("", 0):
                    tqdm.write(f"{split}/{result['protein_id']}: {result['sequence_mismatches']} residues differ from FASTA")

    order = {pid: i for i, pid in enumerate(ids)}
    rows.sort(key=lambda r: order[r["protein_id"]])
    with (out_dir / "chains.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=TSV_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    tqdm.write(f"{split}: wrote {len(rows)} chains to {out_dir}, {failed} failed")
    return failed


def main() -> int:
    parser = argparse.ArgumentParser(description="Extract one label-numbered reference chain per protein ID.")
    parser.add_argument("splits", nargs="*", choices=SPLITS, help="Default: train eval test")
    parser.add_argument("--structures-dir", type=Path, default=ROOT / "data" / "protein_data")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "data" / "chains")
    parser.add_argument("--ids-dir", type=Path, default=ROOT / "splited_protein_ids")
    parser.add_argument("--fasta-dir", type=Path, default=ROOT / "data" / "fasta")
    parser.add_argument("-j", "--jobs", type=int, default=os.cpu_count(), help="parallel processes")
    parser.add_argument("--force", action="store_true", help="overwrite existing chain files")
    args = parser.parse_args()
    failures = sum(
        extract_split(s, args.structures_dir, args.output_dir, args.ids_dir, args.fasta_dir, args.jobs, args.force)
        for s in (args.splits or SPLITS)
    )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
