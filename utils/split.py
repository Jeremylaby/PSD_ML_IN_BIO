import argparse
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

MEMBERS_PER_CLUSTER = 10
SPLIT_PROTEINS = {"train": 4000, "eval": 500, "test": 500}
SEED = 42


def split_clusters(input_path: str | Path = ROOT / "data" / "clusters" / "filtered_ids.txt", output_dir: str | Path = ROOT / "splited_protein_ids", force: bool = False) -> None:
	rng = random.Random(SEED)

	# 1. Select clusters with at least MEMBERS_PER_CLUSTER members
	with Path(input_path).open("r", encoding="utf-8") as f:
		clusters = [line.split() for line in f]
	clusters = [(idx, members) for idx, members in enumerate(clusters) if len(members) >= MEMBERS_PER_CLUSTER]

	# 2. Shuffle clusters
	rng.shuffle(clusters)

	needed = sum(SPLIT_PROTEINS.values()) // MEMBERS_PER_CLUSTER
	if len(clusters) < needed:
		raise ValueError(f"Need {needed} clusters, got {len(clusters)}")

	out = Path(output_dir)
	# Pliki z ID wskazują na dane w Azure - nie nadpisujemy ich przypadkiem.
	existing = [out / name for name in ("splits.tsv", *(f"{s}.txt" for s in SPLIT_PROTEINS)) if (out / name).exists()]
	if existing and not force:
		raise FileExistsError(f"{', '.join(str(p) for p in existing)} already exist; use --force or another output directory")
	out.mkdir(parents=True, exist_ok=True)
	start = 0
	with (out / "splits.tsv").open("w", encoding="utf-8") as f_tsv:
		f_tsv.write("protein_id\tcluster\tsplit\n")
		# 4. Assign whole clusters to splits
		for split, n_proteins in SPLIT_PROTEINS.items():
			n_clusters = n_proteins // MEMBERS_PER_CLUSTER
			with (out / f"{split}.txt").open("w", encoding="utf-8") as f_split:
				for cluster_idx, members in clusters[start:start + n_clusters]:
					# 3. Select MEMBERS_PER_CLUSTER random members of the cluster
					for protein_id in rng.sample(members, MEMBERS_PER_CLUSTER):
						f_split.write(f"{protein_id}\n")
						f_tsv.write(f"{protein_id}\t{cluster_idx}\t{split}\n")
			start += n_clusters


if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Assign whole clusters to train/eval/test (seed 42).")
	parser.add_argument("input", nargs="?", default=ROOT / "data" / "clusters" / "filtered_ids.txt")
	parser.add_argument("output_dir", nargs="?", default=ROOT / "splited_protein_ids")
	parser.add_argument("--force", action="store_true", help="overwrite an existing split")
	args = parser.parse_args()
	split_clusters(args.input, args.output_dir, args.force)
