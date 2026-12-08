# PSD_ML_IN_BIO

## Setup and shared data (DVC + Azure)

After cloning the repository, run the following commands from its root directory.
Install [uv](https://docs.astral.sh/uv/getting-started/installation/) first if needed.

```sh
uv sync
```

This installs the project dependencies, including DVC with Azure support and tqdm.
Python 3.13 or newer is required.

### Configure access to Azure

DVC is already initialized in this repository. The shared `.dvc/config` defines:

- Default remote: `storage`
- Storage account: `psdmlinbio2026`
- Blob container: `dvc` (`azure://dvc`)

Do not run `dvc init` or add the remote again after cloning. Get the Azure storage
account access key from the project owner privately, then configure it locally:

```sh
uv run dvc remote modify --local storage account_key 'YOUR_AZURE_STORAGE_ACCOUNT_KEY'
```

Replace the placeholder with the access key, not a connection string or SAS token.
The `--local` flag stores the key in `.dvc/config.local`, which is ignored by Git.
Never commit the key or paste it into the README or `.dvc/config`.

See the [DVC Azure authentication documentation](https://doc.dvc.org/user-guide/data-management/remote-storage/azure-blob-storage).

### Download the shared dataset

Once the project owner has uploaded the data, run:

```sh
uv run dvc pull
```

This restores the version of `data/` referenced by `data.dvc`. To get an updated
dataset later, run `git pull` followed by `uv run dvc pull`.

### Rebuild the split from scratch

The committed split in `splited_protein_ids/` was made around 2026-10-28 from a
version of `clusters-by-entity-50.txt` that was not saved; RCSB regenerates the
file every week, so it cannot be rebuilt exactly.
For a new split, record the cluster file version first:

```sh
uv run python utils/download_clusters.py   # -> data/clusters/ + splited_protein_ids/clusters_source.json
uv run python utils/parse.py               # -> data/clusters/filtered_ids.txt
uv run python utils/split.py --force       # -> splited_protein_ids/ (seed 42)
```

`split.py` refuses to overwrite an existing split without `--force`, because the
structures in Azure belong to the committed one.

### Download structures from PDB

To download the structures directly from PDB instead, run:

```sh
uv run python utils/download_structures.py
```

To download only one split:

```sh
uv run python utils/download_structures.py train
```

The script reads IDs from `splited_protein_ids/` and saves whole PDB structures to
`data/protein_data/{train,eval,test}/`. Multiple entity IDs pointing to the same
PDB entry are downloaded once per split. The tqdm bar shows downloaded, skipped,
and failed files.

Existing nonempty `.cif` files are skipped. Press `Ctrl+C` to interrupt and rerun
the same command to continue. An interrupted file is downloaded again from the
beginning; temporary `.part` files are not treated as completed downloads.
Failed files are reported and can be retried by rerunning the command.

### Extract sequences to FASTA

```sh
uv run python utils/cif_to_fasta.py        # or: ... test
```

For every ID in `splited_protein_ids/{split}.txt` (e.g. `10ZN_1` = entry 10ZN,
entity 1) the script takes the full canonical sequence of that entity
(`_entity_poly.pdbx_seq_one_letter_code_can`, modified residues mapped to their
standard parent) from `data/protein_data/{split}/{PDB}.cif` and writes
`data/fasta/{split}.fasta`. Only the file header is parsed, the coordinates are
skipped. A full run takes about 5 minutes.

### Extract reference chains

```sh
uv run python utils/extract_chains.py             # or: ... test -j 8
```

Writes one reference structure per ID to `data/chains/{split}/{ID}.pdb` and a
summary `data/chains/{split}/chains.tsv`. Residues are numbered by
`label_seq_id`, so residue *i* in the reference is the *i*-th letter in
`data/fasta/{split}.fasta` and the *i*-th CA of a prediction; unobserved residues
are simply missing. One chain per ID (the chain of the entity with the most
observed CA atoms), first model only, no hydrogens, chain renamed to `A`, all
residues written as `ATOM`. `chains.tsv` lists the chosen chain, the observed
residue range and `sequence_mismatches` (residues that differ from the FASTA;
should be 0).

### Upload a new dataset version

After downloading or changing data, publish it to Azure and record its version:

```sh
uv run dvc add data
uv run dvc push
git add data.dvc .gitignore .dvc/config
git commit -m "Update protein dataset"
git push
```

Commit the project code and dependency files as usual. Git stores code, ID lists,
and DVC metadata; Azure stores the contents of `data/`.

## Structure predictor template

`predictor/` contains a template predictor: it reads a multi-protein FASTA file
(parsed with `skbio.io.read()`), runs a dummy PyTorch model and writes a PDB file
with one CA `ATOM` record per residue, one `MODEL` block per protein.

```sh
uv run python -m predictor.predict examples/example.fasta --seed 0
```

Each run is saved to its own folder (`outputs/` is ignored by Git):

```
outputs/run_<timestamp>/
  predicted.pdb   # CA-only structure, one MODEL per protein
  models/<ID>.pdb # the same, one file per protein (input for evaluation)
  info.json       # run metadata
```

Evaluation tools (TMscore, OpenStructure) read only the first model of a file,
so use `models/`. Disable it with `--no-per-protein`; with `-o file.pdb` the
folder is `file_models/`.

`info.json` stores the input file, parameters (`max_len`, `batch_size`, `seed`;
when no `--seed` is given a random one is drawn and recorded, so every run can
be repeated), Python/torch versions and one entry per protein:

- indices: `fasta_index` (position in the input FASTA, from 0), `pdb_model`
  (number of its `MODEL` block, from 1), `batch_index`, `position_in_batch`;
- lengths: `sequence_length`, `processed_length` (CA atoms written), `truncated`;
- `model_file`: the protein's file in `models/` (or `null`);
- `source`: for IDs from `splited_protein_ids/splits.tsv` the split, sequence
  cluster, PDB entry, entity, local CIF file and RCSB link; for other sequences
  only `{"in_dataset": false}`.

Use `-o file.pdb` to write somewhere else; the metadata then goes to
`file.info.json`.

Options: `--max-len` (D, default 1024), `--batch-size` (B, default 16), `--seed`,
`--outputs-dir` (default `outputs`).

To predict all proteins of one split, pass its FASTA file (see
[Extract sequences to FASTA](#extract-sequences-to-fasta)):

```sh
uv run python -m predictor.predict data/fasta/test.fasta
```

### Single protein

`scripts/predict_single.sh` finds one protein ID in `data/fasta/` and predicts
only that protein:

```sh
scripts/predict_single.sh 7ZX8_2                 # search train, eval and test
scripts/predict_single.sh 7ZX8_2 test            # search only the test split
scripts/predict_single.sh 7ZX8_2 -- --seed 0     # options after -- go to the predictor
```

The ID must match the FASTA header exactly (`7ZX8_2`, not `7ZX8`). The result is
saved like any other run, in `outputs/run_<timestamp>/predicted.pdb`. A relative
`-o` path is resolved from the repository root. The script exits with code 1
when the ID is not found.

- `predictor/vocab.py` - 22-token vocabulary (20 amino acids, `X`, `PAD`) and
  one-hot encoding to shape `(B, D, N)` with a `(B, D)` padding mask. Longer
  sequences are truncated to D, non-standard residues map to `X` (`UNK` in PDB).
- `predictor/model.py` - `DummyStructureModel`, returns random coordinates of
  shape `(B, D, 3)` with padded positions zeroed; `predict()` gives one `(L, 3)`
  tensor per sequence, `L = min(len, D)`.
- `predictor/pdb_writer.py` - fixed-column ATOM records per the wwPDB v3.3 spec.

Run the tests with:

```sh
uv run pytest
```

## Evaluation (Meeting 4)

Results and their explanation: [`docs/m4_evaluation.md`](docs/m4_evaluation.md).

### Tools

```sh
scripts/install_tools.sh
```

- **TMscore** (RMSD, TM-score, GDT_TS) is compiled from the Zhang lab C++ source
  into `tools/bin/TMscore` (needs `g++`).
- **OpenStructure** (CA-only lDDT) runs from its official Docker image, so
  Docker must be running. On Apple Silicon the amd64 image runs under emulation.

### Evaluate predictions

```sh
uv run python -m evaluation.evaluate <pred_dir> data/chains/test -o results/<method>.csv
```

`<pred_dir>` holds one `<ID>.pdb` per protein (`models/` of a predictor run).
For every reference chain in `data/chains/test/` (see
[Extract reference chains](#extract-reference-chains)) it writes:

- `<method>.csv` - `proteinID,RMSD,TM_score,GDT_TS,lDDT`;
- `<method>_details.csv` - plus `n_reference` (observed residues),
  `n_common` (residues paired with the prediction), `coverage` and `error`;
- `<method>.json` - inputs, tool versions, mean and median of every metric.

Residues are paired **by residue number** in both tools, which is why the
reference chains are numbered by FASTA position. Scores are normalized by the
reference. `--no-lddt` skips OpenStructure (no Docker needed).

Docker can only mount folders shared with it (by default `/Users`, not the
macOS temp folder), so keep predictions and references inside the repository.

### Reproduce Meeting 4

```sh
scripts/run_m4.sh
```

Extracts the test reference chains, runs the random predictor (seed 0), creates
control predictions (reference + Gaussian noise, and the reference randomly
rotated and shifted, `evaluation/controls.py`) and
evaluates all of them into `results/m4/`, then draws the figures in
`docs/figures/` (`scripts/plot_m4.py`).

## Original assignment and reference snippets

Protein structure prediction
Download protein clusters from https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-50.txt (one cluster per line; note that in a realistic scenario we would use 30% sequence identity clustering)
Consider clusters coming from specific source:
Team 1 (PDB): exclude protein IDs prepended with AF_ and MA_
Team 2 (AFDB): consider only protein IDs prepended with AF_
Select clusters with at least 10 members
Shuffle clusters (rows)
For each cluster select 10 random members
Assign whole clusters to splits: this should result in 4000/500/500 proteins in train/eval/test
Save IDs (one protein ID per line) to train_pdb.txt (train_af.txt) etc.
Download structure files using this script (download_structures.sh; note that both PDB and AFDB IDs need preprocessing):
```cmd
#!/usr/bin/env bash
# Usage: ./download_structures.sh train pdb
#        ./download_structures.sh eval  af

SPLIT=$1   # train / eval / test
DB=$2      # pdb / af
OUT="structures/${SPLIT}/${DB}"
mkdir -p "$OUT"

if [[ "$DB" == "pdb" ]]; then
    awk -F'_' '{print "https://files.rcsb.org/download/"$1".cif"}' "${SPLIT}_pdb.txt" \
        | sort -u | wget -i - -P "$OUT"

elif [[ "$DB" == "af" ]]; then
    python3 -c "
import re
for line in open('${SPLIT}_af.txt'):
    m = re.match(r'AF_AF(.+?)(F\d+)_\d+$', line.strip())
    if m:
        print(f'https://alphafold.ebi.ac.uk/files/AF-{m.group(1)}-{m.group(2)}-model_v6.cif')
" | sort -u | wget -i - -P "$OUT"
fi
```

   9. Team 1: split PDB files into separate chains using (extract_chain.py; this can be easily parallelized e.g. with xargs or GNU parallel):

```cmd #!/usr/bin/env python3
# Usage:
#   cat train_pdb.txt | python extract_chain.py structures/train/pdb chains/train/

import sys
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import MMCIFParser, MMCIFIO, Select

entry_id, in_dir, out_dir = sys.argv[1:4]
pdb_id, entity_id = entry_id.rsplit("_", 1)

d = MMCIF2Dict(f"{in_dir}/{pdb_id}.cif")
chains = {c for c, e in zip(d["_struct_asym.id"], d["_struct_asym.entity_id"]) if e == entity_id}

class Keep(Select):
    def accept_chain(self, chain): return chain.id in chains

st = MMCIFParser(QUIET=True).get_structure(pdb_id, f"{in_dir}/{pdb_id}.cif")
io = MMCIFIO()
io.set_structure(st)
Path(out_dir).mkdir(parents=True, exist_ok=True)
io.save(f"{out_dir}/{entry_id}.cif", Keep())
```
