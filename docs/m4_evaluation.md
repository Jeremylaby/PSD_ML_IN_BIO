# PSP Evaluation

We evaluated predicted structures with four metrics, on three kinds of
predictions compared with the ground truth from the PDB:

- the ground truth itself, randomly rotated and shifted,
- the ground truth with added noise,
- our dummy model, which draws random coordinates regardless of the sequence.

All metrics use CA atoms only, on 500 proteins from the test set. Per-protein
results are saved as `proteinID,RMSD,TM_score,GDT_TS,lDDT` in
[`results/m4/`](../results/m4/).

## Ground truth

The ground truth is one chain per protein, cut out of its PDB mmCIF file.
Residues are numbered by their position in the sequence, so residue *i* of the
reference matches the *i*-th predicted atom; residues not resolved in the
crystal are simply missing.

## Predictions

Besides one `predicted.pdb` with all proteins as `MODEL` blocks, the predictor
writes every protein to its own file `models/<ID>.pdb`. TMscore and
OpenStructure read only the first model of a file, and separate files with the
same names as the references make it easy to pair each prediction with its
ground truth.

## Metrics

- **RMSD** (Å, lower is better) – *how far off are we on average?*
  The average distance between matching atoms after superimposing the two
  structures.

  ```
  RMSD = √( (1/N) · Σᵢ dᵢ² )
  ```

- **TM-score** (0–1, higher is better) – *is the overall shape right?*
  Also superimposes the structures, but is robust to local errors and
  comparable across protein lengths. Below 0.17 the similarity is random,
  above 0.5 the fold is the same.

  ```
  TM-score = max (1/L) · Σᵢ 1 / (1 + (dᵢ/d₀)²),   d₀ = 1.24 · ∛(L − 15) − 1.8
  ```

- **GDT_TS** (0–1, higher is better) – *what fraction of the protein is in
  place?* The fraction of residues within 1, 2, 4 and 8 Å of the reference,
  averaged over the thresholds. For example, if 30% of residues are within
  1 Å, 50% within 2 Å, 70% within 4 Å and 90% within 8 Å, then
  GDT_TS = (0.3 + 0.5 + 0.7 + 0.9) / 4 = 0.6. The main metric of the CASP
  competition.

  ```
  GDT_TS = (P₁ + P₂ + P₄ + P₈) / 4
  ```

- **lDDT** (0–1, higher is better) – *are the local details right?*
  Does not superimpose the structures; it checks whether distances between
  neighbouring atoms match the reference, so it measures local accuracy.

RMSD, TM-score and GDT_TS are computed with TMscore, lDDT with OpenStructure.

## Rotated ground truth

The rotation and shift are drawn by `random_rigid_transform` in
`evaluation/controls.py`:

- draws a random 3×3 matrix and takes the orthogonal matrix Q from its QR
  decomposition; an orthogonal matrix keeps all distances and angles,
- multiplies the columns of Q by the signs of the diagonal of R, so that every
  rotation is equally likely,
- checks the determinant of Q: −1 means a mirror reflection, +1 a valid
  rotation,
- if it is a reflection, flips one column of Q, which turns it into a rotation,
- draws one random shift of up to 50 Å along each axis, applied to the whole
  protein.

We never mirror a protein, because its mirror image is a different molecule:
it would be built from D- instead of L-amino acids, with helices twisted the
other way. A rotated and shifted protein is still the same structure, so it
must get perfect scores.

## Ground truth with noise

The noisy copies are generated in `evaluation/controls.py`, separately for each
standard deviation σ = 0, 1, 2, 4 and 8 Å:

- `main` loops over the σ values and writes each level to its own folder,
- `write_noisy_copy` goes through the CA atoms of the reference one by one
  (each CA represents one amino acid),
- with the `--rigid` option it first applies the rotation and shift drawn by
  `random_rigid_transform`, the same for the whole protein,
- then for every atom separately it draws noise for each of the three
  coordinates from a normal distribution with mean 0 and standard deviation σ,
  and adds it to the atom's position.

The rotation and shift move the protein as a rigid body and keep its shape;
the noise moves every atom differently, so it distorts the shape. The larger
σ, the worse the scores should be, and RMSD should be about √3·σ, because
the noise acts along three axes.

## Results

Means over 500 test proteins:

| | RMSD [Å] | TM-score | GDT_TS | lDDT |
|:--|--:|--:|--:|--:|
| ground truth, rotated and shifted | 0.0004 | 1 | 1 | 1 |
| ground truth, noise σ = 1 Å | 1.72 | 0.86 | 0.75 | 0.66 |
| ground truth, rotated and shifted, noise σ = 1 Å | 1.72 | 0.86 | 0.75 | 0.66 |
| ground truth, noise σ = 2 Å | 3.44 | 0.70 | 0.52 | 0.44 |
| ground truth, noise σ = 4 Å | 6.88 | 0.46 | 0.28 | 0.24 |
| ground truth, noise σ = 8 Å | 13.75 | 0.23 | 0.10 | 0.10 |
| dummy model | 26.2 | 0.105 | 0.051 | 0.085 |

![Metrics as a function of noise](figures/m4_controls.png)

![Metric distributions for the dummy model](figures/m4_random_hist.png)

The rotated ground truth gets perfect scores, with or without noise the
position does not change the result. The tiny RMSD comes from rounding, as the
PDB format stores coordinates to 0.001 Å. With noise all metrics get steadily
worse, and RMSD matches √3·σ. The dummy model scores as random structures
should: no protein exceeds the TM-score threshold of 0.17.

## How to reproduce

```sh
scripts/install_tools.sh                          # TMscore + OpenStructure (Docker)
uv run python utils/download_structures.py test   # test structures from the PDB
scripts/run_m4.sh                                 # reference chains, predictions, controls, metrics, plots
```
