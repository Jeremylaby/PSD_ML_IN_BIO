# PSP Evaluation

In this stage we built the evaluation for protein structure prediction. We
compare a predicted structure with the reference structure from the PDB and
compute four metrics: RMSD, TM-score, GDT_TS and lDDT. We tested it on the
random predictor from the previous stage, on 500 proteins from the test set.

## Key points

- The output is a CSV file `proteinID,RMSD,TM_score,GDT_TS,lDDT`. The first
  three metrics are computed by the TMscore program and lDDT by OpenStructure,
  as required by the assignment.
- The main pitfall is residue numbering. TMscore pairs residues by their
  numbers, and crystal structures are often missing the chain ends or loops.
  So we number the reference so that residue *i* matches the *i*-th letter of
  the sequence we predict from. Otherwise we would compare the wrong residues.
- To check that the metrics themselves are computed correctly, we used the
  reference structures with added noise. The results are exactly what we
  expected: without noise everything is perfect, and the more noise, the worse
  the scores.
- The random predictor behaves as it should. Its mean TM-score is 0.105 and no
  protein exceeds 0.17, the threshold below which similarity is random.

## Metrics

All metrics use CA atoms only, because that is all the predictor outputs.

- **RMSD** is the average distance between matching atoms after superimposing
  the two structures, in ångströms. Lower is better. It is intuitive, but a
  single misplaced loop can inflate it for the whole protein, so it is not
  enough on its own.
- **TM-score** also superimposes the structures, but it is robust to local
  errors and depends much less on protein length. It ranges from 0 to 1.
  Below 0.17 the similarity is random, above 0.5 the fold is the same.
- **GDT_TS** tells what fraction of the protein is close to the reference,
  averaged over the 1, 2, 4 and 8 Å thresholds. It is the main metric of the
  CASP competition. Range 0 to 1.
- **lDDT** does not superimpose the structures. Instead it checks whether the
  distances between neighbouring atoms match the reference. It measures local
  accuracy and does not penalize domains placed wrongly relative to each other.
  AlphaFold's pLDDT is based on it. Range 0 to 1.

## What we had to watch out for

**Residue numbering.** The sequence we predict from is the full protein
sequence, but some residues are not visible in the crystal. So when extracting
the reference structure we number residues by their position in the sequence,
and residues without coordinates are simply absent. We checked that for all
500 proteins the residues match the sequence. Most proteins have almost the
whole sequence resolved, but several dozen have less than half:

![Fraction of the sequence with coordinates in the reference](figures/m4_coverage.png)

**Several copies of the same chain.** Almost half of the proteins appear in
their structure as several identical copies. The predictor returns one, so we
compare it with the copy that has the most resolved residues.

**Long proteins.** The predictor truncates sequences to 1024 residues, which
affects 21 test proteins. The missing residues lower TM-score, GDT_TS and lDDT,
because these metrics are computed against the whole reference. RMSD does not
see this, because it only uses the residues present in both structures.

**Unusual chain ends.** A few peptides have chemical groups without a CA atom
at their ends, and OpenStructure crashed on them. So before computing lDDT we
keep only standard amino acids.

## Does the evaluation compute correctly?

Random predictions show that the whole thing runs, but not whether the numbers
are right. So we prepared predictions with a known answer: reference structures
with every coordinate shifted by random noise with standard deviation σ. We
expect perfect scores without noise, an RMSD of about √3·σ, and every metric
getting worse as the noise grows.

Means over 500 proteins:

| | RMSD [Å] | TM-score | GDT_TS | lDDT |
|:--|--:|--:|--:|--:|
| σ = 0 Å | 0 | 1 | 1 | 1 |
| σ = 1 Å | 1.72 | 0.86 | 0.75 | 0.66 |
| σ = 2 Å | 3.44 | 0.70 | 0.52 | 0.44 |
| σ = 4 Å | 6.88 | 0.46 | 0.28 | 0.24 |
| σ = 8 Å | 13.75 | 0.23 | 0.10 | 0.10 |
| random predictor | 26.21 | 0.11 | 0.05 | 0.09 |

![Metrics as a function of noise](figures/m4_controls.png)

Everything matches our expectations. RMSD follows the theoretical curve and
the metrics decrease steadily with noise. The metrics also clearly measure
different things: at 2 Å of noise TM-score still says "same fold", while lDDT
drops below 0.5. TM-score judges the overall shape and lDDT the fine detail,
which is why it is worth looking at both. We also computed lDDT with our own
code and the result matches OpenStructure.

## Random predictor

The predictor from the previous stage places atoms at random, regardless of
the sequence. All 500 proteins were evaluated successfully.

| | RMSD [Å] | TM-score | GDT_TS | lDDT |
|:--|--:|--:|--:|--:|
| mean | 26.2 | 0.105 | 0.051 | 0.085 |
| median | 25.3 | 0.110 | 0.042 | 0.088 |
| best | 14.5 | 0.149 | 0.312 | 0.170 |

![Metric distributions for the random predictor](figures/m4_random_hist.png)

![Metrics versus protein length](figures/m4_random_vs_length.png)

What this shows:
- Random structures have nothing in common with real ones. No protein exceeds
  the random-similarity threshold of TM-score.
- The scores depend on protein length. The random cloud of atoms always has a
  similar size, while real proteins grow with length. So these numbers should
  not be compared with results reported in the literature for other datasets.
- The highest GDT_TS values belong to very short peptides. They are so small
  that some atoms fall within the 8 Å threshold by chance.
- The vertical groups of points in the plots are proteins from the same
  cluster. We took 10 proteins from each cluster, often the same protein from
  different PDB entries.

## Limitations

- The same protein appears in the test set several times, so it weighs more in
  the mean than the others.
- For some proteins less than half of the sequence is visible in the crystal.
  We can only evaluate what is visible.
- Proteins longer than 1024 residues are penalized for the missing part. This
  comes from the predictor, not from the evaluation.
- We only evaluate the protein backbone, i.e. CA atoms, not the side chains.

## How to reproduce these results

1. Install the project dependencies:
   ```sh
   uv sync
   ```
2. Install the evaluation tools. This script compiles TMscore and pulls
   OpenStructure as a Docker image, so Docker must be running:
   ```sh
   scripts/install_tools.sh
   ```
3. Download the test protein structures from the PDB, about 7 minutes:
   ```sh
   uv run python utils/download_structures.py test
   ```
4. Extract the reference structures from them:
   ```sh
   uv run python utils/extract_chains.py test
   ```
5. Run the random predictor on the test sequences:
   ```sh
   uv run python -m predictor.predict data/fasta/test.fasta --seed 0 -o outputs/m4/random.pdb
   ```
6. Prepare the noisy control predictions:
   ```sh
   uv run python -m evaluation.controls data/chains/test outputs/m4/controls --sigmas 0 1 2 4 8
   ```
7. Compute the metrics for the random predictor and for every noise level:
   ```sh
   uv run python -m evaluation.evaluate outputs/m4/random_models data/chains/test -o results/m4/random.csv
   for s in 0 1 2 4 8; do
       uv run python -m evaluation.evaluate outputs/m4/controls/noise_$s data/chains/test -o results/m4/noise_$s.csv
   done
   ```
8. Draw the plots:
   ```sh
   uv run python scripts/plot_m4.py
   ```

Steps 4 to 8 are run in one go by `scripts/run_m4.sh`. For lDDT, the
predictions and reference structures must be inside the project folder,
because Docker cannot see the system's temporary files.
