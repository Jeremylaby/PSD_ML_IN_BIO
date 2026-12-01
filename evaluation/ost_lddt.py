"""CA-only lDDT for many model/reference pairs. Runs INSIDE the OpenStructure container.

Do not run directly - evaluation/lddt.py starts it with:
    docker run -i ... openstructure /work/ost_lddt.py < pairs

stdin: one "protein_id <TAB> model path <TAB> reference path" per line
(paths inside the container). Prints one JSON object per pair to stdout.
"""

import json
import sys

from ost import io, mol
from ost.mol.alg.lddt import lDDTScorer


def score(model_path, reference_path):
    # Tylko aminokwasy: grupy zamykające końce peptydu (ACE, NH2) należą do polimeru,
    # ale nie mają atomu CA, a lDDT w trybie bb_only na nich się wywraca.
    reference = mol.CreateEntityFromView(io.LoadPDB(reference_path).Select("peptide=true"), True)
    model = mol.CreateEntityFromView(io.LoadPDB(model_path).Select("peptide=true"), True)
    # bb_only=True: tylko atomy CA (nasz model przewiduje wyłącznie CA).
    scorer = lDDTScorer(reference, bb_only=True)
    # Bez residue_mapping reszty są parowane po numerach - tak samo jak w TMscore.
    # check_resnames=False: referencja zapisuje np. MSE, model MET (ta sama reszta).
    lddt, _ = scorer.lDDT(model, chain_mapping={"A": "A"}, check_resnames=False)
    return lddt


def main():
    for line in sys.stdin:
        protein_id, model_path, reference_path = line.rstrip("\n").split("\t")
        try:
            result = {"protein_id": protein_id, "lDDT": score(model_path, reference_path)}
        except Exception as error:
            result = {"protein_id": protein_id, "error": "%s: %s" % (type(error).__name__, error)}
        print(json.dumps(result), flush=True)


main()
