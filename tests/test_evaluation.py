import csv
import json

import numpy as np
import pytest

from evaluation.controls import read_ca, write_noisy_copy
from evaluation.evaluate import evaluate, write_results
from evaluation.tmscore import TMSCORE_BIN, parse_tmscore_output
from predictor.pdb_writer import format_ca_atom

TMSCORE_OUTPUT = """
Structure1: model.pdb    Length= 1024
Structure2: ref.pdb    Length= 1136 (by which all scores are normalized)
Number of residues in common=  986
RMSD of  the common residues=   36.403

TM-score    = 0.1257  (d0= 11.08)
MaxSub-score= 0.0051  (d0= 3.50)
GDT-TS-score= 0.0108 %(d<1)=0.0035 %(d<2)=0.0044 %(d<4)=0.0088 %(d<8)=0.0264
"""

needs_tmscore = pytest.mark.skipif(not TMSCORE_BIN.is_file(), reason="run scripts/install_tools.sh")


def test_parse_tmscore_output():
    assert parse_tmscore_output(TMSCORE_OUTPUT) == {
        "n_reference": 1136, "n_common": 986, "RMSD": 36.403, "TM_score": 0.1257, "GDT_TS": 0.0108,
    }


def test_parse_tmscore_output_without_scores():
    with pytest.raises(ValueError):
        parse_tmscore_output("There is no common residues in the input structures\n")


def write_helix(path, n=40, start=1):
    """An ideal alpha helix: 1.5 A rise and 100 degrees per residue, radius 2.3 A."""
    lines = []
    for i in range(n):
        angle = np.deg2rad(100 * i)
        lines.append(format_ca_atom(i + 1, "ALA", "A", start + i, 2.3 * np.cos(angle), 2.3 * np.sin(angle), 1.5 * i))
    path.write_text("\n".join(lines + ["END"]) + "\n")


def test_noisy_copy_keeps_residue_numbers(tmp_path):
    write_helix(tmp_path / "ref.pdb", n=10, start=5)
    write_noisy_copy(tmp_path / "ref.pdb", tmp_path / "noisy.pdb", 1.0, np.random.default_rng(0))
    ref, noisy = read_ca(tmp_path / "ref.pdb"), read_ca(tmp_path / "noisy.pdb")
    assert [n for _, n, _ in noisy] == list(range(5, 15))
    assert not np.allclose(ref[0][2], noisy[0][2])


@needs_tmscore
def test_evaluate_perfect_and_missing_prediction(tmp_path):
    ref_dir, pred_dir = tmp_path / "ref", tmp_path / "pred"
    ref_dir.mkdir(), pred_dir.mkdir()
    write_helix(ref_dir / "P1_1.pdb")
    write_helix(ref_dir / "P2_1.pdb")
    write_noisy_copy(ref_dir / "P1_1.pdb", pred_dir / "P1_1.pdb", 0.0, np.random.default_rng(0))  # P2_1: no prediction

    rows = evaluate(pred_dir, ref_dir, jobs=2, lddt=False)
    assert rows[0]["proteinID"] == "P1_1"
    assert (rows[0]["RMSD"], rows[0]["TM_score"], rows[0]["GDT_TS"], rows[0]["coverage"]) == (0.0, 1.0, 1.0, 1.0)
    assert rows[1] == {"proteinID": "P2_1", "error": "no prediction"}

    out = tmp_path / "res" / "m.csv"
    info = write_results(rows, out, pred_dir, ref_dir)
    with out.open() as f:
        assert list(csv.reader(f)) == [
            ["proteinID", "RMSD", "TM_score", "GDT_TS", "lDDT"],
            ["P1_1", "0.0", "1.0", "1.0", ""],
            ["P2_1", "", "", "", ""],
        ]
    assert info["n_failed"] == 1 and info["summary"]["TM_score"]["mean"] == 1.0
    assert json.loads(out.with_suffix(".json").read_text())["n_proteins"] == 2


def test_rigid_transform_is_a_rotation():
    from evaluation.controls import random_rigid_transform

    rotation, shift = random_rigid_transform(np.random.default_rng(0))
    assert np.allclose(rotation @ rotation.T, np.eye(3))
    assert np.isclose(np.linalg.det(rotation), 1.0)
    assert np.all(np.abs(shift) <= 50)


@needs_tmscore
def test_rotated_and_shifted_reference_is_perfect(tmp_path):
    from evaluation.controls import random_rigid_transform

    ref_dir, pred_dir = tmp_path / "ref", tmp_path / "pred"
    ref_dir.mkdir(), pred_dir.mkdir()
    write_helix(ref_dir / "P1_1.pdb")
    rng = np.random.default_rng(0)
    write_noisy_copy(ref_dir / "P1_1.pdb", pred_dir / "P1_1.pdb", 0.0, rng, random_rigid_transform(rng))

    assert read_ca(pred_dir / "P1_1.pdb")[0][2].tolist() != read_ca(ref_dir / "P1_1.pdb")[0][2].tolist()
    row = evaluate(pred_dir, ref_dir, jobs=1, lddt=False)[0]
    assert row["RMSD"] < 0.01 and row["TM_score"] > 0.999 and row["GDT_TS"] == 1.0
