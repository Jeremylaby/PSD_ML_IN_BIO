"""RMSD, TM-score and GDT_TS with the TMscore program (Zhang lab).

TMscore pairs residues of the two structures by residue number (it does not
align sequences), superimposes them and normalizes the scores by the length
of the reference. Reference chains from utils/extract_chains.py and our
predictions are both numbered by position in the FASTA sequence, so the
pairing is correct.
"""

import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TMSCORE_BIN = ROOT / "tools" / "bin" / "TMscore"

_PATTERNS = {
    "n_reference": r"Structure2:.*Length=\s*(\d+)",
    "n_common": r"Number of residues in common=\s*(\d+)",
    "RMSD": r"RMSD of\s+the common residues=\s*([\d.]+)",
    "TM_score": r"TM-score\s*=\s*([\d.]+)",
    "GDT_TS": r"GDT-TS-score=\s*([\d.]+)",
}


def parse_tmscore_output(text: str) -> dict[str, float]:
    """Read n_reference, n_common, RMSD, TM_score and GDT_TS from the TMscore output.

    GDT_TS is returned as a fraction (0-1), like TM-score.
    Raises ValueError if the output has no scores (e.g. no common residues).
    """
    result = {}
    for key, pattern in _PATTERNS.items():
        match = re.search(pattern, text)
        if match is None:
            # Bez wspólnych reszt TMscore wypisuje tylko ostrzeżenie zamiast wyników.
            raise ValueError(f"no '{key}' in TMscore output: {text.strip().splitlines()[-1:] or 'empty'}")
        result[key] = float(match.group(1))
    result["n_reference"] = int(result["n_reference"])
    result["n_common"] = int(result["n_common"])
    return result


def run_tmscore(model: str | Path, reference: str | Path, binary: str | Path = TMSCORE_BIN) -> dict[str, float]:
    """Compare ``model`` with ``reference`` (scores normalized by the reference)."""
    if not Path(binary).is_file():
        raise FileNotFoundError(f"{binary} not found - run scripts/install_tools.sh")
    # Kolejność ma znaczenie: drugi plik to referencja, po jej długości normalizujemy wyniki.
    output = subprocess.run([str(binary), str(model), str(reference)],
                            capture_output=True, text=True, timeout=300).stdout
    return parse_tmscore_output(output)
