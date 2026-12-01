"""CA-only lDDT with OpenStructure, run through its Docker image."""

import json
import shutil
import subprocess
from pathlib import Path

from tqdm import tqdm

OST_IMAGE = "registry.scicore.unibas.ch/schwede/openstructure:latest"
OST_SCRIPT = Path(__file__).with_name("ost_lddt.py")


def run_lddt(protein_ids: list[str], pred_dir: Path, ref_dir: Path,
             image: str = OST_IMAGE) -> dict[str, float | str]:
    """lDDT of pred_dir/<ID>.pdb against ref_dir/<ID>.pdb for every ID.

    Returns {ID: lDDT} or {ID: error message}. All pairs are scored in a single
    container, because starting a container takes a few seconds.
    """
    if shutil.which("docker") is None:
        raise FileNotFoundError("docker not found - lDDT needs the OpenStructure image (scripts/install_tools.sh)")
    # Skrypt montujemy prosto z repo, a listę par podajemy przez stdin: Docker Desktop
    # nie współdzieli katalogu tymczasowego macOS (/var/folders), więc tam pliki są niewidoczne.
    pairs = "".join(f"{pid}\t/pred/{pid}.pdb\t/ref/{pid}.pdb\n" for pid in protein_ids)
    command = [
        "docker", "run", "--rm", "-i", "--platform", "linux/amd64",
        "-v", f"{OST_SCRIPT.parent.resolve()}:/work:ro",
        "-v", f"{Path(pred_dir).resolve()}:/pred:ro",
        "-v", f"{Path(ref_dir).resolve()}:/ref:ro",
        image, f"/work/{OST_SCRIPT.name}",
    ]
    results: dict[str, float | str] = {}
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as process:
        process.stdin.write(pairs)
        process.stdin.close()
        for line in tqdm(process.stdout, total=len(protein_ids), desc="lDDT", unit="pair"):
            if not line.startswith("{"):
                continue  # komunikaty OST, które nie są wynikiem
            row = json.loads(line)
            results[row["protein_id"]] = row.get("lDDT", row.get("error"))
        stderr = process.stderr.read()
    if process.returncode != 0:
        raise RuntimeError(f"OpenStructure container failed ({process.returncode}): {stderr.strip()[-500:]}")
    return results
