"""Download the RCSB 50% sequence identity clusters and record where they came from.

Usage:
    uv run python utils/download_clusters.py

Saves the file to data/clusters/clusters-by-entity-50.txt (versioned with DVC) and
its metadata (URL, download time, Last-Modified, ETag, MD5, size, number of
clusters) to splited_protein_ids/clusters_source.json (versioned with Git).
RCSB regenerates this file every week, so the MD5 in the JSON is the only way
to tell which version a split was made from.
"""

import argparse
import hashlib
import json
import shutil
import ssl
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import urlopen

import certifi

ROOT = Path(__file__).resolve().parents[1]
URL = "https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-50.txt"


def download_clusters(output: Path, metadata: Path, url: str = URL) -> dict:
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(output.suffix + ".part")
    downloaded_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    # cdn.rcsb.org ma certyfikat od roota SSL.com 2022, którego brakuje w magazynie Pythona z uv.
    context = ssl.create_default_context(cafile=certifi.where())
    with urlopen(url, timeout=120, context=context) as response, temporary.open("wb") as f:
        shutil.copyfileobj(response, f)
        headers = response.headers
    temporary.replace(output)

    data = output.read_bytes()
    info = {
        "url": url,
        "downloaded_at": downloaded_at,
        "last_modified": headers.get("Last-Modified"),
        "etag": (headers.get("ETag") or "").strip('"') or None,
        "md5": hashlib.md5(data).hexdigest(),
        "size_bytes": len(data),
        "n_clusters": data.count(b"\n"),
        "file": str(output.relative_to(ROOT)) if output.is_relative_to(ROOT) else str(output),
    }
    metadata.parent.mkdir(parents=True, exist_ok=True)
    metadata.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return info


def main() -> int:
    parser = argparse.ArgumentParser(description="Download RCSB clusters-by-entity-50.txt with provenance metadata.")
    parser.add_argument("-o", "--output", type=Path, default=ROOT / "data" / "clusters" / "clusters-by-entity-50.txt")
    parser.add_argument("--metadata", type=Path, default=ROOT / "splited_protein_ids" / "clusters_source.json")
    args = parser.parse_args()
    info = download_clusters(args.output, args.metadata)
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
