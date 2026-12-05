"""Project aggregate lag bins from the saved, checksum-pinned registered report."""
import argparse
import hashlib
import json
from pathlib import Path

def project(path, expected_sha):
    content = path.read_bytes()
    sha = hashlib.sha256(content).hexdigest()
    if sha != expected_sha:
        raise ValueError("Registered summary differs from the archived V1 pin.")
    fields = ("side", "bin", "clusters", "cells", "S_cf_mean_mm",
              "placebo_mean_mm", "interpretable")
    rows = [{key: row[key] for key in fields}
            for row in json.loads(content)["track_S_descriptive"]]
    return {"source_sha256": sha, "rows": rows}

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("registered_summary", type=Path)
    p.add_argument("--pin", type=Path, default=Path("data/v1_summary.json"))
    a = p.parse_args()
    pin = json.loads(a.pin.read_text())["source"]["registered_summary_sha256"]
    print(json.dumps(project(a.registered_summary, pin), indent=2, sort_keys=True))
