#!/usr/bin/env python3
"""Write a stable provenance manifest for competition review."""
import hashlib
import json
import os
import platform
import sys
from datetime import datetime, timezone

import numpy
import pandas
import sklearn
import torch

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
INCLUDE = ["README.md", "requirements.txt", "run_pipeline.py", "data", "scripts", "competition"]


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    files = []
    for item in INCLUDE:
        path = os.path.join(BASE, item)
        candidates = [path] if os.path.isfile(path) else [
            os.path.join(root, name) for root, _, names in os.walk(path) for name in names
        ]
        for file in sorted(candidates):
            if "__pycache__" in file or file.endswith(".pyc"):
                continue
            files.append({"path": os.path.relpath(file, BASE).replace("\\", "/"),
                          "bytes": os.path.getsize(file), "sha256": digest(file)})
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version,
        "platform": platform.platform(),
        "seed": 42,
        "versions": {"numpy": numpy.__version__, "pandas": pandas.__version__,
                     "scikit_learn": sklearn.__version__, "torch": torch.__version__},
        "primary_command": "python run_pipeline.py",
        "pipeline_profile": "final_frozen_evidence",
        "files": files,
    }
    with open(os.path.join(RES, "reproducibility_manifest.json"), "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, ensure_ascii=False, indent=2)
    print(f"[ok] Manifest: {len(files)} files")


if __name__ == "__main__":
    main()
