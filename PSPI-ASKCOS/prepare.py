"""Regenerate the verified structures with the existing 09.askcos RDKit runtime."""
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
args = ["docker","exec","-i","deploy-app-1","/opt/conda/bin/python","-c",
        (here/"prepare_chemistry.py").read_text(encoding="utf-8")]
with (here/"model.json").open("rb") as source:
    data = subprocess.check_output(args, stdin=source)
(here/"chemistry.json").write_bytes(data)
print("chemistry.json", len(data), "bytes")
