"""Small, local, immutable reports for the three Council 17 checks."""
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def positive(value, name):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"expected a positive finite {name}")
    return value


def verified(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"input changed: {path}")
    if path.suffix == ".pdf" and not data.startswith(b"%PDF-"):
        raise ValueError(f"invalid PDF: {path}")
    return data


def save(path, report, script):
    # Publish by linking a closed temporary file on the same volume. Neither
    # a retry nor a concurrent operator can overwrite a previous decision.
    sources = {p.name: sha256(p.read_bytes()).hexdigest()
               for p in (Path(script), Path(__file__))}
    payload = json.dumps(dict(report, scripts_sha256=sources), allow_nan=False,
                         indent=2, sort_keys=True) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        temp = Path(f.name)
    try:
        temp.write_bytes(payload.encode("utf-8"))
        os.link(temp, path)
    finally:
        temp.unlink(missing_ok=True)
    print(path.name, report["verdict"], sha256(payload.encode("utf-8")).hexdigest())
