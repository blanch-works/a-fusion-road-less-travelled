"""Build a small, self-contained T-193 Colab input archive. No account data.
Run through the CPU launcher after t193_donor.py --seed N. Source and start
hashes come from the already verified T-191 run. No notebook or results included.
"""
from pathlib import Path
import argparse
import hashlib
import json
import zipfile

ROOT = Path(__file__).resolve().parents[1]
FILES = {
    "scripts": ("launch t167_start_audit t168_start_fields t169_start t172_dense_run "
                "t175_species_run t175_start t191_counts t191_diag t191_start t193_bridge t193_donor"),
    "src/opentrap": "launch runctl govpool lhd_box2d",
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build(root, seed):
    if seed not in (1, 2):
        raise ValueError("expected seed 1 or 2")
    logs = root / "logs"
    directory = logs / f"t191/seed{seed}_i512_e256"
    state = json.loads((directory / "state.json").read_text(encoding="utf8"))
    ms = state["matched_start"]
    ref = json.loads((logs / ("t193_donor.json" if seed == 1 else "t193_donor2.json")).read_text(encoding="utf8"))
    cpu = json.loads((root / "findings/t190_donors.json").read_text(encoding="utf8"))["settings"][f"seed{seed}|m512"]
    if not (cpu["passed"] and ms["passed"] and ms["seed"] == seed
            and state["header"]["config"] == ref["config"] and ref["config"]["rng_seed"] == seed
            and ms["ions_sha256"] == cpu["ions_sha256"] == ref["hashes"]["ions_sha256"]
            and ms["electrons_sha256"] == ref["hashes"]["electrons_sha256"]):
        raise ValueError("inconsistent start")
    ref.update(local_gpu=ms["arrays_sha256"], local_cpu=cpu["arrays_sha256"])
    output = logs / f"t193_seed{seed}_bundle.zip"
    tmp = output.with_suffix(".tmp")
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for folder, names in FILES.items():
            for name in names.split():
                p = root / folder / (name + ".py")
                if name not in ("launch", "runctl", "govpool", "t193_donor", "t193_bridge"):
                    if sha(p) != state["header"]["sources"][p.name]:
                        raise ValueError(f"source differs from T-191: {p.name}")
                z.write(p, p.relative_to(root).as_posix())
        z.writestr("src/opentrap/__init__.py", "")
        for p, key, name in [(logs/f"t190/seed{seed}_m512.npz", "local_cpu", "cpu.npz"),
                             (directory/f"start/initial-{ms['arrays_sha256']}.npz", "local_gpu", "initial.npz")]:
            if sha(p) != ref[key]:
                raise ValueError(f"initial archive changed: {name}")
            z.write(p, name)
        z.writestr("reference.json", json.dumps(ref))
    tmp.replace(output)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=(1, 2), required=True)
    args = parser.parse_args()
    archive = build(ROOT, args.seed)
    print(archive.name, archive.stat().st_size, sha(archive))
