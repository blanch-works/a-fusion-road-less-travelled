"""Build one T-194 electron doubling from local T-190 and the matched T-193 package.
Run locally via Rule W with --seed N. No credentials or lab outputs are uploaded.
"""
import argparse
import json
from pathlib import Path
import zipfile

import t193_bundle as pack

ROOT = Path(__file__).resolve().parents[1]


def build(root, seed, electron_hashes):
    if seed not in (1, 2):
        raise ValueError("unknown draw")
    logs = root / "logs"
    prior = logs / ("t193_donor.json" if seed == 1 else "t193_donor2.json")
    ref = json.loads(prior.read_text())
    high = json.loads((root/"findings/t190_donors.json").read_text())["settings"][f"seed{seed}|m512"]
    cfg = ref["config"]
    if (not high["passed"] or high["ions_sha256"] != ref["hashes"]["ions_sha256"]
            or high["electrons_sha256"] != electron_hashes["electrons_sha256"]
            or cfg["rng_seed"] != seed or (cfg["n_ion"], cfg["n_ele"]) != (512*9216, 256*9216)
            or set(electron_hashes) != {"electrons_sha256", "ele", "s", "radius", "nring", "phase"}):
        raise ValueError("wrong donor inputs")
    ref["hashes"].update(electron_hashes)
    cfg["n_ele"] = cfg["n_ion"]
    ref.update(local_cpu=high["arrays_sha256"], weights_sha256=high["weights_sha256"])
    cpu = logs / f"t190/seed{seed}_m512.npz"
    if pack.sha(cpu) != ref["local_cpu"]:
        raise ValueError("T-190 archive changed")
    state = json.loads((logs/f"t191/seed{seed}_i512_e256/state.json").read_text())
    if state["header"]["config"] != dict(cfg, n_ele=256*9216):
        raise ValueError("settings differ from T-191")
    dest = logs / f"t194_seed{seed}_bundle.zip"
    tmp = dest.with_suffix(".tmp")
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for folder, names in pack.FILES.items():
            for name in names.split():
                if name == "t193_bridge":
                    name = "t194_bridge"
                p = root / folder / (name + ".py")
                if name not in ("launch", "runctl", "govpool", "t193_donor", "t194_bridge"):
                    if pack.sha(p) != state["header"]["sources"][p.name]:
                        raise ValueError(f"source differs from T-191: {p.name}")
                z.write(p, p.relative_to(root).as_posix())
        z.writestr("src/opentrap/__init__.py", "")
        z.write(root/"scripts/t194_checkpoint.py", "scripts/t194_checkpoint.py")
        z.write(cpu, "cpu.npz")
        z.writestr("reference.json", json.dumps(ref))
    tmp.replace(dest)
    return dest


def donor_hashes(root, seed):
    import t193_donor as d
    import numpy as np
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority("idle")
    pause = PauseRequest()
    ref = json.loads((root/"findings/t190_donors.json").read_text())["settings"][f"seed{seed}|m512"]
    if pause.requested():
        raise SystemExit(3)
    low = json.loads((root/f"logs/t191/seed{seed}_i512_e256/state.json").read_text())
    cfg = d.B.BoxConfig(**dict(low["header"]["config"], n_ele=512*9216))
    m = d.B.load_markers(cfg)
    if pause.requested():
        raise SystemExit(3)
    if d.recipe.fingerprint(m) != ref["fingerprint_non_weight"] or np.any(m["ele"][2]):
        raise ValueError("T-190 fingerprint or initial electron weight")
    hashes = {"electrons_sha256": d.donor.electron_sha(m)}
    for k in d.donor.ELECTRON:
        hashes[k] = d.fields.sha(np.rint(m[k]*1e8).astype(np.int64))
    return hashes


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--seed", type=int, choices=(1, 2), required=True)
    n = p.parse_args().seed
    archive = build(ROOT, n, donor_hashes(ROOT, n))
    print(archive.name, pack.sha(archive), archive.stat().st_size)
