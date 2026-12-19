"""T-218. Fresh second ion draw, through step 174000. T-214 start and transfer conventions."""
from pathlib import Path
import json

N_END = 174000
MODULE = "scripts/t218_ion.py"


def run(ion, reference):
    driver = ion.flat.driver
    if reference["config"]["rng_seed"] != 2 or driver.N_END != 87000 or driver.TEST != "T-191":
        raise ValueError("expected draw two and the frozen 87000-step driver")
    cfg = ion.ion_config(ion.mixed_config(ion.flat.B.BoxConfig(**reference["config"])))
    full = ion.replace(cfg, t_end=N_END * cfg.dt)
    if full.n_steps != N_END or full.diag_every != 87 or full.dt != cfg.dt or full.rng_seed != 2:
        raise ValueError("long ion history grid")
    # As in T-211, this single-process entry point sets only driver bookkeeping.
    original = ion.ion_config

    def long_config(mixed):
        short = original(mixed)
        if short.to_dict() != cfg.to_dict():
            raise ValueError("unexpected ion donor")
        return full

    saved = driver.N_END, driver.TEST, ion.NEW
    try:
        driver.N_END, driver.TEST, ion.NEW = N_END, "T-218", ion.NEW | {MODULE}
        ion.ion_config = long_config
        return ion.main()
    finally:
        ion.ion_config = original
        driver.N_END, driver.TEST, ion.NEW = saved


if __name__ == "__main__":
    import t214_ion
    raise SystemExit(run(t214_ion, json.loads((Path(__file__).resolve().parents[1]/"reference.json").read_bytes())))
