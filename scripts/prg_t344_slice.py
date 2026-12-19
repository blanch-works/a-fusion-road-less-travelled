"""Publication audit paired point for T-344 (gpu_replay_manifest.md rank 12): a matched two-energy helium slice.

0.30 and 3.5 MeV helium, linear +140 kV/m, 5 ms, same pools and streams as the archived He_lin140 unit, at step
HE_DS (default 0.05 m against the archived 0.10 m). The driver is imported unchanged (its module step is set for the
slice only; no regression gate runs here); writes go to the tagged replay root (CACHE/slice_ds<HE_DS>.json).
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name prg02-344 --expect-seconds 900 --detach \
      --self-reporting --log logs/prg02-344.log -- scripts/prg_t344_slice.py --tag prg02 0.05 > logs/prg02-344.out 2>&1
"""
import json
import sys
from pathlib import Path

import replay_roots
import t344_ash_sieve as D


def slice_main():
    import warp as wp
    from opentrap.runctl import Phase, PauseRequest, RunReporter, lower_priority
    lower_priority()
    pause, ds = PauseRequest(), float(sys.argv[1])
    if pause.requested():
        return 3
    wp.init()
    D.m.verify_rng(D.DEVICE)
    D.HE_DS, key, out = ds, f"ds{ds:g}", D.CACHE/f"slice_ds{ds:g}.json"
    ident = D.digest(Path(__file__).read_bytes()+(D.SCRIPTS/"t344_ash_sieve.py").read_bytes()+key.encode())
    rep = RunReporter(title=f"t344 slice {key}", kind="generic", uses_gpu=True, resume_argv=None,
                      run_key=f"t344_slice_{key}:{D.CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=[key], weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    fig, a = D.m.fig8_table(), float(json.loads((D.ROOT/"findings/t292_geometry.json").read_text())["plasma"]["a_m"])
    pools = D.make_pools(a)
    units = D.build_units([dict(key=f"He_slice_{key}", kind="he", shape="linear", edge=1.4e5, energies=(.3, 3.5),
                                t_end=D.HE_T)], fig, a, pools)
    ck, got, clock = D.CACHE/f"state_slice_{key}.npz", {}, D.t6.Clock()
    D.load_state(units, ck, ident)
    rep.unit_started("Units", key)
    try:
        D.run_units(units, check, lambda u, r: got.update(D.he_summary(r, u, pools)), clock,
                    ckpt=lambda: D.save_state(units, ck, ident))
    except InterruptedError:
        D.save_state(units, ck, ident)
        rep.close(state="paused", message="resume from the last checkpoint")
        return 3
    out.write_text(json.dumps(dict(HE_DS=ds, active_s=clock.active, value=got), indent=1,
                              default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)), encoding="utf-8")
    rep.unit_done("Units", key)
    rep.close(state="finished", message=f"slice {key}: {clock.active:.0f} active GPU s")
    return 0


D.main = slice_main

if __name__ == "__main__":
    argv = sys.argv[1:]
    k = 2 if argv[:1] == ["--tag"] else 0
    raise SystemExit(replay_roots.run(argv[:k]+["t344_ash_sieve"]+argv[k:]))
