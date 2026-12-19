"""Publication audit paired point for T-314 (gpu_replay_manifest.md rank 8): the late twin.

The archived run (--within-cap --keep-pm10) trimmed every fine (0.05 m) twin to 5 ms, so the late +20 kV/m D rate
(10-20 ms) was never checked against a finer step. This wrapper extends one twin, Ep20 D at 0.05 m, to 20 ms and
keeps only the deciding +-20 kV/m group (with E0) so the pair costs its own minutes, leaving case order, trims, streams and the
cap guard as archived. t314_score.resolution() then pairs the twin
with the 0.10 m unit over 10-20 ms by itself. The driver is imported unchanged; writes go to the tagged replay root.

Start through the launcher only, with a fresh tag (prg02):
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name prg02-314 --expect-seconds 2000 --detach \
      --self-reporting --log logs/prg02-314.log -- scripts/prg_t314_late_twin.py --tag prg02 all --within-cap \
      --keep-pm10 > logs/prg02-314.out 2>&1
"""
import sys

import replay_roots
import t306_efield as t6
import t314_return_transport as D

_make_units = D.make_units


def make_units(cases, P, mod, fig, L0=D.L_PROD, suffix=""):
    out = _make_units(cases, P, mod, fig, L0=L0, suffix=suffix)
    for u in out:
        if u["key"] == "Ep20_D_fine":
            u.update(t_end=2e-2, snaps=t6.snaps_for("D", 2e-2))
    return out


_plan_variant = D.plan_variant


def plan_variant(level, cases, keep_pm10=False):      # the pair needs only the deciding group (+-20 kV/m)
    cs, twin_end = _plan_variant(level, cases, keep_pm10)
    return [c for c in cs if c["name"] in ("E0", "Ep20", "Em20")], twin_end


D.make_units, D.plan_variant = make_units, plan_variant

if __name__ == "__main__":
    argv = sys.argv[1:]
    k = 2 if argv[:1] == ["--tag"] else 0
    raise SystemExit(replay_roots.run(argv[:k]+["t314_return_transport"]+argv[k:]))
