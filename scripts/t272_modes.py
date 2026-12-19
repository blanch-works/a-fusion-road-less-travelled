"""Short rejection screen, then one independent CPU dispersion map per admitted arm."""
import argparse
import json
import math
from pathlib import Path
from scipy.optimize import root

from c17_batches import ROOT, MIRROR, campaign, checked, commit, encode, sources
from opentrap.disp_lhd import LayerParams, dispersion, magnetised_roots
from opentrap.runctl import PauseRequest
import t216_lattice as lattice

LX = 3.191060780883806
LY = LX*8
PROFILE = {"W":"mixed20", "H":"flat25"}
TARGET = {"W":21, "H":17}
HERE = Path(__file__).resolve()
REF = ROOT/"findings/t216_lattice.json"
GATE = ROOT/"findings/t272_modes.json"
INPUTS = [HERE, REF, HERE.with_name("t216_lattice.py"), HERE.with_name("t144_eta_scan.py"),
          ROOT/"src/opentrap/disp_lhd.py", ROOT/"src/opentrap/rootfind.py"]
PROBE = (1,2,3,4,17,21,27,32,40,48,64,96)


def evaluate(arm, m):
    d, ee, ei = lattice.PROFILES[PROFILE[arm]]
    sample = lattice.sample(d, ee, ei, LY, m)
    k = sample["k"]
    if m <= 4:
        # At small k the usual drift-frequency window misses the first harmonic.
        # Resolve a fixed ion-frame interval as well. Retain all growing roots.
        base = LayerParams(drift=d, tau=1., beta_i=.15, sigma=.645, ions="magnetised",
                           eta_e=ee, eta_i=ei, mass_ratio=3670.48)
        lo, hi = 1.-1.5/(k*d), 1.+.5/(k*d)
        b = k/base.k_rho_i(1.)
        r = magnetised_roots(base, b, stage_floors=(), deep=True,
                             harmonic_floor=lattice.scan.HARMONIC_FLOOR_L, re_span=(lo, hi))
        if not r.complete or not r.deep:
            raise ValueError(("incomplete long-wave contour",arm,m))
        sample["spans"].append(dict(lo=lo, hi=hi, frequencies=[float(z.real/base.k_ve(b)) for z in r.roots]))
        for z in r.roots:
            frame = float((z.real-base.k_ve(b))/base.omega_ci)
            gamma = float(z.imag/base.omega_ci)
            if not any(math.hypot(frame-a["frame"],gamma-a["gamma"]) <= 1.e-6 for a in sample["roots"]):
                sample["roots"].append(dict(frame=frame, gamma=gamma, selected=abs(frame+1.)<=.3))
    p = LayerParams(drift=d, tau=1., beta_i=.15, sigma=.645, ions="magnetised",
                    eta_e=ee, eta_i=ei, mass_ratio=3670.48, ion_panels=2.)
    def system(z):
        freq = complex(z[0]+d*k, z[1])/math.sqrt(3670.48)
        val = dispersion(p, k*math.sqrt(2/3670.48), freq)
        return val.real, val.imag
    for mode in sample["roots"]:
        if mode["gamma"] <= 0:
            continue
        start = [mode["frame"], mode["gamma"]]
        fit = root(system, start, tol=1.e-11)
        drift = float(max(abs(fit.x-start)))
        error = float(max(map(abs, system(fit.x))))
        if not (drift < 1.e-5 and error < 1.e-6):
            raise ValueError((arm,m,mode,drift,error))
        mode.update(refinement=drift, residual=error)
    return sample


def compare(rows):
    rates = {a["m"]:max([0.]+[z["gamma"] for z in a["roots"]]) for a in rows}
    low = max(rates[m] for m in range(1,5))
    top = max(rates.values())
    return dict(low=low, peak=top, m=max(rates,key=rates.get), competitive=top>0 and low>=.5*top)


def screen():
    pause = PauseRequest()
    ref = json.loads(REF.read_bytes())
    arms = {}
    for arm, profile in PROFILE.items():
        rows = []
        for m in (PROBE if arm == "W" else (TARGET[arm],)):
            if pause.requested():
                raise SystemExit(3)
            rows.append(evaluate(arm,m))
        goal = ref["peaks"][profile]["strip"]["gamma"]
        mode = next(row for row in rows if row["m"] == TARGET[arm])
        fraction = lattice.best([mode])["gamma"]/goal
        arms[arm] = dict(rows=rows, fraction=fraction)
    result = compare(arms["W"]["rows"])
    passed = result["competitive"] and min(a["fraction"] for a in arms.values()) >= .8
    return dict(test="T-272", sources=sources(INPUTS), ly=LY, arms=arms, screen=result, passed=passed)


def gate():
    data = checked(json.loads(GATE.read_bytes()))
    if (not data["passed"] or data["ly"] != LY or data["sources"] != sources(INPUTS)
            or GATE.read_bytes() != (MIRROR/"t272"/GATE.name).read_bytes()
            or not compare(data["arms"]["W"]["rows"])["competitive"]):
        raise ValueError("strip screening gate")
    return data


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("arm", choices=["probe","W","H"])
    arm = parser.parse_args().arm
    if arm == "probe":
        if GATE.exists():
            raise FileExistsError(GATE)
        result = screen()
        for dest in (MIRROR/"t272"/GATE.name, GATE):
            commit(dest, encode(result))
        print(result["screen"], result["passed"])
        return
    data = gate()
    pre = {z["m"]:z for z in data["arms"][arm]["rows"]}
    def solve(key, check):
        m = int(key)
        return pre[m] if m in pre else evaluate(arm,m)
    return campaign("t272_map_"+arm, [str(m) for m in range(1,257)], [*INPUTS,GATE],
                    solve, lambda rows:compare(rows.values()))


if __name__ == "__main__":
    raise SystemExit(main())
