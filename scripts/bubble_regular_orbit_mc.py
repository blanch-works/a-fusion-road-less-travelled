"""Regular-orbit ceiling of the diamagnetic bubble (T-136, Council 12).

How long, in ion deflection times, does a field-free bubble hold a thermal ion if every orbit is regular (adiabatic)
and the only thing that moves ions into the escape region is pitch-angle scattering?

Model (units: bubble radius a = 1, ion speed v = 1, deflection rate nu_d = 1; time in deflection times):
  invariants between collisions: mu = v_z / v, s = sqrt(1 - mu^2), p = canonical angular momentum about the axis in
  units m v a, p > 0 counter-rotating (against the cyclotron sense), p < 0 co-rotating; impact parameter b = abs(p)/s,
  incidence angle alpha with sin(alpha) = p / s.
  orbit-averaged collision step dt: position drawn uniformly on the ion's chord (l uniform in +-sqrt(1-b^2),
  r = sqrt(b^2 + l^2), v_r = s l / r, v_theta = p / r, v_z = mu); Lorentz kick (two Gaussian components of variance
  nu_d dt perpendicular to v, renormalised); new invariants mu' = v_z', s' = sqrt(1 - mu'^2), p' = r v_theta'.
  escape, tested after every kick (loss is prompt):
    absolutely confined (never lost): p < 0 and abs(p) > I_c, I_c = eps / (2 R_v), eps = rho / a
    chaotic model: lost if not absolutely confined
    regular model: lost if not absolutely confined and I(s, alpha) < I_c, I = I_0 + k1 I_1,
      I_0 = (s / 2 pi) [2 cos(alpha) - (pi - 2 abs(alpha)) abs(sin(alpha))]            (Kotelnikov 2020 eq. 117)
      I_1 = (s eps / pi) Int_0^umax sqrt(1 - (sin(alpha) - (2 / (9 pi^2 s)) u^4)^2) du,
            umax = [(9 pi^2 s / 2)(1 + sin(alpha))]^(1/4)                               (eq. 113 with eq. 118)
      The substitution u = s^(1/4) w gives I_1 = eps s^(5/4) h(sin alpha) exactly, with
      h(x) = (1/pi) Int_0^wmax sqrt(1 - (x - C w^4)^2) dw, C = 2 / (9 pi^2), wmax = ((1 + x) / C)^(1/4); so the 2-D table
      in (s, sin alpha) reduces to a 1-D table of h (tested against direct quadrature).  Prefactor 1/pi as in eq. 113;
      the extracted text of eq. 119 shows 1/(2 pi); the k1 = 0.5 and 2 runs cover the factor of 2.
    cone benchmark (acceptance test T3): lost if abs(mu) > mu_c.
  time step: dt = eta * max(s^2, s_floor^2) * max(1 - b^2, g(s)) (see step_size), each ion on its own clock; ions are advanced in
  windows so that the survival curve is exact up to the end of the last completed window.

Run: .venv/Scripts/pythonw.exe scripts/bubble_regular_orbit_mc.py > log 2>&1   (add --fresh to start over)
Output: findings/bubble_regular_orbit_mc.json.  Reports to the Run Console, checkpoints each unit, honours PAUSE.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
ROOT = _HERE.parent
OUT_JSON = ROOT / "findings" / "bubble_regular_orbit_mc.json"

C_LAYER = 2.0 / (9.0 * math.pi ** 2)
S_FLOOR_NONE = 1e-3
S_FLOOR_FRAC = 0.25  # regular and chaotic models: s floor = S_FLOOR_FRAC * I_c (alive ions have s > I_c)
G_MIN = 0.01
H1 = 0.4683  # h(1), checked against h_direct(1) in the tests
ETA = 1e-3
WINDOW = 2.0
REBUILD = 64


def set_low_priority():
    os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
    if sys.platform == "win32":
        try:
            import ctypes
            k = ctypes.windll.kernel32
            k.GetCurrentProcess.restype = ctypes.c_void_p
            k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
            k.SetPriorityClass(k.GetCurrentProcess(), 0x40)
        except Exception:
            pass


# ----------------------------------------------------------------------------------------------- boundary-layer term
def h_direct(x: float) -> float:
    """h(x) = (1/pi) Int_0^wmax sqrt(1 - (x - C w^4)^2) dw by quadrature."""
    from scipy.integrate import quad
    if x <= -1.0:
        return 0.0
    wmax = ((1.0 + x) / C_LAYER) ** 0.25

    def f(w):
        y = x - C_LAYER * w ** 4
        return math.sqrt(max(0.0, 1.0 - y * y))
    val, _ = quad(f, 0.0, wmax, limit=200, epsabs=1e-12, epsrel=1e-10)
    return val / math.pi


def i1_direct(s: float, x: float, eps: float) -> float:
    """I_1 exactly as specified (u variable, s inside the integrand), for testing the table."""
    from scipy.integrate import quad
    if x <= -1.0 or s <= 0.0:
        return 0.0
    umax = ((9.0 * math.pi ** 2 * s / 2.0) * (1.0 + x)) ** 0.25

    def f(u):
        y = x - (2.0 / (9.0 * math.pi ** 2 * s)) * u ** 4
        return math.sqrt(max(0.0, 1.0 - y * y))
    val, _ = quad(f, 0.0, umax, limit=200, epsabs=1e-13, epsrel=1e-10)
    return s * eps / math.pi * val


_H_TABLE = None


def h_table():
    global _H_TABLE
    if _H_TABLE is None:
        t = np.linspace(0.0, 1.0, 2001)
        xs = -1.0 + 2.0 * (1.0 - np.cos(np.pi * t)) / 2.0  # dense at both ends
        hs = np.array([h_direct(float(x)) for x in xs])
        _H_TABLE = (xs, hs)
    return _H_TABLE


def h_interp(x):
    xs, hs = h_table()
    return np.interp(x, xs, hs)


def invariant_I(s, p, eps, k1=1.0):
    """I = I_0 + k1 I_1 in units m v a (arrays)."""
    x = np.clip(p / np.maximum(s, 1e-300), -1.0, 1.0)
    ax = np.abs(x)
    aal = np.arcsin(ax)
    i0 = s / (2.0 * math.pi) * (2.0 * np.sqrt(1.0 - x * x) - (math.pi - 2.0 * aal) * ax)
    if k1 == 0.0:
        return i0
    return i0 + k1 * eps * s ** 1.25 * h_interp(x)


# ----------------------------------------------------------------------------------------------------- escape rules
def lost_mask(model: str, mu, p, s, eps=None, rv=None, k1=1.0, mu_c=None):
    if model == "none":
        return np.zeros(mu.shape, bool)
    if model == "cone":
        return np.abs(mu) > mu_c
    ic = eps / (2.0 * rv)
    absconf = p < -ic
    if model == "chaotic":
        return ~absconf
    if model == "regular":
        out = ~absconf
        idx = np.nonzero(out)[0]
        if idx.size:
            out[idx] = invariant_I(s[idx], p[idx], eps, k1) < ic
        return out
    raise ValueError(model)


# ------------------------------------------------------------------------------------------------------ ensembles
def initial_ensemble(n: int, rng):
    """Uniform in the unit disc, isotropic velocity of unit speed."""
    r = np.sqrt(rng.random(n))
    mu = 2.0 * rng.random(n) - 1.0
    s = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))
    phi = 2.0 * math.pi * rng.random(n)
    p = r * s * np.sin(phi)
    return mu, p


def static_escape_stats(model, eps, rv, k1=1.0, n=10_000_000, seed=12345, chunk=1_000_000):
    """F_E and <abs(mu)> over the escape set of the initial (equilibrium) ensemble."""
    rng = np.random.default_rng(seed)
    n_e = 0
    sum_mu = 0.0
    done = 0
    while done < n:
        m = min(chunk, n - done)
        mu, p = initial_ensemble(m, rng)
        s = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))
        lm = lost_mask(model, mu, p, s, eps, rv, k1)
        n_e += int(lm.sum())
        sum_mu += float(np.abs(mu[lm]).sum())
        done += m
    fe = n_e / n
    return {"F_E": fe, "F_E_err": math.sqrt(fe * (1 - fe) / n), "mean_abs_mu_E": sum_mu / max(n_e, 1), "n": n,
            "n_escape": n_e}


# ---------------------------------------------------------------------------------------------------------- kernel
def kick(mu, p, s, dt, rng, law="chord"):
    """One orbit-averaged Lorentz step for arrays; returns new (mu, p, s).
    law "chord": position uniform in l along the chord (the specified law); "radius": r uniform in (b, 1), a wrong law
    kept only so that test T2 can show it is caught."""
    n = mu.size
    sp = np.maximum(s, 1e-300)
    b = np.minimum(np.abs(p) / sp, 1.0)
    c2 = np.maximum(0.0, 1.0 - b * b)
    lh = np.sqrt(c2)
    if law == "chord":
        l = (2.0 * rng.random(n) - 1.0) * lh
        r = np.sqrt(b * b + l * l)
    else:
        r = b + (1.0 - b) * rng.random(n)
        l = np.sign(rng.random(n) - 0.5) * np.sqrt(np.maximum(0.0, r * r - b * b))
    rr = np.maximum(r, 1e-300)
    vr = s * l / rr
    vt = p / rr
    vz = mu
    g = rng.standard_normal((3, n)) * np.sqrt(dt)
    gd = g[0] * vr + g[1] * vt + g[2] * vz
    vr = vr + g[0] - gd * vr
    vt = vt + g[1] - gd * vt
    vz = vz + g[2] - gd * vz
    nrm = np.sqrt(vr * vr + vt * vt + vz * vz)
    vr /= nrm
    vt /= nrm
    vz /= nrm
    s_new = np.sqrt(vr * vr + vt * vt)
    return vz, r * vt, s_new


def default_s_floor(model, eps=None, rv=None):
    """Floor on s in the step rule.  Every ion with s < I_c is in the escape set of the regular and chaotic models,
    so a floor of a quarter of I_c never coarsens the step of a surviving ion near its escape region."""
    if model in ("regular", "chaotic"):
        return S_FLOOR_FRAC * eps / (2.0 * rv)
    return S_FLOOR_NONE


def step_size(s, p, eta, model="regular", eps=None, rv=None, k1=1.0, s_floor=None, g_min=G_MIN):
    """dt = eta * max(s^2, s_floor^2) * [max(1 - b^2, g(s)) for the regular model, 1 otherwise].

    The factor 1 - b^2 = cos^2(alpha) keeps the relative step in 1 - sin(alpha) near grazing at about 2 sqrt(eta),
    which is needed only where the escape horn of the regular model exists (s below s_c, where the layer term alone
    reaches I_c); there g(s) = max(beta_c(s)^2 / 4, g_min), beta_c(s)^2 = (3 pi (I_c - k1 eps h(1) s^1.25) / s)^(2/3)
    the horn's half-width near grazing, so alive ions (which sit outside the horn) are never slowed by the floor.
    Above 1.5 s_c, and for co-rotating ions (p <= 0, whose escape set lies at p near 0, not at grazing), the factor
    is 1."""
    if s_floor is None:
        s_floor = default_s_floor(model, eps, rv)
    base = eta * np.maximum(s * s, s_floor * s_floor)
    if model != "regular":
        return base
    ic = eps / (2.0 * rv)
    sp = np.maximum(s, 1e-300)
    b = np.minimum(np.abs(p) / sp, 1.0)
    rem = ic - k1 * eps * H1 * sp ** 1.25
    bc2 = np.where(rem > 0, (3.0 * math.pi * np.maximum(rem, 0.0) / sp) ** (2.0 / 3.0), 0.0)
    s_c = (1.0 / (2.0 * rv * k1 * H1)) ** 0.8
    g = np.where(sp > 1.5 * s_c, 1.0, np.clip(bc2 / 4.0, g_min, 1.0))
    return base * np.where(p > 0, np.maximum(1.0 - b * b, g), 1.0)


def evolve(model: str, n: int, seed: int, eps=None, rv=None, k1=1.0, mu_c=None, eta=ETA, t_max=60.0,
           stop_survival=0.03, init=None, s_floor=None, g_min=G_MIN, window=WINDOW, snapshot_at=None,
           stop_check=None, law="chord"):
    """Evolve n test ions; returns loss times (inf if alive at the end), the end time T_end up to which the survival
    curve is exact, the prompt-loss fraction, the final state, and optional snapshots of the survivors."""
    rng = np.random.default_rng(seed)
    if init is None:
        mu, p = initial_ensemble(n, rng)
    else:
        mu, p = (np.array(init[0], float).copy(), np.array(init[1], float).copy())
        n = mu.size
    s = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))
    clock = np.zeros(n)
    tloss = np.full(n, np.inf)
    lm = lost_mask(model, mu, p, s, eps, rv, k1, mu_c)
    tloss[lm] = 0.0
    alive = ~lm
    f_prompt = float(lm.mean())
    t_cap = window
    snaps = {}
    snap_levels = sorted(snapshot_at or [], reverse=True)  # highest survival level first
    n_iter = 0
    n_steps = 0
    while True:
        idx = np.nonzero(alive & (clock < t_cap))[0]
        if idx.size == 0:
            surv = float(np.mean(alive | (tloss > t_cap)))
            while snap_levels and surv <= snap_levels[0]:
                lev = snap_levels.pop(0)
                a = np.nonzero(alive)[0]
                snaps[str(lev)] = {"t": t_cap, "mu": mu[a].copy(), "p": p[a].copy(), "s": s[a].copy()}
            if surv <= stop_survival or t_cap >= t_max - 1e-12:
                break
            if stop_check is not None and stop_check():
                raise KeyboardInterrupt("pause requested")
            t_cap = min(t_max, t_cap + window)
            continue
        m_ = mu[idx]
        p_ = p[idx]
        s_ = s[idx]
        c_ = clock[idx]
        live = np.ones(idx.size, bool)
        for _ in range(REBUILD):
            dt = step_size(s_, p_, eta, model, eps, rv, k1, s_floor, g_min)
            m_, p_, s_ = kick(m_, p_, s_, dt, rng, law)
            c_ = c_ + dt
            n_iter += 1
            n_steps += m_.size
            lost = lost_mask(model, m_, p_, s_, eps, rv, k1, mu_c)
            if lost.any():
                li = np.nonzero(lost)[0]
                gl = idx[li]
                tloss[gl] = c_[li]
                alive[gl] = False
                mu[gl] = m_[li]
                p[gl] = p_[li]
                s[gl] = s_[li]
                clock[gl] = c_[li]
                keep = ~lost
                idx = idx[keep]
                m_, p_, s_, c_ = m_[keep], p_[keep], s_[keep], c_[keep]
            if idx.size == 0:
                break
            fin = c_ >= t_cap
            if fin.any():
                # freeze ions that reached the window end, so that every surviving ion is sampled at (just past)
                # the same physical time and never at a fixed iteration count
                fi = np.nonzero(fin)[0]
                gf = idx[fi]
                mu[gf] = m_[fi]
                p[gf] = p_[fi]
                s[gf] = s_[fi]
                clock[gf] = c_[fi]
                keep = ~fin
                idx = idx[keep]
                m_, p_, s_, c_ = m_[keep], p_[keep], s_[keep], c_[keep]
                if idx.size == 0:
                    break
        mu[idx] = m_
        p[idx] = p_
        s[idx] = s_
        clock[idx] = c_
    return {"tloss": tloss, "t_end": float(t_cap), "f_prompt": f_prompt, "mu": mu, "p": p, "s": s, "clock": clock,
            "alive": alive, "snapshots": snaps, "n_iter": n_iter, "n_steps": n_steps}


# --------------------------------------------------------------------------------------------------------- analysis
def survival_fit(tloss, t_end, s_hi=0.3, s_lo=0.03):
    """Slope of ln S(t) over the events with S between s_hi and s_lo (S relative to the full ensemble).
    Returns the decay time tau (1 / rate) or nan if the window is not reached."""
    n = tloss.size
    t = np.sort(tloss[np.isfinite(tloss) & (tloss <= t_end)])
    if t.size == 0:
        return float("nan")
    surv = (n - np.arange(1, t.size + 1)) / n
    sel = (surv <= s_hi) & (surv >= s_lo)
    if sel.sum() < 10:
        return float("nan")
    x = t[sel]
    y = np.log(surv[sel])
    slope = np.polyfit(x, y, 1)[0]
    return float(-1.0 / slope) if slope < 0 else float("inf")


def bootstrap_tau(tloss, t_end, nboot=200, seed=7, **kw):
    rng = np.random.default_rng(seed)
    n = tloss.size
    vals = []
    for _ in range(nboot):
        vals.append(survival_fit(tloss[rng.integers(0, n, n)], t_end, **kw))
    vals = np.array(vals)
    vals = vals[np.isfinite(vals)]
    return float(vals.std(ddof=1)) if vals.size > 2 else float("nan")


def survival_curve(tloss, t_end, n_pts=121):
    n = tloss.size
    ts = np.linspace(0.0, t_end, n_pts)
    tl = np.where(np.isfinite(tloss), tloss, np.inf)
    st = np.sort(tl)
    surv = 1.0 - np.searchsorted(st, ts, side="right") / n
    return [[round(float(a), 4), round(float(b), 6)] for a, b in zip(ts, surv)]


def describe_population(mu, p, s, eps, rv, k1=1.0):
    """Summary of a set of ions: abs(mu) and alpha quantiles, fraction absolutely confined, counter-rotating."""
    if mu.size == 0:
        return {"n": 0}
    ic = eps / (2 * rv)
    x = np.clip(p / np.maximum(s, 1e-300), -1, 1)
    al = np.arcsin(x)
    q = [0.1, 0.25, 0.5, 0.75, 0.9]
    hist_mu = np.histogram(np.abs(mu), bins=10, range=(0, 1))[0]
    hist_al = np.histogram(al, bins=12, range=(-math.pi / 2, math.pi / 2))[0]
    return {
        "n": int(mu.size),
        "abs_mu_quantiles": [round(float(v), 4) for v in np.quantile(np.abs(mu), q)],
        "alpha_quantiles": [round(float(v), 4) for v in np.quantile(al, q)],
        "frac_abs_confined": round(float((p < -ic).mean()), 4),
        "frac_counter_rotating": round(float((p > 0).mean()), 4),
        "abs_mu_hist_10bins": hist_mu.tolist(),
        "alpha_hist_12bins": hist_al.tolist(),
        "frac_I_over_Ic_below_3": round(float((invariant_I(s, p, eps, k1) < 3 * ic).mean()), 4),
    }


def run_point(model, eps, rv, n, seed, k1=1.0, eta=ETA, t_max=60.0, mu_c=None, stop_check=None):
    t0 = time.perf_counter()
    res = evolve(model, n, seed, eps=eps, rv=rv, k1=k1, eta=eta, t_max=t_max, mu_c=mu_c,
                 snapshot_at=[0.3, 0.1, 0.03], stop_check=stop_check)
    tl, te = res["tloss"], res["t_end"]
    tau = survival_fit(tl, te)
    tau_err = bootstrap_tau(tl, te)
    tau_early = survival_fit(tl, te, 0.3, 0.1)
    tau_late = survival_fit(tl, te, 0.1, 0.03)
    tl_c = np.where(np.isfinite(tl), tl, te)
    conf0 = tl > 0
    out = {
        "model": model, "eps": eps, "a_over_rho": round(1 / eps, 6) if eps else None, "R_v": rv, "k1": k1,
        "eta": eta, "n": int(tl.size), "seed": seed,
        "F_prompt_run": res["f_prompt"],
        "t_end": te, "surv_at_end": float(np.mean(~np.isfinite(tl) | (tl > te))),
        "tau_asym": tau, "tau_asym_err": tau_err, "tau_fit_0.3_0.1": tau_early, "tau_fit_0.1_0.03": tau_late,
        "mean_lifetime_all": float(tl_c.mean()), "mean_lifetime_initially_confined": float(tl_c[conf0].mean()),
        "mean_is_lower_bound": bool(np.any(~np.isfinite(tl))),
        "survival_curve": survival_curve(tl, te),
        "n_iter": res["n_iter"], "n_ion_steps": res["n_steps"],
        "survivor_snapshots": {k: dict(t=v["t"], **describe_population(v["mu"], v["p"], v["s"], eps, rv, k1))
                               for k, v in res["snapshots"].items()} if eps else {},
        "seconds": time.perf_counter() - t0,
    }
    if eps:
        lost_t = np.isfinite(tl) & (tl > 0)
        out["lost_ions_at_loss"] = describe_population(res["mu"][lost_t], res["p"][lost_t], res["s"][lost_t],
                                                       eps, rv, k1)
    return out


# -------------------------------------------------------------------------------------------------- cone benchmark
def cone_eigenvalue(mu_c: float, m: int = 4000) -> float:
    """Lowest eigenvalue of -(1/2) d/dmu (1 - mu^2) d/dmu on (-mu_c, mu_c), zero at both ends (finite differences)."""
    from scipy.linalg import eigh_tridiagonal
    h = 2 * mu_c / m
    x = -mu_c + h * np.arange(1, m)
    xp = x + h / 2
    xm = x - h / 2
    dp = 0.5 * (1 - xp ** 2) / h ** 2
    dm = 0.5 * (1 - xm ** 2) / h ** 2
    diag = dp + dm
    off = -dp[:-1]
    w = eigh_tridiagonal(diag, off, select="i", select_range=(0, 0), eigvals_only=True)
    return float(w[0])


def cone_benchmark(R, n, seed, eta=ETA):
    mu_c = math.sqrt(1 - 1 / R)
    lam = cone_eigenvalue(mu_c)
    res = evolve("cone", n, seed, mu_c=mu_c, eta=eta, t_max=60.0)
    tau = survival_fit(res["tloss"], res["t_end"])
    return {"R": R, "mu_c": mu_c, "eigenvalue": lam, "tau_eig": 1 / lam, "tau_mc": tau,
            "tau_mc_err": bootstrap_tau(res["tloss"], res["t_end"], nboot=100),
            "rel_diff": tau * lam - 1, "n": n, "eta": eta}


# ------------------------------------------------------------------------------------------------------- the sweep
A_OVER_RHO = [50, 200, 600]
RV = [2, 4, 10]
N_MAIN = 20000


def all_units():
    units = []
    for model in ("regular", "chaotic"):
        for ar in A_OVER_RHO:
            for rv in RV:
                units.append((f"{model}|{ar}|{rv}|1|{ETA}", dict(model=model, eps=1 / ar, rv=rv, k1=1.0, eta=ETA)))
    for k1 in (0.5, 2.0):
        units.append((f"regular|200|4|{k1}|{ETA}", dict(model="regular", eps=1 / 200, rv=4, k1=k1, eta=ETA)))
    units.append((f"regular|200|4|1|{ETA / 2}", dict(model="regular", eps=1 / 200, rv=4, k1=1.0, eta=ETA / 2)))
    # extra (not asked for): the same convergence check at the smallest escape target, a/rho 600, R_v 10
    units.append((f"regular|600|10|1|{ETA / 2}", dict(model="regular", eps=1 / 600, rv=10, k1=1.0, eta=ETA / 2)))
    for R in (10, 100):
        units.append((f"cone|{R}|{ETA}", dict(model="cone", R=R, eta=ETA)))
    return units


def run_unit(kw):
    kw = dict(kw)
    model = kw.pop("model")
    seed = 1000 + int(hashlib.sha1(json.dumps(sorted(kw.items())).encode()).hexdigest()[:8], 16) % 100000
    if model == "cone":
        return cone_benchmark(kw["R"], N_MAIN, seed=int(seed), eta=kw["eta"])
    if model == "static":
        return static_escape_stats(kw["m"], kw["eps"], kw["rv"], kw.get("k1", 1.0))
    r = run_point(model, kw["eps"], kw["rv"], N_MAIN, seed=int(seed), k1=kw["k1"], eta=kw["eta"])
    r["static"] = static_escape_stats(model, kw["eps"], kw["rv"], kw["k1"])
    return r


def _sha1(path: Path) -> str:
    return hashlib.sha1(path.read_bytes()).hexdigest()[:12]


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return None if not math.isfinite(f) else f
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def _pool_init():
    set_low_priority()


def _f(x, nd=4):
    return None if x is None or not math.isfinite(x) else round(float(x), nd)


def evaluate(values: dict) -> dict:
    """Assemble the per-point table and judge P1-P5 and the kill mark."""
    pts = {}
    for ar in A_OVER_RHO:
        for rv in RV:
            reg = values.get(f"regular|{ar}|{rv}|1|{ETA}")
            cha = values.get(f"chaotic|{ar}|{rv}|1|{ETA}")
            if reg is None or cha is None:
                continue
            st = reg["static"]
            ratio = (1 / ar / rv) / (st["F_E"] * st["mean_abs_mu_E"]) if st["F_E"] > 0 else None
            pts[f"{ar}|{rv}"] = {
                "a_over_rho": ar, "R_v": rv,
                "regular_tau_asym": reg["tau_asym"], "regular_tau_asym_err": reg["tau_asym_err"],
                "regular_mean_lifetime": reg["mean_lifetime_all"],
                "regular_tau_fit_0.3_0.1": reg["tau_fit_0.3_0.1"], "regular_tau_fit_0.1_0.03": reg["tau_fit_0.1_0.03"],
                "chaotic_tau_asym": cha["tau_asym"], "chaotic_tau_asym_err": cha["tau_asym_err"],
                "chaotic_mean_lifetime": cha["mean_lifetime_all"],
                "F_E_regular": st["F_E"], "F_E_regular_err": st["F_E_err"], "mean_abs_mu_E_regular": st["mean_abs_mu_E"],
                "F_E_chaotic": cha["static"]["F_E"], "mean_abs_mu_E_chaotic": cha["static"]["mean_abs_mu_E"],
                "P5_ratio": ratio,
            }
    out = {"points": pts}
    if len(pts) < 9:
        out["complete"] = False
        return out
    reg_tau = {k: v["regular_tau_asym"] for k, v in pts.items()}
    cha_tau = {k: v["chaotic_tau_asym"] for k, v in pts.items()}
    p1 = all(1.5 <= v <= 6 for v in reg_tau.values())
    rises = {rv: reg_tau[f"600|{rv}"] / reg_tau[f"50|{rv}"] for rv in RV}
    p2 = all(r < 2 for r in rises.values())
    cha_spread = {rv: max(cha_tau[f"{ar}|{rv}"] for ar in A_OVER_RHO) / min(cha_tau[f"{ar}|{rv}"] for ar in A_OVER_RHO) - 1
                  for rv in RV}
    p3 = all(0.3 <= v <= 1.5 for v in cha_tau.values()) and all(v <= 0.2 for v in cha_spread.values())
    sens = {}
    base = values.get(f"regular|200|4|1|{ETA}")
    for k1 in (0.5, 2.0):
        u = values.get(f"regular|200|4|{k1}|{ETA}")
        if u and base:
            sens[str(k1)] = {"tau_asym": u["tau_asym"], "tau_asym_err": u["tau_asym_err"],
                             "mean_lifetime": u["mean_lifetime_all"], "F_E": u["static"]["F_E"],
                             "ratio_to_k1_1": u["tau_asym"] / base["tau_asym"]}
    p4 = all(1 / 1.6 < v["ratio_to_k1_1"] < 1.6 for v in sens.values()) and len(sens) == 2
    p5r = {k: v["P5_ratio"] for k, v in pts.items()}
    p5_range = all(r is not None and 1.5 <= r <= 20 for r in p5r.values())
    p5_rising = all(p5r[f"{ar}|2"] < p5r[f"{ar}|4"] < p5r[f"{ar}|10"] for ar in A_OVER_RHO)
    p5_spread = {rv: max(p5r[f"{ar}|{rv}"] for ar in A_OVER_RHO) / min(p5r[f"{ar}|{rv}"] for ar in A_OVER_RHO) - 1
                 for rv in RV}
    p5_same = all(v <= 0.3 for v in p5_spread.values())
    conv = values.get(f"regular|200|4|1|{ETA / 2}")
    convergence = None
    if conv and base:
        convergence = {"eta": ETA, "tau_eta": base["tau_asym"], "tau_eta_err": base["tau_asym_err"],
                       "eta_half": ETA / 2, "tau_eta_half": conv["tau_asym"], "tau_eta_half_err": conv["tau_asym_err"],
                       "mean_eta": base["mean_lifetime_all"], "mean_eta_half": conv["mean_lifetime_all"],
                       "rel_change": conv["tau_asym"] / base["tau_asym"] - 1}
        convergence["pass_5pct"] = abs(convergence["rel_change"]) < 0.05
    conv2 = values.get(f"regular|600|10|1|{ETA / 2}")
    base2 = values.get(f"regular|600|10|1|{ETA}")
    convergence_extra = None
    if conv2 and base2:
        convergence_extra = {"point": "a/rho 600, R_v 10", "tau_eta": base2["tau_asym"],
                             "tau_eta_err": base2["tau_asym_err"], "tau_eta_half": conv2["tau_asym"],
                             "tau_eta_half_err": conv2["tau_asym_err"],
                             "rel_change": conv2["tau_asym"] / base2["tau_asym"] - 1}
    kill = any(v > 30 for v in reg_tau.values()) or any(r > 5 for r in rises.values())
    out.update({
        "complete": True,
        "regular_tau_range": [min(reg_tau.values()), max(reg_tau.values())],
        "chaotic_tau_range": [min(cha_tau.values()), max(cha_tau.values())],
        "sensitivity_k1": sens, "convergence_T4": convergence, "convergence_extra_600_10": convergence_extra,
        "predictions": {
            "P1": {"hit": p1, "regular_tau_range": [min(reg_tau.values()), max(reg_tau.values())],
                   "claim": "regular asymptotic lifetime 1.5-6 at all nine points"},
            "P2": {"hit": p2, "rise_50_to_600_by_R_v": rises, "claim": "rise from a/rho 50 to 600 below 2 at fixed R_v"},
            "P3": {"hit": p3, "chaotic_tau_range": [min(cha_tau.values()), max(cha_tau.values())],
                   "spread_over_a_rho_by_R_v": cha_spread, "claim": "chaotic 0.3-1.5, same within 20 % at all a/rho"},
            "P4": {"hit": p4, "ratios": {k: v["ratio_to_k1_1"] for k, v in sens.items()},
                   "claim": "k1 0.5 or 2 changes the regular lifetime by less than 1.6 times"},
            "P5": {"hit": p5_range and p5_rising and p5_same, "in_1.5_20": p5_range, "rises_with_R_v": p5_rising,
                   "spread_over_a_rho_by_R_v": p5_spread, "same_within_30pct": p5_same, "ratios": p5r,
                   "claim": "(eps/R_v)/(F_E <abs mu>_E) in 1.5-20, rising with R_v, same within 30 % over a/rho"},
        },
        "kill_mark": {"met": kill, "max_regular_tau": max(reg_tau.values()), "max_rise": max(rises.values()),
                      "rule": "any regular lifetime above 30, or a rise above 5 times from a/rho 50 to 600"},
    })
    return out


def write_out(path: Path, values: dict, n_all: int, run_s: float, complete: bool):
    data = {
        "test": "T-136", "script": "scripts/bubble_regular_orbit_mc.py", "date": "2026-12-09",
        "complete": complete, "units_done": len(values), "units_total": n_all, "unit_seconds_total": run_s,
        "parameters": {
            "units": "a = 1, v = 1, nu_d = 1; time in deflection times; p in m v a, p > 0 counter-rotating",
            "a_over_rho": A_OVER_RHO, "R_v": RV, "n_ions_per_run": N_MAIN, "eta": ETA, "s_floor": "0.25 I_c (regular, chaotic); 1e-3 otherwise",
            "G_MIN": G_MIN, "window": WINDOW, "t_max": 60.0, "stop_survival": 0.03,
            "fit_window": "ln S between S = 0.3 and 0.03 (S relative to all N, prompt losses included); error from "
                          "200 bootstrap resamples",
            "F_E": "static sample of 1e7 draws from the initial (equilibrium) ensemble",
            "I_1_prefactor": "1/pi as in Kotelnikov eq. 113 (the extracted text of eq. 119 shows 1/(2 pi)); "
                             "k1 = 0.5 and 2 cover the factor of 2",
            "I_1_table": "exact scaling I_1 = eps s^(5/4) h(sin alpha) (substitution u = s^(1/4) w), 1-D table of h "
                         "on 2001 points, checked against direct quadrature in (s, sin alpha) in the tests",
            "h_of_1": H1,
            "step": "dt = eta max(s^2, s_floor^2) times, for counter-rotating ions in the regular model only, "
                    "max(1 - b^2, g(s)); g = 1 above 1.5 s_c, else max(beta_c(s)^2/4, G_MIN)",
            "survival_exact_until": "t_end of each run: every surviving ion's clock has reached it",
        },
        "units": {k: v for k, v in values.items()},
    }
    data["results"] = evaluate(values)
    cones = {k: v for k, v in values.items() if k.startswith("cone")}
    data["T3_cone_benchmark_production_eta"] = cones
    path.write_text(json.dumps(_clean(data), indent=1), encoding="utf-8")


class _Paused(Exception):
    pass


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(OUT_JSON))
    ap.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    argv = list(sys.argv[1:] if argv is None else argv)
    args = ap.parse_args(argv)
    set_low_priority()
    if str(ROOT / "src") not in sys.path:
        sys.path.insert(0, str(ROOT / "src"))
    from opentrap.runctl import (CheckpointMismatch, JsonlCheckpoint, PauseRequest, Phase, RunReporter,
                                 gentle_worker_count, set_priority, strip_fresh_flag)
    out_path = Path(args.out).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    units = all_units()
    n_all = len(units)
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {"script": "bubble_regular_orbit_mc", "code": _sha1(Path(__file__).resolve())}
    try:
        ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    except CheckpointMismatch as exc:
        print(f"{exc}\nRe-run with --fresh to start over.", flush=True)
        return 2
    pause = PauseRequest(out_path.with_suffix(".pause"))
    workers0 = gentle_worker_count()
    reporter = RunReporter(
        title="Bubble regular-orbit ceiling (T-136)", kind="generic",
        resume_argv=[sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(argv)],
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        run_key=f"bubble_regular_orbit_mc:{out_path}", workers=workers0, workers_max=8, fresh=args.fresh)
    prior = {"regular": 600.0, "chaotic": 60.0, "cone": 60.0}
    reporter.plan([Phase("runs", keys=[k for k, _ in units],
                         weights=[prior[kw["model"]] * (2 if kw.get("eta", ETA) < ETA else 1) for _, kw in units],
                         weights_quality="prior")])
    for key, _ in units:
        if key in ckpt:
            reporter.unit_done("runs", key, seconds=ckpt.get(key)["s"], already=True, flush=False)
    reporter.flush()
    values = {k: ckpt.get(k)["v"] for k, _ in units if k in ckpt}
    print(f"T-136: {n_all} units, {len(values)} from {ckpt_path.name}; pool of {workers0}, idle", flush=True)
    prio = ["idle"]
    nw = [workers0]

    def stop_requested() -> bool:
        ctrl = reporter.control()
        if ctrl.priority and ctrl.priority != prio[0]:
            set_priority(ctrl.priority)
            prio[0] = ctrl.priority
        if ctrl.workers and ctrl.workers != nw[0]:
            nw[0] = max(1, min(8, int(ctrl.workers)))
            reporter.set_workers(nw[0])
        return pause.requested() or ctrl.pause

    def run_time():
        return sum(ckpt.get(k)["s"] for k in values if k in ckpt)

    # longest first, so the pool drains evenly
    todo = sorted([u for u in units if u[0] not in ckpt],
                  key=lambda u: -prior[u[1]["model"]] * (2 if u[1].get("eta", ETA) < ETA else 1))
    pool = ProcessPoolExecutor(max_workers=8, initializer=_pool_init)
    inflight = {}
    paused = None
    try:
        while todo or inflight:
            while todo and len(inflight) < nw[0] and paused is None:
                if stop_requested():
                    paused = "Paused"
                    break
                key, kw = todo.pop(0)
                reporter.unit_started("runs", key)
                inflight[pool.submit(run_unit, kw)] = (key, time.perf_counter())
            if paused is not None:
                todo = []
            if not inflight:
                break
            fin, _ = wait(list(inflight), timeout=5.0, return_when=FIRST_COMPLETED)
            for fu in fin:
                key, tu = inflight.pop(fu)
                v = _clean(fu.result())
                dt = time.perf_counter() - tu
                ckpt.append(key, {"v": v, "s": dt})
                values[key] = v
                reporter.unit_done("runs", key, seconds=dt)
                reporter.set_activity(f"done {key} ({dt:.0f} s)")
                print(f"done {key}: tau {v.get('tau_asym', v.get('tau_mc'))} in {dt:.0f} s", flush=True)
            if paused is None and stop_requested():
                paused = "Paused"
        write_out(out_path, values, n_all, run_time(), complete=len(values) == n_all)
        if paused is not None:
            raise _Paused(paused)
    except _Paused as stop:
        pool.shutdown(wait=True)
        reporter.close(state="paused", message=str(stop))
        print(f"PAUSED: {len(values)}/{n_all} units in {ckpt_path.name}; re-run the same command to continue.",
              flush=True)
        return 3
    except BaseException as exc:
        pool.shutdown(wait=False, cancel_futures=True)
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    pool.shutdown(wait=True)
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print("wrote", out_path, round(run_time(), 1), "s of unit time", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
