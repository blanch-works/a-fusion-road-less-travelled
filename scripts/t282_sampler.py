"""T-282 sampler: check_stage3a_door.simulate_coll with extra per-ion accumulators, nothing else changed.

The body below is the sealed function's text with additions marked "# T-282". It draws the same random numbers in
the same order, so P, lost, ret, circ, Nb, trapped_ever, iterations and diag are bit for bit those of the sealed
function (tests/test_t282_pump.py). Extra outputs (n, ntau), all weighted by survival and splitting multiplicity:
  lost_tr, ret_tr        lost over the plug / returned through the throat after having been trapped
  tP, tlost_tr, tret_tr  the same weights times the time since entry of the ending (pumping: mean time within the
                         bounce or macro step given a pump there)
  nbP, nblost_tr, nbret_tr  the same weights times the trapped bounces completed at the ending
"""
import math

import numpy as np

from check_stage3a_door import (B_T, D_MACRO_K, D_MACRO_MIN, D_SPLIT_D0, D_TAUS, D_TMAX, E, K_PAR, KEV,
                                LB_EXTRA, _case, du_law, pitch_angle, pitch_kick, pitch_kick_sphere, theta_edge,
                                wave_omega)

EXTRA = ("lost_tr", "ret_tr", "tP", "tlost_tr", "tret_tr", "nbP", "nblost_tr", "nbret_tr")


def _mean_time(dt, tau):
    """Mean time within an interval dt of a pump event, given one happened there (exponential hazard 1/tau)."""
    e1 = -np.expm1(-dt/tau)
    return tau-dt*(1.0-e1)/e1


def simulate_coll_x(ions, rng, taus=D_TAUS, t_max=D_TMAX, macro_k=D_MACRO_K, macro_min=D_MACRO_MIN, split=True,
                  max_iter=2_000_000, max_active=4_000_000, log=None, case=None):
    """Part B's ``simulate`` for one-entry fuel ions, with pitch scattering once per one-way pass.

    Extra per-ion inputs: ``scatA`` (``nu_pitch = scatA / v^3``, 0: no scattering), optional ``sph`` (two-
    dimensional scattering on the sphere, information variant).  With ``scatA == 0`` everywhere the random
    numbers drawn, their order and every output are those of ``simulate`` (acceptance D1).

    The scattering kick of a pass follows the RF kick of that pass; its variance is ``nu_pitch L_b / v_par``
    with ``v_par`` at the start of the pass (the same speed that sets part B's bounce time).

    Scattered trapped ions far from the absorbing edge take a macro step: the brief's kick is a random walk in
    theta whose variance grows by ``nu_pitch`` per unit time whatever the pass time, so ``dt`` of bounces is one
    Gaussian step of variance ``nu_pitch dt`` (folded at pi/2), the edge at least ``macro_k`` standard deviations
    away.  Pumping over the step is exact (Poisson in time), the bounce count is ``dt / t_b``; the RF kicks of
    the step (part D's RF case only) are summed as a Gaussian with the random-phase mean and variance.  Trapped
    ions are split in two each time they double their distance from the edge (``d0 2^j``), each copy with half
    the weight (importance splitting for the long-lived tail).  Outputs are accumulated per original ion.

    Per-ion outputs (n, ntau): ``P`` pumped, ``lost`` over the plug, ``ret`` returned to the central cell,
    ``circ`` still trapped at ``t_max``, ``Nb`` bounces made by a trapped ion before it is pumped (sum of survival
    weights at the start of each trapped bounce).  Per ion: ``trapped_ever``.  ``case``: the plug and barrier
    potentials (``None``: p-B11).
    """
    cs = _case(case)
    PHI_P_, PHI_B_ = cs.phi_p, cs.phi_b
    taus = np.asarray(taus, float)
    ntau = taus.size
    inv_tau = 1.0 / taus
    n = ions["W"].size
    if np.any(ions["revisit"]):
        raise ValueError("simulate_coll follows one-entry fuel ions only")
    out = {k: np.zeros((n, ntau)) for k in ("P", "lost", "ret", "circ", "Nb")}
    out["trapped_ever"] = np.zeros(n, bool)
    out.update({k: np.zeros((n, ntau)) for k in EXTRA})  # T-282
    diag = {"kpar_clamped": 0, "macro_steps": 0, "pass_scatter_kicks": 0, "splits": 0, "max_active": n,
            "kperp_over_Kb_min": math.inf, "kperp_over_Kb_max": -math.inf, "max_rel_dW_rf_off": 0.0,
            "macro_rf_steps": 0}
    A = np.asarray(ions.get("scatA", np.zeros(n)), float)
    sph = np.asarray(ions.get("sph", np.zeros(n, bool)), bool)
    q0 = ions["Z"] * E
    m0 = ions["m"].astype(float)
    Kb0 = ions["W"] - q0 * PHI_B_
    vt0 = np.sqrt(2.0 * Kb0 / m0)
    d0 = np.where(A > 0, D_SPLIT_D0 * np.sqrt(A / vt0 ** 3 * (ions["L"] + LB_EXTRA) / vt0), 0.0)
    L = dict(
        gid=np.arange(n), q=q0, m=m0, Bb=ions["B_b"].astype(float),
        L=ions["L"].astype(float), env=ions["env"].astype(np.int64), E0=ions["E0"].astype(float),
        dfix=ions["dfix"].astype(float), W=ions["W"].astype(float).copy(), mu=ions["mu"].astype(float).copy(),
        W0=ions["W"].astype(float).copy(), t=np.zeros(n), trapped=np.zeros(n, bool), S=np.ones((n, ntau)),
        A=A.copy(), sph=sph.copy(), mult=np.ones(n), lev=np.zeros(n, np.int64), d0=d0,
        nbk=np.zeros(n),  # T-282: trapped bounces completed
    )
    L["om"] = wave_omega(L["Bb"])
    dPhi_plug = PHI_P_ - PHI_B_
    floor = 1.0 * E
    half_pi = 0.5 * math.pi

    def scatter(idx, W, mu, dt_var):
        """Kick ions ``idx`` (in place on ``mu``) with pitch variance ``nu_pitch * dt_var``."""
        q, m, Bb = L["q"][idx], L["m"][idx], L["Bb"][idx]
        Wi = W[idx]
        mui = mu[idx]
        Kb = Wi - q * PHI_B_
        vt = np.sqrt(2.0 * Kb / m)
        sig = np.sqrt(L["A"][idx] / vt ** 3 * dt_var)
        s2 = L["sph"][idx]
        new = np.empty(idx.size)
        i1 = np.nonzero(~s2)[0]
        if i1.size:
            g = rng.standard_normal(i1.size)
            new[i1] = pitch_kick(Wi[i1], mui[i1], q[i1], Bb[i1], sig[i1] * g, cs)
        i2 = np.nonzero(s2)[0]
        if i2.size:
            g = rng.standard_normal((2, i2.size))
            new[i2] = pitch_kick_sphere(Wi[i2], mui[i2], q[i2], Bb[i2], sig[i2] * g[0], sig[i2] * g[1], cs)
        r = new * Bb / Kb
        diag["kperp_over_Kb_min"] = min(diag["kperp_over_Kb_min"], float(r.min()))
        diag["kperp_over_Kb_max"] = max(diag["kperp_over_Kb_max"], float(r.max()))
        mu[idx] = new

    it = 0
    while L["gid"].size and it < max_iter:
        it += 1
        q, m, Bb, W, mu = L["q"], L["m"], L["Bb"], L["W"], L["mu"]
        om = L["om"]
        k = L["gid"].size
        Kpar = W - mu * Bb - q * PHI_B_
        bad = Kpar < floor
        if np.any(bad):
            diag["kpar_clamped"] += int(bad.sum())
            Kpar = np.maximum(Kpar, floor)
        v = np.sqrt(2.0 * Kpar / m)
        tb = 2.0 * (L["L"] + LB_EXTRA) / v
        fixed = ~np.isnan(L["dfix"])
        coll = L["A"] > 0
        # ---- macro-step candidates: trapped, scattered, far from the absorbing edge
        mac = np.zeros(k, bool)
        dt_mac = None
        if macro_k:
            cand = np.nonzero(coll & L["trapped"])[0]
            if cand.size:
                th, Kb = pitch_angle(W[cand], mu[cand], q[cand], Bb[cand], cs)
                dd = th - theta_edge(W[cand], q[cand], Bb[cand], cs)
                vt = np.sqrt(2.0 * Kb / m[cand])
                nup = L["A"][cand] / vt ** 3
                dtm = (np.maximum(dd, 0.0) / macro_k) ** 2 / nup
                ok = dtm >= macro_min * tb[cand]
                mac[cand[ok]] = True
                dt_mac = np.minimum(dtm[ok], t_max - L["t"][cand[ok]])
        W_start, mu_start = W, mu
        # ---- outward transit (part B verbatim), then the scattering kick of the pass
        du = du_law(q, m, Bb, L["L"], L["E0"], L["env"], v)
        if np.any(fixed):
            du = np.where(fixed, np.sqrt(2.0 * np.where(fixed, L["dfix"], 0.0) * KEV / m), du)
        uabs = np.sqrt(np.maximum(2.0 * mu * Bb / m, 0.0))
        c = np.cos(2.0 * math.pi * rng.random(k))
        dKp = 0.5 * m * du * (du + 2.0 * uabs * c)
        eta = K_PAR * v / (om - K_PAR * v)
        W = W + dKp * (1.0 + eta)
        mu = np.maximum(mu + dKp / Bb, 0.0)
        sc1 = np.nonzero(coll & ~mac)[0]
        if sc1.size:
            scatter(sc1, W, mu, (L["L"][sc1] + LB_EXTRA) / v[sc1])
            diag["pass_scatter_kicks"] += int(sc1.size)
        Kpar = W - mu * Bb - q * PHI_B_
        lost = Kpar > q * dPhi_plug
        if np.any(mac):
            lost = lost & ~mac
        # ---- inward transit, then the scattering kick of the pass
        bad = Kpar < floor
        if np.any(bad & ~lost):
            diag["kpar_clamped"] += int((bad & ~lost).sum())
        v2 = np.sqrt(2.0 * np.maximum(Kpar, floor) / m)
        du2 = du_law(q, m, Bb, L["L"], L["E0"], L["env"], -v2)
        if np.any(fixed):
            du2 = np.where(fixed, np.sqrt(2.0 * np.where(fixed, L["dfix"], 0.0) * KEV / m), du2)
        uabs = np.sqrt(np.maximum(2.0 * mu * Bb / m, 0.0))
        c = np.cos(2.0 * math.pi * rng.random(k))
        dKp2 = 0.5 * m * du2 * (du2 + 2.0 * uabs * c)
        eta2 = -K_PAR * v2 / (om + K_PAR * v2)
        keep = ~lost
        W = np.where(keep, W + dKp2 * (1.0 + eta2), W)
        mu = np.where(keep, np.maximum(mu + dKp2 / Bb, 0.0), mu)
        sc2 = np.nonzero(coll & keep & ~mac)[0]
        if sc2.size:
            scatter(sc2, W, mu, (L["L"][sc2] + LB_EXTRA) / v2[sc2])
            diag["pass_scatter_kicks"] += int(sc2.size)
        # ---- macro steps replace the per-pass result
        im = np.nonzero(mac)[0]
        if im.size:
            diag["macro_steps"] += int(im.size)
            Wm, mum = W_start[im].copy(), mu_start[im].copy()
            rf = (L["E0"][im] > 0) | fixed[im]
            if np.any(rf):
                diag["macro_rf_steps"] += int(rf.sum())
                ir = im[rf]
                M = dt_mac[rf] / tb[ir]
                dK1o = 0.5 * m[ir] * du[ir] ** 2
                dui = du_law(q[ir], m[ir], Bb[ir], L["L"][ir], L["E0"][ir], L["env"][ir], -v[ir])
                fx = fixed[ir]
                if np.any(fx):
                    dui = np.where(fx, np.sqrt(2.0 * np.where(fx, L["dfix"][ir], 0.0) * KEV / m[ir]), dui)
                dK1i = 0.5 * m[ir] * dui ** 2
                s1 = dK1o + dK1i
                Kp = mum[rf] * Bb[ir]
                dK = M * s1 + np.sqrt(2.0 * M * np.maximum(Kp, 0.0) * s1) * rng.standard_normal(ir.size)
                vv = v[ir]
                e_o = K_PAR * vv / (om[ir] - K_PAR * vv)
                e_i = -K_PAR * vv / (om[ir] + K_PAR * vv)
                with np.errstate(divide="ignore", invalid="ignore"):
                    fW = np.where(s1 > 0, (dK1o * (1 + e_o) + dK1i * (1 + e_i)) / s1, 1.0)
                Wm[rf] = Wm[rf] + dK * fW
                mum[rf] = np.maximum(mum[rf] + dK / Bb[ir], 0.0)
            W = W.copy()
            W[im] = Wm
            mu = mu.copy()
            mu[im] = mum
            scatter(im, W, mu, dt_mac)
            keep = keep.copy()
            keep[im] = True
        L["W"], L["mu"] = W, mu
        t0 = L["t"]
        mult = L["mult"]
        # ---- pump hazard over a completed trapped bounce (per pass) or over the macro step
        hz = L["trapped"] & keep & ~mac
        if np.any(hz):
            ih = np.nonzero(hz)[0]
            e1 = -np.expm1(-tb[ih, None] * inv_tau[None, :])
            Sb = L["S"][ih]
            w = Sb * e1
            g = L["gid"][ih]
            np.add.at(out["Nb"], g, mult[ih, None] * Sb)
            L["S"][ih] -= w
            np.add.at(out["P"], g, mult[ih, None] * w)
            # T-282
            wm = mult[ih, None] * w
            np.add.at(out["tP"], g, wm * (t0[ih, None] + _mean_time(tb[ih, None], taus[None, :])))
            np.add.at(out["nbP"], g, wm * (L["nbk"][ih, None] + 1.0))
            L["nbk"][ih] += 1.0
        if im.size:
            e1 = -np.expm1(-dt_mac[:, None] * inv_tau[None, :])
            eb = -np.expm1(-tb[im, None] * inv_tau[None, :])
            Sb = L["S"][im]
            w = Sb * e1
            g = L["gid"][im]
            np.add.at(out["Nb"], g, mult[im, None] * Sb * e1 / eb)
            L["S"][im] -= w
            np.add.at(out["P"], g, mult[im, None] * w)
            # T-282
            wm = mult[im, None] * w
            tm_ = _mean_time(dt_mac[:, None], taus[None, :])
            np.add.at(out["tP"], g, wm * (t0[im, None] + tm_))
            np.add.at(out["nbP"], g, wm * (L["nbk"][im, None] + tm_ / tb[im, None]))
            L["nbk"][im] += dt_mac / tb[im]
        t = t0 + np.where(lost, 0.5 * tb, tb)
        if im.size:
            t[im] = np.where(dt_mac >= t_max - t0[im], t_max, t0[im] + dt_mac)
        open_ = keep & (W - mu * B_T > 0.0)
        done = lost.copy()
        if np.any(lost):
            np.add.at(out["lost"], L["gid"][lost], mult[lost, None] * L["S"][lost])
        ret = open_
        if np.any(ret):
            np.add.at(out["ret"], L["gid"][ret], mult[ret, None] * L["S"][ret])
            done |= ret
        # T-282: endings of ions trapped before this bounce
        for key, end in (("lost", lost), ("ret", ret)):
            et = end & L["trapped"]
            if np.any(et):
                ge = L["gid"][et]
                we = mult[et, None] * L["S"][et]
                np.add.at(out[key + "_tr"], ge, we)
                np.add.at(out["t" + key + "_tr"], ge, we * t[et, None])
                np.add.at(out["nb" + key + "_tr"], ge, we * L["nbk"][et, None])
        closed = keep & ~open_
        newtrap = closed & ~L["trapped"]
        if np.any(newtrap):
            out["trapped_ever"][L["gid"][newtrap]] = True
        L["trapped"] = L["trapped"] | closed
        L["t"] = t
        tl = ~done & (t >= t_max)
        if np.any(tl):
            np.add.at(out["circ"], L["gid"][tl], mult[tl, None] * L["S"][tl])
            done |= tl
        if np.any(done):
            idn = np.nonzero(done)[0]
            nrf = idn[(L["E0"][idn] == 0) & np.isnan(L["dfix"][idn])]
            if nrf.size:
                diag["max_rel_dW_rf_off"] = max(diag["max_rel_dW_rf_off"],
                                                float(np.max(np.abs(L["W"][nrf] / L["W0"][nrf] - 1.0))))
            kp = ~done
            for key in list(L.keys()):
                L[key] = L[key][kp]
        # ---- importance splitting of the trapped, scattered ions
        if split and L["gid"].size:
            its = np.nonzero(L["trapped"] & (L["A"] > 0))[0]
            if its.size:
                th, _ = pitch_angle(L["W"][its], L["mu"][its], L["q"][its], L["Bb"][its], cs)
                tha = theta_edge(L["W"][its], L["q"][its], L["Bb"][its], cs)
                dd = th - tha
                d0i = L["d0"][its]
                jmax = np.floor(np.log2(np.maximum(0.5 * (half_pi - tha) / d0i, 1.0)))
                lv = np.floor(np.log2(np.maximum(dd / d0i, 1e-300)))
                lv = np.clip(lv, 0, jmax).astype(np.int64)
                up = np.minimum(lv - L["lev"][its], 6)
                sel = up > 0
                if np.any(sel):
                    rep = np.ones(L["gid"].size, np.int64)
                    rep[its[sel]] = 2 ** up[sel]
                    L["lev"][its[sel]] += up[sel]
                    L["mult"] = L["mult"] / rep
                    diag["splits"] += int((rep - 1).sum())
                    for key in list(L.keys()):
                        L[key] = np.repeat(L[key], rep, axis=0)
                    diag["max_active"] = max(diag["max_active"], int(L["gid"].size))
                    if L["gid"].size > max_active:
                        raise RuntimeError(f"simulate_coll: {L['gid'].size} active ions after splitting")
        if log is not None and it % 20000 == 0:
            log(f"[D]   iteration {it}: {L['gid'].size} active, t_min {L['t'].min() if L['t'].size else 0:.3g} s")
    if L["gid"].size:
        raise RuntimeError(f"simulate_coll: {L['gid'].size} ions left after max_iter={max_iter}")
    out["iterations"] = it
    out["diag"] = diag
    return out

