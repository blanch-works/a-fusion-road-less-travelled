"""T-335. Can an external field hold a long elliptical FRC (elongation 20-27) at 3 GW? (notes/t330_frc_line_review.md
section 2 baseline, section 3 'Elongation trades tilt against orbit size', section 5 rank 3.)

Stage 1-2 (this file so far): T-235 escape floor, T-236 dilution and requirement, T-237 size screens generalised from
a = 1 m to general a, c and B at the true peak pressure. Regression: at a = 1 m, c = 5 m, 3 and 3.5 T, 5 He per 100
electrons, Z_eff 1.2, reproduce the archived T-236 floors and requirements and the T-237 S*/E. Then the elongation
scan at fixed peak pressure, 3 GW, composition and profile: a = 1.425 (5/E)^(1/3) m, B = 3.5 sqrt(4.04/(4 + E^-2)) T.
The escape envelope depends on B a only (Hill drift in units of a; gyroradius / a), so T-235's solver is called with
B a in place of its 1 m field; the bath rates use the true peak density.

Stage 3 (mode exterior): exact exterior vacuum field in prolate spheroidal harmonics l = 1, 3 for the dual-pass rows,
matched to the Hill separatrix (tangential field, zero normal field), with the E -> 1 Hill-sphere gate and div, curl,
psi and continuity gates. Stage 4 (mode coils): circular-loop fits (elliptic integrals) on a fixed cylinder and a shaped
surface at 0.2 a clearance, 16-512 loops, regularised least squares with the tips (|eta| > 0.95) held out of the fit
and of the lambda choice; winding-field estimate and loop axial forces.
Modes (Rule W launcher, CPU): screen, exterior, coils.
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t221_deposition as prior  # noqa: E402
import t231_budget as budget  # noqa: E402
import t231_equilibrium as hill  # noqa: E402
import t235_escape as esc  # noqa: E402
import t236_composition as comp  # noqa: E402
import zero_d_advanced_fuels as fuel  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

OUT = ROOT/"findings/t335_long_ellipse.json"
BACKUP = MIRROR/"t335"
ZEFF, ASH = 1.2, .05
SECONDS = .578
E_SCAN = (5, 10, 15, 20, 23, 25, 27)
A_3GW, B_REF = 1.425, 3.5
TEMP_EV = 12000.
LOG_LAMBDA = 17.
SCREEN_SE = 4.


def geometry(E):
    """Section 3 rule: fixed peak pressure and volume (a^2 c = 1.425^3 * 5)."""
    return A_3GW*(5/E)**(1/3), B_REF*math.sqrt(4.04/(4+E**-2))


def requirement(B, a, c):
    """T-231 requirement for a general ellipsoid (budget.source is general; requirement() fixes a = 1, c = 5)."""
    src = budget.source(B, a, c)
    ratio = prior.invert(src, "Q10", SECONDS, .2)["required_fraction"]
    return dict(**src, required_fraction=ratio, assumed_seconds=SECONDS)


def deposition(B, a, c, zeff=ZEFF, ash=ASH, levels=((64, 256), (96, 512))):
    """T-236 case() at general a, c: true peak density, escape solved at B a."""
    ref = requirement(B, a, c)
    ions = comp.mix(zeff, ash)
    dt = ions[0][2]+ions[1][2]
    scale = 2/(1+sum(f for _, _, f in ions))
    peak = hill.p_max(a, c, B)*scale/(2*comp.T*fuel.KEV)
    fusion = ref["fusion_W"]*(dt*scale)**2
    brem = ref["brems_W"]*scale**2*fuel.brems_W_m3(1e20, zeff, comp.T)/fuel.brems_W_m3(1e20, 1., comp.T)
    required = (ref["thermal_J"]/(.8*ref["assumed_seconds"])+brem-fusion/10)/(fusion*3.5/17.6)

    def envelope(energy):
        return comp.rates(energy, ions, peak)

    coarse, fine = [esc.solve(B*a, order, n, envelope) for order, n in levels]
    floor = fine["deposition_floor"]
    shift = abs(floor-coarse["deposition_floor"])
    if max(shift, fine["integration_bracket"]) > .001:
        raise ValueError("unresolved integration")
    return dict(B_T=B, a_m=a, c_m=c, Ba_Tm=B*a, peak_ne_m3=peak, fusion_W=fusion, brems_W=brem,
                thermal_J=ref["thermal_J"], volume_m3=ref["volume_m3"], required=required, floor=floor,
                margin=floor-required, accessible=fine["accessible"], refinement_shift=shift,
                integration_bracket=fine["integration_bracket"])


def sizes(B, a, c, ne, zeff=ZEFF, ash=ASH):
    """T-237 evaluate() at general a, c (same formulas; A, C were module constants there)."""
    E = hill.E_CHARGE
    ions = comp.mix(zeff, ash)
    mass = (ions[0][0]+ions[1][0])/2
    temp = E*TEMP_EV
    p0 = hill.p_max(a, c, B)
    if not math.isclose(p0, ne*temp*(1+sum(f for _, _, f in ions)), rel_tol=1e-10):
        raise ValueError("pressure or composition mismatch")
    rho = math.sqrt(mass*temp)/(E*B)
    skin = 1/math.sqrt(hill.MU0*ne*E**2*sum(zj**2*f/m for m, zj, f in ions))
    volume = 4*math.pi*a*a*c/3
    eta = 1.03e-4*zeff*LOG_LAMBDA/TEMP_EV**1.5
    j_edge = B*(4/a**2+1/c**2)*a/hill.MU0
    rho_alpha = hill.M_ALPHA*hill.SPEED/(hill.Q_ALPHA*B)
    return dict(rho_i_m=rho, sbar=a/(8*rho), Sstar_mix=a/skin, Sstar_over_E_mix=a*a/(skin*c),
                Sstar_over_E_mix_mean=a*a*math.sqrt(16/35)/(skin*c), rho_alpha_m=rho_alpha, K=a/rho_alpha,
                J_edge_A_m2=j_edge, I_phi_A=2*a*c*j_edge/3, ohmic_W=eta*j_edge**2*.4*volume,
                flux_Wb=2*math.pi*B*a*a/8, tip_radius_m=a*a/c)


def regression():
    """Archived T-236 floors and requirements and T-237 S*/E at a = 1 m, c = 5 m."""
    data = (ROOT/"findings/t237_hill.json").read_bytes()
    ref = {r["B_T"]: r for r in json.loads(data)["rows"]}
    t236 = {(r["B_T"], r["Zeff"], r["helium_per_electron"]): r
            for r in json.loads((ROOT/"findings/t236_composition.json").read_bytes())["rows"]}
    out = []
    for B in (3., 3.5):
        d = deposition(B, 1., 5.)
        s = sizes(B, 1., 5., d["peak_ne_m3"])
        old = t236[(B, ZEFF, ASH)]
        row = dict(B_T=B, floor=d["floor"], floor_archived=old["floor"], required=d["required"],
                   required_archived=old["required"], Sstar_over_E=s["Sstar_over_E_mix"],
                   Sstar_over_E_archived=ref[B]["Sstar_over_E_mix"], peak_ne=d["peak_ne_m3"],
                   peak_ne_archived=old["peak_ne_m3"])
        row["max_rel_diff"] = max(abs(row[k]/row[k+"_archived"]-1)
                                  for k in ("floor", "required", "Sstar_over_E", "peak_ne"))
        out.append(row)
    return dict(rows=out, t237_sha256=hashlib.sha256(data).hexdigest(),
                passed=all(r["max_rel_diff"] < 1e-9 for r in out))


def scan():
    rows = []
    for E in E_SCAN:
        a, B = geometry(E)
        c = E*a
        d = deposition(B, a, c)
        s = sizes(B, a, c, d["peak_ne_m3"])
        row = dict(E=E, length_m=2*c, **d, **s)
        row["passes_S"] = bool(s["Sstar_over_E_mix"] <= SCREEN_SE)
        row["passes_floor"] = bool(d["floor"] >= d["required"])
        row["passes_both"] = row["passes_S"] and row["passes_floor"]
        rows.append(row)
        print(json.dumps({k: row[k] for k in ("E", "a_m", "B_T", "Ba_Tm", "Sstar_over_E_mix", "K", "floor",
                                               "required", "I_phi_A", "ohmic_W")}), flush=True)
    return rows


# ---- Stage 3: exact exterior vacuum field (prolate spheroidal harmonics l = 1, 3) ----
def _p(l, x):
    return (x, 1.) if l == 1 else ((5*x**3 - 3*x)/2, (15*x*x - 3)/2)


def _q(l, x):
    """Q_l(x), Q_l'(x) for x > 1: closed form near 1, hypergeometric series in 1/x^2 for x > 2 (no cancellation)."""
    if x <= 2.:
        L = math.log((x + 1)/(x - 1))
        if l == 1:
            return x*L/2 - 1, L/2 - x/(x*x - 1)
        p, dp = _p(3, x)
        return p*L/2 - 2.5*x*x + 2/3, dp*L/2 - p/(x*x - 1) - 5*x
    pre = 1/3 if l == 1 else 2/35
    q = dq = 0.
    t, k, u = pre, 0, 1/(x*x)
    while True:
        n = l + 1 + 2*k
        q += t*x**-n
        dq -= n*t*x**-(n + 1)
        if abs(t)*u**k < 1e-19*abs(pre):
            break
        t *= ((l + 1)/2 + k)*((l + 2)/2 + k)/((l + 1.5 + k)*(k + 1))
        k += 1
    return q, dq


def exterior(a, c, B0):
    """V = sum_l [A_l P_l(xi) + B_l Q_l(xi)] P_l(eta); surface V = -B0 c [eta - (1 - E^-2) eta^3/3] (the Hill
    separatrix tangential field) and dV/dxi = 0 there (no normal field). A_l P_l is the coil (source) field."""
    f = math.sqrt(c*c - a*a)
    xi0, k = c/f, 1 - (a/c)**2
    v = {1: -B0*c*(1 - k/5), 3: B0*c*2*k/15}
    coef = {}
    for l in (1, 3):
        P, dP = _p(l, xi0)
        Q, dQ = _q(l, xi0)
        det = P*dQ - Q*dP
        coef[l] = (v[l]*dQ/det, -v[l]*dP/det)
    return dict(f=f, xi0=xi0, coef=coef, a=a, c=c, B0=B0)


def _xe(ex, rho, z):
    f = ex["f"]
    d1, d2 = math.hypot(rho, z + f), math.hypot(rho, z - f)
    return (d1 + d2)/(2*f), 2*z/(d1 + d2)


def vb_psi(ex, rho, z, part="all"):
    """Potential, (B_rho, B_z), psi at (rho, z) outside the separatrix. part: all, source (A_l P_l only)."""
    f = ex["f"]
    xi, eta = _xe(ex, rho, z)
    V = Vx = Ve = psi = 0.
    for l, (A, Bc) in ex["coef"].items():
        P, dP = _p(l, xi)
        Q, dQ = _q(l, xi)
        if part == "source":
            Bc = 0.
        R, dR = A*P + Bc*Q, A*dP + Bc*dQ
        pe, dpe = _p(l, eta)
        V += R*pe
        Vx += dR*pe
        Ve += R*dpe
        psi += -f*(xi*xi - 1)*(1 - eta*eta)*dR*dpe/(l*(l + 1))
    sx, se = math.sqrt(xi*xi - 1), math.sqrt(max(1 - eta*eta, 0.))
    # V_xi = V_z f eta + V_rho f xi se/sx ; V_eta = V_z f xi - V_rho f eta sx/se
    J = np.array([[f*eta, f*xi*se/sx], [f*xi, -f*eta*sx/se]])
    Vz, Vr = np.linalg.solve(J, [Vx, Ve])
    return V, (-Vr, -Vz), psi


def _fd(fun, x, h):
    return (fun(x - 2*h) - 8*fun(x - h) + 8*fun(x + h) - fun(x + 2*h))/(12*h)


def exterior_gates(ex, h_rel=1e-4):
    a, c, B0, f, xi0 = ex["a"], ex["c"], ex["B0"], ex["f"], ex["xi0"]
    h = h_rel*a
    pts = [(f*math.sqrt(x*x - 1)*math.sqrt(1 - e*e), f*x*e)
           for x in (xi0 + (xi0 - 1), xi0 + .3*(xi0 + 1)) for e in (0., .3, .6, .9, .99)]
    div = curl = psib = 0.
    for r, z in pts:
        Br = lambda rr, zz: vb_psi(ex, rr, zz)[1][0]
        Bz = lambda rr, zz: vb_psi(ex, rr, zz)[1][1]
        ps = lambda rr, zz: vb_psi(ex, rr, zz)[2]
        dBr_dr = _fd(lambda u: u*Br(u, z), r, h)/r
        dBz_dz = _fd(lambda u: Bz(r, u), z, h)
        div = max(div, abs(dBr_dr + dBz_dz)*a/B0)
        curl = max(curl, abs(_fd(lambda u: Br(r, u), z, h) - _fd(lambda u: Bz(u, z), r, h))*a/B0)
        br, bz = vb_psi(ex, r, z)[1]
        psib = max(psib, abs(_fd(lambda u: ps(u, z), r, h)/r - bz)/B0, abs(-_fd(lambda u: ps(r, u), z, h)/r - br)/B0)
    surf = cont_t = cont_n = cont_psi = 0.
    for e in np.linspace(-.995, .995, 41):
        r, z = a*math.sqrt(1 - e*e), c*e
        nr, nz = r/a**2, z/c**2
        nn = math.hypot(nr, nz)
        nr, nz = nr/nn, nz/nn
        tr, tz = -nz, nr
        _, (br, bz), ps = vb_psi(ex, r, z)
        bi = hill.field(np.array([r, 0., z]), a, c, B0)
        cont_t = max(cont_t, abs((br*tr + bz*tz) - (bi[0]*tr + bi[2]*tz))/B0)
        cont_n = max(cont_n, abs(br*nr + bz*nz)/B0)
        cont_psi = max(cont_psi, abs(ps - float(hill.flux(np.array([r, 0., z]), a, c, B0)))/(B0*a*a))
    return dict(div_max=div, curl_max=curl, psi_vs_B_max=psib, tangential_jump_max=cont_t, normal_B_max=cont_n,
                psi_jump_max=cont_psi, fd_step_over_a=h_rel,
                passed=bool(max(div, curl, psib, cont_t, cont_n, cont_psi) <= 1e-8))


def sphere_limit(B0=3.5, a=1., eps=1e-9):
    """E -> 1: exterior must be Hill's, V = -(2/3)B0 (R + a^3/(2 R^2)) cos(theta)."""
    ex = exterior(a, a*(1 + eps), B0)
    worst = 0.
    for R in (1.05, 1.5, 3.):
        for th in np.linspace(.05, math.pi - .05, 9):
            r, z = R*a*math.sin(th), R*a*math.cos(th)
            Bp = 2*B0/3
            # B = -grad V; V = -Bp (R + a^3/(2R^2)) cos th
            BR = Bp*(1 - a**3/(R*a)**3)*math.cos(th)
            Bt = -Bp*(1 + a**3/(2*(R*a)**3))*math.sin(th)
            br_ex = BR*math.sin(th) + Bt*math.cos(th)
            bz_ex = BR*math.cos(th) - Bt*math.sin(th)
            br, bz = vb_psi(ex, r, z)[1]
            worst = max(worst, math.hypot(br - br_ex, bz - bz_ex)/B0)
    return dict(eps=eps, max_rel_error=worst, passed=bool(worst <= 1e-8))


def exterior_row(E):
    a, B = geometry(E)
    c = E*a
    ex = exterior(a, c, B)
    g = exterior_gates(ex)
    src_mid = vb_psi(ex, 1.2*a, 0., "source")[1][1]
    src_tip = vb_psi(ex, 1e-6*a, 1.2*c, "source")[1][1]
    return dict(E=E, a_m=a, c_m=c, B0_T=B, xi0=ex["xi0"], f_m=ex["f"],
                coef={str(l): list(v) for l, v in ex["coef"].items()},
                source_Bz_at_1p2a_midplane_T=src_mid, source_Bz_on_axis_1p2c_T=src_tip, gates=g)


# ---- Stage 4: loop-coil fits (elliptic-integral Green functions, regularised least squares) ----
MU0 = 4e-7*math.pi
CLEAR, B_WIND_MAX, FIT_TOL, TIP_ETA = .2, 10., .01, .95
LOOPS = (16, 32, 64, 128, 256, 512)  # 256 and 512 are diagnostics beyond the 16-128 spec
N_TRAIN, N_CHECK = 801, 2001


def loop_field(R, zc, rho, z):
    """(B_rho, B_z) per ampere of circular loops radius R at zc (arrays broadcast)."""
    from scipy.special import ellipe, ellipk
    dz = z - zc
    rho = np.maximum(rho, 1e-12)
    s = (R + rho)**2 + dz*dz
    m = 4*R*rho/s
    K, Ek = ellipk(m), ellipe(m)
    d = (R - rho)**2 + dz*dz
    pre = MU0/(2*math.pi*np.sqrt(s))
    bz = pre*(K + (R*R - rho*rho - dz*dz)/d*Ek)
    br = pre*dz/rho*(-K + (R*R + rho*rho + dz*dz)/d*Ek)
    return br, bz


def surface_targets(ex, n=241):
    a, c = ex["a"], ex["c"]
    eta = np.cos(np.linspace(.01, math.pi - .01, n))
    pts, tgt = [], []
    for e in eta:
        r, z = a*math.sqrt(1 - e*e), c*e
        pts.append((r, z))
        tgt.append(vb_psi(ex, r, z, "source")[1])
    return eta, np.array(pts), np.array(tgt)


def coil_positions(ex, n, case):
    a, c = ex["a"], ex["c"]
    if case == "cylinder":
        z = np.linspace(-1.25*c, 1.25*c, n)
        return np.full(n, (1 + CLEAR)*a), z
    # shaped: on the spheroid offset 0.2 a along the outward normal, spaced in the angle theta (dense at the tips)
    th = np.linspace(.5*math.pi/n, math.pi - .5*math.pi/n, n)
    e = np.cos(th)
    r0, z0 = a*np.sin(th), c*e
    nr, nz = r0/a**2, z0/c**2
    nn = np.hypot(nr, nz)
    return r0 + CLEAR*a*nr/nn, z0 + CLEAR*a*nz/nn


def coil_fit(ex, n, case):
    B0 = ex["B0"]
    R, zc = coil_positions(ex, n, case)

    def design(m):
        eta, pts, tgt = surface_targets(ex, m)
        br, bz = loop_field(R[None, :], zc[None, :], pts[:, :1], pts[:, 1:])
        return eta, np.vstack([br, bz]), np.concatenate([tgt[:, 0], tgt[:, 1]])
    eta_t, Gt, bt = design(N_TRAIN)
    keep = np.concatenate([np.abs(eta_t) <= TIP_ETA]*2)
    Gt, bt = Gt[keep], bt[keep]
    eta, G, b = design(N_CHECK)
    smax = np.linalg.norm(Gt, 2)
    # winding-field ingredients: field of the other loops and the plasma (decaying part) at each loop, plus the
    # local sheet field mu0 I / (2 spacing)
    cbr, cbz = loop_field(R[None, :], zc[None, :], R[:, None] + 1e-9, zc[:, None])
    np.fill_diagonal(cbr, 0.)
    np.fill_diagonal(cbz, 0.)
    pl = []
    for r, z in zip(R, zc):
        tot, src = vb_psi(ex, r, z)[1], vb_psi(ex, r, z, "source")[1]
        pl.append((tot[0] - src[0], tot[1] - src[1]))
    pl = np.array(pl)
    gap = np.hypot(np.diff(R), np.diff(zc))
    sp = np.concatenate([[gap[0]], (gap[:-1] + gap[1:])/2, [gap[-1]]])
    best, ladder = None, []
    for lam in (0., 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2):
        A = np.vstack([Gt, math.sqrt(lam)*smax*np.eye(n)])
        I = np.linalg.lstsq(A, np.concatenate([bt, np.zeros(n)]), rcond=None)[0]
        res = np.hypot(*(G@I - b).reshape(2, -1))/B0
        bw_r, bw_z = cbr@I + pl[:, 0], cbz@I + pl[:, 1]
        bwind = np.hypot(bw_r, bw_z) + MU0*np.abs(I)/(2*sp)
        fz = -2*math.pi*R*I*bw_r
        row = dict(lambda_rel=lam, residual_train_max=float(res[np.abs(eta) <= TIP_ETA].max()),
                   residual_tips_max=float(res[np.abs(eta) > TIP_ETA].max()), residual_max=float(res.max()),
                   I_max_A=float(np.abs(I).max()), B_wind_max_T=float(bwind.max()),
                   Fz_upper_half_N=float(fz[zc > 0].sum()), Fz_max_coil_N=float(np.abs(fz).max()),
                   Fz_net_N=float(fz.sum()))
        row["passes"] = bool(row["residual_max"] < FIT_TOL and row["B_wind_max_T"] <= B_WIND_MAX)
        ladder.append(dict(row))
        ok = row["B_wind_max_T"] <= B_WIND_MAX
        key = (not ok, row["residual_train_max"])  # lambda chosen on the dense non-tip grid; tips stay held out
        if best is None or key < best[0]:
            best = (key, row)
    out = best[1]
    out.update(case=case, loops=n, ladder=ladder, n_train=N_TRAIN, n_check=N_CHECK, coil_r_min_m=float(R.min()), coil_z_span_m=[float(zc.min()), float(zc.max())])
    return out


def coil_rows(E):
    a, B = geometry(E)
    ex = exterior(a, E*a, B)
    return [coil_fit(ex, n, case) for case in ("cylinder", "shaped") for n in LOOPS]


def note_check(rows):
    """The note's hand values at E = 23."""
    r = [x for x in rows if x["E"] == 23][0]
    hand = dict(a_m=(.857, .0005), length_m=(39.4, .05), B_T=(3.52, .005), Sstar_mix=(90., .5),
                Sstar_over_E_mix=(3.9, .05), Ba_Tm=(3.01, .005), floor=(.41, .01), I_phi_A=(147e6, .5e6),
                ohmic_W=(6.6e6, .05e6))
    return {k: dict(note=v, tolerance=t, computed=r[k], reproduces=bool(abs(r[k]-v) <= t))
            for k, (v, t) in hand.items()}


def write(doc):
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
    for p in (OUT, BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    if digest((BACKUP/OUT.name).read_bytes()) != digest(data):
        raise ValueError("mirror readback")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("screen", "exterior", "coils"))
    args = ap.parse_args()
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    if PauseRequest().requested():
        return 3
    if args.mode == "coils":
        doc = json.loads(OUT.read_text(encoding="utf-8"))
        rep = RunReporter(title="t335_long_ellipse coils", kind="generic", uses_gpu=False,
                          resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve()), "coils"],
                          run_key="t335_long_ellipse_coils", workers=1, workers_max=1)
        keys = [f"E{e}" for e in doc["dual_pass_E"]]
        rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
        rows = []
        for e in doc["dual_pass_E"]:
            if rep.control().pause:
                rep.close(state="paused", message="paused before E%d" % e)
                return 3
            rep.unit_started("Units", f"E{e}")
            for r in coil_rows(e):
                r["E"] = e
                rows.append(r)
                print(json.dumps(r), flush=True)
            rep.unit_done("Units", f"E{e}")
        doc["coils"] = dict(clearance_over_a=CLEAR, B_wind_max_T=B_WIND_MAX, tolerance_over_B0=FIT_TOL,
                            tips_held_out_eta=TIP_ETA, rows=rows,
                            pass_shaped=[r["E"] for r in rows if r["case"] == "shaped" and r["passes"]],
                            pass_cylinder=[r["E"] for r in rows if r["case"] == "cylinder" and r["passes"]])
        doc["status"] = "stages 1-4 run"
        write(doc)
        rep.close(state="finished", message="coil fits done")
        return 0
    if args.mode == "exterior":
        doc = json.loads(OUT.read_text(encoding="utf-8"))
        rep = RunReporter(title="t335_long_ellipse exterior", kind="generic", uses_gpu=False,
                          resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve()), "exterior"],
                          run_key="t335_long_ellipse_exterior", workers=1, workers_max=1)
        keys = ["sphere"] + [f"E{e}" for e in doc["dual_pass_E"]]
        rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
        rep.unit_started("Units", "sphere")
        out = dict(sphere_limit=sphere_limit(), rows=[])
        rep.unit_done("Units", "sphere")
        print(json.dumps(out["sphere_limit"]), flush=True)
        for e in doc["dual_pass_E"]:
            rep.unit_started("Units", f"E{e}")
            out["rows"].append(exterior_row(e))
            rep.unit_done("Units", f"E{e}")
            print(json.dumps(out["rows"][-1]), flush=True)
        out["passed"] = bool(out["sphere_limit"]["passed"] and all(r["gates"]["passed"] for r in out["rows"]))
        doc["exterior"] = out
        doc["status"] = "PARTIAL: stages 1-3 (screens, exact exterior field); coil fits (stage 4) not yet run"
        write(doc)
        rep.close(state="finished", message=f"exterior gates passed {out['passed']}")
        return 0
    rep = RunReporter(title="t335_long_ellipse screen", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve()), "screen"],
                      run_key="t335_long_ellipse_screen", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=["regression", "scan"], weights_quality="prior")])
    rep.unit_started("Units", "regression")
    reg = regression()
    rep.unit_done("Units", "regression")
    print(json.dumps(reg), flush=True)
    doc = dict(test="T-335", status="PARTIAL: stages 1-2 (screens); exterior field and coil fits not yet run",
               regression=reg, Zeff=ZEFF, helium_per_electron=ASH, seconds=SECONDS, screen_Sstar_over_E=SCREEN_SE)
    if not reg["passed"]:
        doc["stopped"] = "regression failed"
        write(doc)
        rep.close(state="finished", message="regression failed")
        return 1
    rep.unit_started("Units", "scan")
    doc["scan"] = scan()
    rep.unit_done("Units", "scan")
    doc["note_E23"] = note_check(doc["scan"])
    doc["dual_pass_E"] = [r["E"] for r in doc["scan"] if r["passes_both"]]
    write(doc)
    print(json.dumps(dict(note_E23={k: v["reproduces"] for k, v in doc["note_E23"].items()},
                          dual_pass_E=doc["dual_pass_E"])), flush=True)
    rep.close(state="finished", message=f"dual pass E {doc['dual_pass_E']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
