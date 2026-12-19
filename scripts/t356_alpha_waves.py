"""T-356. Alpha-driven ion cyclotron waves as an ash exit (B3) and a fuel heater (D2, C2).

Spec: notes/council18_kill_round.md row W . 13,18 (line 101), verdict rows 13 and 18 (lines 58, 63); entries
notes/council18_seat_B.md lines 46-57 (B3), notes/council18_seat_D.md lines 44-72 (D2), notes/council18_seat_C.md
rank 2 (C2).  Row W follow (multibounce paths, line 102) is not built.

Solver: src/opentrap/disp_em.py unchanged.  Full complex roots omega(k_perp, k_par) of the hot electromagnetic
dispersion relation with D, T, alpha and electrons in the dielectric and in the signed work terms
(P_s / 2 W_E = Re[-i omega e^H Q_s e], > 0 absorbs).  Electrons use the relativistic Juttner n = 0 term
("juttner_1d", the hot-electron correction); C2's best modes are re-solved with "cutoff_c" for comparison.

Hosts: B3/D2 at 3 T, n0 = 5e19 /m^3, T_i 30 keV, T_e 24 and 30 keV, mirror ratio 8.33 (seat B);
       C2 at 1.25 T, n0 = 5e19, T_i 30 keV, T_e 90 keV, R = 20 (T-285).
n_D = n_T = (n0 - 2 n_alpha)/2, n_e = n0.  rho_D = sqrt(2 T_i / m_D) / Omega_D.
Scan: harmonics n = 1-4 of Omega_alpha; alpha fraction 0.005 and 0.01; k_par = n (Omega_alpha - Omega_D)/v_thD
times 0.5, 1, 2 (the offset-bridging k_par; 0.54 n /m at 3 T); k_perp rho_D on 13 log points 0.1-10.
Alpha distributions: cold ring at 3.52 MeV, v_par = 0 (upper case for drive); isotropic birth shell (Brysk width at
T_i) with the mirror loss cone; slowing-down 1/(v^3 + v_c^3) below the birth edge with the loss cone.

Readings that are mine (stated in the finding):
  * accessible (D2) = the mode grows (self-excited); a driven but damped mode would have to be launched (T-111).
  * absorbed shares are over the absorbing species D, T, e (positive P_s) at the complex root.
  * damping length = |v_g| / (2 |gamma_abs|), gamma_abs the D + T + e damping rate from the real-omega Hermitian
    eigenvalue (T-346 wave_at form), v_g from the same eigenvalue; power e-fold, so the shorter reading.
  * alpha exit energy (D2) = R/(R-1) * m_alpha v_res^2 / 2 with v_res = (Re omega - n Omega_alpha)/k_par: the
    resonant alpha keeps K_par (pure perpendicular drain, (omega - n Omega)/omega << 1) and leaves at the cone.

Modes (Rule W launcher, CPU slot): run [--pilot]; reslim (rewrite the small JSON from the D-drive full file);
t360 (T-360: the three T-350 plain-tandem rows, registered into HOSTS only in this mode, own cache on D);
t364 (T-364 W2: the same for the x = 2 A7 host, own cache on D).
"""
import argparse
import json
import math
import shutil
import sys
from time import monotonic, process_time

import numpy as np
from scipy.special import erfc

from c17_batches import ROOT, MIRROR, digest, encode

sys.path.insert(0, str(ROOT/"src"))
from opentrap.species import E_CHARGE as E, EPS0, C_LIGHT, make_species  # noqa: E402
from opentrap.disp_em import ElectromagneticDispersion  # noqa: E402
from opentrap.disp_es import DispersionSpecies  # noqa: E402
from opentrap.dist import ColdRingDistribution, GyrotropicGrid  # noqa: E402

HERE = ROOT/"scripts/t356_alpha_waves.py"
OUT = ROOT/"findings/t356_alpha_waves.json"
FULL = MIRROR/"t356"/"t356_alpha_waves_full.json"
CACHE = MIRROR/"t356"/"units"
E_ALPHA = 3.52e6
N0 = 5e19
TI_KEV = 30.
HOSTS = {
    "B3D2_Te24": dict(B=3., Te_keV=24., R=8.33),
    "B3D2_Te30": dict(B=3., Te_keV=30., R=8.33),
    "C2_Te90": dict(B=1.25, Te_keV=90., R=20.),
}
FRACS = (.01, .005)
HARM = (1, 2, 3, 4)
KPAR_MULT = (.5, 1., 2.)
KR = tuple(float(x) for x in np.logspace(-1, 1, 13))
SEEDS = ((-.25, 1e-3), (-.06, 1e-3), (-.015, 1e-3), (-.004, 1e-3), (.004, 1e-3), (.015, 1e-3), (.06, 1e-3),
         (.25, 1e-3), (-.015, -3e-3), (.015, -3e-3))
N_CONT = 6
GROW_TOL = 1e-8                        # gamma / Omega_alpha above this counts as growth
GRID = dict(n_perp=300, n_par=461, vmax=1.15)
LC_WIDTH = .02                         # loss-cone edge width in sin^2(theta)
CPU_CAP_S = 17*60.
M_ALPHA = make_species("alpha", 1.).mass
# T-360 rows: T-350 sweep host, kappa key, archive T_e (keV), Council 19 seat B alpha fraction; 1.25 T, R 20
T360_ROWS = {"PT_P": ("R20_coincident", "0", 41.7568, .023), "PT_S": ("R20_separated", "0.5", 88.6134, .036),
             "PT_F": ("R20_separated", "1", 95.3581, .037)}
T360_DIR = MIRROR/"t360"
# T-364 W2: the x = 2 plain-tandem host of T-350's A7 case (archive path, kappa key, T_e; no seat value)
T364_ROWS = {"A7_x2": ("reflector_ideal/R20_separated/rows", "0", 45., None)}
T350_FULL = MIRROR/"t350"/"t350_plant_ledger_full.json"


# ---------------------------------------------------------------- hosts, species, distributions
def species(host, frac, alpha_T_eV=0.):
    h = HOSTS[host]
    na = frac*N0
    return dict(D=make_species("D", (N0-2*na)/2, T_eV=TI_KEV*1e3), T=make_species("T", (N0-2*na)/2, T_eV=TI_KEV*1e3),
                e=make_species("e", N0, T_eV=h["Te_keV"]*1e3),
                alpha=make_species("alpha", na, T_eV=alpha_T_eV, role="energetic" if alpha_T_eV == 0. else "thermal"))


def scales(host):
    h = HOSTS[host]
    sp = species(host, .01)
    D, T, a = sp["D"], sp["T"], sp["alpha"]
    OmA, OmD, OmT = a.omega_c(h["B"]), D.omega_c(h["B"]), T.omega_c(h["B"])
    vthD = math.sqrt(2*TI_KEV*1e3*E/D.mass)
    return dict(OmA=OmA, OmD=OmD, OmT=OmT, rhoD=vthD/OmD, vthD=vthD, kb1=(OmA-OmD)/vthD,
                vb=math.sqrt(2*E_ALPHA*E/a.mass))


def critical_energy_eV(Te_keV):
    """Stix critical energy for alphas on a 50:50 D-T background (electron and ion drag equal)."""
    s = .5/2.0136+.5/3.0155                       # sum n_j Z_j^2 / (n_e A_j)
    return 14.8*Te_keV*1e3*4.0015*s**(2/3)


def brysk_width(Ti_keV=TI_KEV):
    """sigma_v / v_b of the D-T alpha birth spectrum: sigma_E^2 = 2 m_a E_a T_i / (m_a + m_n)."""
    sE = math.sqrt(2*4.0015*E_ALPHA*Ti_keV*1e3/(4.0015+1.0087))
    return sE/(2*E_ALPHA)


def grid_dist(host, kind, T_eV=None):
    """GyrotropicGrid alpha distribution: 'shell', 'slowing', 'slowing_iso' (Gardner control), 'maxwell'."""
    h = HOSTS[host]
    vb = scales(host)["vb"]
    vp = np.linspace(0., GRID["vmax"]*vb, GRID["n_perp"])
    vz = np.linspace(-GRID["vmax"]*vb, GRID["vmax"]*vb, GRID["n_par"])
    V = np.sqrt(vp[:, None]**2+vz[None, :]**2)
    s2 = np.divide(vp[:, None]**2, V**2, out=np.zeros_like(V), where=V > 0)
    lc = .5*(1+np.tanh((s2-1/h["R"])/LC_WIDTH))
    w = brysk_width()
    if kind == "shell":
        f = np.exp(-.5*((V-vb)/(w*vb))**2)*lc
    elif kind in ("slowing", "slowing_iso"):
        vc = vb*math.sqrt(critical_energy_eV(h["Te_keV"])/E_ALPHA)
        edge = .5*erfc((V-vb)/(math.sqrt(2)*w*vb))
        f = edge/(V**3+vc**3)
        if kind == "slowing":
            f = f*lc
    elif kind == "maxwell":
        vt = math.sqrt(T_eV*E/M_ALPHA)
        f = np.exp(-.5*(V/vt)**2)
    else:
        raise ValueError(kind)
    return GyrotropicGrid(vp, vz, f, label=f"t356_{kind}").normalize_()


def build(host, frac, dist, mode="juttner_1d"):
    """ElectromagneticDispersion for (host, alpha fraction, alpha distribution).  One object per unit, so the
    per-k_perp Bessel / Maxwellian tables of disp_em are cached across omega, k_par and seeds."""
    h = HOSTS[host]
    if dist == "maxwell_Ti":
        sp = species(host, frac, alpha_T_eV=TI_KEV*1e3)
        ents = [DispersionSpecies(sp[s]) for s in ("D", "T", "e", "alpha")]
    else:
        sp = species(host, frac)
        if dist == "ring":
            ad = ColdRingDistribution.from_energy_eV(E_ALPHA, sp["alpha"].mass)
        elif dist == "maxwell_grid":
            ad = grid_dist(host, "maxwell", T_eV=300e3)
        else:
            ad = grid_dist(host, dist)
        ents = [DispersionSpecies(sp[s]) for s in ("D", "T", "e")]+[DispersionSpecies(sp["alpha"], dist=ad)]
    return ElectromagneticDispersion(ents, h["B"], electron_landau_mode=mode)


# ---------------------------------------------------------------- roots and per-root physics
def accept(r, n, OmA):
    w = r.omega/OmA
    return bool(r.converged and math.isfinite(w.real) and w.real > 0 and abs(w.real-n) < .5 and w.imag > -.3)


def root_row(em, r, OmA, n):
    info = em.polarization_and_power(r.omega, r.k_perp, r.k_par)
    P = {k: float(v) for k, v in info["P_over_2WE"].items()}
    absP = {s: max(P.get(s, 0.), 0.) for s in ("D", "T", "e")}
    tot = sum(absP.values())
    return dict(n=n, kperp=r.k_perp, kpar=r.k_par, w=r.omega.real/OmA, g=r.omega.imag/OmA, P=P,
                eta_DT=(absP["D"]+absP["T"])/tot if tot > 0 else None, eta_e=absP["e"]/tot if tot > 0 else None,
                alpha_drives=bool(P.get("alpha", 0.) < 0), sv=r.min_singular_ratio, closure=r.closure_rel_error,
                WB_WE=r.WB_over_WE, long=r.longitudinal_frac)


def dedupe(rows, OmA):
    out = []
    for r in sorted(rows, key=lambda x: -x["g"]):
        if all(abs(complex(r["w"], r["g"])-complex(o["w"], o["g"])) > 1e-7 for o in out):
            out.append(r)
    return out


def column(em, n, kpar, sc, check, solves):
    """Roots near n Omega_alpha along the k_perp grid at fixed k_par: fresh seeds plus continuation."""
    OmA, rhoD = sc["OmA"], sc["rhoD"]
    prev, rows = [], []
    for kr in KR:
        check()
        kp = kr/rhoD
        seeds = [complex(n+d, gi) for d, gi in SEEDS]+[complex(p["w"], p["g"]) for p in prev[:N_CONT]]
        found = []
        for s in seeds:
            solves[0] += 1
            try:
                with np.errstate(all="ignore"):
                    r = em.solve_root(s*OmA, kp, kpar, max_iter=45)
            except (FloatingPointError, ValueError, ZeroDivisionError, np.linalg.LinAlgError):
                continue
            if accept(r, n, OmA):
                found.append(root_row(em, r, OmA, n))
        found = dedupe(found, OmA)
        for f in found:
            f["kr"] = kr
        rows += found
        prev = found
    return rows


def MH(em, w, kp, kz):
    M, Q = em.wave_matrix(complex(w, 0.), kp, kz)
    return .5*(M+M.conj().T), Q


def wave_at(em, w, kp, kz):
    """T-346 form at real omega: eigenvalue lambda of the Hermitian part nearest zero, per-species
    gamma_s = -Im(e^H Q_s e)/(d lambda/d omega), group velocity -grad_k lambda / (d lambda/d omega)."""
    H, Q = MH(em, w, kp, kz)
    ev, vec = np.linalg.eigh(H)
    i = int(np.argmin(np.abs(ev)))
    e = vec[:, i]

    def lam(ww, a, b):
        return float(np.vdot(e, MH(em, ww, a, b)[0] @ e).real)
    dk, dz, dw = 1e-4*kp, 1e-4*max(abs(kz), 1e-3), 1e-6*w
    dl_dkp = (lam(w, kp+dk, kz)-lam(w, kp-dk, kz))/(2*dk)
    dl_dkz = (lam(w, kp, kz+dz)-lam(w, kp, kz-dz))/(2*dz)
    dl_dw = (lam(w+dw, kp, kz)-lam(w-dw, kp, kz))/(2*dw)
    im_q = {nm: float(np.vdot(e, Qs @ e).imag) for nm, Qs in Q.items()}
    g_s = {nm: -v/dl_dw for nm, v in im_q.items()}
    vg = (-dl_dkp/dl_dw, -dl_dkz/dl_dw)
    return dict(g_s=g_s, vg_perp=vg[0], vg_par=vg[1], vg=math.hypot(*vg), energy_sign=float(np.sign(w*dl_dw)),
                resid=float(np.min(np.abs(ev))/np.max(np.abs(ev))))


def complex_vg(em, row, OmA):
    """d omega / d k from re-solved complex roots (cross-check of the real-omega group velocity)."""
    w0 = complex(row["w"], row["g"])*OmA
    kp, kz = row["kperp"], row["kpar"]
    out = []
    for a, b, d in ((kp*(1+1e-3), kz, kp*1e-3), (kp, kz*(1+1e-3), kz*1e-3)):
        with np.errstate(all="ignore"):
            r1 = em.solve_root(w0, a, b, max_iter=45)
            r0 = em.solve_root(w0, 2*kp-a if a != kp else a, 2*kz-b if b != kz else b, max_iter=45)
        out.append(((r1.omega-r0.omega)/(2*d)).real if (r1.converged and r0.converged) else float("nan"))
    return dict(vg_perp=out[0], vg_par=out[1], vg=math.hypot(*out))


def diss_split(em, row, OmA):
    """Dissipated power by species at the real frequency Re omega with the complex root's own eigenvector:
    P_s = Re omega * Im(e^H Q_s e) (> 0 absorbs).  Unlike the complex-root work it carries no reactive
    (sloshing) energy growth, so its D, T, e split is the absorbed-power split the marks ask for."""
    w = complex(row["w"], row["g"])*OmA
    e = em.polarization_and_power(w, row["kperp"], row["kpar"])["e_hat"]
    _, Q = em.wave_matrix(complex(w.real, 0.), row["kperp"], row["kpar"])
    P = {nm: w.real*float(np.vdot(e, Qs @ e).imag) for nm, Qs in Q.items()}
    ab = {s: max(P.get(s, 0.), 0.) for s in ("D", "T", "e")}
    tot = sum(ab.values())
    return dict(P=P, eta_DT=(ab["D"]+ab["T"])/tot if tot > 0 else None, eta_e=ab["e"]/tot if tot > 0 else None,
                alpha_kinetic_drive=bool(P.get("alpha", 0.) < 0))


def physics(em, row, host, sc):
    """Dissipated split, damping length, exit energy and convective gain for one root.  The real-omega
    (T-346) damping length is kept only where that reading is valid: Hermitian residual < 1e-3, positive wave
    energy and, for a growing root, its group velocity within 30% of d omega/d k from the complex roots.
    Otherwise the root is labelled reactive (the cold-ring coupling) and has no damping length."""
    h = HOSTS[host]
    OmA = sc["OmA"]
    w = row["w"]*OmA
    out = dict(diss=diss_split(em, row, OmA))
    wa = wave_at(em, w, row["kperp"], row["kpar"])
    g_abs = sum(wa["g_s"].get(s, 0.) for s in ("D", "T", "e"))
    n = int(round(row["w"]))
    v_res = (w-n*OmA)/row["kpar"]
    out.update(g_abs_over_OmA=g_abs/OmA, g_pert_over_OmA=sum(wa["g_s"].values())/OmA, vg_herm=wa["vg"],
               vg_perp=wa["vg_perp"], vg_par=wa["vg_par"], energy_sign=wa["energy_sign"], herm_resid=wa["resid"],
               v_res=v_res, E_exit_MeV=h["R"]/(h["R"]-1)*.5*M_ALPHA*v_res**2/E/1e6)
    kinetic = bool(wa["resid"] < 1e-3 and wa["energy_sign"] > 0)
    vg = wa["vg"]
    if row["g"] > GROW_TOL:
        cv = complex_vg(em, row, OmA)
        out["vg_complex"] = cv
        if math.isfinite(cv["vg"]) and cv["vg"] > 0:
            kinetic = kinetic and abs(wa["vg"]/cv["vg"]-1) < .3
            vg = cv["vg"]
        out["gain_per_m"] = 2*row["g"]*OmA/vg if vg > 0 else float("inf")         # power e-folds per metre
        out["L_gain10"] = math.log(10)/out["gain_per_m"] if out["gain_per_m"] > 0 else float("inf")
    out["kinetic"] = kinetic
    out["vg"] = vg
    out["L_damp"] = (wa["vg"]/(2*abs(g_abs)) if g_abs < 0 else float("inf")) if kinetic else None
    return out


# ---------------------------------------------------------------- gates
def qin_fisch_gate():
    """Qin & Fisch (2026) LAPD alpha-ring IBW instability, as tests/test_disp_em.py, plus physical c."""
    B0 = .05
    sp_p = make_species("p", 1e17, T_eV=5., mass_mode="integer")
    sp_a = make_species("alpha", 2e15, T_eV=0., mass_mode="integer", role="energetic")
    sp_e = make_species("e", 1e17+4e15, T_eV=10., mass_mode="integer", role="cold_electron")
    ring = ColdRingDistribution.from_energy_eV(24e3, sp_a.mass)
    em = ElectromagneticDispersion([DispersionSpecies(sp_p), DispersionSpecies(sp_e),
                                    DispersionSpecies(sp_a, dist=ring)], B0, electron_landau_mode="nonrel")
    Om = sp_p.omega_c(B0)
    r = em.solve_root(complex(1.498*Om, 1.3e-3*Om), 252.7, 0., c_light=1e4*C_LIGHT, sv_tol=1e-11)
    rc = em.solve_root(complex(1.498*Om, 1.3e-3*Om), 252.7, 0., sv_tol=1e-10)
    ref = complex(1.498325, 1.328365e-3)
    w = r.omega/Om
    return dict(ref="Qin & Fisch 2026 (arXiv 2609.07732) LAPD: B 0.05 T, p 1e17 at 5 eV, alpha ring 2e15 at 24 keV",
                w=[w.real, w.imag], w_ref=[ref.real, ref.imag], share_p=r.shares_Lalpha.get("p"),
                w_phys_c=[(rc.omega/Om).real, (rc.omega/Om).imag], conv=[r.converged, rc.converged],
                ok=bool(r.converged and abs(w-ref) < 3e-6 and w.imag > 0 and rc.converged and rc.omega.imag > 0))


def cold_limit_gate(host="B3D2_Te30"):
    """1 eV D, T, e and alpha: hot S and D against cold Stix S and D within 1%, away from every pole."""
    h = HOSTS[host]
    sp = species(host, .01)
    cold = {k: make_species(k, v.density, T_eV=1.) for k, v in sp.items()}
    em = ElectromagneticDispersion([DispersionSpecies(cold[s]) for s in ("D", "T", "e", "alpha")], h["B"],
                                   electron_landau_mode="nonrel")
    OmD = sp["D"].omega_c(h["B"])
    rows = []
    for q in (.8, 1.2, 1.6, 2.5, 3.5):
        w = q*OmD
        M, _ = em.wave_matrix(complex(w, 0.), 1e-3, 0.)
        S, Dd = 1., 0.
        for s in cold.values():
            qs = s.Z*E
            wp2 = s.density*qs*qs/(EPS0*s.mass)
            Om = qs*h["B"]/s.mass
            S -= wp2/(w*w-Om*Om)
            Dd += Om*wp2/(w*(w*w-Om*Om))
        rows.append(dict(q=q, S_rel=abs(M[0, 0].real/S-1), D_rel=abs((1j*M[0, 1]).real/Dd-1)))
    return dict(rows=rows, ok=all(r["S_rel"] < .01 and r["D_rel"] < .01 for r in rows))


def hand_numbers():
    sc = scales("B3D2_Te30")
    R = HOSTS["B3D2_Te30"]["R"]
    give = E_ALPHA*(2/3-1/(3*(R-1)))/1e6
    return dict(OmA_over_OmD=sc["OmA"]/sc["OmD"], twoOmA_over_3OmT=2*sc["OmA"]/(3*sc["OmT"]),
                kpar_bridge_per_n=sc["kb1"], kpar_bridge_C2=scales("C2_Te90")["kb1"],
                rhoD_3T=sc["rhoD"], rhoD_C2=scales("C2_Te90")["rhoD"],
                B3_wave_MeV=give, B3_wave_frac=give/3.52, B3_exit_MeV=3.52-give,
                B3_He_MW=596.6*(3.52-give)/3.52, Ec_keV={k: critical_energy_eV(v["Te_keV"])/1e3 for k, v in HOSTS.items()},
                brysk_sigma_v=brysk_width(),
                C2_isotropic_wave_frac=2/3-1/(3*(HOSTS["C2_Te90"]["R"]-1)),
                D2_isotropic_exit_ge_04=1-math.sqrt(.4*(R-1)/R/3.52))


# ---------------------------------------------------------------- run
def units():
    """(host, dist, frac, n) in priority order: the Maxwellian gate first, then ring, slowing-down, shell, then
    the grid-path controls on the 3 T T_e 30 host."""
    out = []
    for host in HOSTS:
        out += [(host, "maxwell_Ti", .01, n) for n in HARM]
    for dist in ("ring", "slowing", "shell"):
        for frac in FRACS:
            for host in HOSTS:
                out += [(host, dist, frac, n) for n in HARM]
    out += [("B3D2_Te30", d, .01, n) for d in ("slowing_iso", "maxwell_grid") for n in HARM]
    return out


def ukey(u):
    return f"{u[0]}_{u[1]}_f{u[2]:g}_n{u[3]}"


def code_identity():
    return digest(HERE.read_bytes()+(ROOT/"src/opentrap/disp_em.py").read_bytes())[:16]


def run_unit(u, check):
    host, dist, frac, n = u
    sc = scales(host)
    em = build(host, frac, dist)
    solves = [0]
    t0 = process_time()
    rows = []
    for m in KPAR_MULT:
        rows += column(em, n, m*n*sc["kb1"], sc, check, solves)
    # physics for growing roots and for the five best alpha-driven fuel absorbers
    grow = [r for r in rows if r["g"] > GROW_TOL]
    fuel = sorted([r for r in rows if r["alpha_drives"] and r["eta_DT"] is not None and r not in grow],
                  key=lambda r: -r["eta_DT"])[:5]
    for r in grow+fuel:
        try:
            r["phys"] = physics(em, r, host, sc)
        except (FloatingPointError, ValueError, ZeroDivisionError, np.linalg.LinAlgError) as ex:
            r["phys"] = dict(error=str(ex))
    if (host == "C2_Te90" or host in T360_ROWS or host in T364_ROWS) and grow:
        # the hot-electron correction against the non-relativistic electron Landau term with a c cut-off
        em2 = build(host, frac, dist, mode="cutoff_c")
        for r in sorted(grow, key=lambda x: -x["g"])[:4]:
            try:
                with np.errstate(all="ignore"):
                    r2 = em2.solve_root(complex(r["w"], r["g"])*sc["OmA"], r["kperp"], r["kpar"], max_iter=45)
                if r2.converged:
                    rr = root_row(em2, r2, sc["OmA"], n)
                    r["cutoff_c"] = dict(w=rr["w"], g=rr["g"], diss=diss_split(em2, rr, sc["OmA"]))
            except (FloatingPointError, ValueError, ZeroDivisionError, np.linalg.LinAlgError) as ex:
                r["cutoff_c"] = dict(error=str(ex))
    return dict(unit=ukey(u), host=host, dist=dist, frac=frac, n=n, solves=solves[0], cpu_s=process_time()-t0,
                n_roots=len(rows), n_grow=len(grow), gmax=max([r["g"] for r in rows] or [None]) if rows else None,
                rows=rows)


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return float(x) if math.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def mode_run(args, t360=None, tag="t360"):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    pause = PauseRequest()
    us = units() if t360 is None else t360_units(t360)
    cache, test = (CACHE, "T-356") if t360 is None else (MIRROR/tag/"units", "T-"+tag[1:])
    if args.pilot:
        us = [("B3D2_Te30", "ring", .01, 1), ("B3D2_Te30", "shell", .01, 2)]
    keys = [ukey(u) for u in us]
    rep = RunReporter(title=f"{test} alpha cyclotron waves", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{test}:{cache}", workers=1, workers_max=1)
    rep.plan([Phase("Gates", keys=["qin_fisch", "cold"], weights_quality="prior"),
              Phase("Units", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    cache.mkdir(parents=True, exist_ok=True)
    ident = code_identity()
    t0, c0 = monotonic(), process_time()
    doc = dict(test=test, identity=ident, hand=hand_numbers() if t360 is None else t360, grid=GRID, kr=KR, seeds=SEEDS, gates={}, units={},
               skipped=[])
    try:
        rep.unit_started("Gates", "qin_fisch")
        doc["gates"]["qin_fisch"] = qin_fisch_gate()
        rep.unit_done("Gates", "qin_fisch")
        rep.unit_started("Gates", "cold")
        doc["gates"]["cold_limit"] = cold_limit_gate("B3D2_Te30" if t360 is None else "PT_S" if tag == "t360" else next(iter(t360)))
        rep.unit_done("Gates", "cold")
        print("gates", json.dumps(clean(doc["gates"]))[:600], flush=True)
        for u, key in zip(us, keys):
            p = cache/f"{key}.json"
            if p.exists() and not args.pilot:
                d = json.loads(p.read_bytes())
                if d.get("identity") == ident:
                    doc["units"][key] = d
                    rep.unit_done("Units", key)
                    continue
            if process_time()-c0 > (CPU_CAP_S if t360 is None else 14*60. if tag == "t360" else 8*60.):
                doc["skipped"].append(key)
                continue
            check()
            rep.unit_started("Units", key)
            d = clean(run_unit(u, check))
            d["identity"] = ident
            if not args.pilot:
                p.write_bytes(encode(d))
            doc["units"][key] = d
            rep.unit_done("Units", key)
            print(key, f"solves {d['solves']} cpu {d['cpu_s']:.1f}s roots {d['n_roots']} grow {d['n_grow']} "
                  f"gmax {d['gmax']}", flush=True)
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    doc["seconds"] = monotonic()-t0
    doc["cpu_seconds"] = process_time()-c0
    if args.pilot:
        print("pilot cpu", doc["cpu_seconds"], flush=True)
        rep.close("finished", "pilot")
        return 0
    if t360 is not None:
        doc["summary"] = t360_summary(doc)
        (MIRROR/tag/f"{tag}_waves_full.json").write_bytes(encode(clean(doc)))
        print("summary", json.dumps(clean(doc["summary"]))[:3000], flush=True)
        rep.close("finished", "")
        return 0
    doc["summary"] = summarise(doc)
    FULL.parent.mkdir(parents=True, exist_ok=True)
    FULL.write_bytes(encode(clean(doc)))
    OUT.write_bytes(encode(clean(slim(doc))))
    shutil.copy2(OUT, FULL.parent/OUT.name)
    rep.close("finished", "")
    return 0


# ---------------------------------------------------------------- summary
def best(rows, key):
    rows = [r for r in rows if key(r) is not None]
    return max(rows, key=key) if rows else None


def brief(r):
    if r is None:
        return None
    ph = r.get("phys") or {}
    di = ph.get("diss") or {}
    return dict(w=r["w"], g=r["g"], kr=r.get("kr"), kpar=r["kpar"], work_eta_DT=r["eta_DT"], work_eta_e=r["eta_e"],
                eta_DT=di.get("eta_DT"), eta_e=di.get("eta_e"), P_work=r["P"], P_diss=di.get("P"),
                alpha_kinetic_drive=di.get("alpha_kinetic_drive"), WB_WE=r["WB_WE"], long=r["long"],
                kinetic=ph.get("kinetic"), L_damp=ph.get("L_damp"), E_exit_MeV=ph.get("E_exit_MeV"), vg=ph.get("vg"),
                vg_herm=ph.get("vg_herm"), vg_complex=(ph.get("vg_complex") or {}).get("vg"),
                L_gain10=ph.get("L_gain10"), g_abs=ph.get("g_abs_over_OmA"), g_pert=ph.get("g_pert_over_OmA"),
                energy_sign=ph.get("energy_sign"), cutoff_c=r.get("cutoff_c"))


def deta(r, k):
    return ((r.get("phys") or {}).get("diss") or {}).get(k)


def d2_pass(r):
    ph = r.get("phys") or {}
    return bool(r["g"] > GROW_TOL and deta(r, "eta_DT") is not None and deta(r, "eta_DT") >= .5
                and deta(r, "eta_e") <= .3 and (ph.get("L_damp") or 0) >= .14 and (ph.get("E_exit_MeV") or 0) >= .4)


def c2_pass(r):
    ph = r.get("phys") or {}
    return bool(deta(r, "eta_e") is not None and deta(r, "eta_e") >= .75 and
                (r["g"] >= 1e-3 or (r["g"] > GROW_TOL and (ph.get("L_gain10") or math.inf) <= 10.)))


def summarise(doc):
    U = doc["units"]
    s = {}
    allrows = [(d, r) for d in U.values() for r in d["rows"]]
    sv = [r["sv"] for _, r in allrows]
    cl = [r["closure"] for _, r in allrows if r["closure"] is not None and abs(r["g"]) > GROW_TOL]
    s["residuals"] = dict(n_roots=len(allrows), sv_max=max(sv) if sv else None, closure_max=max(cl) if cl else None,
                          closure_p99=float(np.percentile(cl, 99)) if cl else None)
    mg = {}
    for d in U.values():
        if d["dist"] in ("maxwell_Ti", "maxwell_grid", "slowing_iso"):
            k = f"{d['host']}_{d['dist']}"
            g = max([r["g"] for r in d["rows"]] or [-math.inf])
            mg[k] = dict(gmax=max(mg.get(k, {}).get("gmax", -math.inf), g),
                         roots=mg.get(k, {}).get("roots", 0)+d["n_roots"])
    for v in mg.values():
        v["ok"] = bool(v["gmax"] <= GROW_TOL)
    s["maxwellian_gate"] = mg
    tab = []
    for d in U.values():
        rows = d["rows"]
        grow = [r for r in rows if r["g"] > GROW_TOL]
        tab.append(dict(unit=d["unit"], host=d["host"], dist=d["dist"], frac=d["frac"], n=d["n"],
                        n_roots=d["n_roots"], n_grow=len(grow), best_growth=brief(best(rows, lambda r: r["g"])),
                        best_fuel_growing=brief(best(grow, lambda r: deta(r, "eta_DT"))),
                        best_e_growing=brief(best(grow, lambda r: deta(r, "eta_e"))),
                        best_fuel_driven=brief(best([r for r in rows if r["alpha_drives"] and r not in grow],
                                                    lambda r: deta(r, "eta_DT"))),
                        growing=[brief(r) for r in sorted(grow, key=lambda x: -x["g"])[:6]],
                        d2_pass=[brief(r) for r in rows if d2_pass(r)][:3],
                        c2_pass=[brief(r) for r in rows if c2_pass(r)][:3]))
    s["table"] = tab
    main = [t for t in tab if t["dist"] in ("ring", "shell", "slowing")]
    s["B3"] = {dist: dict(any_growth=any(t["n_grow"] > 0 for t in main if t["dist"] == dist and t["host"] != "C2_Te90"),
                          harmonics=sorted({t["n"] for t in main if t["dist"] == dist and t["n_grow"] > 0
                                            and t["host"] != "C2_Te90"}))
               for dist in ("ring", "shell", "slowing")}
    s["D2_pass"] = any(t["d2_pass"] for t in main if t["host"] != "C2_Te90")
    s["C2_pass_wave"] = any(t["c2_pass"] for t in main if t["host"] == "C2_Te90")
    return s


SLIM_KEYS = ("w", "g", "kr", "kpar", "eta_DT", "eta_e", "kinetic", "L_damp", "E_exit_MeV", "vg", "L_gain10")


def tiny(b):
    if b is None:
        return None
    out = {k: b.get(k) for k in SLIM_KEYS}
    pd = b.get("P_diss") or {}
    if pd.get("alpha") or (b.get("P_work") or {}).get("alpha"):
        drive = abs((b.get("P_work") or {}).get("alpha") or 0.)
        out["fuel_over_drive"] = (max(pd.get("D", 0.), 0.)+max(pd.get("T", 0.), 0.))/drive if drive else None
    if b.get("cutoff_c"):
        out["cutoff_c_eta_e"] = (b["cutoff_c"].get("diss") or {}).get("eta_e")
    return out


def slim(doc):
    """Small committed JSON: gates, hand numbers, residuals, flags and the best modes per unit."""
    out = {k: v for k, v in doc.items() if k not in ("units", "summary")}
    s = doc["summary"]
    out["summary"] = {k: v for k, v in s.items() if k != "table"}
    out["units"] = {t["unit"]: dict(n_roots=t["n_roots"], n_grow=t["n_grow"], best_growth=tiny(t["best_growth"]),
                                    best_fuel_growing=tiny(t["best_fuel_growing"]),
                                    best_e_growing=tiny(t["best_e_growing"]),
                                    n_d2_pass=len(t["d2_pass"]), d2_first=tiny((t["d2_pass"] or [None])[0]),
                                    n_c2_pass=len(t["c2_pass"]), c2_first=tiny((t["c2_pass"] or [None])[0]),
                                    cpu_s=doc["units"][t["unit"]]["cpu_s"])
                    for t in s["table"]}
    return out


# ---------------------------------------------------------------- T-360 rows
def t360_register(rows=None):
    HOSTS.update({h: dict(B=1.25, Te_keV=r[2], R=20.) for h, r in (T360_ROWS if rows is None else rows).items()})


def t360_fractions(rows=None):
    """Alpha fraction per row: T-350's fast-alpha pressure proxy (t350_plant_ledger.ledger p_fast, checked against
    the stored beta_c) over (2/3) <E> of this script's loss-cone slowing-down grid.  Seat B's value is used unless
    mine differs by more than 10%."""
    import t350_plant_ledger as PL
    rows = T360_ROWS if rows is None else rows
    t360_register(rows)
    full = json.loads(T350_FULL.read_bytes())
    m, out = PL.machine(), {}
    for h, (src, k, te0, fB) in rows.items():
        node = full["sweep"][src] if "/" not in src else full
        for q in (src.split("/") if "/" in src else ()):
            node = node[q]
        r = node[k]
        te, x = r["T_e"], r["x"]
        assert abs(te-te0) < 1e-3, (h, te)
        ceil = math.sqrt(1-(1-2*x*m["T_i"]/3520.)/m["R"])
        H = m["D"]*((3520.+m["share"])*PL.F_G0*ceil/PL.RET0-45.*PL.P_H0*ceil/PL.RET0)
        p = .134e6*(te/30.)**1.5*(PL.h0(te)/.636)*(H/486.)*(PL.V0/m["V"])*(PL.N0/m["n"])
        p_beta = r["beta_c"]/(1-r["beta_c"])*m["b_c"]**2/(2*PL.MU0)-m["n"]*PL.KEV*(m["T_i"]+te)
        g = grid_dist(h, "slowing")
        wt = g.f*g.v_perp[:, None]
        Em = float((wt*(g.v_perp[:, None]**2+g.v_par[None, :]**2)).sum()/wt.sum())*.5*M_ALPHA/E/1e3
        a3, s = (critical_energy_eV(te)/E_ALPHA)**1.5, np.linspace(0., 1., 20001)
        Eiso = 3520.*(.5-a3*np.trapezoid(s/(s**3+a3), s))/(math.log(1+1/a3)/3)
        f = 1.5*p/(Em*PL.KEV*m["n"])
        out[h] = dict(src=src, kappa=k, T_e=te, x=x, ePhi_keV=x*m["T_i"], n0=m["n"], p_fast_MPa=p/1e6,
                      p_fast_from_beta_MPa=p_beta/1e6, E_mean_keV=Em, E_mean_iso_keV=Eiso, frac_mine=f, frac_B=fB,
                      frac_iso=1.5*p/(Eiso*PL.KEV*m["n"]),
                      frac_used=fB if fB is not None and abs(f/fB-1) <= .1 else f)
    return out


def t360_units(fr):
    return [(h, d, fr[h]["frac_used"], n) for d in ("slowing", "maxwell_Ti", "slowing_iso") for h in fr
            for n in HARM]


def t360_summary(doc):
    """Per row: controls, gate marks over every root, the growing slowing-down roots and seat B's marks."""
    out = {}
    for h in doc["hand"]:
        U = [d for d in doc["units"].values() if d["host"] == h]
        allr = [r for d in U for r in d["rows"]]
        grow = []
        for d in U:
            if d["dist"] != "slowing":
                continue
            for r in d["rows"]:
                if r["g"] <= GROW_TOL:
                    continue
                ph = r.get("phys") or {}
                ds, vc = ph.get("diss") or {}, ph.get("vg_complex") or {}
                grow.append(dict(n=r["n"], w=r["w"], g=r["g"], kr=r["kr"], kpar=r["kpar"], eta_e=ds.get("eta_e"),
                                 eta_DT=ds.get("eta_DT"), drive=ds.get("alpha_kinetic_drive"), kinetic=ph.get("kinetic"),
                                 vg_perp=vc.get("vg_perp", ph.get("vg_perp")), vg_par=vc.get("vg_par", ph.get("vg_par")),
                                 L_gain10=ph.get("L_gain10"), sv=r["sv"], closure=r["closure"],
                                 g_cutoff_c=(r.get("cutoff_c") or {}).get("g")))
        grow.sort(key=lambda r: -r["g"])
        ok = [r for r in grow if r["kinetic"] and r["drive"]]
        el = [r for r in ok if (r["eta_e"] or 0) >= .75]
        out[h] = dict(controls={dist: sum(d["n_grow"] for d in U if d["dist"] == dist)
                                for dist in ("maxwell_Ti", "slowing_iso")},
                      sv_max=max(r["sv"] for r in allr), closure_max=max(r["closure"] for r in allr),
                      n_grow=len(grow), n_kinetic_driven=len(ok), n_electron=len(el), grow=grow,
                      B_pass=any((r["L_gain10"] or 1e30) <= 50 or r["g"] >= 1e-3 for r in el),
                      B_kill=all((r["L_gain10"] or 1e30) >= 100 and r["g"] < 1e-4 for r in el))
    return out


def mode_reslim():
    doc = json.loads(FULL.read_bytes())
    OUT.write_bytes(encode(clean(slim(doc))))
    shutil.copy2(OUT, FULL.parent/OUT.name)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run", "reslim", "t360", "t364"))
    ap.add_argument("--pilot", action="store_true")
    a = ap.parse_args()
    if a.mode == "t364":
        return mode_run(a, t360_fractions(T364_ROWS), "t364")
    return mode_reslim() if a.mode == "reslim" else mode_run(a, t360_fractions() if a.mode == "t360" else None)


if __name__ == "__main__":
    sys.exit(main())
