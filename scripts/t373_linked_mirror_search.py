"""T-373: a linked-mirror field of our own (D56; spec notes/t372_qiu_without_field_data.md section 2).

Stage A (section 2.1, first row of 2.2): a bounded family of racetrack linked mirrors. Planar axis, two straights of
4.8 and two semicircular bends of radius 1.2 (compact units, a0 = 0.2; lengths x k so the target tube holds
159.25 m^3), period two by a proper pi rotation about the vertical. Target on axis: flat straight centres, ln(B/Bmin)
rising 0 -> ln R over the last fraction h of each straight end with H(t) = 10t^3 - 15t^4 + 6t^5, bends
B/Bmin = R[1 - d sin^2(pi u)]. Bend shaping: xi = xi0 W(u), W(u) = H(min(1, u/.2, (1-u)/.2)), ellipse axes rotated by
Delta/2 with Delta' ~ W^2 scaled so 2 int xi^2 Delta'/(1+xi^2) du = 2 pi iota*, target X = A[cos th + delta W cos 2th],
Y = D sin th, A/D = (1+xi)/(1-xi), AD = a0^2 Bmin/B. Coils: 16 circular loops per straight, 12 shaped loops per bend
(interval centres) on the target enlarged by the start offset (0.20 m wall + 1.10 m, physical), bend geometry
variables (stand-off and ellipticity scales, centre shift, axial warp) ramped with W. 28 paired nonnegative currents
by regularised least squares on 64 axis stations and 64 x 16 target samples over one half circuit (exact by the pi
symmetry). 32 seeds (8 per R in 3, 4, 6, 8: the named seed with both signs of delta = .25, six scrambled-Sobol
points with alternating delta sign), then at most 48 bounded coordinate trials on the best two. Biot-Savart:
T-370 Coils (the T-261 sum), 64 segments in the search, finalists verified at 128 and 256.

Stage B (section 2.2 second row and the B. paragraphs): the real vacuum tube of the promoted fits. See the stage B
section below.

Run (Rule W): .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name t373_A --expect-seconds N
  --log logs/t373/A.txt -- scripts/t373_linked_mirror_search.py A > /dev/null 2>&1
"""
import argparse
import json
import sys
from math import pi, sqrt, log
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import nnls
from scipy.spatial import cKDTree
from scipy.special import ellipk, ellipe
from scipy.stats import qmc

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t370_w7x_field as fa  # noqa: E402  (T-370 Coils: the T-261 Biot-Savart sum)
from c17_batches import ROOT, MIRROR, digest  # noqa: E402

LOGD = ROOT/"logs"/"t373"
BACKUP = MIRROR/"t373"
FINDING = ROOT/"findings"/"t373_linked_mirror_search.json"
STATE_A = LOGD/"stageA.json"

LS, RB, A0 = 4.8, 1.2, 0.2                 # compact straight length, bend radius, a0 (m at k = 1)
L0 = 2*LS+2*pi*RB                          # 17.14 m
V_TARGET = 159.2468463997253               # m^3
WALL, GAP, START = 0.20, 1.0, 1.10         # plasma-wall, wall-filament, start offset beyond the wall (m)
SEP_MIN, CURV_MIN = 0.40, 0.30             # coil separation and curvature radius (m)
NS, NB = 16, 12
NPAIR = NS+NB
MU0 = 4e-7*pi
K_SIZES = (1.0, 1.5, 2.0, 2.52)
AREA_MIN = 801.0                           # m^2 after the wall offset (3 MW/m^2 mean)
MARKS = dict(axis_rms=0.05, normal_rms=0.01, peak=0.04, R_lo=2.8, R_hi=8.2)
BOX = dict(h=(.20, .40), d=(0., .06), xi0=(.28, .48), iota=(.12, .26), delta=(-.30, .30), so=(.8, 1.2), se=(.8, 1.2),
           cs=(-.15, .15), c2=(-.2, .2), s2=(-.2, .2), c3=(-.2, .2))
STEPS = dict(xi0=.04, iota=.03, delta=.10, h=.05, d=.02, so=.10, se=.10, cs=.05, c2=.10, s2=.10, c3=.10)
DEFAULT_GEOM = dict(so=1., se=1., cs=0., c2=0., s2=0., c3=0.)
# ruling extension: second harmonic on the transition coils at the entry join (straight -> bend) and exit join
JOIN_KEYS = ("jic", "jis", "joc", "jos")
JOIN_W = 0.4                               # Gaussian width of the join weight (compact m; about one loop spacing)
BOX.update({k: (-.3, .3) for k in JOIN_KEYS})
STEPS.update({k: .10 for k in JOIN_KEYS})
N_STATIONS, N_THETA = 64, 16


# ---------------------------------------------------------------- target
def Hs(t):
    t = np.clip(t, 0., 1.)
    return t*t*t*(10-15*t+6*t*t)


def Wb(u):
    return Hs(np.minimum(1., np.minimum(np.asarray(u)/.2, (1-np.asarray(u))/.2)))


def spectral_theta(S):
    """d/dtheta along axis 1 (uniform periodic samples), spectrally: the origin is far from the tube, so
    r.n in the divergence-theorem volume cancels heavily and needs accurate derivatives."""
    n = S.shape[1]
    m = np.fft.fftfreq(n, 1/n)
    return np.fft.ifft(1j*m[None, :, None]*np.fft.fft(S, axis=1), axis=1).real


class Target:
    """Axis, |B| on axis, bend shaping and the target surface for one parameter set (compact units, Bmin = 1)."""

    def __init__(self, P):
        self.P = dict(P)
        u = np.linspace(0, 1, 4001)
        W = Wb(u)
        xi = P["xi0"]*W
        f = xi*xi/(1+xi*xi)*W*W
        I = np.sum((f[1:]+f[:-1])/2*np.diff(u))
        c = pi*P["iota"]/I if I > 0 else 0.                 # Delta' = c W^2 per unit u, per bend (no shaping: none)
        cumW2 = np.concatenate([[0.], np.cumsum((W[1:]**2+W[:-1]**2)/2*np.diff(u))])
        self.delta_total = c*cumW2[-1]
        self.iota_capped = False
        if self.delta_total > 2*pi:                         # cap the Delta advance at 2 pi per bend
            c *= 2*pi/self.delta_total
            self.delta_total = 2*pi
            self.iota_capped = True
        self.iota_eff = c*I/pi
        self._u, self._D = u, c*cumW2

    def seg(self, l):
        """Segment data for arc length l (array): half index, kind (0 straight, 1 bend), local coordinate."""
        l = np.mod(np.asarray(l, float), L0)
        half = (l >= L0/2).astype(int)
        lh = l-half*L0/2
        bend = lh >= LS
        loc = np.where(bend, (lh-LS)/(pi*RB), lh/LS)
        return half, bend, loc

    def frame(self, l):
        """Position, tangent, outward in-plane normal eR (z is the other transverse axis)."""
        half, bend, loc = self.seg(l)
        phi = -pi/2+pi*loc
        p = np.where(bend[:, None], np.stack([LS/2+RB*np.cos(phi), RB*np.sin(phi), 0*phi], 1),
                     np.stack([-LS/2+LS*loc, -RB+0*loc, 0*loc], 1))
        t = np.where(bend[:, None], np.stack([-np.sin(phi), np.cos(phi), 0*phi], 1),
                     np.stack([1+0*loc, 0*loc, 0*loc], 1))
        sg = np.where(half == 1, -1., 1.)[:, None]                # pi rotation about z for the second half
        p = np.where(sg > 0, p, p*[-1, -1, 1])
        t = np.where(sg > 0, t, t*[-1, -1, 1])
        eR = np.stack([t[:, 1], -t[:, 0], 0*t[:, 0]], 1)
        return p, t, eR

    def B0(self, l):
        half, bend, loc = self.seg(l)
        P = self.P
        h = P["h"]
        tt = np.maximum((loc-(1-h))/h, (h-loc)/h)
        Bs = np.exp(Hs(tt)*log(P["R"]))
        Bb = P["R"]*(1-P["d"]*np.sin(pi*loc)**2)
        return np.where(bend, Bb, Bs)

    def shape(self, l):
        """xi, Delta, W at arc length l (zero on the straights)."""
        half, bend, loc = self.seg(l)
        W = np.where(bend, Wb(loc), 0.)
        D = np.where(bend, np.interp(loc, self._u, self._D), 0.)
        return self.P["xi0"]*W, D, W

    def section(self, l, th, off=0., coil=None):
        """Points of the target section (off = 0) or of a coil (off = offset, coil = geometry dict) at stations l
        (array) and angles th (array): shape (len(l), len(th), 3)."""
        l = np.atleast_1d(l)
        p, t, eR = self.frame(l)
        xi, Dl, W = self.shape(l)
        a = A0/np.sqrt(self.B0(l))
        g = DEFAULT_GEOM if coil is None else coil
        xic = xi*(1+(g["se"]-1)*W)
        A = a*np.sqrt((1+xic)/(1-xic))
        D = a*np.sqrt((1-xic)/(1+xic))
        o = off*(1+(g["so"]-1)*W)
        Ae, De = A+o, D+o
        At = a*np.sqrt((1+xi)/(1-xi))                         # triangular displacement unchanged by the offset
        c, s = np.cos(th)[None], np.sin(th)[None]
        X = Ae[:, None]*c+(At*self.P["delta"]*W)[:, None]*np.cos(2*th)[None]
        Y = De[:, None]*s
        if any(g.get(q, 0.) for q in JOIN_KEYS):           # join extension: coils only
            lh = np.mod(l, L0/2)
            Ji = np.exp(-((lh-LS)/JOIN_W)**2)
            Jo = np.exp(-(np.minimum(lh, abs(lh-(LS+pi*RB)))/JOIN_W)**2)
            F = 1+Ji[:, None]*(g.get("jic", 0.)*np.cos(2*th)+g.get("jis", 0.)*np.sin(2*th))[None] \
                + Jo[:, None]*(g.get("joc", 0.)*np.cos(2*th)+g.get("jos", 0.)*np.sin(2*th))[None]
            X, Y = X*F, Y*F
        X = X+(g["cs"]*A0*W)[:, None]
        al = (Dl/2)[:, None]
        Xr, Yr = X*np.cos(al)-Y*np.sin(al), X*np.sin(al)+Y*np.cos(al)
        warp = (A0*W)[:, None]*(g["c2"]*np.cos(2*th)+g["s2"]*np.sin(2*th)+g["c3"]*np.cos(3*th))[None]
        z = np.array([0., 0., 1.])
        return p[:, None]+Xr[..., None]*eR[:, None]+Yr[..., None]*z+warp[..., None]*t[:, None]

    def volume_area(self, n_l=1024, n_th=128, wall=0.):
        """Volume of the target tube (by the divergence theorem on the surface) and area of the surface offset
        outward by `wall` (compact units), by quadrature on the parametrised surface."""
        l = (np.arange(n_l)+.5)*L0/n_l
        th = 2*pi*np.arange(n_th)/n_th
        S = self.section(l, th)
        dl = (np.roll(S, -1, 0)-np.roll(S, 1, 0))/(2*L0/n_l)          # closed tube: periodic in l
        dth = spectral_theta(S)
        nvec = np.cross(dl, dth)
        V = abs(np.sum(np.einsum("ijk,ijk->ij", S, nvec))*(L0/n_l)*(2*pi/n_th)/3)
        if wall:
            nh = nvec/np.linalg.norm(nvec, axis=-1)[..., None]
            sgn = np.sign(np.sum(np.einsum("ijk,ijk->ij", S-S.mean(1, keepdims=True), nh)))
            S = S+sgn*wall*nh
            dl = (np.roll(S, -1, 0)-np.roll(S, 1, 0))/(2*L0/n_l)          # closed tube: periodic in l
            dth = spectral_theta(S)
        area = float(np.sum(np.linalg.norm(np.cross(dl, dth), axis=-1))*(L0/n_l)*(2*pi/n_th))
        return float(V), area


# ---------------------------------------------------------------- coils
def coil_paths(T, k, n=64, geom=None):
    """56 filaments (28 independent + their pi-rotated copies) at compact size k. Paths run so that a positive
    current gives field along +t. Returns paths (28, n, 3) for the first half and the station arc lengths."""
    geom = geom or DEFAULT_GEOM
    off = (WALL+START)/k
    th = -2*pi*np.arange(n)/n                               # reversed: circulation along +t
    ls = (np.arange(NS)+.5)/NS*LS
    lb = LS+(np.arange(NB)+.5)/NB*pi*RB
    st = T.section(ls, th, off=off, coil=geom)               # straights: W = 0, circular (join extension only)
    bd = T.section(lb, th, off=off, coil=geom)
    return np.concatenate([st, bd]), np.concatenate([ls, lb])


def rotate(p):
    return p*np.array([-1., -1., 1.])


def pair_coils(paths, currents=None):
    cur = np.ones(len(paths)) if currents is None else currents
    out = []
    for i, p in enumerate(paths):
        out.append((f"{i}a", p, float(cur[i])))
        out.append((f"{i}b", rotate(p), float(cur[i])))
    return out


def responses(paths, pts):
    """Field of each pair (unit current) at pts: (npair, npts, 3)."""
    return np.stack([fa.Coils(pair_coils(paths[i:i+1]))(pts) for i in range(len(paths))])


def geometry_checks(T, paths_fine, k):
    """Physical clearances at size k (paths at compact units): filament to target plasma, coil separation,
    curvature radius, monotone polar angle in the section plane (no cusp, self-intersection or reversal)."""
    allp = np.concatenate([paths_fine, rotate(paths_fine)])
    n = allp.shape[1]
    # curvature radius by spectral derivatives
    m = np.fft.fftfreq(n, 1/n)
    d1 = np.fft.ifft(1j*m[None, :, None]*np.fft.fft(allp, axis=1), axis=1).real
    d2 = np.fft.ifft(-(m**2)[None, :, None]*np.fft.fft(allp, axis=1), axis=1).real
    kap = np.linalg.norm(np.cross(d1, d2), axis=-1)/np.linalg.norm(d1, axis=-1)**3
    curv_min = float(1/kap.max())*k
    # separation between distinct coils
    lab = np.repeat(np.arange(len(allp)), n)
    P = allp.reshape(-1, 3)
    tree = cKDTree(P)
    dmin = np.inf
    for i in range(len(allp)):
        d, j = tree.query(allp[i], k=n+8)
        other = lab[np.minimum(j, len(lab)-1)] != i
        dd = np.where(other & np.isfinite(d), d, np.inf).min()
        dmin = min(dmin, dd)
    sep_min = float(dmin)*k
    # filament to plasma (target surface, dense)
    l = (np.arange(1024)+.5)*L0/1024
    S = T.section(l, 2*pi*np.arange(64)/64).reshape(-1, 3)
    dp, _ = cKDTree(S).query(P)
    plasma_min = float(dp.min())*k
    per_coil = (dp.reshape(len(allp), n).min(1)*k)[:len(paths_fine)]
    # monotone polar angle about the station centre, in the plane normal to the axis
    mono = True
    for q, path in enumerate(paths_fine):
        c = path.mean(0)
        tg = np.cross(path[1]-c, path[n//4]-c)
        tg /= np.linalg.norm(tg)
        e1 = path[0]-c-np.dot(path[0]-c, tg)*tg
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(tg, e1)
        ang = np.unwrap(np.arctan2((path-c)@e2, (path-c)@e1))
        dang = np.diff(np.concatenate([ang, [ang[0]+2*pi*np.sign(ang[-1]-ang[0])]]))
        if not (np.all(dang > 0) or np.all(dang < 0)) or abs(abs(ang[-1]-ang[0])-2*pi) > 2*pi/n*1.5:
            mono = False
    ok = curv_min >= CURV_MIN and sep_min >= SEP_MIN and plasma_min >= WALL+GAP and mono
    return dict(curvature_radius_min_m=curv_min, separation_min_m=sep_min, filament_to_plasma_min_m=plasma_min,
                plasma_distance_per_coil_m=per_coil.tolist(), closest_coil=int(per_coil.argmin()),
                monotone_sections=mono, clearance_ok=bool(ok))


def scale_k(T):
    V1, _ = T.volume_area(512, 64)
    return (V_TARGET/V1)**(1/3), V1


def fit(P, n_seg=64, full=False):
    """One fit: target, coils at compact size, NNLS currents, metrics. Returns a result dict."""
    T = Target(P)
    k, V1 = scale_k(T)
    geom = {g: P.get(g, DEFAULT_GEOM[g]) for g in DEFAULT_GEOM}
    geom.update({q: P[q] for q in JOIN_KEYS if q in P})
    paths, lst = coil_paths(T, k, n_seg, geom)
    la = (np.arange(N_STATIONS)+.5)/N_STATIONS*L0/2
    pa, ta, _ = T.frame(la)
    Ba = T.B0(la)
    th = 2*pi*np.arange(N_THETA)/N_THETA
    S = T.section(la, th)
    eps = 1e-4
    dSl = (T.section(la+eps, th)-T.section(la-eps, th))/(2*eps)
    dSt = (T.section(la, th+eps)-T.section(la, th-eps))/(2*eps)
    nrm = np.cross(dSl, dSt)
    nrm /= np.linalg.norm(nrm, axis=-1)[..., None]
    pts = np.concatenate([pa, S.reshape(-1, 3)])
    G = responses(paths, pts)                                         # (28, npts, 3)
    Iu = P["R"]*L0/(56*MU0)
    Gax = G[:, :N_STATIONS]/Ba[None, :, None]
    Gn = np.einsum("pjk,jk->pj", G[:, N_STATIONS:], nrm.reshape(-1, 3))/np.repeat(Ba, N_THETA)[None]
    rows = [Gax.transpose(1, 2, 0).reshape(-1, NPAIR)*sqrt(1/N_STATIONS),
            Gn.T*sqrt(10/(N_STATIONS*N_THETA))]
    D = (np.roll(np.eye(NPAIR), -1, 1)-np.eye(NPAIR))/Iu
    rows.append(D*sqrt(1e-4/NPAIR))
    A = np.concatenate(rows)*Iu
    b = np.concatenate([ta.reshape(-1)*sqrt(1/N_STATIONS), np.zeros(N_STATIONS*N_THETA+NPAIR)])
    x, rn = nnls(A, b, maxiter=2000)
    I = x*Iu
    Bax = np.einsum("p,pjk->jk", I, G[:, :N_STATIONS])
    ax_err = np.linalg.norm(Bax-Ba[:, None]*ta, axis=1)/Ba
    Bn = np.einsum("p,pj->j", I, Gn)
    obj = float(np.mean(ax_err**2)+10*np.mean(Bn**2)+1e-4*np.mean((np.diff(np.concatenate([x, x[:1]])))**2))
    # on-axis |B| on a fine half-circuit grid (full coil set)
    lf = (np.arange(512)+.5)/512*L0/2
    pf, tf, _ = T.frame(lf)
    C = fa.Coils(pair_coils(paths, I))
    Bf = np.linalg.norm(C(pf), axis=1)
    R_meas = float(Bf.max()/Bf.min())
    peak = float(abs(Bf.max()/P["R"]-1))
    res = dict(P={k_: float(v) for k_, v in P.items()}, k=float(k), V_compact_unit=float(V1), obj=obj,
               axis_rms=float(sqrt(np.mean(ax_err**2))), axis_max=float(ax_err.max()),
               normal_rms=float(sqrt(np.mean(Bn**2))), normal_max=float(abs(Bn).max()), peak=peak, R_meas=R_meas,
               B_axis_min=float(Bf.min()), B_axis_max=float(Bf.max()), currents_unit=x.tolist(), nnls_resid=float(rn),
               zero_currents=int((x <= 0).sum()), iota_target_eff=float(T.iota_eff), iota_capped=T.iota_capped,
               delta_total_rad=float(T.delta_total),
               normal_rms_by_station=np.sqrt(np.mean(Bn.reshape(N_STATIONS, N_THETA)**2, 1)).tolist(),
               axis_err_by_station=ax_err.tolist())
    fine, _ = coil_paths(T, k, 256, geom)
    res["geometry"] = geometry_checks(T, fine, k)
    res["passes"] = bool(res["axis_rms"] <= MARKS["axis_rms"] and res["normal_rms"] <= MARKS["normal_rms"]
                         and res["peak"] <= MARKS["peak"] and MARKS["R_lo"] <= R_meas <= MARKS["R_hi"]
                         and res["geometry"]["clearance_ok"])
    if full:
        res.update(engineering(T, paths, I, k, R_meas, P))
    return res


def engineering(T, paths, I, k, R_meas, P):
    """Physical scaling at Bmax = 25 T on the coil-field axis: currents, lengths, wall area by size, pressure."""
    # the fit's own axis minimum is B_axis_min (T at compact size); rescale so the axis maximum is 25 T at size k
    lf = (np.arange(512)+.5)/512*L0/2
    pf, _, _ = T.frame(lf)
    Bf = np.linalg.norm(fa.Coils(pair_coils(paths, I))(pf), axis=1)
    fac = 25.0/Bf.max()                                        # field factor at compact geometry
    I_phys = I*fac*k                                           # same field at k times the length needs k times I
    seglen = np.linalg.norm(np.roll(paths, -1, 1)-paths, axis=-1).sum(1)*k
    out = dict(B_axis_min_T=float(Bf.min()*fac), B_axis_max_T=25.0, currents_MA=(I_phys/1e6).tolist(),
               peak_current_MA=float(I_phys.max()/1e6), coil_length_m=seglen.tolist(),
               total_conductor_MAm=float(2*np.sum(I_phys*seglen)/1e6))
    rows = {}
    for ks in K_SIZES:
        kk = k*ks
        V, area = T.volume_area(1024, 128, wall=WALL/kk)
        Vp, Ap = V*kk**3, area*kk**2
        n0 = 2e20*sqrt(V_TARGET/(Vp*8/15))                     # uniform dV/ds estimate (stage B uses traced dV)
        beta0 = 4*MU0*n0*30e3*1.602176634e-19/(Bf.min()*fac)**2
        rows[str(ks)] = dict(volume_m3=float(Vp), wall_area_m2=float(Ap), area_ok=bool(Ap >= AREA_MIN), n0=float(n0),
                             beta0=float(beta0), clearance_scale=ks)
    smallest = next((ks for ks in K_SIZES if rows[str(ks)]["area_ok"]), None)
    out["sizes"] = rows
    out["smallest_area_feasible_size"] = smallest
    return out


# ---------------------------------------------------------------- stage A search
def seeds():
    sob = qmc.Sobol(d=5, scramble=True, seed=373).random(32)
    out = []
    for q, R in enumerate((3., 4., 6., 8.)):
        for dl in (.25, -.25):
            out.append(dict(R=R, h=.30, d=0., xi0=.41, iota=.16, delta=dl, **DEFAULT_GEOM, seed=f"R{R:g} named {dl:+.2f}"))
        blk = sob[8*q:8*q+6]
        for j, s in enumerate(blk):
            P = dict(R=R, h=.20+.20*s[0], d=.06*s[1], xi0=.28+.20*s[2], iota=.12+.14*s[3],
                     delta=(.30*s[4])*(1 if j % 2 == 0 else -1), **DEFAULT_GEOM, seed=f"R{R:g} sobol {8*q+j}")
            out.append(P)
    return out


def params(d):
    return {k: v for k, v in d.items() if k != "seed"}


def score(r):
    """Ranking: feasible fits by objective; infeasible ones after all feasible ones."""
    return (0 if r["geometry"]["clearance_ok"] else 1, r["obj"])


def stage_a(log=print, check=lambda: None):
    st = json.loads(STATE_A.read_text()) if STATE_A.exists() else dict(evals=[])
    done = {e["key"]: e for e in st["evals"]}
    t0 = monotonic()

    def run(P, key, lineage):
        if key in done:
            return done[key]
        check()
        r = fit(params(P))
        r.update(key=key, lineage=lineage)
        st["evals"].append(r)
        done[key] = r
        fa.write_json(STATE_A, st, BACKUP/STATE_A.name)
        log(f"{key}: obj {r['obj']:.3e} axis {r['axis_rms']:.3f} normal {r['normal_rms']:.4f} peak {r['peak']:.3f} "
            f"R {r['R_meas']:.2f} clear {r['geometry']['clearance_ok']} pass {r['passes']}")
        return r

    S = seeds()
    res = [run(P, P["seed"], P["seed"]) for P in S]
    best2 = sorted(res, key=score)[:2]
    trials = 0
    for b in best2:
        cur = dict(b["P"])
        cur_r = b
        lineage = b["lineage"]
        budget = 24
        while budget > 0:
            moved = False
            for v in ("xi0", "iota", "delta", "h", "d", "so", "se", "cs", "c2", "s2", "c3"):
                if budget <= 0:
                    break
                for sgn in (1, -1):
                    if budget <= 0:
                        break
                    val = float(np.clip(cur[v]+sgn*STEPS[v], *BOX[v]))
                    if val == cur[v]:
                        continue
                    P = dict(cur, **{v: val})
                    key = f"{lineage} trial {24-budget+1}: {v} {val:+.3f}"
                    r = run(P, key, lineage)
                    budget -= 1
                    trials += 1
                    if score(r) < score(cur_r):
                        cur, cur_r, moved = P, r, True
                        break
            if not moved:
                break
    st["seconds"] = st.get("seconds", 0.)+monotonic()-t0
    st["trials"] = trials
    # promotion: best passing member of each lineage, at most four, by objective
    passing = {}
    for e in st["evals"]:
        if e["passes"] and (e["lineage"] not in passing or e["obj"] < passing[e["lineage"]]["obj"]):
            passing[e["lineage"]] = e
    promoted = sorted(passing.values(), key=lambda e: e["obj"])[:4]
    st["promoted"] = []
    for e in promoted:
        v = {}
        for n in (128, 256):
            rr = fit(params(e["P"]), n_seg=n)
            v[str(n)] = dict(axis_rms=rr["axis_rms"], normal_rms=rr["normal_rms"], peak=rr["peak"], R_meas=rr["R_meas"])
        full = fit(params(e["P"]), n_seg=128, full=True)
        st["promoted"].append(dict(key=e["key"], P=e["P"], fit=full, verify=v))
    best = sorted(st["evals"], key=score)[0]
    st["best"] = dict(key=best["key"], P=best["P"], axis_rms=best["axis_rms"], normal_rms=best["normal_rms"],
                      peak=best["peak"], R_meas=best["R_meas"], geometry=best["geometry"], obj=best["obj"])
    fa.write_json(STATE_A, st, BACKUP/STATE_A.name)
    return st


# ---------------------------------------------------------------- stage A continued (chair ruling)
STATE_A2 = LOGD/"stageA2.json"
BASE_VARS = ("xi0", "iota", "delta", "h", "d", "so", "se", "cs", "c2", "s2", "c3")
CONV_POINTS = 0.02                         # stop a phase when 20 trials improve normal RMS by less than this (points)
PROMOTE_NORMAL = 0.025


def safe_write(path, value, mirror, tries=5):
    from time import sleep
    for i in range(tries):
        try:
            fa.write_json(path, value, mirror)
            return
        except OSError:
            if i == tries-1:
                raise
            sleep(1.0+i)


def compact(r):
    keep = ("P", "k", "obj", "axis_rms", "normal_rms", "peak", "R_meas", "passes")
    out = {k: r[k] for k in keep}
    out["clearance_ok"] = r["geometry"]["clearance_ok"]
    out["filament_to_plasma_min_m"] = r["geometry"]["filament_to_plasma_min_m"]
    return out


def marks_ok(e, normal=PROMOTE_NORMAL):
    return (e["axis_rms"] <= MARKS["axis_rms"] and e["normal_rms"] <= normal and e["peak"] <= MARKS["peak"]
            and MARKS["R_lo"] <= e["R_meas"] <= MARKS["R_hi"] and e["clearance_ok"])


def cscore(e):
    return (0 if e["clearance_ok"] and MARKS["R_lo"] <= e["R_meas"] <= MARKS["R_hi"] else 1, e["obj"])


def stage_a_continue(budget_s, log=print, check=lambda: None, redo_phase2=False):
    """Pattern search per ratio group from its best feasible stage A fit: first-improvement coordinate moves,
    steps halved after a full cycle without improvement (to 1/8 of the starting step). Phase 1 uses the declared
    family; phase 2 adds the join extension. A phase ends when 20 trials improve the leader's normal RMS by less
    than 0.02 points, or its steps are exhausted. Groups take turns in blocks of 20 trials; all stop at the budget."""
    base = json.loads(STATE_A.read_text())
    st = json.loads(STATE_A2.read_text()) if STATE_A2.exists() else None
    if st is None:
        groups = {}
        for R in (3., 4., 6., 8.):
            ev = [e for e in base["evals"] if e["P"]["R"] == R]
            lead = sorted(ev, key=lambda e: (0 if e["geometry"]["clearance_ok"] else 1, e["obj"]))[0]
            groups[f"R{R:g}"] = dict(phase=1, leader=compact(lead), start_key=lead["key"], steps=dict(STEPS),
                                     cursor=0, trials=0, history=[compact(lead)["normal_rms"]], done=False, log=[])
        st = dict(groups=groups, seconds=0., evals=0)
    if redo_phase2 and "phase2_first_run" not in st:          # rerun phase 2 with the join keys first
        st["phase2_first_run"] = {n: dict(phase_end=g.get("phase_end", {}).get("2"), trials=g["trials"])
                                  for n, g in st["groups"].items()}
        for g in st["groups"].values():
            g["leader"] = g["phase_end"]["1"]["leader"]
            g["phase"], g["steps"], g["cursor"], g["cycle_improved"], g["done"] = 2, dict(STEPS), len(BASE_VARS), False, False
            g["phase_end"].pop("2", None)
            g["history"].append(g["leader"]["normal_rms"])
        st.pop("stopped", None)
    t0 = monotonic()
    sec0 = st["seconds"]

    def one_block(g):
        vars_ = BASE_VARS+(JOIN_KEYS if g["phase"] == 2 else ())
        n = 0
        while n < 20:
            check()
            if monotonic()-t0+sec0 > budget_s:
                raise TimeoutError
            if all(g["steps"][v] < STEPS[v]/8-1e-12 for v in vars_):
                return "steps"
            v = vars_[g["cursor"] % len(vars_)]
            improved = False
            for sgn in (1, -1):
                cur = g["leader"]["P"]
                val = float(np.clip(cur.get(v, 0.)+sgn*g["steps"][v], *BOX[v]))
                if abs(val-cur.get(v, 0.)) < 1e-12:
                    continue
                P = dict(cur, **{v: val})
                r = compact(fit(P))
                n += 1
                g["trials"] += 1
                st["evals"] += 1
                if cscore(r) < cscore(g["leader"]):
                    g["leader"] = r
                    g["log"].append(dict(trial=g["trials"], phase=g["phase"], var=v, val=val, normal=r["normal_rms"],
                                         obj=r["obj"]))
                    improved = True
                    break
            if improved:
                g["cycle_improved"] = True
            g["cursor"] += 1
            if g["cursor"] % len(vars_) == 0:               # end of a full cycle: halve the steps if it gained nothing
                if not g.get("cycle_improved", False):
                    for q in vars_:
                        g["steps"][q] /= 2
                g["cycle_improved"] = False
        return "block"

    try:
        while not all(g["done"] for g in st["groups"].values()):
            for name, g in st["groups"].items():
                if g["done"]:
                    continue
                res = one_block(g)
                g["history"].append(g["leader"]["normal_rms"])
                gain = (g["history"][-2]-g["history"][-1])*100
                log(f"{name} phase {g['phase']}: trials {g['trials']}, normal {g['leader']['normal_rms']*100:.3f}%, "
                    f"gain {gain:.3f} points, {res}")
                if res == "steps" or gain < CONV_POINTS:
                    g.setdefault("phase_end", {})[str(g["phase"])] = dict(trials=g["trials"], leader=g["leader"],
                                                                        reason="steps" if res == "steps" else "gain")
                    if g["phase"] == 1:
                        # phase 2 starts on the join keys (the first run started at cursor 0, so its single
                        # 20-trial block never reached them; slip disclosed, phase 2 rerun from the phase-1 leaders)
                        g["phase"], g["steps"], g["cursor"], g["cycle_improved"] = 2, dict(STEPS), len(BASE_VARS), False
                        g["history"].append(g["leader"]["normal_rms"])
                    else:
                        g["done"] = True
                st["seconds"] = sec0+monotonic()-t0
                safe_write(STATE_A2, st, BACKUP/STATE_A2.name)
    except TimeoutError:
        st["stopped"] = "cap"
    st["seconds"] = sec0+monotonic()-t0
    # promotion under the ruling: best fit per group with normal RMS <= 2.5% and all other marks met
    st["promoted"] = []
    for name, g in st["groups"].items():
        cands = [g["leader"]]+[pe["leader"] for pe in g.get("phase_end", {}).values()]
        ok = [c for c in cands if marks_ok(c)]
        if ok:
            best = min(ok, key=lambda c: c["normal_rms"])
            ext = any(abs(best["P"].get(q, 0.)) > 0 for q in JOIN_KEYS)
            st["promoted"].append(dict(group=name, P=best["P"], normal_rms=best["normal_rms"], axis_rms=best["axis_rms"],
                                       peak=best["peak"], R_meas=best["R_meas"], uses_join_extension=ext,
                                       label="unpromoted on the 1% mark" if best["normal_rms"] > MARKS["normal_rms"]
                                       else "meets the 1% mark"))
    st["promoted"] = sorted(st["promoted"], key=lambda c: c["normal_rms"])[:4]
    for c in st["promoted"]:
        full = fit(params(c["P"]), n_seg=128, full=True)
        c["verify_256"] = {q: fit(params(c["P"]), n_seg=256)[q] for q in ("axis_rms", "normal_rms", "peak", "R_meas")}
        c["engineering"] = {k: full[k] for k in ("B_axis_min_T", "peak_current_MA", "total_conductor_MAm", "sizes",
                                                 "smallest_area_feasible_size", "geometry")}
        c["engineering"]["geometry"] = {k: v for k, v in c["engineering"]["geometry"].items()
                                        if k != "plasma_distance_per_coil_m"}
        c["k"] = full["k"]
    safe_write(STATE_A2, st, BACKUP/STATE_A2.name)
    return st


def main_a2(budget_s, redo_phase2=False):
    pause, rep, check = reporter("t373_stageA2", ["continue"])
    if pause.requested():
        return 3
    rep.unit_started("t373_stageA2", "continue")
    try:
        st = stage_a_continue(budget_s, log=lambda m: print(m, flush=True), check=check, redo_phase2=redo_phase2)
    except InterruptedError:
        rep.close(state="paused", message="resume from the last 20-trial block")
        return 3
    st["script_sha256"] = digest(HERE.read_bytes())
    safe_write(STATE_A2, st, BACKUP/STATE_A2.name)
    doc = json.loads(FINDING.read_text(encoding="utf8"))
    doc["stageA_continued"] = {k: v for k, v in st.items()}
    safe_write(FINDING, doc, BACKUP/FINDING.name)
    rep.unit_done("t373_stageA2", "continue")
    rep.close(state="finished", message=f"{len(st['promoted'])} carried to B")
    print("promoted", json.dumps(st["promoted"], default=float)[:3000], flush=True)
    return 0


# ---------------------------------------------------------------- stage B: the actual vacuum tube
# Field lines are traced through the direct Biot-Savart sum of the fitted filaments (exact field, nothing splined;
# the spec's grid and its interpolation gates are not needed on this route, and a 64- against 128-segment check on
# 2,048 points in the tube stands in for them). Section: the plane x = 0 at the straight-1 centre; the period map
# runs to the straight-2 centre and is brought back by the pi rotation, which in section coordinates
# q = (|y| - RB, z) (outward, vertical) is the identity, so q is continuous across periods.
STATE_B = LOGD/"stageB.json"
S_J = (.25, .5, .8)
U_J = (.98, 1.01, 1.03, 1.1, 1.3, 2.)
F_RAY = tuple(float(f) for f in .9*np.arange(1, 17)/16) + (.95, 1.0, 1.1, 1.2, 1.35, 1.5)
R_LOST, Z_LOST, B_LOST = 3*A0, 2.0, 40.
PHI_T = pi*A0*A0                           # target flux through the straight-centre section (compact, Bmin = 1)
GATES_B = dict(n_nested=12, s_outer=.90, closure=.005, iota_lo=.08, iota_hi=.32, vol_half=.005, iota_half=.002,
               well_09=.002, well_res=.0005)
B_CAP_CPU_S = 120*60.
GL_X, GL_W = np.polynomial.legendre.leggauss(8)


def _rhs(field, X):
    """d/dl of (x, y, z, int dl/|B|) along the unit field direction."""
    B = field(X[:, :3])
    b = np.linalg.norm(B, axis=1)
    return np.concatenate([B/b[:, None], (1/b)[:, None]], 1)


def rk4(field, X, h):
    k1 = _rhs(field, X)
    k2 = _rhs(field, X+.5*h*k1)
    k3 = _rhs(field, X+.5*h*k2)
    k4 = _rhs(field, X+h*k3)
    return X+h/6*(k1+2*k2+2*k3+k4), k1


def q_to_xyz(q):
    q = np.atleast_2d(np.asarray(q, float))
    return np.stack([0*q[:, 0], -RB-q[:, 0], q[:, 1]], 1)


def trace(field, p0, n_cross, steps, sign=1., record=False, check=lambda: None, ckpt=None):
    """Field lines from points p0 on the section x = 0 by RK4 in arc length, h = (L0/2)/steps. Keeps the first
    n_cross later crossings of x = 0 (straight centres; each placed by one Newton-corrected partial step): q, arc
    length and int dl/|B|. A line is lost at |B| > B_LOST, |z| > Z_LOST, a non-finite state, or a crossing more than
    R_LOST from the reference axis. record=True keeps (l, |B|) at every step start."""
    # ckpt: npz path; the state is saved every 4,000 steps and on a pause, and a matching file resumes the trace
    p0 = np.atleast_2d(np.asarray(p0, float))
    N = len(p0)
    h = sign*(L0/2)/steps
    X = np.concatenate([p0, np.zeros((N, 1))], 1)
    l = np.zeros(N)
    out = np.full((N, n_cross, 4), np.nan)
    nc = np.zeros(N, int)
    lost = np.zeros(N, bool)
    rec = []
    it0 = 0
    if ckpt is not None and Path(ckpt).exists():
        z = np.load(ckpt)
        if (z["p0"].shape == p0.shape and np.array_equal(z["p0"], p0) and int(z["n_cross"]) == n_cross
                and int(z["steps"]) == steps and float(z["sign"]) == sign):
            X, l, out, nc, lost = (z[q].copy() for q in ("X", "l", "out", "nc", "lost"))
            it0 = int(z["it"])

    def save(it):
        if ckpt is not None and not record:
            tmp = Path(ckpt).with_name(Path(ckpt).stem+".part.npz")
            try:
                np.savez(tmp, p0=p0, n_cross=n_cross, steps=steps, sign=sign, X=X, l=l, out=out, nc=nc, lost=lost, it=it)
                tmp.replace(ckpt)
            except OSError:                                  # transient Windows write error: keep going
                pass
    for it in range(it0, int(n_cross*steps*1.6)+16):
        idx = np.flatnonzero(~lost & (nc < n_cross))
        if not len(idx):
            break
        if it % 200 == 0:
            try:
                check()
            except InterruptedError:
                save(it)
                raise
        if it % 4000 == 0 and it > it0:
            save(it)
        X0 = X[idx]
        with np.errstate(all="ignore"):
            X1, k1 = rk4(field, X0, h)
        b0 = 1/k1[:, 3]
        if record:
            rec.append((idx, l[idx].copy(), b0))
        bad = ~np.isfinite(X1).all(1) | (b0 > B_LOST) | (np.abs(X1[:, 2]) > Z_LOST)
        cr = (X0[:, 0]*X1[:, 0] < 0) & ~bad
        if cr.any():
            j = np.flatnonzero(cr)
            Xa = X0[j]
            hs = (h*Xa[:, 0]/(Xa[:, 0]-X1[j, 0]))[:, None]
            Xs, _ = rk4(field, Xa, hs)
            hs = hs-(Xs[:, 0]/_rhs(field, Xs)[:, 0])[:, None]
            Xs, _ = rk4(field, Xa, hs)
            g = idx[j]
            q = np.stack([np.abs(Xs[:, 1])-RB, Xs[:, 2]], 1)
            out[g, nc[g]] = np.column_stack([q, l[g]+hs[:, 0], Xs[:, 3]])
            nc[g] += 1
            lost[g[np.hypot(q[:, 0], q[:, 1]) > R_LOST]] = True
        lost[idx[bad]] = True
        X[idx] = X1
        l[idx] += h
    res = dict(cross=out, n=nc, lost=lost | (nc < n_cross))
    if record:
        ids = np.concatenate([r[0] for r in rec])
        ls = np.concatenate([r[1] for r in rec])
        bs = np.concatenate([r[2] for r in rec])
        res["profile"] = [(ls[ids == i], bs[ids == i]) for i in range(N)]
    return res


def fixed_point(field, steps, q0=(0., 0.), d=1e-5, it_max=12, check=lambda: None):
    """Newton on the period map with a central-difference Jacobian; the transform on axis from its trace."""
    q = np.array(q0, float)
    hist = []
    for it in range(it_max):
        pts = np.array([q, q+[d, 0], q-[d, 0], q+[0, d], q-[0, d]])
        tr = trace(field, q_to_xyz(pts), 1, steps, check=check)
        if tr["lost"].any():
            return dict(found=False, reason="lost", history=hist)
        F = tr["cross"][:, 0, :2]
        J = np.column_stack([(F[1]-F[2])/(2*d), (F[3]-F[4])/(2*d)])
        res = float(np.linalg.norm(F[0]-q))
        hist.append(res)
        if res < 1e-11:
            break
        try:
            q = q-np.linalg.solve(J-np.eye(2), F[0]-q)
        except np.linalg.LinAlgError:
            return dict(found=False, reason="singular", history=hist)
        if np.hypot(*q) > R_LOST:
            return dict(found=False, reason="diverged", history=hist)
    half = float(np.trace(J)/2)
    out = dict(found=hist[-1] < 1e-7, q=q.tolist(), residual=hist[-1], history=hist, det_J=float(np.linalg.det(J)),
               trace_half=half, elliptic=abs(half) < 1)
    out["iota_axis_abs"] = float(2*np.arccos(np.clip(half, -1, 1))/(2*pi)) if abs(half) < 1 else None
    return out


def fourier_rows(th, order):
    m = np.arange(1, order+1)
    return np.column_stack([np.ones_like(th), np.cos(np.outer(th, m)), np.sin(np.outer(th, m))])


def surface_fit(Q, qstar, order=12, max_gap=pi/2):
    """Section curve of one line in its whitened frame: rel = M w with the second moment of rel about the fixed
    point mapped to the unit matrix, so an elongated section becomes nearly circular and r_w(theta_w) converges
    fast (a polar fit about the axis does not: at aspect ratio 5 its RMS residual is a few per cent of r).
    Returns dict(M, coef), the RMS physical closure error, coverage (largest gap in theta_w under 90 degrees, so
    the line encircles the axis) and the transform per circuit (2 x mean rotation per period / 2 pi)."""
    rel = Q-qstar
    ev, V = np.linalg.eigh(rel.T@rel/len(rel))
    M = V@np.diag(np.sqrt(np.maximum(ev, 1e-300)))
    if np.linalg.det(M) < 0:                                    # keep orientation: no reflection
        M[:, 1] *= -1
    w = rel@np.linalg.inv(M).T
    r = np.hypot(w[:, 0], w[:, 1])
    th = np.arctan2(w[:, 1], w[:, 0])
    order = min(order, (len(th)-1)//4)
    A = fourier_rows(th, order)
    c, *_ = np.linalg.lstsq(A, r, rcond=None)
    fitp = ((A@c)[:, None]*np.stack([np.cos(th), np.sin(th)], 1))@M.T
    clos = float(np.sqrt(np.mean(np.sum((rel-fitp)**2, 1))))
    ts = np.sort(th)
    cover = bool(np.max(np.diff(np.concatenate([ts, [ts[0]+2*pi]]))) < max_gap)
    thu = np.unwrap(th)                                         # rotation per period: least-squares slope, so
    slope = np.polyfit(np.arange(len(thu)), thu, 1)[0]          # the bounded angle wobble averages out
    return dict(M=M.tolist(), coef=c.tolist()), clos, cover, float(slope/pi)


def eval_fit(c, th):
    return fourier_rows(th, (len(c)-1)//2)@np.asarray(c)


def curve_rel(surf, th):
    """Physical points (relative to the fixed point) of a fitted curve at whitened angles th."""
    r = eval_fit(surf["coef"], th)
    return (r[:, None]*np.stack([np.cos(th), np.sin(th)], 1))@np.asarray(surf["M"]).T


def radius_in_frame(surf_frame, rel, th):
    """Whitened radius, in the frame of surf_frame, of the closed curve through points rel, along angles th."""
    w = rel@np.linalg.inv(np.asarray(surf_frame["M"])).T
    t = np.arctan2(w[:, 1], w[:, 0])
    o = np.argsort(t)
    t, r = t[o], np.hypot(w[o, 0], w[o, 1])
    return np.interp(th, np.concatenate([t-2*pi, t, t+2*pi]), np.tile(r, 3))


def encloses(outer, inner, n=256):
    th = 2*pi*np.arange(n)/n
    rel = curve_rel(inner, th)
    w = rel@np.linalg.inv(np.asarray(outer["M"])).T
    return bool(np.all(np.hypot(w[:, 0], w[:, 1]) < eval_fit(outer["coef"], np.arctan2(w[:, 1], w[:, 0]))))


def flux_area(field, qstar, surf, n_th=96):
    """Flux of B_x through the fitted section curve (polar Gauss-Legendre in its whitened frame, Jacobian det M)
    and its area."""
    th = 2*pi*np.arange(n_th)/n_th
    R = eval_fit(surf["coef"], th)
    M = np.asarray(surf["M"])
    det = abs(np.linalg.det(M))
    rho = (GL_X[None]+1)/2*R[:, None]
    w = GL_W[None]/2*R[:, None]
    wpts = np.stack([rho*np.cos(th)[:, None], rho*np.sin(th)[:, None]], -1).reshape(-1, 2)
    q = np.asarray(qstar)+wpts@M.T
    Bx = field(q_to_xyz(q))[:, 0].reshape(rho.shape)
    return float(det*np.sum(Bx*rho*w)*(2*pi/n_th)), float(det*np.sum(R*R/2)*(2*pi/n_th))


def bounce_wells(l, b, u, Bmax):
    """Complete wells (b < Bmax/u, bounded inside the record) with J/(mv) = 2 int sqrt(1 - u b/Bmax) dl; turning
    points by linear interpolation, the two end intervals integrated exactly for linear b (weight 2/3)."""
    bt = Bmax/u
    inside = b < bt
    n = len(b)
    edges = np.flatnonzero(np.diff(np.concatenate([[0], inside.astype(int), [0]])))
    out = []
    for a, e in zip(edges[::2], edges[1::2]):
        if a == 0 or e == n:
            continue
        la = l[a-1]+(bt-b[a-1])/(b[a]-b[a-1])*(l[a]-l[a-1])
        le = l[e-1]+(bt-b[e-1])/(b[e]-b[e-1])*(l[e]-l[e-1])
        ll = np.concatenate([[la], l[a:e], [le]])
        f = np.sqrt(np.clip(1-u*np.concatenate([[bt], b[a:e], [bt]])/Bmax, 0, None))
        dl = np.diff(ll)
        w = (f[1:]+f[:-1])/2*dl
        w[0], w[-1] = 2/3*f[1]*dl[0], 2/3*f[-2]*dl[-1]
        if len(w) == 1:
            w[0] = 0.
        out.append((float(la), float(le), float(2*np.sum(w))))
    return out


def analyse(field, qstar, Q0, tr, circuits):
    """Ray lines (row 0 the axis): surfaces, nesting, flux, transform, specific volume, well, traced volume."""
    m = 2*circuits
    rows = []
    for i in range(len(Q0)):
        n = int(min(tr["n"][i], m))
        row = dict(crossings=n)
        if n < m:
            row["status"] = "lost"
            rows.append(row)
            continue
        cr = tr["cross"][i, :m]
        row["U"] = float(cr[m-1, 3]/circuits)                  # int dl/|B| per circuit
        if i == 0:
            row.update(status="axis", s=0., iota=None)
            rows.append(row)
            continue
        Q = np.vstack([Q0[i], cr[:, :2]])
        surf, clos, cover, iota = surface_fit(Q, qstar)
        Phi, area = flux_area(field, qstar, surf)
        ev = np.linalg.svd(np.asarray(surf["M"]), compute_uv=False)
        row.update(closure_over_a=clos/A0, coverage=cover, iota=iota, s=Phi/PHI_T, area_over_target=area/PHI_T,
                   surf=surf, elongation=float(ev[0]/ev[1]),
                   status="surface" if (clos < GATES_B["closure"]*A0 and cover) else "broken")
        rows.append(row)
    # nested set: consecutive surfaces outward from the axis, each enclosing the last everywhere
    nested, crossing, prev = [], False, None
    for i in range(1, len(rows)):
        r = rows[i]
        if r["status"] != "surface":
            break
        cur = r["surf"]
        if prev is not None and not encloses(cur, prev):
            crossing = True
            break
        nested.append(i)
        prev = cur
    out = dict(lines=rows, nested=nested, n_nested=len(nested), crossing_found=crossing,
               s_outer=rows[nested[-1]]["s"] if nested else 0.)
    U0 = rows[0].get("U")
    if U0 is None:
        out["axis_lost"] = True
        return out
    s = np.array([0.]+[rows[i]["s"] for i in nested])
    U = np.array([U0]+[rows[i]["U"] for i in nested])
    if len(s) >= 3:
        deg = min(3, len(s)-1)
        A = np.column_stack([s**p for p in range(1, deg+1)])
        cf, *_ = np.linalg.lstsq(A, U-U0, rcond=None)
        Uf = lambda x: U0+sum(cf[p]*np.asarray(x)**(p+1) for p in range(deg))   # noqa: E731
        out["U_fit"] = [float(U0)]+cf.tolist()
        out["U_fit_rms_rel"] = float(np.sqrt(np.mean((Uf(s)-U)**2))/U0)
        out["well"] = {str(x): (float(1-Uf(x)/U0) if x <= out["s_outer"]+1e-9 else None) for x in (.25, .5, .8, .9, 1.)}
        out["well_raw"] = [[float(a), float(1-b/U0)] for a, b in zip(s[1:], U[1:])]
        sg = np.linspace(0, 1, 401)
        Ug = Uf(sg)
        tz = lambda y: float(np.sum((y[1:]+y[:-1])/2*np.diff(sg)))                   # noqa: E731
        out["V_traced_s1_compact"] = PHI_T*tz(Ug)
        out["V_traced_s1_extrapolated"] = bool(out["s_outer"] < 1.)
        out["profile_ratio"] = tz((1-sg**2)**2*Ug)/tz(Ug)                              # int (1-s^2)^2 dV / V
        so = out["s_outer"]
        out["V_traced_outer_compact"] = PHI_T*tz(np.where(sg <= so, Ug, 0.))
    io = [rows[i]["iota"] for i in nested]
    out["iota_surfaces"] = [float(x) for x in io]
    return out


def j_lines(field, qstar, res, labels, steps, check=lambda: None):
    """Field-line labels on the surfaces s = .25, .5, .8 (inside the nested set; on 16 or 32 rays in the whitened
    frame of the outer neighbouring nested surface, radius interpolated in s between the two neighbours), traced one period back and one forward with |B| recorded."""
    rows = res["lines"]
    nested = res["nested"]
    s_n = np.array([0.]+[rows[i]["s"] for i in nested])
    thl = 2*pi*np.arange(labels)/labels
    thd = 2*pi*np.arange(512)/512
    pts, tags = [], []
    for sv in S_J:
        if not nested or sv > s_n[-1]:
            continue
        j = int(np.searchsorted(s_n, sv))
        w = (sv-s_n[j-1])/(s_n[j]-s_n[j-1])
        so = rows[nested[j-1]]["surf"]                          # labels on rays in the outer surface's frame
        r_out = eval_fit(so["coef"], thl)
        r_in = 0*thl if j == 1 else radius_in_frame(so, curve_rel(rows[nested[j-2]]["surf"], thd), thl)
        r = (1-w)*r_in+w*r_out
        pts.append(np.asarray(qstar)+(r[:, None]*np.stack([np.cos(thl), np.sin(thl)], 1))@np.asarray(so["M"]).T)
        tags.append(sv)
    if not pts:
        return {}
    P = q_to_xyz(np.concatenate(pts))
    fw = trace(field, P, 1, steps, 1., record=True, check=check)
    bw = trace(field, P, 1, steps, -1., record=True, check=check)
    prof = []
    for i in range(len(P)):
        lf, bf = fw["profile"][i]
        lb, bb = bw["profile"][i]
        prof.append((np.concatenate([lb[::-1][:-1], lf]), np.concatenate([bb[::-1][:-1], bf]),
                     bool(fw["lost"][i] or bw["lost"][i])))
    return dict(tags=tags, labels=labels, profiles=prof)


def j_spread(jl, Bmax):
    """Per surface and u: trapped labels (complete well containing the straight centre), topology changes across
    labels (main well present and number of complete wells, against the commonest pattern), rms(J)/mean(J)."""
    out = {}
    if not jl:
        return out
    L = jl["labels"]
    for k, sv in enumerate(jl["tags"]):
        rows = {}
        for u in U_J:
            pats, Js, lostn = [], [], 0
            for prof in jl["profiles"][k*L:(k+1)*L]:
                l, b, lost = prof
                if lost:
                    lostn += 1
                    continue
                wl = bounce_wells(l, b, u, Bmax)
                main = [w for w in wl if w[0] < 0 < w[1]]
                pats.append((bool(main), len(wl)))
                if main:
                    Js.append(main[0][2])
            if pats:
                vals, cnt = np.unique(np.array(pats), axis=0, return_counts=True)
                mode = tuple(vals[cnt.argmax()])
                changes = int(sum(1 for p in pats if tuple(np.array(p)) != mode))
            else:
                changes = None
            Js = np.array(Js)
            rows[str(u)] = dict(trapped=int(len(Js)), labels=L-lostn, topology_changes=changes,
                                mean_J=float(Js.mean()) if len(Js) else None,
                                spread=float(Js.std()/Js.mean()) if len(Js) >= 2 and Js.mean() > 0 else None)
        out[str(sv)] = rows
    return out


def candidate_field(P, n_seg=64):
    T = Target(P)
    k, V1 = scale_k(T)
    geom = {g: P.get(g, DEFAULT_GEOM[g]) for g in DEFAULT_GEOM}
    geom.update({q: P[q] for q in JOIN_KEYS if q in P})
    r = fit(P)
    I = np.array(r["currents_unit"])*P["R"]*L0/(56*MU0)
    paths, _ = coil_paths(T, k, n_seg, geom)
    return fa.Coils(pair_coils(paths, I)), T, k, V1, geom, I, r


def field_model_check(T, k, geom, I, n=2048, seed=7):
    """64- against 128-segment filaments at random points inside 1.2 x the target tube."""
    rng = np.random.default_rng(seed)
    l = rng.uniform(0, L0, n)
    th = rng.uniform(0, 2*pi, n)
    rho = 1.2*np.sqrt(rng.uniform(0, 1, n))
    p, _, _ = T.frame(l)
    S = np.array([T.section(l[i:i+1], th[i:i+1])[0, 0] for i in range(n)])
    pts = p+rho[:, None]*(S-p)
    B64 = fa.Coils(pair_coils(coil_paths(T, k, 64, geom)[0], I))(pts)
    B128 = fa.Coils(pair_coils(coil_paths(T, k, 128, geom)[0], I))(pts)
    return float(np.max(np.linalg.norm(B64-B128, axis=1)/np.linalg.norm(B128, axis=1)))


def pressure_rows(ratio, R_axis, kA):
    """beta0 at Bmax 25 T on axis with the traced profile ratio int (1-s^2)^2 dV / V; traced volume 159.25 m^3 at
    size 1, lengths x ks."""
    out = {}
    Bmin = 25.0/R_axis
    for ks in K_SIZES:
        n0 = 2e20*sqrt(1/(ks**3*ratio))
        out[str(ks)] = dict(n0=float(n0), beta0=float(4*MU0*n0*30e3*1.602176634e-19/Bmin**2))
    return out


def nested_counts(res):
    """Nested surfaces inside s 0.9 plus the first at or beyond it (the 12-surface gate), and missing surfaces:
    zero when the nested set reaches s 0.9, else the first 16 launches (the s <= 0.9 targets) not nested."""
    s = [res["lines"][i]["s"] for i in res["nested"]]
    n90 = sum(1 for x in s if x < GATES_B["s_outer"])+(1 if any(x >= GATES_B["s_outer"] for x in s) else 0)
    miss = 0 if res["s_outer"] >= GATES_B["s_outer"] else sum(1 for i in range(1, 17) if i not in res["nested"])
    return dict(n_nested_to_90=int(n90), missing_required=int(miss))


def launch_for_s(cr):
    """Launch fractions for the full pass: invert the coarse s(launch) of the nested lines at s targets .9 k/16,
    then .95, 1, 1.1, 1.2, 1.35, 1.5 (linear extrapolation from the last two nested lines, capped at 1.6)."""
    f = np.array([cr["launch_f"][i] for i in cr["nested"]])
    s = np.array([cr["lines"][i]["s"] for i in cr["nested"]])
    tgt = np.array(F_RAY)
    out = np.interp(tgt, s, f)
    hi = tgt > s[-1]
    if hi.any() and len(s) >= 2:
        out[hi] = f[-1]+(tgt[hi]-s[-1])*(f[-1]-f[-2])/(s[-1]-s[-2])
    lo = tgt < s[0]
    out[lo] = f[0]*tgt[lo]/s[0]
    return tuple(float(x) for x in np.minimum(out, 1.6))


HILL_SKIP = -0.005                         # coarse W(0.9) below this (10 x the 0.05-point tolerance): no full pass


def stage_b_candidate(field, circuits, steps, labels, check=lambda: None, f_ray=F_RAY, ckpt_tag=None):
    from time import process_time
    t0, c0 = monotonic(), process_time()
    fp = fixed_point(field, 2*steps, check=check)
    out = dict(circuits=circuits, steps_per_period=steps, labels=labels, fixed_point=fp)
    if not fp["found"]:
        return out
    qs = np.array(fp["q"])
    Q0 = np.vstack([qs]+[qs+[0., A0*sqrt(f)] for f in f_ray])                  # vertical ray from the axis
    tr = trace(field, q_to_xyz(Q0), 2*circuits, steps, check=check,
               ckpt=LOGD/f"ckpt_{ckpt_tag}_ray.npz" if ckpt_tag else None)
    ax = trace(field, q_to_xyz(qs), 2, 2*steps, record=True, check=check)
    lb = ax["profile"][0][1]
    Bmax, Bmin = float(lb.max()), float(lb.min())
    res = analyse(field, qs, Q0, tr, circuits)
    res["launch_f"] = [0.]+[float(f) for f in f_ray]
    res["B_axis_max"], res["B_axis_min"], res["R_axis"] = Bmax, Bmin, Bmax/Bmin
    res.update(nested_counts(res))
    jl = j_lines(field, qs, res, labels, 2*steps, check=check)
    res["J"] = j_spread(jl, Bmax)
    tot, worst = 0, 0.
    for sv, rows in res["J"].items():
        for u, r in rows.items():
            tot += r["topology_changes"] or 0
            if r["spread"] is not None:
                worst = max(worst, r["spread"])
    res["topology_changes_total"], res["worst_spread"] = tot, worst
    res["rank_key"] = [res["missing_required"], tot, worst]
    out.update(res)
    out["seconds"], out["cpu_seconds"] = monotonic()-t0, process_time()-c0
    out["_tr"] = tr                                            # kept in memory only (halving comparison)
    out["_Q0"] = Q0
    return out


def truncated(tr, m):
    return dict(cross=tr["cross"][:, :m], n=np.minimum(tr["n"], m), lost=tr["n"] < m)


def halving_check(field, full, circuits, check=lambda: None, ckpt_tag=None):
    """Same launch points at twice the steps for `circuits` circuits, compared with the full run truncated to the
    same circuits: traced volume to the common outer surface, transform per surface, well at s = .5 and .9."""
    qs = np.array(full["fixed_point"]["q"])
    steps2 = 2*full["steps_per_period"]
    fp2 = fixed_point(field, 2*steps2, q0=qs, check=check)
    tr2 = trace(field, q_to_xyz(full["_Q0"]), 2*circuits, steps2, check=check,
                ckpt=LOGD/f"ckpt_{ckpt_tag}_half.npz" if ckpt_tag else None)
    a = analyse(field, qs, full["_Q0"], truncated(full["_tr"], 2*circuits), circuits)
    b = analyse(field, np.array(fp2["q"]) if fp2["found"] else qs, full["_Q0"], tr2, circuits)
    common = [i for i in a["nested"] if i in b["nested"]]
    out = dict(circuits=circuits, steps_per_period=steps2, n_nested=(a["n_nested"], b["n_nested"]),
               fixed_point_shift=float(np.hypot(*(np.array(fp2.get("q", qs))-qs))))
    if common and "U_fit" in a and "U_fit" in b:
        def vol(res):
            s = [0.]+[res["lines"][i]["s"] for i in common]
            U = [res["lines"][0]["U"]]+[res["lines"][i]["U"] for i in common]
            return PHI_T*float(np.sum((np.array(U[1:])+np.array(U[:-1]))/2*np.diff(s)))
        va, vb = vol(a), vol(b)
        di = max(abs(a["lines"][i]["iota"]-b["lines"][i]["iota"]) for i in common)
        out.update(volume_rel=abs(va-vb)/va, iota_max_diff=float(di),
                   well_diff={x: (abs(a["well"][x]-b["well"][x]) if a["well"].get(x) is not None
                                  and b["well"].get(x) is not None else None) for x in ("0.5", "0.9")})
        out["ok"] = bool(out["volume_rel"] <= GATES_B["vol_half"] and di <= GATES_B["iota_half"])
    else:
        out["ok"] = None
    return out


def b_verdict(c, half=None):
    """Which stage B requirements a candidate meets (None where not reached)."""
    fp = c["fixed_point"]
    has = dict(fixed_point=bool(fp["found"]))
    if not fp["found"]:
        return has
    io = [abs(x) for x in c.get("iota_surfaces", [])]
    has["nested_12_to_90"] = bool(c.get("n_nested_to_90", 0) >= GATES_B["n_nested"] and c["s_outer"] >= GATES_B["s_outer"])
    has["no_crossing"] = not c["crossing_found"]
    ia = fp.get("iota_axis_abs")
    has["iota_axis_in_range"] = bool(ia is not None and GATES_B["iota_lo"] <= ia <= GATES_B["iota_hi"])
    w = c.get("well", {})
    has["well_positive_05"] = None if w.get("0.5") is None else bool(w["0.5"] > 0)
    has["well_09_ge_0.2pct"] = None if w.get("0.9") is None else bool(w["0.9"] >= GATES_B["well_09"])
    if half is not None:
        has["halving_ok"] = half.get("ok")
        wd = (half.get("well_diff") or {}).get("0.9")
        has["well_resolution_ok"] = None if wd is None else bool(wd <= GATES_B["well_res"])
    has["passes_B"] = bool(all(has.get(q) for q in ("fixed_point", "nested_12_to_90", "no_crossing",
                                                     "iota_axis_in_range", "well_positive_05", "well_09_ge_0.2pct"))
                           and (half is None or (has.get("halving_ok") and has.get("well_resolution_ok"))))
    return has


def public(c):
    return {k: v for k, v in c.items() if not k.startswith("_")}


def save_crossings(tag, r):
    """Raw ray crossings (q, arc length, int dl/|B|), launch points and fixed point, so the analysis can be redone
    without retracing."""
    if "_tr" in r:
        p = LOGD/f"stageB_{tag}.npz"
        fa.save_npz(p, BACKUP/p.name, cross=r["_tr"]["cross"], n=r["_tr"]["n"], Q0=r["_Q0"],
                    qstar=np.array(r["fixed_point"]["q"]))


def b_candidates():
    doc = json.loads(FINDING.read_text(encoding="utf8"))
    return doc["stageA_continued"]["promoted"]


def main_b(probe_only=False):
    from time import process_time
    cands = b_candidates()
    names = [c["group"] for c in cands]
    pause, rep, check = reporter("t373_stageB", ["checks"]+[f"coarse {n}" for n in names]+[f"full {n}" for n in names])
    if pause.requested():
        return 3
    st = json.loads(STATE_B.read_text()) if STATE_B.exists() and not probe_only else dict(coarse={}, full={}, cpu_s=0.)
    st["full"] = {n: v for n, v in st["full"].items() if "skipped" not in v or "cap" not in v["skipped"]}
    cpu0, sec0 = process_time(), st["cpu_s"]
    cpu = lambda: sec0+process_time()-cpu0                                       # noqa: E731
    check_pause = check

    def check():                                           # pause, and the hard CPU cap inside a pass
        check_pause()
        if not probe_only and cpu() > B_CAP_CPU_S:
            raise TimeoutError
    try:
        if probe_only:
            c = cands[0]
            field, T, k, V1, geom, I, _ = candidate_field(params(c["P"]))
            t = monotonic()
            r = stage_b_candidate(field, 4, 64, 8, check=check)
            print(f"probe {c['group']}: 4 circuits x 23 lines at 64 steps + fixed point + 8 labels: "
                  f"{monotonic()-t:.1f} s; nested {r.get('n_nested')}, s_outer {r.get('s_outer')}", flush=True)
            t = monotonic()
            tr = trace(field, q_to_xyz(np.array(r["fixed_point"]["q"])[None]+[[0., .1]]*23), 40, 128, check=check)
            print(f"probe: 20 circuits x 23 lines at 128 steps {monotonic()-t:.1f} s", flush=True)
            rep.close(state="finished", message="probe")
            return 0
        if "checks" not in st:
            rep.unit_started("t373_stageB", "checks")
            st["checks"] = tracer_checks()
            print("checks", st["checks"], flush=True)
            rep.unit_done("t373_stageB", "checks")
        for c in cands:
            n = c["group"]
            if n in st["coarse"]:
                continue
            rep.unit_started("t373_stageB", f"coarse {n}")
            field, T, k, V1, geom, I, _ = candidate_field(params(c["P"]))
            fm = field_model_check(T, k, geom, I)
            if fm >= 1e-4:
                field, *_ = candidate_field(params(c["P"]), n_seg=128)
            rr = stage_b_candidate(field, 64, 256, 16, check=check)       # diagB: 64 steps/period does not converge
            save_crossings(f"coarse_{n}", rr)
            r = public(rr)
            r["field_model_64_vs_128"], r["n_seg"] = fm, 64 if fm < 1e-4 else 128
            r["has"] = b_verdict(r)
            if "profile_ratio" in r:
                r["pressure"] = pressure_rows(r["profile_ratio"], r["R_axis"], k)
                r["k_traced_over_k"] = (V1/r["V_traced_s1_compact"])**(1/3)
            st["coarse"][n] = r
            st["cpu_s"] = cpu()
            safe_write(STATE_B, st, BACKUP/STATE_B.name)
            print(f"coarse {n}: nested {r.get('n_nested')} to s {r.get('s_outer', 0):.3f}, missing {r.get('missing_required')},"
                  f" well {r.get('well')}, topo {r.get('topology_changes_total')}, worst J spread "
                  f"{r.get('worst_spread')}, iota axis {r['fixed_point'].get('iota_axis_abs')}, "
                  f"{r.get('seconds', 0):.0f} s", flush=True)
            rep.unit_done("t373_stageB", f"coarse {n}")
        for n in names:                                    # gate counts and missing surfaces by flux (fixed after the
            cr = st["coarse"][n]                           # first 256-step coarse pass; recomputed from its own lines)
            if cr.get("lines") and cr.get("nested") is not None:
                cr.update(nested_counts(cr))
                if cr.get("rank_key"):
                    cr["rank_key"][0] = cr["missing_required"]
                cr["has"] = b_verdict(cr)
        med = float(np.median([st["coarse"][n].get("cpu_seconds", st["coarse"][n].get("seconds", 0.)) for n in names]))
        def hard_fail(cr):                                 # a coarse failure the full pass cannot reverse: the axis
            ia = cr.get("fixed_point", {}).get("iota_axis_abs")  # transform (converged to 2e-7 in diagB)
            return 0 if ia is not None and GATES_B["iota_lo"] <= ia <= GATES_B["iota_hi"] else 1
        order = sorted(names, key=lambda n: (hard_fail(st["coarse"][n]), st["coarse"][n].get("rank_key") or [99, 99, 99]))
        st["coarse_order"] = order
        for n in order:
            cr = st["coarse"][n]
            if n in st["full"] or not cr.get("n_nested"):
                continue
            if hard_fail(cr):                              # chair ruling after the second hold
                st["full"][n] = dict(skipped="fails the transform floor on the coarse pass; full pass not run (cannot "
                                             "change the verdict)")
                continue
            w09 = (cr.get("well") or {}).get("0.9")
            if w09 is not None and w09 < HILL_SKIP:
                st["full"][n] = dict(skipped=f"clear magnetic hill at coarse: W(0.9) = {100*w09:.2f}% (more than ten times "
                                             "the 0.05-point resolution tolerance below zero); full pass not spent")
                continue
            cs = cr.get("cpu_seconds", min(cr.get("seconds", med), med))         # wall time of a frozen run overstates
            est = cs*(500/64+(100/64)*2)                                        # full + halving at the same and twice the steps
            if cpu()+est > B_CAP_CPU_S:
                st["full"][n] = dict(skipped=f"cap: estimate {est/60:.0f} CPU min with {cpu()/60:.0f} spent")
                continue
            rep.unit_started("t373_stageB", f"full {n}")
            c = next(x for x in cands if x["group"] == n)
            field, T, k, V1, geom, I, _ = candidate_field(params(c["P"]), n_seg=cr["n_seg"])
            try:
                r = stage_b_candidate(field, 500, 256, 32, check=check, f_ray=launch_for_s(cr), ckpt_tag=f"full_{n}")
                save_crossings(f"full_{n}", r)
                half = halving_check(field, r, 100, check=check, ckpt_tag=f"full_{n}") if r["fixed_point"]["found"] else None
            except TimeoutError:
                st["full"][n] = dict(skipped=f"cap reached inside the full pass at {cpu()/60:.1f} CPU min (state in "
                                             f"logs/t373/ckpt_full_{n}_*.npz)")
                print(f"full {n}: cap reached", flush=True)
                continue
            r = public(r)
            r["halving"] = half
            r["has"] = b_verdict(r, half)
            if "profile_ratio" in r:
                r["pressure"] = pressure_rows(r["profile_ratio"], r["R_axis"], k)
                r["k_traced_over_k"] = (V1/r["V_traced_s1_compact"])**(1/3)
            st["full"][n] = r
            st["cpu_s"] = cpu()
            safe_write(STATE_B, st, BACKUP/STATE_B.name)
            print(f"full {n}: nested {r.get('n_nested')} to s {r.get('s_outer', 0):.3f}, well {r.get('well')}, "
                  f"halving {half}, has {r['has']}, {r.get('seconds', 0):.0f} s", flush=True)
            rep.unit_done("t373_stageB", f"full {n}")
    except InterruptedError:
        st["cpu_s"] = cpu()
        if not probe_only:
            safe_write(STATE_B, st, BACKUP/STATE_B.name)
        rep.close(state="paused", message="resume skips finished candidates")
        return 3
    st["cpu_s"] = cpu()
    st["script_sha256"] = digest(HERE.read_bytes())
    safe_write(STATE_B, st, BACKUP/STATE_B.name)
    doc = json.loads(FINDING.read_text(encoding="utf8"))
    doc["stageB"] = st
    safe_write(FINDING, doc, BACKUP/FINDING.name)
    rep.close(state="finished", message=f"{sum(1 for r in st['full'].values() if r.get('has', {}).get('passes_B'))} pass B")
    print(f"done: stage B, CPU {st['cpu_s']/60:.1f} min", flush=True)
    return 0


def diag_b():
    """Step-size convergence of the section maps on the first candidate (R 8): two ray lines at 64 to 512 steps
    per period for 32 circuits; closure, transform, and the drift of the mean whitened radius per circuit."""
    c = b_candidates()[0]
    field, *_ = candidate_field(params(c["P"]))
    out = []
    for steps in (64, 128, 256, 512):
        fp = fixed_point(field, 2*steps)
        qs = np.array(fp["q"])
        Q0 = np.vstack([qs+[0., A0*sqrt(f)] for f in (.225, .9)])
        t = monotonic()
        tr = trace(field, q_to_xyz(Q0), 64, steps)
        for i, f in enumerate((.225, .9)):
            if tr["lost"][i]:
                print(dict(steps=steps, f=f, lost_after=int(tr["n"][i])), flush=True)
                continue
            Q = np.vstack([Q0[i], tr["cross"][i, :, :2]])
            surf, clos, cover, iota = surface_fit(Q, qs)
            rel = Q-qs
            r = np.hypot(rel[:, 0], rel[:, 1])
            odd, even = surface_fit(Q[1::2], qs), surface_fit(Q[::2], qs)
            row = dict(steps=steps, f=f, closure_over_a=clos/A0, iota=iota, odd_closure=odd[1]/A0,
                       even_closure=even[1]/A0, r_drift_per_circuit_over_a=float(np.polyfit(np.arange(len(r)), r, 1)[0]*2/A0),
                       q_axis=qs.tolist(), seconds=monotonic()-t)
            out.append(row)
            print(row, flush=True)
    return 0

def well_convergence(group="R4"):
    """Well and traced volume from the saved full-pass crossings truncated at 64, 100, 250 and 500 circuits: how
    much of the coarse-to-full change is circuit sampling (the halving check tests steps, not circuits)."""
    c = next(x for x in b_candidates() if x["group"] == group)
    field, *_ = candidate_field(params(c["P"]))
    z = np.load(LOGD/f"stageB_full_{group}.npz")
    tr = dict(cross=z["cross"], n=z["n"], lost=z["n"] < z["cross"].shape[1])
    out = {}
    for m in (64, 100, 250, 500):
        a = analyse(field, z["qstar"], z["Q0"], truncated(tr, 2*m), m)
        a.update(nested_counts(a))
        out[str(m)] = dict(well=a.get("well"), n_nested=a["n_nested"], n_nested_to_90=a["n_nested_to_90"],
                           s_outer=a["s_outer"], V_traced_s1_compact=a.get("V_traced_s1_compact"),
                           U_fit_rms_rel=a.get("U_fit_rms_rel"), well_raw=a.get("well_raw"))
        print(m, {k: v for k, v in out[str(m)].items() if k != "well_raw"}, flush=True)
    st = json.loads(STATE_B.read_text())
    st.setdefault("full", {}).setdefault(group, {})["well_vs_circuits"] = out
    safe_write(STATE_B, st, BACKUP/STATE_B.name)
    doc = json.loads(FINDING.read_text(encoding="utf8"))
    doc["stageB"] = st
    safe_write(FINDING, doc, BACKUP/FINDING.name)
    return 0

def summary_b():
    st = json.loads(STATE_B.read_text())
    for kind in ("coarse", "full"):
        for n, r in st[kind].items():
            if "fixed_point" not in r:
                print(kind, n, r.get("skipped"), flush=True)
                continue
            fp = r["fixed_point"]
            el = [r["lines"][i].get("elongation") for i in r["nested"]]
            cl = max(r["lines"][i]["closure_over_a"] for i in r["nested"]) if r["nested"] else None
            io = r.get("iota_surfaces", [])
            J = r.get("J", {})
            spr = {u: max((J[s][u]["spread"] or 0.) for s in J) for u in map(str, U_J)} if J else {}
            top = {u: sum((J[s][u]["topology_changes"] or 0) for s in J) for u in map(str, U_J)} if J else {}
            trp = {u: min(J[s][u]["trapped"] for s in J) for u in map(str, U_J)} if J else {}
            pr = r.get("pressure", {})
            print(kind, n, dict(q_axis=fp["q"], iota_axis=fp.get("iota_axis_abs"), det_J=fp.get("det_J"), R_axis=r.get("R_axis"),
                  n_nested=r["n_nested"], n_to_90=r.get("n_nested_to_90"), s_outer=r["s_outer"], crossing=r["crossing_found"],
                  closure_max=cl, elong=(min(el), max(el)) if el else None, iota_edge=io[-1] if io else None,
                  well=r.get("well"), profile_ratio=r.get("profile_ratio"), V1=r.get("V_traced_s1_compact"),
                  k_ratio=r.get("k_traced_over_k"), beta=({k: v["beta0"] for k, v in pr.items()}), fm=r.get("field_model_64_vs_128"),
                  spread=spr, topo=top, trapped_min=trp, has=r.get("has"), cpu=r.get("cpu_seconds"), sec=r.get("seconds")), flush=True)
    print("cpu_s", st["cpu_s"], flush=True)
    return 0

def analytic_field(omega=.2):
    """Test field: circular axis of radius RB about z (crossing x = 0 at the two straight-centre sections), rigid
    poloidal rotation with d theta/d phi = omega, so iota per circuit = omega and the surfaces are circles."""
    def f(p):
        x, y, z = p.T
        rho = np.hypot(x, y)
        ephi = np.stack([-y/rho, x/rho, 0*x], 1)
        erho = np.stack([x/rho, y/rho, 0*x], 1)
        ez = np.array([0., 0., 1.])
        return ephi+omega*((-z)[:, None]*erho+(rho-RB)[:, None]*ez)/rho[:, None]
    return f


def tracer_checks():
    f = analytic_field(.2)
    fp = fixed_point(f, 128, q0=(.01, -.005))
    Q0 = np.array([[.05, 0.], [.1, 0.]])
    tr = trace(f, q_to_xyz(Q0), 40, 64)
    fits = [surface_fit(np.vstack([Q0[i], tr["cross"][i, :, :2]]), np.zeros(2)) for i in range(2)]
    return dict(fixed_point_err=float(np.hypot(*fp["q"])), iota_axis=fp["iota_axis_abs"],
                iota_surfaces=[x[3] for x in fits], closure=[x[1] for x in fits],
                ok=bool(np.hypot(*fp["q"]) < 1e-6 and abs(fp["iota_axis_abs"]-.2) < 1e-6
                        and all(abs(x[3]-.2) < 1e-4 and x[1] < 1e-8 for x in fits)))


# ---------------------------------------------------------------- checks
def loop_field_exact(a, pts):
    """Analytic field of a circular loop of radius a in z = 0 carrying 1 A (cylindrical, elliptic integrals)."""
    x, y, z = pts.T
    r = np.hypot(x, y)
    a2, r2, z2 = a*a, r*r, z*z
    al2 = a2+r2+z2-2*a*r
    be2 = a2+r2+z2+2*a*r
    k2 = 1-al2/be2
    C = MU0/pi
    K, E = ellipk(k2), ellipe(k2)
    Bz = C/(2*al2*np.sqrt(be2))*((a2-r2-z2)*E+al2*K)
    Br = np.where(r > 0, C*z/(2*al2*np.sqrt(be2)*np.where(r > 0, r, 1))*((a2+r2+z2)*E-al2*K), 0.)
    return np.stack([Br*x/np.where(r > 0, r, 1), Br*y/np.where(r > 0, r, 1), Bz], 1)


def self_checks():
    th = 2*pi*np.arange(64)/64
    loop = np.stack([0.5*np.cos(th), 0.5*np.sin(th), 0*th], 1)
    rng = np.random.default_rng(1)
    pts = rng.uniform(-.3, .3, (200, 3))
    Bc = fa.Coils([("loop", loop, 1.0)])(pts)
    Be = loop_field_exact(0.5, pts)
    loop_err = float(np.max(np.linalg.norm(Bc-Be, axis=1))/np.max(np.linalg.norm(Be, axis=1)))
    P = dict(R=4., h=.3, d=.02, xi0=.41, iota=.16, delta=.25, **DEFAULT_GEOM)
    T = Target(P)
    k, _ = scale_k(T)
    paths, _ = coil_paths(T, k, 64)
    C = fa.Coils(pair_coils(paths, np.linspace(1, 2, NPAIR)))
    q = rng.uniform(-3, 3, (200, 3))*[1, 1, .3]
    B1, B2 = C(q), C(rotate(q))
    sym = float(np.max(np.linalg.norm(rotate(B1)-B2, axis=1))/np.max(np.linalg.norm(B1, axis=1)))
    return dict(loop_vs_analytic=loop_err, loop_ok=loop_err < 1e-5, period_symmetry=sym, period_ok=sym < 1e-9)


# ---------------------------------------------------------------- driver
def reporter(title, keys_):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{digest(HERE.read_bytes())[:12]}", workers=1, workers_max=1)
    rep.plan([Phase(title, keys=list(keys_), weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


def main_a():
    LOGD.mkdir(parents=True, exist_ok=True)
    pause, rep, check = reporter("t373_stageA", ["checks", "search"])
    if pause.requested():
        return 3
    try:
        rep.unit_started("t373_stageA", "checks")
        chk = self_checks()
        print("checks", chk, flush=True)
        rep.unit_done("t373_stageA", "checks")
        rep.unit_started("t373_stageA", "search")
        st = stage_a(log=lambda m: print(m, flush=True), check=check)
        st["checks"] = chk
        st["script_sha256"] = digest(HERE.read_bytes())
        fa.write_json(STATE_A, st, BACKUP/STATE_A.name)
        rep.unit_done("t373_stageA", "search")
    except InterruptedError:
        rep.close(state="paused", message="resume reuses finished fits")
        return 3
    doc = json.loads(FINDING.read_text(encoding="utf8")) if FINDING.exists() else {}
    doc["stageA"] = {k: v for k, v in st.items() if k != "evals"}
    doc["stageA"]["evals"] = [{k: v for k, v in e.items() if k != "currents_unit"} for e in st["evals"]]
    fa.write_json(FINDING, doc, BACKUP/FINDING.name)
    rep.close(state="finished", message=f"{len(st['promoted'])} promoted")
    print("promoted", [p["key"] for p in st["promoted"]], "best", st["best"], flush=True)
    return 0


def diag_a():
    """Diagnostics on the best stage A miss (no promotion): where the normal error sits, and whether it follows
    the coil stand-off or the bend aspect ratio. Variants change module geometry constants temporarily."""
    global NS, NB, NPAIR, START
    st = json.loads(STATE_A.read_text())
    P = {k: v for k, v in st["best"]["P"].items()}
    base = fit(P)
    nb = np.array(base["normal_rms_by_station"])
    la = (np.arange(N_STATIONS)+.5)/N_STATIONS*L0/2
    T = Target(P)
    _, bend, loc = T.seg(la)
    xi, _, W = T.shape(la)
    groups = dict(straight=~bend, bend_ramps=bend & (W < 1), bend_core=bend & (W >= 1))
    out = dict(best_key=st["best"]["key"], base=dict(normal_rms=base["normal_rms"], axis_rms=base["axis_rms"],
               by_group={g: float(np.sqrt(np.mean(nb[m]**2))) for g, m in groups.items()}))
    rows = []
    saved = (NS, NB, NPAIR, START)
    for name, ns, nb_, startm in (("loops doubled (32 per straight, 24 per bend)", 2*NS, 2*NB, START),
                                  ("loops x1.5 (24, 18)", 24, 18, START)):
        NS, NB, NPAIR, START = ns, nb_, ns+nb_, startm
        try:
            r = fit(P)
        finally:
            NS, NB, NPAIR, START = saved
        rows.append(dict(variant=name, normal_rms=r["normal_rms"], axis_rms=r["axis_rms"], peak=r["peak"],
                         R_meas=r["R_meas"], k=r["k"]))
    out["variants"] = rows
    full = fit(P, n_seg=128, full=True)
    out["best_engineering"] = {k: full[k] for k in ("B_axis_min_T", "peak_current_MA", "total_conductor_MAm", "sizes",
                                                    "smallest_area_feasible_size", "geometry")}
    out["best_engineering"]["coil_length_m_range"] = [min(full["coil_length_m"]), max(full["coil_length_m"])]
    out["best_verify"] = {str(n): {q: fit(P, n_seg=n)[q] for q in ("axis_rms", "normal_rms", "peak", "R_meas")} for n in (128, 256)}
    out["note"] = ("diagnostic only, outside the declared family (coil count); a first try that moved the coils closer "
                   "or doubled the bend radius was confounded by discrete-coil ripple and is not reported as evidence")
    st["diagnostics"] = out
    fa.write_json(STATE_A, st, BACKUP/STATE_A.name)
    doc = json.loads(FINDING.read_text(encoding="utf8"))
    doc["stageA"]["diagnostics"] = out
    fa.write_json(FINDING, doc, BACKUP/FINDING.name)
    print(json.dumps(out, indent=1), flush=True)
    return 0


def probe():
    t = monotonic()
    r = fit(dict(R=4., h=.3, d=0., xi0=.41, iota=.16, delta=.25, **DEFAULT_GEOM))
    print(json.dumps({k: v for k, v in r.items() if k != "currents_unit"}, indent=1), flush=True)
    print(f"one fit {monotonic()-t:.2f} s", flush=True)
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["probe", "A", "diagA", "A2", "A2x", "probeB", "B", "diagB", "wellconv", "summaryB"])
    args = ap.parse_args()
    if args.mode == "probe":
        sys.exit(probe())
    if args.mode == "A":
        sys.exit(main_a())
    if args.mode == "diagA":
        sys.exit(diag_a())
    if args.mode == "A2":
        sys.exit(main_a2(31*60.))
    if args.mode == "A2x":
        sys.exit(main_a2(31*60., redo_phase2=True))
    if args.mode == "probeB":
        sys.exit(main_b(probe_only=True))
    if args.mode == "B":
        sys.exit(main_b())
    if args.mode == "diagB":
        sys.exit(diag_b())
    if args.mode == "wellconv":
        sys.exit(well_convergence())
    if args.mode == "summaryB":
        sys.exit(summary_b())
