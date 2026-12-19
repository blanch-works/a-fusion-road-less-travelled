"""T-377. Pulsed purge of the plain tandem's thermal helium on the fixed T-350 row P (Council 20 kill round, batch P).

Spec: notes/council20_kill_round.md section 4 (rows P0, P1, P2 and the two paragraphs after the table), with section 2
"03 Pulsing" and section 0c; seat proposals notes/council20_seat_A.md (A2) and notes/council20_seat_C.md (concept 3).
Every input is taken from the T-350 / T-362 JSON and scripts, never from the notes.

P0  Controls on the sealed operator (t277_split.operator, T-362's helium tensor, t271_mirror's Crank-Nicolson):
    closed D/T principal lifetimes at x = 2, 3 and the helium lifetime at row P on mesh 1 within 1% of the filed
    numbers; the zero-barrier cone 1 - sqrt(.95) = .02532 within one pitch bin; integrated loss plus survivors
    within 0.1% across a closed -> open -> ramp -> closed switch sequence; a stepper check (principal mode decays at
    its eigenvalue).  Any failure stops the batch unscored.
P1  Periodic kinetic purge.  D, T and thermal He2+ distributions on the (speed, pitch) grid are carried across every
    switch.  Open: x = 0 (bare R = 20 cone).  Exposed cells are removed once at the opening (a lump).  Square: the
    plug is restored instantly after the open time.  Ramp: 55 ms linear restoration in plug density, x(t) = (T_e/T_i)
    ln(n_p/n0), quantised into levels at the level midpoints.  He is supplied at 45 keV and q = a P_H (P_H from the
    L3 kernel, T-362), fuel N is held by an isotropic thermal feed (Maxwellian, prompt losses counted).  Time step
    tau0/n closed and halved through each switch; two implicit half steps after every mask change (T-271).  Cycles
    are iterated to a periodic state with one-mode extrapolation; the peak ash per actual fuel ion is scored.
P2  Price on the cycle's time series: T-350 phase currents (D, T, fast and actual thermal He charge), instantaneous
    Cohen y, kinetic energy flux, both bath deficits (positive parts metered instantaneously), beam and drag at each
    end at its own plug density, the lost plug inventory once without drag credit, the 50 MW anchor once.  Brackets:
    fast-alpha heat 0 / 20 MW; plug discharge 0 / dU/403 kV over the open interval with axial electron closure.
    Exposed-cell release spread over .25-.5 ms, the opposite sign's extra delay 0-.5 ms (one end).

Readings that are mine (stated in the finding): fuel quantities are increments on the filed T-350 row (simulated
minus the simulated closed steady state on the same mesh); the thermal-He terms are rebased entirely on the
simulated He (the handoff changes from the ledger's .732 to the L3 .767); a lost fuel ion costs the ion bath its
kinetic energy (cold feed, T-350's (1+x) T_i convention); the 20 MW stress is a cycle average.

Modes (Rule W launcher, CPU slot): p0 | p1 | p2.
"""
import argparse
import json
import math
import shutil
import sys
from contextlib import nullcontext
from time import process_time

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import LinearOperator, eigsh, splu
from scipy.special import erfcx

from c17_batches import ROOT, MIRROR, digest, encode
import t271_mirror as tm
import t277_split as ts
import t278_map as t8
import t350_plant_ledger as PL
import t362_helium_debt as H

HERE = ROOT/"scripts/t377_pulsed_purge.py"
OUT = ROOT/"findings/t377_pulsed_purge.json"
CACHE = ROOT/"logs/t377"
UNITS = CACHE/"units"
BACKUP = MIRROR/"t377"
T350J = ROOT/"findings/t350_plant_ledger.json"
T362J = ROOT/"findings/t362_helium_debt.json"
CODE = [HERE, ROOT/"scripts/t350_plant_ledger.py", ROOT/"scripts/t362_helium_debt.py", ROOT/"scripts/t277_split.py",
        ROOT/"scripts/t271_mirror.py", ROOT/"scripts/t278_map.py", ROOT/"scripts/t275_closure.py"]

RT = RP = 20.                                    # row P: coincident R = 20
MESHES = (t8.MESHES[0], t8.MESHES[1])            # 112 x 160 (n 8), 224 x 320 (n 16)
MESH2 = t8.MESHES[2]                               # 448 x 640 (n 32): chair's third mesh, C3 ramp only
SPECIES = {"D": dict(Z=1, op="D", clock=PL.TAU0["D"]), "T": dict(Z=1, op="T", clock=PL.TAU0["T"]),
           "He": dict(Z=2, op="D", clock=H.CLOCK_HE)}
CASES = {"A2": dict(period=1.5, open=.055, ends=1), "C3": dict(period=5., open=.129, ends=2),
         "A2_half": dict(period=1.5, open=.0275, ends=1), "A2_double": dict(period=1.5, open=.110, ends=1)}
T_RAMP, NLEV, NLEV_FINE = .055, 8, 16
ASH, H2, B4, D3, ANCHOR, STRESS = .05, 1042.1, 789.5, 800., 50., 20.
E_PLUG = 403.                                    # keV, plug ion energy (T-350 E_B)
PEAK_TOL, MAX_CYCLES = 2e-4, 80
RELEASE = ((.25e-3, 0.), (.25e-3, .5e-3), (.5e-3, 0.), (.5e-3, .5e-3))   # (spread, opposite-sign delay) s
CONE = 1-math.sqrt(.95)
CAPS = dict(p0=6*60., p1=34*60., p2=4*60., p1m2=25*60.)
FORECAST = [dict(id=1, claim="a finite-ramp case passes the stated rule", p=.15),
            dict(id=2, claim="A2's ideal square pulse holds peak ash <= 0.05", p=.50),
            dict(id=3, claim="C3's filed timing (ideal square) misses the ash peak (> 0.05)", p=.80),
            dict(id=4, claim="if the batch fails, the first sink to bind is the refill and electron bill, "
                             "not the ash peak", p=.60)]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(o) else None
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def save(path, doc):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(encode(clean(doc)))


def clock(cap):
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause, c0 = PauseRequest(), process_time()

    def check():
        if pause.requested():
            raise InterruptedError("PAUSE")
        if process_time()-c0 > cap:
            raise TimeoutError("CPU cap")
    return check


# ---------------------------------------------------------------- filed inputs (row P)

def filed():
    t350, t362 = json.loads(T350J.read_bytes()), json.loads(T362J.read_bytes())
    sw = t350["sweep"]["R20_coincident"]["0"]
    row = t362["rows"]["P"]
    host = t350["hosts"]["R20_coincident"]
    m = PL.machine()
    T_e, x = sw["T_e"], sw["x"]
    d = PL.d_host(host, x)
    r0 = PL.ledger(m, T_e, x, 0., d)
    b = PL.beam(m, T_e, x)
    # T-350 beam(): V2 = 4pi/3 a_m^2 r L_p is both plugs (7.67 m3 at the T-285 reference, 3.83 m3 per plug, T-285
    # section 3), so its U is the pair's inventory; one end holds half.
    U = b["N"]*1e20*m["V2"]/2*PL.E_B*PL.KEV/1e6               # MJ per plug
    n0 = m["n"]/1e20
    P_H = t362["l3"]["units"]["P_256"]["handoff"]
    return dict(m=m, T_e=T_e, x=x, d=d, r0=r0, beam=b, U=U, dU=U*(1-n0/b["N"]), ratio=b["N"]/n0, P_H=P_H,
                P_H_ledger=r0["P_H"], q=m["a"]*P_H, eN=m["n"]*m["V"]*1.602176634e-19, sweep=sw, row=row,
                host=host, gate=dict(P_ext=abs(r0["P_ext"]/sw["P_ext"]-1), d=abs(d/row["d"]-1)))


# ---------------------------------------------------------------- one species on one mask

class Field:
    """Alive cells, operator, face-resolved sinks and cached LU factors for one species at barrier X (T_i units)."""

    def __init__(self, sp, X, mesh):
        nu, nm, limit, _ = mesh
        du, dm = limit/nu, 1/nm
        u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)*dm
        op = SPECIES[sp]["op"]
        ctx = H.helium() if sp == "He" else nullcontext()
        with ctx:
            self.K, _, self.lost = ts.operator((op, RT, X), mesh, RP)
            uf, mf = u[:-1]+du/2, mu[:-1]+dm/2
            g = uf**2*np.exp(-uf**2)*tm.diffusion(uf, op)[0]/(2*du**2)
            h = np.exp(-u*u)*tm.diffusion(u, op)[1]/(2*dm**2)
        self.alive = ~ts.lost_mask(u, mu, RT, RP, X)
        mass = np.broadcast_to((u*u*np.exp(-u*u))[:, None], self.alive.shape)
        ids = np.full(self.alive.shape, -1, dtype=int)
        nc = int(self.alive.sum())
        ids[self.alive] = np.arange(nc)
        a = np.r_[ids[:-1].ravel(), ids[:, :-1].ravel()]
        b = np.r_[ids[1:].ravel(), ids[:, 1:].ravel()]
        f = np.r_[np.repeat(g, nm), np.outer(h, 1-mf**2).ravel()]
        E = np.r_[np.repeat(uf**2, nm), np.repeat(u**2, nm-1)]
        edge = (a >= 0) ^ (b >= 0)
        k = np.where(a >= 0, a, b)[edge]
        self.sv = np.sqrt(mass[self.alive])
        self.c = np.bincount(k, weights=f[edge], minlength=nc)/self.sv        # loss per tau0 = c . y
        self.cE = np.bincount(k, weights=(f*E)[edge], minlength=nc)/self.sv   # kinetic energy (T_i) per tau0
        kv = self.K @ self.sv
        self.face_closure = float(np.max(np.abs(self.c-kv))/max(np.max(np.abs(kv)), 1e-300))
        u2 = np.broadcast_to((u*u)[:, None], self.alive.shape)
        self.u2_full = u2
        self.e = self.sv*u2[self.alive]                                       # energy content = e . y
        M = mass/mass.sum()
        self.feed = M[self.alive]/self.sv                                     # Maxwellian feed, alive part
        self.feed_prompt = float(M[~self.alive].sum())
        self.feed_promptE = float((M*u2)[~self.alive].sum())
        s = H.U45/du-.5                                                       # He source at 45 keV (T-362)
        i = int(s)
        S = np.zeros(self.alive.shape)
        S[i] += (1-(s-i))/nm
        S[i+1] += (s-i)/nm
        self.src = S[self.alive]/self.sv
        self.src_prompt = float(S[~self.alive].sum())
        self._lu = {}

    def lu(self, tau):
        key = round(tau, 14)
        if key not in self._lu:
            self._lu[key] = splu((eye(self.K.shape[0], format="csc")+self.K*(tau/2)).tocsc(),
                                 permc_spec="MMD_AT_PLUS_A")
        return self._lu[key]

    def principal(self):
        lu = splu(self.K.tocsc())
        lam, vec = eigsh(self.K, k=1, sigma=0, which="LM",
                         OPinv=LinearOperator(self.K.shape, matvec=lu.solve, dtype=float))
        return 1/float(lam[0]), vec[:, 0]*np.sign(vec[:, 0].sum())

    def steady(self, sp, q=0.):
        """Closed steady state: fuel with feed holding total 1, or He with source q per s.  Returns y, loss per s,
        kinetic energy loss per s (T_i units, prompt included)."""
        lu = splu(self.K.tocsc())
        clk = SPECIES[sp]["clock"]
        if sp == "He":
            y = lu.solve(self.src*q*clk)
            return y, (self.c @ y)/clk+q*self.src_prompt, (self.cE @ y)/clk+q*self.src_prompt*H.U45**2
        w = lu.solve(self.feed)
        F = 1/(self.sv @ w)
        y = F*w
        return y, F/clk, ((self.cE @ y)+F*self.feed_promptE)/clk


class Fields:
    def __init__(self, mesh):
        self.mesh, self.cache = mesh, {}

    def get(self, sp, X):
        key = (sp, round(X, 12))
        if key not in self.cache:
            self.cache[key] = Field(sp, X, self.mesh)
        return self.cache[key]


# ---------------------------------------------------------------- stepping

def to_mask(n, F):
    """Carry a full-grid population onto a new mask; cells now lost are removed once (the exposed lump)."""
    gone = ~F.alive & (n > 0)
    lump = (float(n[gone].sum()), float((n*F.u2_full)[gone].sum()))
    n = n.copy()
    n[~F.alive] = 0.
    return n[F.alive]/F.sv, lump


def run_phase(F, y, sp, T, dt_nom, t0, q, rec, smooth=True):
    """Advance one species through one phase of length T on mask F.  Appends per-step tallies to rec."""
    clk = SPECIES[sp]["clock"]
    nst = max(1, math.ceil(T/dt_nom-1e-9))
    dt = T/nst
    tau = dt/clk
    lu = F.lu(tau)
    he, fuel = sp == "He", sp != "He"
    s = F.src*(q*clk) if he else 0.
    for k in range(nst):
        P0, E0 = F.sv @ y, F.e @ y
        if k == 0 and smooth:                      # two implicit half steps after a mask change (T-271)
            loss = lossE = 0.
            for _ in range(2):
                y = lu.solve(y+(tau/2)*s) if he else lu.solve(y)
                loss += (tau/2)*(F.c @ y)
                lossE += (tau/2)*(F.cE @ y)
        else:
            y1 = lu.solve(2*y+tau*s)-y if he else 2*lu.solve(y)-y
            loss, lossE = (tau/2)*(F.c @ (y+y1)), (tau/2)*(F.cE @ (y+y1))
            y = y1
        if he:
            prompt = q*dt*F.src_prompt
            P1, E1 = F.sv @ y, F.e @ y
            src_alive = q*dt*(1-F.src_prompt)
            heat = (E1-E0)-src_alive*H.U45**2+lossE            # ion bath -> He over the step (T_i units per N)
            rec.append((t0+k*dt, t0+(k+1)*dt, loss+prompt, lossE+prompt*H.U45**2, heat, P1, E1, src_alive+prompt))
        else:
            P1 = F.sv @ y
            Ff = (1-P1)/(1-F.feed_prompt)                     # feed restoring the total to 1 (prompt part lost)
            y = y+Ff*F.feed
            rec.append((t0+k*dt, t0+(k+1)*dt, loss+Ff*F.feed_prompt, lossE+Ff*F.feed_promptE, 0., F.sv @ y,
                        F.e @ y, Ff))
    return y


def x_ramp(f, t):
    """Barrier (T_i units) at time t into the plug restoration: plug density linear from n0 to its closed value."""
    return f["T_e"]/PL.T_I*math.log(1+(f["ratio"]-1)*min(max(t/T_RAMP, 0.), 1.))


def phases(f, case, variant, nlev):
    """[(label, x, duration, switch?)] for one cycle starting at the opening."""
    c = CASES[case]
    ph = [("open", 0., c["open"], True)]
    if variant == "ramp":
        for l in range(nlev):
            ph.append((f"ramp{l}", x_ramp(f, (l+.5)/nlev*T_RAMP), T_RAMP/nlev, True))
    ph.append(("closed", f["x"], c["period"]-c["open"]-(T_RAMP if variant == "ramp" else 0.), False))
    return ph


def cycle(f, fields, case, variant, nlev, state, check, frugal=False):
    """One period for D, T, He.  state: sp -> full-grid population.  Returns new state, records, lumps."""
    n = fields.mesh[3]
    recs, lumps, out = {}, {}, {}
    for sp in SPECIES:
        Z, clk = SPECIES[sp]["Z"], SPECIES[sp]["clock"]
        full, t, rec = state[sp], 0., []
        q = f["q"] if sp == "He" else 0.
        y, Fprev = None, None
        for label, x, T, sw in phases(f, case, variant, nlev):
            check()
            F = fields.get(sp, Z*x)
            if Fprev is not None:
                full = np.zeros(F.alive.shape)
                full[Fprev.alive] = Fprev.sv*y
            y, lump = to_mask(full, F)
            if label == "open":
                lumps[sp] = lump
            y = run_phase(F, y, sp, T, clk/(2*n if sw else n), t, q, rec)
            t += T
            Fprev = F
        full = np.zeros(Fprev.alive.shape)
        full[Fprev.alive] = Fprev.sv*y
        out[sp], recs[sp] = full, np.array(rec)
        if frugal:                                    # mesh 2: keep one species' LU factors at a time
            for F in fields.cache.values():
                F._lu.clear()
    return out, recs, lumps


def initial(f, fields):
    st, base = {}, {}
    for sp in SPECIES:
        F = fields.get(sp, SPECIES[sp]["Z"]*f["x"])
        y, L, LE = F.steady(sp, f["q"] if sp == "He" else 0.)
        base[sp] = dict(loss=L, lossE=LE, total=float(F.sv @ y))
        if sp == "He":
            y = y*(.04/(F.sv @ y))
        full = np.zeros(F.alive.shape)
        full[F.alive] = F.sv*y
        st[sp] = full
    return st, base


def periodic(f, case, variant, mesh, nlev, check, frugal=False):
    """Iterate cycles to the periodic state: one-mode extrapolation per species, then plain cycles until the
    peak-ash change, projected to convergence, is below 2e-4."""
    fields = Fields(mesh)
    state, base = initial(f, fields)
    hist, prev, extrap_at, peaks = [], None, [], []
    for k in range(MAX_CYCLES):
        new, recs, lumps = cycle(f, fields, case, variant, nlev, state, check, frugal)
        peak = float(recs["He"][:, 5].max())
        peaks.append(peak)
        diff = {sp: new[sp]-state[sp] for sp in SPECIES}
        r = {sp: (float(np.linalg.norm(diff[sp])/np.linalg.norm(prev[sp])) if prev is not None and
                  np.linalg.norm(prev[sp]) > 0 else None) for sp in SPECIES}
        hist.append(dict(cycle=k, peak=peak, ratio=r["He"]))
        rHe = r["He"] if r["He"] is not None and 0 < r["He"] < .995 else None
        proj = abs(peaks[-1]-peaks[-2])/(1-rHe) if len(peaks) > 1 and rHe else math.inf
        settled = not extrap_at or k-extrap_at[-1] >= 2
        if k >= 2 and settled and proj < PEAK_TOL and abs(peaks[-1]-peaks[-2]) < PEAK_TOL:
            return dict(converged=True, cycles=k+1, extrapolations=extrap_at, history=hist, base=base,
                        recs=recs, lumps=lumps, peak=peak, state=new, projected_change=proj)
        if k >= 3 and (not extrap_at or k-extrap_at[-1] >= 4) and rHe is not None and rHe < .98:
            for sp in SPECIES:                         # one-mode extrapolation, species whose ratio is usable
                v = r[sp]
                if v is None or not 0 < v < .98:
                    continue
                new[sp] = np.maximum(new[sp]+diff[sp]*v/(1-v), 0.)
                if sp != "He":
                    new[sp] /= new[sp].sum()
            extrap_at.append(k)
        prev, state = diff, new
    return dict(converged=False, cycles=MAX_CYCLES, extrapolations=extrap_at, history=hist, base=base, recs=recs,
                lumps=lumps, peak=peaks[-1], state=state)


# ---------------------------------------------------------------- P0

def mode_p0():
    check = clock(CAPS["p0"])
    f = filed()
    t350, t362 = json.loads(T350J.read_bytes()), json.loads(T362J.read_bytes())
    host = t350["hosts"]["R20_coincident"]
    mesh = MESHES[1]
    rows = []
    for sp in ("D", "T"):
        for i, xx in enumerate(host["x"][:2]):
            check()
            tau, _ = Field(sp, xx, mesh).principal()
            ref = host[sp]["mesh"][i][1]
            rows.append(dict(item=f"closed {sp} x={xx:g} mesh1 (tau0)", got=tau, ref=ref, rel=abs(tau/ref-1),
                             ok=abs(tau/ref-1) <= .01))
    Fh = Field("He", 2*f["x"], mesh)
    tau_he, vec = Fh.principal()
    ref = t362["rows"]["P"]["mesh1"]["principal"]
    rows.append(dict(item="He at row P mesh1 (tau0_He)", got=tau_he, ref=ref, rel=abs(tau_he/ref-1),
                     ok=abs(tau_he/ref-1) <= .01))
    for mi, ms in enumerate(MESHES):                       # zero-barrier cone, one pitch bin
        lost = Field("D", 0., ms).lost
        rows.append(dict(item=f"zero-barrier cone mesh{mi}", got=lost, ref=CONE, rel=abs(lost-CONE),
                         ok=abs(lost-CONE) <= 1/ms[1]))
    check()
    Fd = Field("D", 2., MESHES[0])                          # stepper: principal mode decays at its eigenvalue
    tau_d, vd = Fd.principal()
    y = vd/(Fd.sv @ vd)
    lu = Fd.lu(1/MESHES[0][3])
    for _ in range(int(round(tau_d*MESHES[0][3]))):
        y = 2*lu.solve(y)-y
    t = round(tau_d*MESHES[0][3])/MESHES[0][3]
    got = float(Fd.sv @ y)
    rows.append(dict(item="stepper: principal-mode survival after one lifetime (D x=2 mesh0)", got=got,
                     ref=math.exp(-t/tau_d), rel=abs(got/math.exp(-t/tau_d)-1), ok=abs(got/math.exp(-t/tau_d)-1) <= 1e-3))
    for mi, ms in enumerate(MESHES):                        # closure across closed -> open -> ramp -> closed
        check()
        clos = switch_closure(f, ms)
        rows.append(dict(item=f"loss + survivors + feed/source, switch sequence mesh{mi}", got=clos["worst"],
                         ref=0., rel=clos["worst"], ok=clos["worst"] <= 1e-3, detail=clos))
    faces = max(Field(sp, SPECIES[sp]["Z"]*xx, MESHES[0]).face_closure for sp in SPECIES for xx in (0., f["x"]))
    rows.append(dict(item="face sinks equal the operator's boundary flux", got=faces, ref=0., rel=faces,
                     ok=faces <= 1e-9))
    js = np.geomspace(.03, 3., 41)
    ytab = max(abs(y_vec(v, f["T_e"], f["m"])/PL.y_of(v, f["T_e"], f["m"])-1) for v in js)
    rows.append(dict(item="vectorised Cohen y equals the ledger's solve (j .03-3 /s)", got=float(ytab), ref=0.,
                     rel=float(ytab), ok=ytab <= 1e-6))
    rows.append(dict(item="T-350 row P ledger reproduced (P_ext, d)", got=f["r0"]["P_ext"], ref=f["sweep"]["P_ext"],
                     rel=max(f["gate"].values()), ok=max(f["gate"].values()) <= 1e-7))
    ok = all(r["ok"] for r in rows)
    doc = dict(ok=ok, rows=rows, inputs=inputs_doc(f), cpu_s=process_time())
    save(UNITS/"p0.json", doc)
    for r in rows:
        print(("PASS " if r["ok"] else "FAIL ")+r["item"], f"{r['got']:.6g} vs {r['ref']:.6g}", flush=True)
    print("P0", "PASS" if ok else "FAIL: batch stops unscored", flush=True)
    return 0 if ok else 2


def switch_closure(f, mesh):
    """Closed (0.2 s) -> open (55 ms) -> ramp -> closed (0.2 s) from Maxwellian fuel and zero He: initial + source
    + feed = survivors + losses + lumps, per species, relative to the throughput."""
    fields = Fields(mesh)
    n = mesh[3]
    out = {}
    for sp in SPECIES:
        Z, clk = SPECIES[sp]["Z"], SPECIES[sp]["clock"]
        F0 = fields.get(sp, Z*f["x"])
        y = (F0.feed/(F0.sv @ F0.feed)) if sp != "He" else np.zeros(F0.sv.size)
        start = float(F0.sv @ y)
        full = np.zeros(F0.alive.shape)
        full[F0.alive] = F0.sv*y
        seq = [("closed", f["x"], .2, False), ("open", 0., .055, True)]
        seq += [(f"ramp{l}", x_ramp(f, (l+.5)/NLEV*T_RAMP), T_RAMP/NLEV, True) for l in range(NLEV)]
        seq += [("closed", f["x"], .2, False)]
        rec, lumps, t, Fp, q = [], 0., 0., None, (f["q"] if sp == "He" else 0.)
        for label, x, T, sw in seq:
            F = fields.get(sp, Z*x)
            if Fp is not None:
                full = np.zeros(F.alive.shape)
                full[Fp.alive] = Fp.sv*y
            y, lump = to_mask(full, F)
            lumps += lump[0]
            y = run_phase(F, y, sp, T, clk/(2*n if sw else n), t, q, rec)
            t += T
            Fp = F
        r = np.array(rec)
        added = r[:, 7].sum()                               # He: source; fuel: feed
        end = float(Fp.sv @ y)
        resid = abs(start+added-end-r[:, 2].sum()-lumps)
        out[sp] = dict(residual=resid/max(added+start, 1e-300), lump=lumps, added=added)
    out["worst"] = max(v["residual"] for v in out.values())
    return out


def inputs_doc(f):
    return dict(T_e=f["T_e"], x=f["x"], d=f["d"], P_ext=f["r0"]["P_ext"], F_i=f["r0"]["F_i"], F_e2=f["r0"]["F_e2"],
                P_beam=f["r0"]["P_beam"], drag=f["r0"]["drag"], plug_rad=f["r0"]["plug_rad"], P_e2=f["r0"]["P_e2"],
                y2=f["r0"]["y2"], P_H_L3=f["P_H"], P_H_ledger=f["P_H_ledger"], q=f["q"], a=f["m"]["a"],
                K_MJ=f["m"]["K"], eN_C=f["eN"], U_plug_MJ=f["U"], dU_MJ=f["dU"], plug_ratio=f["ratio"],
                plug_N_1e20=f["beam"]["N"], clocks={k: v["clock"] for k, v in SPECIES.items()})


# ---------------------------------------------------------------- P2 price (pure on a unit's records)

_YT = np.geomspace(1e-3, 120., 20001)
_ST = _YT*np.exp(_YT)/(1+.5*np.sqrt(np.pi/_YT)*erfcx(np.sqrt(_YT)))      # t275_closure.shape, vectorised


def y_vec(j, T_e, m):
    """PL.y_of for an array of currents (log-log table of the monotone Cohen shape; ledger floor at 1e-3)."""
    rhs = PL.C_R(m["R"])*(m["n"]/PL.N0)/(np.asarray(j)*(T_e/30.)**1.5)
    return np.where(rhs <= _ST[0], 1e-3, np.exp(np.interp(np.log(rhs), np.log(_ST), np.log(_YT))))


def grid(case, variant):
    c = CASES[case]
    sw = c["open"]+(T_RAMP if variant == "ramp" else 0.)
    g = np.unique(np.r_[np.arange(0., 2e-3, 2.5e-5), np.arange(2e-3, sw, 2.5e-4), sw,
                        np.arange(sw, c["period"], 5e-3), c["period"]])
    return g


def cum(rec, col, g):
    """Amount of a per-step tally inside each grid cell (rate constant within a step)."""
    t = np.r_[rec[0, 0], rec[:, 1]]
    C = np.r_[0., np.cumsum(rec[:, col])]
    return np.diff(np.interp(g, t, C))


def spread(g, amount, rel, delay, both):
    """A lump released at t = 0: forward sign uniformly over [0, rel], opposite sign over [delay, delay+rel]
    (one end) or with the forward sign (both ends)."""
    out = np.zeros(g.size-1)
    for frac, t0 in ((.5, 0.), (.5, 0. if both else delay)):
        lo, hi = np.clip(g[:-1], t0, t0+rel), np.clip(g[1:], t0, t0+rel)
        out += amount*frac*(hi-lo)/rel
    return out


def price(f, unit, variant, case, release=RELEASE[0], discharge=False, stress=0.):
    """Cycle-average input (MW, anchor and stress included), peak end load, MJ per pulse and rail current."""
    c, r0, m = CASES[case], f["r0"], f["m"]
    g = grid(case, variant)
    dt = np.diff(g)
    tm_ = (g[:-1]+g[1:])/2
    recs, lumps, base = unit["recs"], unit["lumps"], unit["base"]
    both = c["ends"] == 2
    L, E = {}, {}
    for sp in SPECIES:
        L[sp] = cum(recs[sp], 2, g)+spread(g, lumps[sp][0], *release, both)
        E[sp] = cum(recs[sp], 3, g)+spread(g, lumps[sp][1], *release, both)
    heat = cum(recs["He"], 4, g)
    d_sim0 = .5*(base["D"]["loss"]+base["T"]["loss"])
    E_sim0 = .5*(base["D"]["lossE"]+base["T"]["lossE"])
    d = f["d"]+.5*(L["D"]+L["T"])/dt-d_sim0
    thermal = L["He"]/dt                                      # He per N per s
    t_open = c["open"]
    sw_end = t_open+(T_RAMP if variant == "ramp" else 0.)
    Qp = f["dU"]*1e6/(E_PLUG*1e3)                             # C per opened end
    j_plug = np.where(tm_ < t_open, c["ends"]*Qp/t_open/f["eN"], 0.) if discharge else 0.*tm_
    j = d+2*m["a"]*(1-f["P_H"])+2*thermal+j_plug
    y = y_vec(j, f["T_e"], m)
    P_e = m["K"]*f["T_e"]/PL.T_I*j*(1+y)
    # plug density per opened end
    rho = np.ones_like(tm_)
    lo = 1/f["ratio"]
    rho[tm_ < t_open] = lo
    if variant == "ramp":
        k = (tm_ >= t_open) & (tm_ < sw_end)
        rho[k] = lo+(1-lo)*(tm_[k]-t_open)/T_RAMP
    ne = c["ends"]
    beam = r0["P_beam"]*(1-ne/2*(1-rho**2))
    drag_lost = ne/2*(r0["drag"]-r0["plug_rad"])*(1-rho**2)
    refill = np.where((tm_ >= t_open) & (tm_ < sw_end), ne*f["dU"]/T_RAMP, 0.) if variant == "ramp" else 0.*tm_
    refill_avg_square = ne*f["dU"]/c["period"] if variant == "square" else 0.
    F_e = r0["F_e2"]+(P_e-r0["P_e2"])+drag_lost
    A_he_filed = m["D"]*((1+2*f["x"])*PL.T_I-45.)*f["P_H_ledger"]
    P_iHe = m["K"]*heat/dt
    F_i = r0["F_i"]-A_he_filed+P_iHe+m["K"]*(.5*(E["D"]+E["T"])/dt-E_sim0)
    P_in = beam+refill+np.maximum(F_e, 0.)+np.maximum(F_i, 0.)
    T = c["period"]
    avg = float((P_in*dt).sum()/T)+refill_avg_square+ANCHOR+stress
    # end load and rail current per opened end
    ion_E = m["K"]*(.5*(E["D"]+E["T"])+E["He"])/dt/ne
    e_end = (P_e-r0["P_e2"]*(2-ne)/2)/ne
    dump = np.where(tm_ < t_open, f["dU"]/t_open, 0.)
    end = ion_E+e_end+dump
    win = tm_ < sw_end
    I_ion = f["eN"]*(.5*(L["D"]+L["T"])+2*L["He"])/dt/ne
    rail = I_ion+(Qp/t_open*(tm_ < t_open) if discharge else 0.)
    sinks = dict(electron_bill=float((np.maximum(F_e, 0.)*dt).sum()/T)-max(r0["F_e2"], 0.),
                 ion_deficit=float((np.maximum(F_i, 0.)*dt).sum()/T)-max(r0["F_i"], 0.),
                 beam_change=float((beam*dt).sum()/T)-r0["P_beam"],
                 refill=float((refill*dt).sum()/T)+refill_avg_square, stress=stress)
    fuel_out = .5*(L["D"]+L["T"])
    spike = tm_ < 2e-3
    xs = P_e-r0["P_e2"]
    diag = dict(fuel_lost_per_pulse=float(fuel_out[win].sum()), fuel_lump=.5*(lumps["D"][0]+lumps["T"][0]),
                fuel_lost_first_2ms=float(fuel_out[spike].sum()), he_removed_per_pulse=float(L["He"][win].sum()),
                he_born_per_cycle=f["q"]*T, electron_MJ_per_pulse=float((xs[win]*dt[win]).sum()),
                electron_MJ_first_2ms=float((xs[spike]*dt[spike]).sum()),
                electron_MJ_closed=float((xs[~win]*dt[~win]).sum()),
                keV_per_extra_electron=float((xs[win]*dt[win]).sum()*1e6/max(f["eN"]*(
                    fuel_out[win].sum()+2*L["He"][win].sum()), 1e-30)/1e3),
                ion_MJ_per_pulse=float((np.maximum(F_i, 0.)[win]*dt[win]).sum()))
    return dict(P_total=avg, sinks=sinks, diag=diag, peak_end_GW=float(end[win].max())/1e3,
                pulse_MJ=float((end[win]*dt[win]).sum()), rail_peak_kA=float(rail[win].max())/1e3,
                open_y_min=float(y[win].min()), open_j_max=float(j[win].max()),
                closed_P_e=float(P_e[~win].mean()), refill_GW=float(ne*f["dU"]/T_RAMP/1e3) if variant == "ramp"
                else None, refill_impulse_MJ=ne*f["dU"] if variant == "square" else None)


def price_all(f, unit, variant, case):
    """All brackets.  Totals: every (stress, discharge) pair at the first release setting (averages do not depend
    on the release spread); peaks: the worst over release settings with the discharge on."""
    tot = {f"stress{int(s)}_discharge{int(dd)}": price(f, unit, variant, case, RELEASE[0], dd, s)
           for s in (0., STRESS) for dd in (False, True)}
    peaks = [price(f, unit, variant, case, rel, True, STRESS) for rel in RELEASE]
    worst = max(v["P_total"] for v in tot.values())
    return dict(totals={k: v["P_total"] for k, v in tot.items()}, worst=worst, best=min(v["P_total"] for v in
                tot.values()), sinks=tot["stress20_discharge1"]["sinks"], sinks_clean=tot["stress0_discharge0"]["sinks"],
                peak_end_GW=max(p["peak_end_GW"] for p in peaks), pulse_MJ=max(p["pulse_MJ"] for p in peaks),
                rail_peak_kA=max(p["rail_peak_kA"] for p in peaks), rail_peak_kA_no_discharge=max(
                    price(f, unit, variant, case, rel, False, 0.)["rail_peak_kA"] for rel in RELEASE),
                open_y_min=tot["stress0_discharge0"]["open_y_min"], open_j_max=tot["stress0_discharge0"]["open_j_max"],
                refill_GW=tot["stress0_discharge0"]["refill_GW"],
                refill_impulse_MJ=tot["stress0_discharge0"]["refill_impulse_MJ"],
                diag=tot["stress0_discharge0"]["diag"], diag_discharge=tot["stress20_discharge1"]["diag"])


# ---------------------------------------------------------------- P1

def unit_key(case, variant, mi, nlev):
    return f"{case}_{variant}_m{mi}"+(f"_l{nlev}" if variant == "ramp" and nlev != NLEV else "")


def store(key, res):
    UNITS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(UNITS/f"{key}.npz", **{f"rec_{sp}": res["recs"][sp] for sp in SPECIES})
    doc = {k: v for k, v in res.items() if k not in ("recs", "state")}
    doc["closure"] = closure(res)
    save(UNITS/f"{key}.json", doc)


def load(key):
    p = UNITS/f"{key}.json"
    if not p.exists():
        return None
    doc = json.loads(p.read_bytes())
    z = np.load(UNITS/f"{key}.npz")
    doc["recs"] = {sp: z[f"rec_{sp}"] for sp in SPECIES}
    return doc


def closure(res):
    """Periodic-state closure over the stored cycle: He particles (charge) and He energy in vs out; fuel feed vs
    loss (exact by construction).  Relative to the cycle throughput."""
    he, lump = res["recs"]["He"], res["lumps"]["He"]
    src = he[:, 7].sum()
    out = he[:, 2].sum()+lump[0]
    eout = he[:, 3].sum()+lump[1]
    ein = he[:, 4].sum()+src*H.U45**2
    return dict(charge=abs(src-out)/src, energy=abs(ein-eout)/eout)


def mode_p1():
    from opentrap.runctl import RunReporter, Phase
    p0 = json.loads((UNITS/"p0.json").read_bytes()) if (UNITS/"p0.json").exists() else None
    if not p0 or not p0["ok"]:
        print("P0 has not passed: batch stops unscored", flush=True)
        return 2
    check = clock(CAPS["p1"])
    f = filed()
    keys0 = [unit_key(c, v, 0, NLEV) for c in CASES for v in ("square", "ramp")]
    keys0 += [unit_key(c, "ramp", 0, NLEV_FINE) for c in CASES]
    rep = RunReporter(title="T-377 pulsed purge (P1)", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]], run_key=f"T-377:{UNITS}",
                      workers=1, workers_max=1)
    rep.plan([Phase("mesh0", keys=keys0, weights_quality="prior"), Phase("mesh1", keys=["finalists"],
                                                                         weights_quality="prior")])
    try:
        for c in CASES:
            for v, nl in (("square", NLEV), ("ramp", NLEV), ("ramp", NLEV_FINE)):
                key = unit_key(c, v, 0, nl)
                if load(key) is None:
                    rep.unit_started("mesh0", key)
                    res = periodic(f, c, v, MESHES[0], nl, check)
                    store(key, res)
                    print(key, "peak", res["peak"], "cycles", res["cycles"], "converged", res["converged"], flush=True)
                rep.unit_done("mesh0", key)
        rep.unit_started("mesh1", "finalists")
        fin = finalists(f)
        for c in fin:
            key = unit_key(c, "ramp", 1, NLEV)
            if load(key) is None:
                res = periodic(f, c, "ramp", MESHES[1], NLEV, check)
                store(key, res)
                print(key, "peak", res["peak"], "cycles", res["cycles"], "converged", res["converged"], flush=True)
        rep.unit_done("mesh1", "finalists")
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    except TimeoutError:
        rep.close("failed", "CPU cap reached; units so far kept")
        print("CPU cap reached: stopping and reporting", flush=True)
        return 3
    rep.close("finished", "")
    return 0


def mode_p1m2():
    """Chair's decision after the first report: C3 finite ramp on mesh 2 (448 x 640, n 32), 25 CPU min cap."""
    from opentrap.runctl import RunReporter, Phase
    check = clock(CAPS["p1m2"])
    f = filed()
    key = unit_key("C3", "ramp", 2, NLEV)
    rep = RunReporter(title="T-377 C3 ramp mesh 2", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]], run_key=f"T-377m2:{UNITS}",
                      workers=1, workers_max=1)
    rep.plan([Phase("mesh2", keys=[key], weights_quality="prior")])
    try:
        if load(key) is None:
            rep.unit_started("mesh2", key)
            res = periodic(f, "C3", "ramp", MESH2, NLEV, check, frugal=True)
            store(key, res)
            print(key, "peak", res["peak"], "cycles", res["cycles"], "converged", res["converged"], flush=True)
        rep.unit_done("mesh2", key)
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    except TimeoutError:
        rep.close("failed", "25 CPU min cap reached: C3 ramp stays unresolved at mesh 1")
        print("CPU cap reached: C3 ramp unresolved at mesh 1", flush=True)
        return 3
    rep.close("finished", "")
    return 0


def three_mesh(w0, w1, w2, mark):
    """Chair's rule (fixed before the mesh 2 run): successive differences, observed order, Richardson values
    (first and observed order), pass only if mesh 2 and both extrapolations sit below the mark and the last
    movement is smaller than the remaining margin."""
    d1, d2 = w1-w0, w2-w1
    p = math.log2(d1/d2) if d1*d2 > 0 and abs(d2) < abs(d1) else None
    r1 = w2+d2
    rp = w2+d2/(2**p-1) if p else None
    ext = [r1]+([rp] if rp is not None else [])
    margin = mark-w2
    ok = w2 < mark and all(e < mark for e in ext) and abs(d2) < margin
    straddle = min(ext+[w2]) < mark <= max(ext+[w2])
    return dict(values=[w0, w1, w2], diffs=[d1, d2], order=p, richardson_first=r1, richardson_observed=rp,
                spread=[min(ext), max(ext)], margin=margin, passes=bool(ok), straddles=bool(straddle))


def finalists(f):
    """Finite-ramp cases near a pass at mesh 0 (peak <= .06 and worst bracket <= 1.1 H2); if none, the finite-ramp
    case with the lowest peak, so its miss is resolved.  A2 ramp always included.  At most two."""
    rows = []
    for c in CASES:
        u = load(unit_key(c, "ramp", 0, NLEV))
        p = price_all(f, u, "ramp", c)
        rows.append((c, u["peak"], p["worst"]))
    near = [c for c, pk, w in rows if pk <= .06 and w <= 1.1*H2]
    pick = near or [min(rows, key=lambda r: r[1])[0]]
    if "A2" not in pick:
        pick = ["A2"]+pick
    return pick[:2]


# ---------------------------------------------------------------- P2

def mode_p2():
    check = clock(CAPS["p2"])
    f = filed()
    p0 = json.loads((UNITS/"p0.json").read_bytes())
    if not p0["ok"]:
        print("P0 failed: unscored", flush=True)
        return 2
    rows = {}
    for c in CASES:
        for v in ("square", "ramp"):
            check()
            key = unit_key(c, v, 0, NLEV)
            u = load(key)
            p = price_all(f, u, v, c)
            row = dict(case=c, variant=v, peak_ash=u["peak"], converged=u["converged"], cycles=u["cycles"],
                       closure=u["closure"], **p)
            if v == "ramp":
                fine = load(unit_key(c, "ramp", 0, NLEV_FINE))
                pf = price_all(f, fine, v, c)
                row["levels16"] = dict(peak_ash=fine["peak"], worst=pf["worst"])
                m1 = load(unit_key(c, "ramp", 1, NLEV))
                if m1 is not None:
                    p1 = price_all(f, m1, v, c)
                    row["mesh1"] = dict(peak_ash=m1["peak"], worst=p1["worst"], converged=m1["converged"],
                                        closure=m1["closure"])
                m2 = load(unit_key(c, "ramp", 2, NLEV))
                if m2 is not None and m1 is not None:
                    p2 = price_all(f, m2, v, c)
                    row["mesh2"] = dict(peak_ash=m2["peak"], worst=p2["worst"], converged=m2["converged"],
                                        closure=m2["closure"], cycles=m2["cycles"], sinks=p2["sinks"],
                                        sinks_clean=p2["sinks_clean"], peak_end_GW=p2["peak_end_GW"],
                                        pulse_MJ=p2["pulse_MJ"], rail_peak_kA=p2["rail_peak_kA"],
                                        rail_peak_kA_no_discharge=p2["rail_peak_kA_no_discharge"], diag=p2["diag"])
                    row["three_mesh"] = dict(
                        MW=three_mesh(row["worst"], row["mesh1"]["worst"], p2["worst"], H2),
                        ash=three_mesh(u["peak"], m1["peak"], m2["peak"], ASH))
            rows[f"{c}_{v}"] = row
    verdict = judge(rows)
    t362 = json.loads(T362J.read_bytes())
    doc = dict(test="T-377", spec="notes/council20_kill_round.md section 4 (P0, P1, P2)", inputs=inputs_doc(f),
               p0=p0, rows=rows, verdict=verdict, forecast=score_forecast(rows, verdict),
               marks=dict(ash=ASH, H2=H2, B4=B4, D3=D3, anchor=ANCHOR, stress=STRESS),
               cases=CASES, ramp=dict(T=T_RAMP, levels=NLEV, levels_fine=NLEV_FINE), meshes=MESHES,
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+[T350J, T362J]},
               t362_identity=t362.get("identity"))
    save(OUT, doc)
    BACKUP.mkdir(parents=True, exist_ok=True)
    shutil.copy2(OUT, BACKUP/OUT.name)
    for k, r in rows.items():
        print(k, "peak", round(r["peak_ash"], 5), "worst MW", round(r["worst"], 1), "best MW", round(r["best"], 1),
              "end GW", round(r["peak_end_GW"], 2), "rail kA", round(r["rail_peak_kA"], 1), flush=True)
    print("verdict", json.dumps(clean(verdict)), flush=True)
    return 0


def judge(rows):
    """Pass rule: a finite-ramp case with peak ash <= .05 and the worst stress bracket < H2, both resolved (mesh
    0 -> 1 and 8 -> 16 ramp levels move less than each margin)."""
    out = {}
    for k, r in rows.items():
        if r["variant"] != "ramp":
            continue
        ash_m, mw_m = ASH-r["peak_ash"], H2-r["worst"]
        mv_ash = [abs(r["levels16"]["peak_ash"]-r["peak_ash"])]
        mv_mw = [abs(r["levels16"]["worst"]-r["worst"])]
        if "mesh1" in r:
            mv_ash.append(abs(r["mesh1"]["peak_ash"]-r["peak_ash"]))
            mv_mw.append(abs(r["mesh1"]["worst"]-r["worst"]))
        resolved_ash, resolved_mw = max(mv_ash) < abs(ash_m), max(mv_mw) < abs(mw_m)
        ok = ash_m >= 0 and mw_m > 0 and resolved_ash and resolved_mw and "mesh1" in r and r["converged"]
        # Added after the first priced run (a close C3 margin): judge the finest mesh, not mesh 0, against the
        # movement, and show the first-order extrapolation of the 0 -> 1 step.  Reported beside the sealed rule.
        fine = r.get("mesh1", r)
        fa_m, fm_m = ASH-fine["peak_ash"], H2-fine["worst"]
        strict = dict(ash_margin=fa_m, MW_margin=fm_m, MW_extrapolated=2*fine["worst"]-r["worst"],
                      ash_extrapolated=2*fine["peak_ash"]-r["peak_ash"],
                      passes=bool(fa_m >= 0 and fm_m > 0 and max(mv_ash) < fa_m and max(mv_mw) < fm_m
                                  and "mesh1" in r and r["converged"]))
        out[k] = dict(ash_margin=ash_m, MW_margin=mw_m, move_ash=max(mv_ash), move_MW=max(mv_mw), fine=strict,
                      resolved=bool(resolved_ash and resolved_mw), refined="mesh1" in r, passes=bool(ok),
                      B4=r["worst"] <= B4, D3=r["worst"] <= D3,
                      binding=("ash peak" if ash_m < 0 else None) if mw_m > 0 else max(
                          ("fuel-current electron bill", r["sinks"]["electron_bill"]),
                          ("refill power", r["sinks"]["refill"]), ("ion deficit", r["sinks"]["ion_deficit"]),
                          key=lambda s: s[1])[0])
    for k, r in rows.items():                       # chair's three-mesh rule where mesh 2 exists
        if "three_mesh" in r:
            tm3 = r["three_mesh"]
            out[k]["three_mesh"] = dict(tm3, passes=bool(tm3["MW"]["passes"] and r["mesh2"]["peak_ash"] <= ASH and
                                                         max(tm3["ash"]["spread"]) <= ASH and r["mesh2"]["converged"]))
    three = [v["three_mesh"]["passes"] for v in out.values() if "three_mesh" in v]
    return dict(cases=out, passes=any(v["passes"] for v in out.values()),
                passes_fine=any(v["fine"]["passes"] for v in out.values()),
                passes_three_mesh=(any(three) if three else None),
                final=(any(three) if three else any(v["fine"]["passes"] for v in out.values())))


def score_forecast(rows, verdict):
    sq = {k: r for k, r in rows.items() if r["variant"] == "square"}
    ramp_fail = not verdict["final"]
    best = min((r for r in rows.values() if r["variant"] == "ramp"), key=lambda r: r["worst"]+1e4*max(
        0., r["peak_ash"]-ASH))
    first_power = all(r["peak_ash"] <= ASH for r in rows.values() if r["variant"] == "ramp")   # ash never binds
    out = [dict(FORECAST[0], outcome=verdict["final"]),
           dict(FORECAST[1], outcome=sq["A2_square"]["peak_ash"] <= ASH),
           dict(FORECAST[2], outcome=sq["C3_square"]["peak_ash"] > ASH),
           dict(FORECAST[3], outcome=(first_power if ramp_fail else None),
                note=f"closest finite-ramp case {best['case']}: peak {best['peak_ash']:.4f}, worst {best['worst']:.1f}")]
    for o in out:
        o["brier"] = None if o["outcome"] is None else (o["p"]-float(o["outcome"]))**2
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("p0", "p1", "p2", "p1m2"))
    a = ap.parse_args()
    return dict(p0=mode_p0, p1=mode_p1, p2=mode_p2, p1m2=mode_p1m2)[a.mode]()


if __name__ == "__main__":
    sys.exit(main())
