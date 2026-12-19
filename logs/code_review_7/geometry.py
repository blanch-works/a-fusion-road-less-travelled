"""Forensic replay of map.log, including the reviewer's failed independent map.

CPU only, via scripts/launch.py. The first map is deliberately preserved as run.
Its horizontal curvature pulse is too long. Discard its bend results. The block
headed REPEAT WITH HOST MAP checks production and confirmation using the analytic
T-292/T-347 NumPy functions against the stored Warp endpoints. See code review 7.
"""
import numpy as np
from numpy import pi, sqrt, sin, cos

L = 358.755348241284
S = 13.103113937902847
ARC = L/2-116-2*S
A = .5042363719431242
QM = 2*1.602176634e-19/(4.001506*1.66053906660e-27)
V = sqrt(3520000*QM)


def smooth(d):
    # Cumulative raised cos^4 taper and its derivative
    t = np.clip(d/1.5, -1, 1)
    return np.array([.5+.5*t+(2/3*sin(pi*t)+sin(2*pi*t)/12)/pi, 8/9*cos(pi*t/2)**4])


def axis(s):
    side = np.where((s % L) < L/2, 1., -1.)
    p = s % (L/2)
    u = np.minimum(p, L/2-p)
    sign = np.where(p < L/4, 1., -1.)
    # Centre of the leg -> centre of connector. Relative to 5 T.
    reg = np.searchsorted([42., 50., 52., 58., 58.+S], u, side='right')
    b = np.choose(reg, [.6, .6, 5., 3., 3., 3.])
    w = np.zeros_like(b)
    w1 = w.copy()
    w2 = w.copy()
    for j, length, ratio, q in [(1, 8, 25/3, 1), (3, 6, 25/15, -1)]:
        m = reg == j
        z = ((u[m]-42) if j == 1 else (58-u[m]))/length
        y = pi*z
        b[m] *= np.exp(np.log(ratio)*(z+(sin(4*y)/12-2*sin(2*y)/3)/pi))
        g = pi*q*sign[m]/length
        c = np.log(ratio)*8/(3*pi)
        w[m] = c*g*sin(y)**4
        w1[m] = 4*c*g**2*sin(y)**3*cos(y)
        w2[m] = 4*c*g**3*sin(y)**2*(3*cos(y)**2-sin(y)**2)
    k = np.zeros((2, 2, len(p)))
    m = u >= 58
    a = p[m]-58-1.5
    d = .5*(S-3)
    # Failed reconstruction in map.log. ARC includes both smoothing margins.
    # The first smooth argument should be a-S-(ARC-3) in this line only.
    k[0, :, m] = ((smooth(a-S-ARC)-smooth(a-S))*.1*side[m]).T
    for r in (a, a-S-ARC):
        k[1, :, m] += ((2*smooth(r-d)-smooth(r)-smooth(r-2*d))*.1*side[m]).T
    return reg, b, w, w1, w2, k[0, 0], k[1, 0], k[0, 1], k[1, 1]


def field(s, X, Y):
    reg, b, w, w1, w2, k, l, dk, dl = axis(s)
    f = 1/sqrt(b)
    u, v = f*X, f*Y
    r2 = u*u+v*v
    c = (3*(k*k+l*l)+4*(w1+w*w))/64
    dc = (6*(k*dk+l*dl)+4*(w2+2*w*w1))/64
    P = 1-(k*u+l*v)/4+c*r2
    x = P*u-k*r2/8
    y = P*v-l*r2/8
    h = 1-k*x-l*y
    pu = P-u*k/2+2*c*u*u
    pv = P-v*l/2+2*c*v*v
    cross = 2*c*u*v-(k*v+l*u)/4
    j = h*(pu*pv-cross**2)/b
    # Differentiate P,u,v and r^2 directly at fixed X,Y.
    dP = ((.5*w*k-dk)*u+(.5*w*l-dl)*v)/4+(dc-w*c)*r2
    dx = (dP-w*P/2)*u+(w*k-dk)*r2/8
    dy = (dP-w*P/2)*v+(w*l-dl)*r2/8
    norm = np.sqrt(h*h+dx*dx+dy*dy)
    basis = np.array([[h, h*0, h*0], [dx, pu*f, cross*f], [dy, cross*f, pv*f]])
    return reg, j, norm/j, np.hypot(x, y), basis, np.array([h, dx, dy])/norm, k, l


def ordering(s, x, y, v):
    # Convert directional derivatives to gradients in the orthonormal (t,e1,e2) frame.
    reg, j, beta, r, M, bh, k, l = field(s, x, y)
    dif = []
    for q in np.eye(3)*1e-4:
        fp = field(s+q[0], x+q[1], y+q[2])
        fm = field(s-q[0], x-q[1], y-q[2])
        dif.append(np.vstack((np.log(fp[2]/fm[2]), fp[5]-fm[5]))/2e-4)
    dif[0][1:] += np.array([-k*bh[1]-l*bh[2], k*bh[0], l*bh[0]])
    grad = np.stack(dif, axis=2).transpose(1, 0, 2) @ np.linalg.inv(M.transpose(2, 0, 1))
    scale = v/(QM*5*beta)
    return scale*np.linalg.norm(grad[:, 0], axis=1), scale*np.linalg.norm(grad[:, 1:], axis=(1, 2))


def births(raw):
    g = np.random.default_rng(3072000)
    n = 65536
    m = 4*n
    s = g.uniform(0, L, m)
    r = A*sqrt(g.random(m))
    ang = g.uniform(0, 2*pi, m)
    x, y = r*cos(ang), r*sin(ang)
    reg, j, b, *_ = field(s, x, y)
    wt = .6*j*(1-(r/A)**4)**2
    u0 = g.uniform(0, 1.1, m)
    keep = np.flatnonzero(u0 < wt)[:n]
    xi = g.uniform(-1, 1, m)
    print("kept, max wt", len(keep), wt.max())
    for key, col in zip(("s", "X1", "X2", "xi", "beta", "lam"), (s, x, y, xi, b, (1-xi*xi)/b)):
        err = np.max(abs(raw[key]-col[keep]))
        print("archive", key, "max error", err)
    # Locate even a single changed rejection without conflating all the shifted rows.
    order = np.argsort(s)
    p = np.searchsorted(s[order], raw["s"]).clip(1, m-1)
    alt = order[np.where(abs(s[order[p]]-raw["s"]) < abs(s[order[p-1]]-raw["s"]), p, p-1)]
    print("first ten s projected/archive", s[keep][:10], raw["s"][:10])
    print("nearest proposal errors s, x, y, xi", *(abs(col[alt]-raw[key]).max()
          for col, key in zip((s, x, y, xi), ("s", "X1", "X2", "xi"))))
    print("ascending?", np.all(np.diff(alt)>0), "last", alt[-1])
    bad = np.setxor1d(alt, keep)
    print("unmatched", len(bad), np.bincount(reg[bad], minlength=6))
    for i in bad[:5]:
        print("unmatched i, s, region, j, wt, threshold", i, s[i], reg[i], j[i], wt[i], u0[i])
    tag0 = axis(raw["s"])[0]
    approx = field(raw["s"], raw["X1"], raw["X2"])[2]
    print("archived beta errors by region", [float(abs(approx-raw["beta"])[tag0 == i].max()) for i in range(6)])
    well = (tag0 >= 3) & (raw["lam"] > .2)
    mismatch = well != (raw["lam"] > 1/raw["H"])
    print("simple vs H mismatches", mismatch.sum(), "by block", mismatch.reshape(8, -1).sum(1))
    print("simple flags, archive-only mismatches by location", well.sum(),
          np.bincount(tag0[mismatch & ~well], minlength=6))
    block = slice(16384, 24576)
    xx = raw["xi"][block]
    print("prod positive pitch, mean xi, mean xi^2, region counts",
          (xx > 0).sum(), xx.mean(), np.mean(xx**2), np.bincount(tag0[block]))
    print("prod differences simple vs H (row, s, beta, H, xi)",
          [(int(i), *(float(raw[key][i]) for key in ("s", "beta", "H", "xi")))
           for i in (np.flatnonzero(mismatch[block])+16384)[:12]])
    # Tensor rule, use one half of the device and integrate out isotropic pitch.
    for ns, nr, nt in [(750, 6, 8), (1500, 8, 12)]:
        p = (np.arange(ns)+.5)*L/(2*ns)
        z, wt = np.polynomial.legendre.leggauss(nr)
        t = (np.arange(nt)+.5)*2*pi/nt
        R, T, Z = np.meshgrid(z, t, p, indexing="ij")
        radius = A*np.sqrt((1+R)/2)
        tag, j, beta, *_ = field(Z.ravel(), (radius*cos(T)).ravel(), (radius*sin(T)).ravel())
        w = j*np.repeat(wt, ns*nt)*(1-(radius.ravel()/A)**4)**2
        pr = (tag >= 3)*np.sqrt(np.maximum(0, 1-beta/5))
        print("quadrature", ns, nr, nt, "geographic, trapped, by region",
              w[tag >= 3].sum()/w.sum(), w@pr/w.sum(), np.bincount(tag, w*pr)/w.sum())


def terminals(raw, name, start):
    with np.load("logs/t399/"+name+".npz") as ar:
        z, hit = ar["st"], ar["status"] == 1
    ix = np.arange(start, start+len(z))
    well = raw["lam"][ix] > 1/raw["H"][ix]
    s, x, y, vp, mu, t, E = z[:, :7].T
    reg, jac, beta, r, M, bh, k, l = field(s, x, y)
    B = 5*beta
    rho = sqrt(2*mu/B)/QM
    env = r+rho
    dif = abs(env-z[:, 13])
    Ek = (vp**2+2*mu*B)/QM/1000
    lam = 10*mu/(QM*E*1000)
    print("\n", name, "max discrepancy envelope (m) and E (keV)", dif.max(), abs(E-Ek).max(),
          "min J, wall flag discrepancies", jac.min(), (hit != (env >= 1)).sum())
    print("hit envelope overshoot range, max live env", env[hit].min()-1, env[hit].max()-1, env[~hit].max())
    print("simple mismatch wall count", (hit & (well != ((axis(raw["s"][ix])[0] >= 3) &
                                                         (raw["lam"][ix] > .2)))).sum())
    print("wall envelope max error, maximum field tilt sine", dif[hit].max(), np.hypot(*bh[1:, hit]).max())
    for lab, subset in [("well", hit & well), ("other", hit & ~well)]:
        print(lab, "birth, hit (leg,up,top,down,S,arc)",
              np.bincount(axis(raw["s"][ix[subset]])[0], minlength=6), np.bincount(reg[subset], minlength=6))
        print("B range T", B[subset].min(), B[subset].max(), "rho mm", 1000*rho[subset].min(),
              1000*rho[subset].max(), "min X", np.hypot(x, y)[subset].min(),
              "centre hits", (r[subset] >= 1).sum())
        print("lambda birth, end percentiles", np.percentile(raw["lam"][ix[subset]], [0, 5, 50, 95, 100]),
              np.percentile(lam[subset], [0, 5, 50, 95, 100]), "end > .2", (lam[subset] > .2).sum())
        print("max v/Omega times norms grad log B, grad bhat",
              *(v.max() for v in ordering(s[subset], x[subset], y[subset], sqrt(E[subset]*QM*1000))))
        print("hit count and points outside S or arc",
              (subset & (reg < 4)).sum(), E[subset & (reg < 4)].sum()/3520*100/len(z))


def compare(raw):
    # Compare against host code only. No Warp launch, setup or device access.
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path("scripts").resolve()))
    import t347_straight_throat as th
    p = th.profile(15.)
    seed = th.band.stream("host", 0)
    print("host", seed, th.A, th.g2.geometry()["total"], th.layout(p))
    core = th.pool_p("alpha", th.A, 65536, seed, p)
    print("uncached host/archive errors", abs(core-np.stack([raw[k] for k in ("s", "X1", "X2", "xi", "lam")], 1)).max(0))
    host = th.make_axis(p)
    s = np.arange(0., L, .002)
    code = host(s)
    reg, b, w, w1, w2, k, l, dk, dl = axis(s)
    for key, ref in zip(("b", "b1", "b2", "b3", "k1", "k2", "k1p", "k2p"),
                        (b, w*b, (w1+w*w)*b, (w2+3*w*w1+w**3)*b, k, l, dk, dl)):
        i = np.argmax(abs(ref-code[key]))
        print("axis", key, "worst s, delta, direct, host", s[i], ref[i]-code[key][i], ref[i], code[key][i])
    def host_field(s, x, y):
        ax = host(s)
        met = th.g2.metric(s, x, y, ax=ax)
        mat = np.zeros((3, 3, len(s)))
        mat[0, 0] = met["h"]
        mat[1:, 0] = met["xs"]
        mat[1:, 1:] = met["J"]
        return (axis(s)[0], met["g3"], met["beta"], np.hypot(*met["x"]), mat,
                mat[:, 0]/met["G"], ax["k1"], ax["k2"])
    x = .41*np.cos(3*s)
    y = .24*np.sin(3*s)
    f1, f2 = field(s, x, y), host_field(s, x, y)
    errs = [abs(a-b).max() for a, b in zip(f1, f2)]
    print("field errors by component", np.array(errs))
    # Compare J on the very same proposed births if needed.
    if max(errs) > 1.e-9 or not np.array_equal(raw["s"], core[:, 0]):
        print("REPEAT WITH HOST MAP")
        saved = globals()["field"]
        globals()["field"] = host_field
        try:
            births(raw)
            for name in ("production", "confirmation"):
                terminals(raw, name, 16384)
        finally:
            globals()["field"] = saved
    print("host bath tau at peak", th.band.TAU0/4.88)
    for e in (1000., 3520.):
        y = e/30
        tr = th.t97.triples_nrl(sqrt(y), 30.)
        tab = th.t97.tables_te(30.)[0]
        c = np.array([np.interp(sqrt(y)*1024, np.arange(len(v)), v) for v in tab.T])
        tau = th.band.TAU0/4.88
        print(e, "A C B", tr.sum(0), "relative interpolation error", c/tr.sum(0)-1,
              "nu", c[2]/(y*tau), "rms per step, 1 ms", 60*sqrt(y*c[1]/tau)*sqrt(np.array([.1/V, .001])),
              "heat per ms", 30*(2*c[0]*y-c[1]-2*c[2])*.001/tau)


if __name__ == "__main__":
    raw = dict(np.load("logs/t347/births/bc15_b0_n65536.npz"))
    for name in ("pair_coarse", "pair_fine", "production", "confirmation"):
        terminals(raw, name, 8192 if name.startswith("pair") else 16384)
    births(raw)
    # Finite grid in plasma. Half device and the sign symmetry cover the bends.
    t = (np.arange(8)+.5)*pi/4
    s, x, a = (v.ravel() for v in np.meshgrid(np.arange(42, L/4, .05), [0., A/2, A], t))
    tag = axis(s)[0]
    for m in ordering(s, x*cos(a), x*sin(a), V):
        print("sampled max ordering by up, plateau, down, S, arc", [float(m[tag == i].max()) for i in range(1, 6)])
    ev = np.load("logs/t347/tracers/bc15_E3500.npz")["ev"]
    labels = np.repeat(np.load("logs/t347/prep/starts_bc15.npz")["labels"], 2)
    for cat in np.unique(labels):
        both = (labels == cat) & (ev[:, 1] >= 0) & (ev[:, 1] <= .001)
        centre = both & (ev[:, 2] >= 0) & (ev[:, 2] <= .001)
        print("T347", cat, "envelope vs centre", both.sum(), centre.sum(),
              "delay us median, max", np.percentile(1e6*(ev[centre, 2]-ev[centre, 1]), [50, 100]) if centre.any() else "-")
    compare(raw)
