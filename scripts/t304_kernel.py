"""T-304 device code (Warp, one thread per history).

avg_walk  bounce-averaged random-phase walker for closed sloshing-D orbits (notes/t304_sloshing_spec.md section 4.1):
          per macro-step dt, exact face-model turns (binary search, monotone U on each side of b), the exact flight
          time per cell D = sum 2 dz/(w_L + w_R), one phase drawn uniformly in flight time, one Ito kick there with
          h = dt/tau_D and every bath evaluated at that point (random-coefficient quadrature of the generator),
          compensated invariant updates, then the instantaneous boundary: T-only, O-only, both-open, disconnected
          side, handoff at W <= 60 keV. Pump and charge exchange as hazards with one left-frozen interval per step and
          the kick carried with weight S_new (section 4.2); three pump rejections s = inf, 30, 1 on one trajectory.
res_walk  resolved reference for G5: the sealed T-298 streaming block (scripts/t298_kernel.py walk, exact constant
          acceleration per cell, face re-synchronisation) copied without pump or bins, with the T-304 collision
          function at the tick midpoint.
g2_*, g3_pitch  stand-alone gate kernels.
Reused read-only from the sealed T-298 kernel: lookup, full_dv, pitch_rot, gauss3, kahan_add, expm1_neg; Philox from
t271_paths.
"""
import warp as wp

import t298_kernel as K
from t271_paths import philox, uniform

RES = K.RES
NTAB = K.NTAB
NSL = 8                     # windows: b10 b05 b025 p10 p05 p025 zone_b zone_p
NREC = 6                    # receivers: D, T, connected e, warm e, hot e, beam self
NZONE = 5                   # T->b, b->p, p->turn (exclusive) | zone_p, zone_b (overlapping)
NFATE = 9
F_OUTER, F_CHOKE, F_BOTH, F_DISC, F_PUMP, F_CX, F_HAND, F_LIVE, F_FATAL = range(NFATE)
NAGE = 74                   # age bins: <1e-4 s, then 12 per decade to 100 s
NDIAG = 21
D_TF, D_BAND1, D_INBAND, D_NEG, D_PCON, D_FDEV, D_KICKS, D_FNEG, D_SAMP, D_FATAL, D_KP0, D_KP1, D_KP2, D_WF, \
    D_EF, D_ZF, D_MAXU, D_STEPS, D_L0, D_L1, D_L2 = range(NDIAG)
NH = 8                      # path heat s(3), generator s inf/30 (2), finite-step correction s inf, spare (2)


@wp.func
def lookup1(tab: wp.array(dtype=wp.vec3), u: float):
    pos = u*float(RES)
    i = int(pos)
    if i > NTAB-2:
        i = NTAB-2
    f = pos-float(i)
    return tab[i]*(1.0-f)+tab[i+1]*f


@wp.func
def lookups(tab: wp.array(dtype=float), u: float):
    pos = u*float(RES)
    i = int(pos)
    if i > NTAB-2:
        i = NTAB-2
    f = pos-float(i)
    return tab[i]*(1.0-f)+tab[i+1]*f


@wp.func
def shell(u: float, us: float):
    """Isotropic mono-speed shell per unit density, averaged over 8 midpoints of a declared +-1% speed spread."""
    acc = wp.vec3(0.0, 0.0, 0.0)
    for m in range(8):
        s = us*(0.99+0.02*(float(2*m+1)/16.0))
        if u < s:
            acc = acc+wp.vec3(0.0, 2.0/(3.0*s), 2.0/(3.0*s))
        else:
            u3 = u*u*u
            acc = acc+wp.vec3(2.0/u3, 2.0*s*s/(3.0*u3), 1.0/u-s*s/(3.0*u3))
    return acc*0.125


@wp.func
def baths(c: int, fr: float, z: float, u: float, ph: float,
          fp: wp.array(dtype=float), ftr: wp.array2d(dtype=float), gbin: wp.array(dtype=int),
          tab: wp.array2d(dtype=wp.vec3), etab: wp.array(dtype=wp.vec3), ne: wp.array(dtype=float),
          wA: wp.array(dtype=float), wC: wp.array(dtype=float), hA: wp.array(dtype=float), hC: wp.array(dtype=float),
          dsf: wp.array(dtype=float), qsf: wp.array(dtype=float), dzf: float, nzf: int, smode: int, ws: float):
    """Six receivers' (A, C, B_v) at position z (cell c, fraction fr), speed u, local phi (units of 30 kV)."""
    fpz = fp[c]+(fp[c+1]-fp[c])*fr
    bb = gbin[c]
    dD = 0.5*(fpz+ftr[0, bb])
    dT = 0.5*(fpz+ftr[1, bb])
    aD = K.lookup(tab, 0, u)*dD
    aT = K.lookup(tab, 1, u)*dT
    nez = ne[c]+(ne[c+1]-ne[c])*fr
    ae = lookup1(etab, u)*nez
    wa = wA[c]+(wA[c+1]-wA[c])*fr
    wc = wC[c]+(wC[c+1]-wC[c])*fr
    aw = wp.vec3(wa, wc, wc)
    ha = hA[c]+(hA[c+1]-hA[c])*fr
    hc = hC[c]+(hC[c+1]-hC[c])*fr
    ah = wp.vec3(ha, hc, hc)
    asf = wp.vec3(0.0, 0.0, 0.0)
    if smode != 0:
        pos = z/dzf
        i = int(pos)
        if i > nzf-2:
            i = nzf-2
        if i < 0:
            i = 0
        f = pos-float(i)
        ds = (dsf[i]*(1.0-f)+dsf[i+1]*f)*ws
        if ds > 0.0:
            if smode == 1:
                qs = qsf[i]*(1.0-f)+qsf[i+1]*f
                gq = K.lookup(tab, 0, qs*u)
                cs = ds*qs*gq[1]
                asf = wp.vec3(2.0*qs*qs*cs, cs, ds*qs*gq[2])
            else:
                us2 = 14.833333333333334-ph
                if us2 < 0.0:
                    us2 = 0.0
                asf = shell(u, wp.sqrt(us2))*ds
    return aD, aT, ae, aw, ah, asf


@wp.func
def saddle(gr: wp.array(dtype=float), gp: wp.array(dtype=float), nf: int, pface: int, k: float):
    lo = pface
    hi = nf-1
    while lo < hi:
        mid = (lo+hi) >> 1
        if gr[mid+1]*k+gp[mid+1] > gr[mid]*k+gp[mid]:
            lo = mid+1
        else:
            hi = mid
    return lo


@wp.func
def fz(y: float, U0: float, U1: float, z0: float, dz: float, zz: float):
    f = y-(U0+(U1-U0)*(zz-z0)/dz)
    if f < 0.0:
        f = 0.0
    return f


@wp.func
def flight(a: float, b: float, Fa: float, Fb: float):
    den = wp.sqrt(Fa)+wp.sqrt(Fb)
    if b > a and den > 0.0:
        return 2.0*(b-a)/den
    return 0.0


@wp.func
def expo(L: wp.float64, dt: wp.float64):
    """[1 - exp(-L dt)]/L, dt at L = 0."""
    x = L*dt
    if x <= wp.float64(0.0):
        return dt
    return dt*K.expm1_neg(x)/x


@wp.func
def age_bin(t: wp.float64):
    if t < wp.float64(1.0e-4):
        return 0
    a = int(wp.float64(12.0)*wp.log10(t/wp.float64(1.0e-4)))+1
    if a > NAGE-1:
        a = NAGE-1
    return a


@wp.kernel
def init_avg(kind: int, ngrp: int, sig: float, th19: float, eps_in: wp.array(dtype=float),
             plocal: wp.array(dtype=int), pstream: wp.array(dtype=int),
             yh: wp.array(dtype=float), yl: wp.array(dtype=float), kh: wp.array(dtype=float),
             kl: wp.array(dtype=float), e0: wp.array(dtype=float)):
    """kind 0: eps stratified in [13, 25] within the group with Philox jitter; 1: mono 475 keV at b, theta Gaussian
    about the eps = 19 direction with rms sig (radians); 2: eps given."""
    i = wp.tid()
    li = plocal[i]
    u0, u1, u2, u3 = philox(li, 0, pstream[i], 0)
    eps = float(0.0)
    mu = float(0.0)
    if kind == 0:
        eps = 13.0+12.0*(float(li % ngrp)+uniform(u0))/float(ngrp)
        mu = (265.0-eps)/4.15
    elif kind == 1:
        g = wp.sqrt(-2.0*wp.log(uniform(u0)))*wp.cos(6.283185307179586*uniform(u1))
        th = th19+sig*g
        s = wp.sin(th)
        mu = 475.0*s*s/1.5
        eps = 265.0-4.15*mu
    else:
        eps = eps_in[i]
        mu = (265.0-eps)/4.15
    yh[i] = 14.833333333333334
    yl[i] = 0.0
    kh[i] = mu/6.0
    kl[i] = 0.0
    e0[i] = eps


@wp.kernel
def avg_walk(idx: wp.array(dtype=int), nt: int, nmax: int, dt: wp.float64, h: float, m: int, nfid: int, pfid: int, rnorm: float, kicks: int,
             # geometry
             gz: wp.array(dtype=float), gr: wp.array(dtype=float), gp: wp.array(dtype=float),
             gbin: wp.array(dtype=int), nf: int, bface: int, pface: int, nb: int,
             wa: wp.array(dtype=float), wb: wp.array(dtype=float), wc0: wp.array(dtype=int),
             wc1: wp.array(dtype=int), zb: float, zp: float,
             # baths
             fp: wp.array(dtype=float), ftr: wp.array2d(dtype=float), tab: wp.array2d(dtype=wp.vec3),
             etab: wp.array(dtype=wp.vec3), ne: wp.array(dtype=float), wA: wp.array(dtype=float),
             wC: wp.array(dtype=float), hA: wp.array(dtype=float), hC: wp.array(dtype=float),
             dsf: wp.array(dtype=float), qsf: wp.array(dtype=float), dzf: float, nzf: int, smode: int, ws: float,
             cxt: wp.array(dtype=float), cxon: int,
             # hazards: decay factors and exposure factors for s = inf, 30, 1 (no CX)
             lam: wp.array(dtype=wp.float64), fdec: wp.array(dtype=wp.float64), fexp: wp.array(dtype=wp.float64),
             snap_t: wp.array(dtype=wp.float64), nsnap: int,
             # identity
             plocal: wp.array(dtype=int), pstn: wp.array(dtype=int), pstp: wp.array(dtype=int),
             # state
             yh: wp.array(dtype=float), yl: wp.array(dtype=float), kh: wp.array(dtype=float),
             kl: wp.array(dtype=float), tt: wp.array(dtype=wp.float64), step: wp.array(dtype=int),
             sw: wp.array2d(dtype=wp.float64), alive: wp.array(dtype=int), isnap: wp.array(dtype=int),
             banded: wp.array(dtype=int),
             # tallies (column = history)
             res: wp.array2d(dtype=wp.float64), age: wp.array2d(dtype=wp.float64),
             fate: wp.array2d(dtype=wp.float64), heat: wp.array2d(dtype=wp.float64),
             hsum: wp.array2d(dtype=wp.float64), diag: wp.array2d(dtype=wp.float64),
             snap: wp.array2d(dtype=float)):
    i = idx[wp.tid()]
    if alive[i] == 0:
        return
    li = plocal[i]
    stn = pstn[i]
    stp = pstp[i]
    y = yh[i]
    ylo = yl[i]
    k = kh[i]
    klo = kl[i]
    t = tt[i]
    st = step[i]
    s0 = sw[0, i]
    s1 = sw[1, i]
    s2 = sw[2, i]
    nwin = nb+NSL+1
    fcode = int(-1)
    zf = float(0.0)
    for jt in range(nt):
        # ---------------- closed test (prompt fates of the source, and after every kick below)
        U0 = gr[0]*k+gp[0]
        js = saddle(gr, gp, nf, pface, k)
        Us = gr[js]*k+gp[js]
        if y >= U0 or y >= Us:
            if y >= U0 and y >= Us:
                fcode = F_BOTH
            elif y >= Us:
                fcode = F_OUTER
            else:
                fcode = F_CHOKE
            break
        if st >= nmax:
            fcode = F_LIVE
            break
        # snapshots of (y, k) at fixed ages
        si = isnap[i]
        if si < nsnap:
            if t >= snap_t[si]:
                snap[2*si, i] = y
                snap[2*si+1, i] = k
                isnap[i] = si+1
        # ---------------- turning points on the face model
        lo = int(0)
        hi = bface
        while hi-lo > 1:
            mid = (lo+hi) >> 1
            if gr[mid]*k+gp[mid] >= y:
                lo = mid
            else:
                hi = mid
        ci = lo
        Ua = gr[ci]*k+gp[ci]
        Ub = gr[ci+1]*k+gp[ci+1]
        zi = gz[ci]+(gz[ci+1]-gz[ci])*(Ua-y)/(Ua-Ub)
        lo = bface
        hi = js
        while hi-lo > 1:
            mid = (lo+hi) >> 1
            if gr[mid]*k+gp[mid] >= y:
                hi = mid
            else:
                lo = mid
        co = lo
        Ua = gr[co]*k+gp[co]
        Ub = gr[co+1]*k+gp[co+1]
        zo = gz[co]+(gz[co+1]-gz[co])*(y-Ua)/(Ub-Ua)
        # ---------------- face sum: total flight D and bins
        D = float(0.0)
        for c in range(ci, co+1):
            U0c = gr[c]*k+gp[c]
            U1c = gr[c+1]*k+gp[c+1]
            a = gz[c]
            bnd = gz[c+1]
            Fa = y-U0c
            Fb = y-U1c
            if c == ci:
                a = zi
                Fa = 0.0
            if c == co:
                bnd = zo
                Fb = 0.0
            if Fa < 0.0:
                Fa = 0.0
            if Fb < 0.0:
                Fb = 0.0
            D = D+flight(a, bnd, Fa, Fb)
        if not (D > 0.0):
            fcode = F_FATAL
            diag[D_FATAL, i] = wp.float64(1.0)
            break
        # ---------------- hazards over [t, t + dt] with the pre-kick orbit (left-frozen)
        # phase and sign
        p0, p1, p2, p3 = philox(li, st, stp, pfid)
        target = uniform(p0)*D
        sgn = float(1.0)
        if uniform(p1) < 0.5:
            sgn = -1.0
        acc = float(0.0)
        cs = co
        tin = float(0.0)
        za = float(0.0)
        zbn = float(0.0)
        wl = float(0.0)
        wr = float(0.0)
        found = int(0)
        for c in range(ci, co+1):
            if found == 0:
                U0c = gr[c]*k+gp[c]
                U1c = gr[c+1]*k+gp[c+1]
                a = gz[c]
                bnd = gz[c+1]
                Fa = y-U0c
                Fb = y-U1c
                if c == ci:
                    a = zi
                    Fa = 0.0
                if c == co:
                    bnd = zo
                    Fb = 0.0
                if Fa < 0.0:
                    Fa = 0.0
                if Fb < 0.0:
                    Fb = 0.0
                d = flight(a, bnd, Fa, Fb)
                if acc+d >= target or c == co:
                    cs = c
                    if d > 0.0:
                        tin = (target-acc)/d
                    if tin > 1.0:
                        tin = 1.0
                    if tin < 0.0:
                        tin = 0.0
                    za = a
                    zbn = bnd
                    wl = wp.sqrt(Fa)
                    wr = wp.sqrt(Fb)
                    found = 1
                acc = acc+d
        if found == 0:
            diag[D_SAMP, i] = diag[D_SAMP, i]+wp.float64(1.0)
        den = wl+wr
        z = za
        if den > 0.0:
            z = za+(zbn-za)*tin*(2.0*wl+tin*(wr-wl))/den
        dzc = gz[cs+1]-gz[cs]
        fr = (z-gz[cs])/dzc
        rr = gr[cs]+(gr[cs+1]-gr[cs])*fr
        phz = gp[cs]+(gp[cs+1]-gp[cs])*fr
        vp2 = rr*k
        if vp2 < 0.0:
            vp2 = 0.0
        Fz = y-vp2-phz
        if Fz < 0.0:
            Fz = 0.0
        vperp = wp.sqrt(vp2)
        vpar = sgn*wp.sqrt(Fz)
        u2 = vp2+Fz
        u = wp.sqrt(u2)
        if u >= 19.9:
            fcode = F_FATAL
            diag[D_FATAL, i] = wp.float64(3.0)
            break
        leg = int(2)
        if z < zb:
            leg = 0
        elif z < zp:
            leg = 1
        diag[D_L0+leg, i] = diag[D_L0+leg, i]+wp.float64(1.0)
        if wp.float64(u) > diag[D_MAXU, i]:
            diag[D_MAXU, i] = wp.float64(u)
        # charge exchange at the sampled point (orbit average by random-coefficient quadrature)
        lcx = wp.float64(0.0)
        if cxon != 0:
            lcx = wp.float64(lookups(cxt, u))
        e0 = wp.float64(0.0)
        e1 = wp.float64(0.0)
        e2 = wp.float64(0.0)
        f0 = fdec[0]
        f1 = fdec[1]
        f2 = fdec[2]
        if cxon == 0:
            e0 = s0*fexp[0]
            e1 = s1*fexp[1]
            e2 = s2*fexp[2]
        else:
            L0 = lam[0]+lcx
            L1 = lam[1]+lcx
            L2 = lam[2]+lcx
            f0 = wp.exp(-L0*dt)
            f1 = wp.exp(-L1*dt)
            f2 = wp.exp(-L2*dt)
            e0 = s0*expo(L0, dt)
            e1 = s1*expo(L1, dt)
            e2 = s2*expo(L2, dt)
        W = wp.float64(30.0)*wp.float64(y)
        Kin = wp.float64(30.0)*wp.float64(u2)
        # pumped and CX masses
        fate[(F_PUMP*3+1)*2, i] = fate[(F_PUMP*3+1)*2, i]+lam[1]*e1
        fate[(F_PUMP*3+1)*2+1, i] = fate[(F_PUMP*3+1)*2+1, i]+lam[1]*e1*W
        fate[(F_PUMP*3+2)*2, i] = fate[(F_PUMP*3+2)*2, i]+lam[2]*e2
        fate[(F_PUMP*3+2)*2+1, i] = fate[(F_PUMP*3+2)*2+1, i]+lam[2]*e2*W
        diag[D_KP1, i] = diag[D_KP1, i]+lam[1]*e1*Kin
        diag[D_KP2, i] = diag[D_KP2, i]+lam[2]*e2*Kin
        if cxon != 0:
            fate[(F_CX*3)*2, i] = fate[(F_CX*3)*2, i]+lcx*e0
            fate[(F_CX*3)*2+1, i] = fate[(F_CX*3)*2+1, i]+lcx*e0*W
            fate[(F_CX*3+1)*2, i] = fate[(F_CX*3+1)*2, i]+lcx*e1
            fate[(F_CX*3+1)*2+1, i] = fate[(F_CX*3+1)*2+1, i]+lcx*e1*W
            fate[(F_CX*3+2)*2, i] = fate[(F_CX*3+2)*2, i]+lcx*e2
            fate[(F_CX*3+2)*2+1, i] = fate[(F_CX*3+2)*2+1, i]+lcx*e2*W
            diag[D_KP0, i] = diag[D_KP0, i]+lcx*e0*Kin
        s0 = s0*f0
        s1 = s1*f1
        s2 = s2*f2
        # ---------------- residence: bins, windows, total, and age histograms (s = inf)
        invD = 1.0/D
        tmid = t+wp.float64(0.5)*dt
        ab = age_bin(tmid)
        curb = gbin[ci]
        accb = float(0.0)
        for c in range(ci, co+1):
            U0c = gr[c]*k+gp[c]
            U1c = gr[c+1]*k+gp[c+1]
            a = gz[c]
            bnd = gz[c+1]
            Fa = y-U0c
            Fb = y-U1c
            if c == ci:
                a = zi
                Fa = 0.0
            if c == co:
                bnd = zo
                Fb = 0.0
            if Fa < 0.0:
                Fa = 0.0
            if Fb < 0.0:
                Fb = 0.0
            bb = gbin[c]
            if bb != curb:
                pf = wp.float64(accb*invD)
                res[curb*3, i] = res[curb*3, i]+e0*pf
                res[curb*3+1, i] = res[curb*3+1, i]+e1*pf
                res[curb*3+2, i] = res[curb*3+2, i]+e2*pf
                accb = 0.0
                curb = bb
            accb = accb+flight(a, bnd, Fa, Fb)
        pf = wp.float64(accb*invD)
        res[curb*3, i] = res[curb*3, i]+e0*pf
        res[curb*3+1, i] = res[curb*3+1, i]+e1*pf
        res[curb*3+2, i] = res[curb*3+2, i]+e2*pf
        for w in range(NSL):
            c0 = wc0[w]
            c1 = wc1[w]
            if c0 < ci:
                c0 = ci
            if c1 > co:
                c1 = co
            tw = float(0.0)
            for c in range(c0, c1+1):
                U0c = gr[c]*k+gp[c]
                U1c = gr[c+1]*k+gp[c+1]
                dzz = gz[c+1]-gz[c]
                a = wp.max(gz[c], wa[w])
                bnd = wp.min(gz[c+1], wb[w])
                if c == ci:
                    a = wp.max(a, zi)
                if c == co:
                    bnd = wp.min(bnd, zo)
                if bnd > a:
                    tw = tw+flight(a, bnd, fz(y, U0c, U1c, gz[c], dzz, a), fz(y, U0c, U1c, gz[c], dzz, bnd))
            pw = wp.float64(tw*invD)
            r0 = (nb+w)*3
            res[r0, i] = res[r0, i]+e0*pw
            res[r0+1, i] = res[r0+1, i]+e1*pw
            res[r0+2, i] = res[r0+2, i]+e2*pw
            if w == 4:
                age[(0*NAGE+ab)*2, i] = age[(0*NAGE+ab)*2, i]+e0*pw
                age[(0*NAGE+ab)*2+1, i] = age[(0*NAGE+ab)*2+1, i]+e0*pw*tmid
            if w == 0:
                age[(1*NAGE+ab)*2, i] = age[(1*NAGE+ab)*2, i]+e0*pw
                age[(1*NAGE+ab)*2+1, i] = age[(1*NAGE+ab)*2+1, i]+e0*pw*tmid
        r0 = (nb+NSL)*3
        res[r0, i] = res[r0, i]+e0
        res[r0+1, i] = res[r0+1, i]+e1
        res[r0+2, i] = res[r0+2, i]+e2
        age[(2*NAGE+ab)*2, i] = age[(2*NAGE+ab)*2, i]+e0
        age[(2*NAGE+ab)*2+1, i] = age[(2*NAGE+ab)*2+1, i]+e0*tmid
        # band diagnostics (s = inf weight), eps from the pre-kick invariants
        eps = 30.0*(y-6.0-0.83*k)
        if eps >= 13.0 and eps <= 25.0:
            diag[D_INBAND, i] = diag[D_INBAND, i]+e0
        if eps < 0.0:
            diag[D_NEG, i] = diag[D_NEG, i]+e0
        else:
            diag[D_PCON, i] = diag[D_PCON, i]+e0
        # ---------------- kick at the sampled phase
        if kicks != 0:
            aD, aT, ae, aw, ah, asf = baths(cs, fr, z, u, phz, fp, ftr, gbin, tab, etab, ne, wA, wC, hA, hC, dsf,
                                            qsf, dzf, nzf, smode, ws)
            tot = aD+aT+ae+aw+ah+asf
            gv = K.gauss3(li, st*m, m, stn, nfid, rnorm)
            vv = wp.vec3(vperp, 0.0, vpar)
            dv = K.full_dv(vv, u, tot[0], tot[1], tot[2], h, gv)
            dy = 2.0*wp.dot(vv, dv)+wp.dot(dv, dv)
            dk = (2.0*vperp*dv[0]+dv[0]*dv[0]+dv[1]*dv[1])/rr
            y, ylo = K.kahan_add(y, ylo, dy)
            k, klo = K.kahan_add(k, klo, dk)
            if k < 0.0:
                k = 0.0
                klo = 0.0
                diag[D_FNEG, i] = diag[D_FNEG, i]+wp.float64(1.0)
            vz = vpar+dv[2]
            fdev = wp.abs((y-(rr*k+phz))-vz*vz)
            if wp.float64(fdev) > diag[D_FDEV, i]:
                diag[D_FDEV, i] = wp.float64(fdev)
            diag[D_KICKS, i] = diag[D_KICKS, i]+wp.float64(1.0)
            # heat by receiver and zone (generator, keV per injected ion), s = inf and 30
            zone = int(2)
            if z < zb:
                zone = 0
            elif z < zp:
                zone = 1
            ov = int(-1)
            if wp.abs(z-zp) <= 0.28:
                ov = 3
            elif wp.abs(z-zb) <= 0.75:
                ov = 4
            hk = wp.float64(30.0*h)
            gsum = wp.float64(0.0)
            for j in range(NREC):
                cj = aD
                if j == 1:
                    cj = aT
                elif j == 2:
                    cj = ae
                elif j == 3:
                    cj = aw
                elif j == 4:
                    cj = ah
                elif j == 5:
                    cj = asf
                hj = hk*wp.float64(2.0*cj[0]*u2-cj[1]-2.0*cj[2])
                gsum = gsum+hj
                heat[(j*NZONE+zone)*2, i] = heat[(j*NZONE+zone)*2, i]+s0*hj
                heat[(j*NZONE+zone)*2+1, i] = heat[(j*NZONE+zone)*2+1, i]+s1*hj
                if ov >= 0:
                    heat[(j*NZONE+ov)*2, i] = heat[(j*NZONE+ov)*2, i]+s0*hj
                    heat[(j*NZONE+ov)*2+1, i] = heat[(j*NZONE+ov)*2+1, i]+s1*hj
            hp = -wp.float64(30.0)*wp.float64(dy)
            hsum[0, i] = hsum[0, i]+s0*hp
            hsum[1, i] = hsum[1, i]+s1*hp
            hsum[2, i] = hsum[2, i]+s2*hp
            hsum[3, i] = hsum[3, i]+s0*gsum
            hsum[4, i] = hsum[4, i]+s1*gsum
            hsum[5, i] = hsum[5, i]-s0*wp.float64(30.0*h*h*tot[0]*tot[0]*u2)
        t = t+dt
        st = st+1
        # first departure from the source band (post-kick invariants)
        epn = 30.0*(y-6.0-0.83*k)
        if banded[i] == 0:
            if epn < 13.0 or epn > 25.0:
                diag[D_BAND1, i] = t
                banded[i] = 1
        # ---------------- instantaneous boundary after the kick
        U0 = gr[0]*k+gp[0]
        js = saddle(gr, gp, nf, pface, k)
        Us = gr[js]*k+gp[js]
        zf = z
        if y >= U0 or y >= Us:
            if y >= U0 and y >= Us:
                fcode = F_BOTH
            elif y >= Us:
                fcode = F_OUTER
            else:
                fcode = F_CHOKE
            break
        if z > gz[js]:
            fcode = F_DISC
            break
        if y <= 2.0:
            fcode = F_HAND
            break
    if fcode >= 0:
        W = wp.float64(30.0)*wp.float64(y)
        fate[(fcode*3)*2, i] = fate[(fcode*3)*2, i]+s0
        fate[(fcode*3)*2+1, i] = fate[(fcode*3)*2+1, i]+s0*W
        fate[(fcode*3+1)*2, i] = fate[(fcode*3+1)*2, i]+s1
        fate[(fcode*3+1)*2+1, i] = fate[(fcode*3+1)*2+1, i]+s1*W
        fate[(fcode*3+2)*2, i] = fate[(fcode*3+2)*2, i]+s2
        fate[(fcode*3+2)*2+1, i] = fate[(fcode*3+2)*2+1, i]+s2*W
        diag[D_TF, i] = t
        diag[D_WF, i] = W
        diag[D_EF, i] = wp.float64(30.0*(y-6.0-0.83*k))
        diag[D_ZF, i] = wp.float64(zf)
        alive[i] = 0
    diag[D_STEPS, i] = wp.float64(st)
    yh[i] = y
    yl[i] = ylo
    kh[i] = k
    kl[i] = klo
    tt[i] = t
    step[i] = st
    sw[0, i] = s0
    sw[1, i] = s1
    sw[2, i] = s2


# ---------------------------------------------------------------- resolved reference (G5)

@wp.kernel
def res_walk(idx: wp.array(dtype=int), nt: int, nmax: int, dth: float, h: float, m: int, nfid: int, rnorm: float, kicks: int,
             gz: wp.array(dtype=float), gr: wp.array(dtype=float), gp: wp.array(dtype=float),
             gbin: wp.array(dtype=int), nf: int, pface: int, rx: float, phx: float, pa: float, pb: float,
             fp: wp.array(dtype=float), ftr: wp.array2d(dtype=float), tab: wp.array2d(dtype=wp.vec3),
             etab: wp.array(dtype=wp.vec3), ne: wp.array(dtype=float), wA: wp.array(dtype=float),
             wC: wp.array(dtype=float), hA: wp.array(dtype=float), hC: wp.array(dtype=float),
             dsf: wp.array(dtype=float), qsf: wp.array(dtype=float), dzf: float, nzf: int, smode: int, ws: float,
             plocal: wp.array(dtype=int), pstn: wp.array(dtype=int),
             yh: wp.array(dtype=float), yl: wp.array(dtype=float), kh: wp.array(dtype=float),
             kl: wp.array(dtype=float), cell: wp.array(dtype=int), pos: wp.array(dtype=float),
             wpar: wp.array(dtype=float), dirn: wp.array(dtype=int), tick: wp.array(dtype=int),
             alive: wp.array(dtype=int), out: wp.array2d(dtype=wp.float64), banded: wp.array(dtype=int)):
    """out rows: 0 fate (1 T, 2 O, 3 horizon), 1 fate time (metres of v* flight), 2 p-slice flight (metres),
    3 first band departure (ticks, -1 none), 4 events, 5 W at stop (keV), 6 eps at stop (keV), 7 stall/fatal."""
    i = idx[wp.tid()]
    if alive[i] == 0:
        return
    li = plocal[i]
    stn = pstn[i]
    y = yh[i]
    ylo = yl[i]
    k = kh[i]
    klo = kl[i]
    c = cell[i]
    x = pos[i]
    wv = wpar[i]
    dr = dirn[i]
    tk = tick[i]
    pfl = out[2, i]
    nev = out[4, i]
    fate = int(0)
    fatal = int(0)
    tf = wp.float64(0.0)
    for jt in range(nt):
        if tk >= nmax:
            fate = 3
            tf = wp.float64(tk)*wp.float64(2.0*dth)
            break
        for half in range(2):
            rem = dth
            stall = int(0)
            while rem > 0.0:
                nev = nev+wp.float64(1.0)
                if stall > 1000000:
                    fatal = 2
                    break
                z0 = gz[c]
                dz = gz[c+1]-z0
                U0 = gr[c]*k+gp[c]
                U1 = gr[c+1]*k+gp[c+1]
                g = (U1-U0)/dz
                d = float(0.0)
                Ft = float(0.0)
                gd = float(0.0)
                if dr > 0:
                    d = dz-x
                    Ft = y-U1
                    gd = g
                else:
                    d = x
                    Ft = y-U0
                    gd = -g
                if d < 0.0:
                    d = 0.0
                F = wv*wv
                seg = float(0.0)
                ev = int(0)
                sf = float(0.0)
                dturn = float(0.0)
                if Ft > 0.0:
                    sf = wp.sqrt(Ft)
                    tf0 = 2.0*d/(wv+sf)
                    if tf0 <= rem:
                        seg = tf0
                        ev = 1
                    else:
                        seg = rem
                else:
                    if gd > 0.0:
                        dturn = wp.min(F/gd, d)
                    fe = wp.max(F-gd*dturn, 0.0)
                    den = wv+wp.sqrt(fe)
                    tt0 = float(0.0)
                    if den > 0.0:
                        tt0 = 2.0*dturn/den
                    if tt0 <= rem:
                        seg = tt0
                        ev = 2
                    else:
                        seg = rem
                xe = x
                wn = wv
                if ev == 1:
                    if dr > 0:
                        xe = dz
                    else:
                        xe = 0.0
                    wn = sf
                elif ev == 2:
                    xe = x+float(dr)*dturn
                    wn = 0.0
                else:
                    l = seg*(wv-gd*seg*0.25)
                    wn = wp.max(wv-0.5*gd*seg, 0.0)
                    xe = wp.min(wp.max(x+float(dr)*l, 0.0), dz)
                # p-slice flight inside this monotone segment (exact for linear F in z)
                za = z0+wp.min(x, xe)
                zbb = z0+wp.max(x, xe)
                lo = wp.max(za, pa)
                hi = wp.min(zbb, pb)
                if hi > lo:
                    pfl = pfl+wp.float64(flight(lo, hi, fz(y, U0, U1, z0, dz, lo), fz(y, U0, U1, z0, dz, hi)))
                x = xe
                wv = wn
                if ev == 0:
                    rem = 0.0
                else:
                    rem = rem-seg
                if ev == 2:
                    dr = -dr
                    if seg == 0.0:
                        stall = stall+1
                        if stall > 8:
                            rem = 0.0
                    else:
                        stall = 0
                elif ev == 1:
                    stall = 0
                    if dr > 0:
                        if c+1 == nf-1:
                            if y-(rx*k+phx) > 0.0:
                                fate = 2
                            else:
                                dr = -1
                        else:
                            c = c+1
                            x = 0.0
                    else:
                        if c == 0:
                            fate = 1
                        else:
                            c = c-1
                            x = gz[c+1]-gz[c]
                    if fate != 0:
                        tf = wp.float64(2*tk+half)*wp.float64(dth)+wp.float64(dth-rem)
                        break
            if fate != 0 or fatal != 0:
                break
            if half == 0 and kicks != 0:
                dz = gz[c+1]-gz[c]
                fr = x/dz
                rr = gr[c]+(gr[c+1]-gr[c])*fr
                phz = gp[c]+(gp[c+1]-gp[c])*fr
                zz = gz[c]+x
                vp2 = rr*k
                if vp2 < 0.0:
                    vp2 = 0.0
                vperp = wp.sqrt(vp2)
                vpar = float(dr)*wv
                u2 = vp2+wv*wv
                u = wp.sqrt(u2)
                if u >= 19.9:
                    fatal = 3
                    break
                aD, aT, ae, aw, ah, asf = baths(c, fr, zz, u, phz, fp, ftr, gbin, tab, etab, ne, wA, wC, hA, hC, dsf,
                                                qsf, dzf, nzf, smode, ws)
                tot = aD+aT+ae+aw+ah+asf
                gv = K.gauss3(li, tk*m, m, stn, nfid, rnorm)
                vv = wp.vec3(vperp, 0.0, vpar)
                dv = K.full_dv(vv, u, tot[0], tot[1], tot[2], h, gv)
                dy = 2.0*wp.dot(vv, dv)+wp.dot(dv, dv)
                dk = (2.0*vperp*dv[0]+dv[0]*dv[0]+dv[1]*dv[1])/rr
                y, ylo = K.kahan_add(y, ylo, dy)
                k, klo = K.kahan_add(k, klo, dk)
                if k < 0.0:
                    k = 0.0
                    klo = 0.0
                vparn = vpar+dv[2]
                if vparn > 0.0:
                    dr = 1
                elif vparn < 0.0:
                    dr = -1
                wv = wp.abs(vparn)
                epn = 30.0*(y-6.0-0.83*k)
                if banded[i] == 0:
                    if epn < 13.0 or epn > 25.0:
                        out[3, i] = wp.float64(tk)
                        banded[i] = 1
        if fate != 0 or fatal != 0:
            break
        tk = tk+1
    out[2, i] = pfl
    out[4, i] = nev
    if fate != 0 or fatal != 0:
        out[0, i] = wp.float64(fate)
        out[1, i] = tf
        out[5, i] = wp.float64(30.0*y)
        out[6, i] = wp.float64(30.0*(y-6.0-0.83*k))
        out[7, i] = wp.float64(fatal)
        alive[i] = 0
    yh[i] = y
    yl[i] = ylo
    kh[i] = k
    kl[i] = klo
    cell[i] = c
    pos[i] = x
    wpar[i] = wv
    dirn[i] = dr
    tick[i] = tk


# ---------------------------------------------------------------- G2 and G3 kernels

@wp.kernel
def g2_ou(v: wp.array(dtype=wp.vec3), a0: float, c0: float, h: float, nsteps: int, m: int, stn: int,
          nfid: int, drag_only: int):
    """Constant-coefficient electron bath (A = a0, C = B = c0): Ito steps on m paired fine normals per step;
    drag_only switches the noise off."""
    i = wp.tid()
    vv = v[i]
    rn = 1.0/wp.sqrt(float(m))
    for j in range(nsteps):
        g = K.gauss3(i, j*m, m, stn, nfid, rn)
        if drag_only != 0:
            vv = vv-a0*h*vv
        else:
            u = wp.length(vv)
            vv = vv+K.full_dv(vv, u, a0, c0, c0, h, g)
    v[i] = vv


@wp.kernel
def g2_fpt(v: wp.array(dtype=wp.vec3), etab: wp.array(dtype=wp.vec3), h: float, nmax: int, m: int, stn: int,
           nfid: int, tout: wp.array(dtype=int)):
    """Full electron triple at n_e = n0: steps until u^2 <= 3 (K <= 90 keV); records the step count."""
    i = wp.tid()
    vv = v[i]
    n = int(-1)
    rn = 1.0/wp.sqrt(float(m))
    for j in range(nmax):
        u = wp.length(vv)
        if u*u <= 3.0:
            n = j
            break
        acb = lookup1(etab, u)
        g = K.gauss3(i, j*m, m, stn, nfid, rn)
        vv = vv+K.full_dv(vv, u, acb[0], acb[1], acb[2], h, g)
    tout[i] = n


@wp.kernel
def g3_pitch(u: float, sig: float, m: int, x1: float, x2: float, xi0: float, nmax: int, stn: int, nfid: int,
             rnorm: float, tout: wp.array(dtype=int), edge: wp.array(dtype=int)):
    """Pitch diffusion at fixed speed by the sealed pitch_rot, paired fine normals (m per step)."""
    i = wp.tid()
    vpar = u*xi0
    vperp = u*wp.sqrt(1.0-xi0*xi0)
    n = int(-1)
    e = int(0)
    for j in range(nmax):
        g = K.gauss3(i, j*m, m, stn, nfid, rnorm)
        s2, nz = K.pitch_rot(vperp, vpar, u, sig, g)
        vperp = u*wp.sqrt(s2)
        vpar = u*nz
        if nz <= x1:
            n = j+1
            e = 0
            break
        if nz >= x2:
            n = j+1
            e = 1
            break
    tout[i] = n
    edge[i] = e
