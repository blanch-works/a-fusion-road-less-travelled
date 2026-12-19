"""T-308 device code: the sealed T-304 bounce-averaged walker (scripts/t304_kernel.py avg_walk) with a pump hazard
that selects on the turning point. Trajectory, phase, kick and boundary code are copied unchanged; only the survival
weights generalise from three uniform rejections to ns scenarios, each with its own law:

    lambda_j = lam_lo[j] while eps = W - 180 - 4.15 mu < ecut[j] (outer turn short of the peak), lam_hi[j] otherwise,

held left-frozen over each step on the pre-kick orbit (as in T-304). Decay and exposure factors are precomputed on the
host for both branches, so a scenario with ecut = +inf and lam_lo = 100/30 repeats T-304's s = 30 arithmetic exactly.
Scenario 0 must be the unpumped one (it carries the age histograms and diagnostics, as T-304's s = inf did).
"""
import warp as wp

import t298_kernel as K
import t304_kernel as KK
from t271_paths import philox, uniform

NSL, NREC, NZONE, NFATE, NAGE = KK.NSL, KK.NREC, KK.NZONE, KK.NFATE, KK.NAGE
F_OUTER, F_CHOKE, F_BOTH, F_DISC, F_PUMP, F_CX, F_HAND, F_LIVE, F_FATAL = range(NFATE)
D_TF, D_BAND1, D_INBAND, D_NEG, D_PCON, D_FDEV, D_KICKS, D_FNEG, D_SAMP, D_FATAL, D_KP0, D_KP1, D_KP2, D_WF, \
    D_EF, D_ZF, D_MAXU, D_STEPS, D_L0, D_L1, D_L2 = range(KK.NDIAG)
NDIAG = KK.NDIAG


@wp.kernel
def sel_walk(idx: wp.array(dtype=int), nt: int, nmax: int, dt: wp.float64, h: float, m: int, nfid: int, pfid: int,
             rnorm: float, kicks: int,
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
             # selective hazards, one entry per scenario
             ns: int, ecut: wp.array(dtype=float),
             llo: wp.array(dtype=wp.float64), dlo: wp.array(dtype=wp.float64), xlo: wp.array(dtype=wp.float64),
             lhi: wp.array(dtype=wp.float64), dhi: wp.array(dtype=wp.float64), xhi: wp.array(dtype=wp.float64),
             # identity
             plocal: wp.array(dtype=int), pstn: wp.array(dtype=int), pstp: wp.array(dtype=int),
             # state
             yh: wp.array(dtype=float), yl: wp.array(dtype=float), kh: wp.array(dtype=float),
             kl: wp.array(dtype=float), tt: wp.array(dtype=wp.float64), step: wp.array(dtype=int),
             sw: wp.array2d(dtype=wp.float64), ex: wp.array2d(dtype=wp.float64), alive: wp.array(dtype=int),
             banded: wp.array(dtype=int),
             # tallies (column = history)
             res: wp.array2d(dtype=wp.float64), age: wp.array2d(dtype=wp.float64),
             fate: wp.array2d(dtype=wp.float64), heat: wp.array2d(dtype=wp.float64),
             hsum: wp.array2d(dtype=wp.float64), kp: wp.array2d(dtype=wp.float64),
             tlow: wp.array2d(dtype=wp.float64), diag: wp.array2d(dtype=wp.float64)):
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
    fcode = int(-1)
    zf = float(0.0)
    for jt in range(nt):
        # ---------------- closed test
        U0 = gr[0]*k+gp[0]
        js = KK.saddle(gr, gp, nf, pface, k)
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
        # ---------------- face sum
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
            D = D+KK.flight(a, bnd, Fa, Fb)
        if not (D > 0.0):
            fcode = F_FATAL
            diag[D_FATAL, i] = wp.float64(1.0)
            break
        # ---------------- phase and sign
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
                d = KK.flight(a, bnd, Fa, Fb)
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
        # ---------------- selective hazards over [t, t + dt], pre-kick orbit
        eps = 30.0*(y-6.0-0.83*k)
        W = wp.float64(30.0)*wp.float64(y)
        Kin = wp.float64(30.0)*wp.float64(u2)
        for j in range(ns):
            s = sw[j, i]
            lj = lhi[j]
            fj = dhi[j]
            xj = xhi[j]
            if eps < ecut[j]:
                lj = llo[j]
                fj = dlo[j]
                xj = xlo[j]
                tlow[j, i] = tlow[j, i]+s*xj
            e = s*xj
            ex[j, i] = e
            fate[(F_PUMP*ns+j)*2, i] = fate[(F_PUMP*ns+j)*2, i]+lj*e
            fate[(F_PUMP*ns+j)*2+1, i] = fate[(F_PUMP*ns+j)*2+1, i]+lj*e*W
            kp[j, i] = kp[j, i]+lj*e*Kin
            sw[j, i] = s*fj
        # ---------------- residence: bins, windows, total; age histograms on scenario 0
        invD = 1.0/D
        tmid = t+wp.float64(0.5)*dt
        ab = KK.age_bin(tmid)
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
                for j in range(ns):
                    res[curb*ns+j, i] = res[curb*ns+j, i]+ex[j, i]*pf
                accb = 0.0
                curb = bb
            accb = accb+KK.flight(a, bnd, Fa, Fb)
        pf = wp.float64(accb*invD)
        for j in range(ns):
            res[curb*ns+j, i] = res[curb*ns+j, i]+ex[j, i]*pf
        e0 = ex[0, i]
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
                    tw = tw+KK.flight(a, bnd, KK.fz(y, U0c, U1c, gz[c], dzz, a), KK.fz(y, U0c, U1c, gz[c], dzz, bnd))
            pw = wp.float64(tw*invD)
            r0 = (nb+w)*ns
            # scenario 0 written as T-304 writes it: the product e0*pw is shared with the age tallies below, and
            # the compiler's choice of fused or separate multiply-add depends on that sharing
            res[r0, i] = res[r0, i]+e0*pw
            for j in range(1, ns):
                res[r0+j, i] = res[r0+j, i]+ex[j, i]*pw
            if w == 4:
                age[(0*NAGE+ab)*2, i] = age[(0*NAGE+ab)*2, i]+e0*pw
                age[(0*NAGE+ab)*2+1, i] = age[(0*NAGE+ab)*2+1, i]+e0*pw*tmid
            if w == 0:
                age[(1*NAGE+ab)*2, i] = age[(1*NAGE+ab)*2, i]+e0*pw
                age[(1*NAGE+ab)*2+1, i] = age[(1*NAGE+ab)*2+1, i]+e0*pw*tmid
        r0 = (nb+NSL)*ns
        res[r0, i] = res[r0, i]+e0
        for j in range(1, ns):
            res[r0+j, i] = res[r0+j, i]+ex[j, i]
        age[(2*NAGE+ab)*2, i] = age[(2*NAGE+ab)*2, i]+e0
        age[(2*NAGE+ab)*2+1, i] = age[(2*NAGE+ab)*2+1, i]+e0*tmid
        if eps >= 13.0 and eps <= 25.0:
            diag[D_INBAND, i] = diag[D_INBAND, i]+e0
        if eps < 0.0:
            diag[D_NEG, i] = diag[D_NEG, i]+e0
        else:
            diag[D_PCON, i] = diag[D_PCON, i]+e0
        # ---------------- kick at the sampled phase
        if kicks != 0:
            aD, aT, ae, aw, ah, asf = KK.baths(cs, fr, z, u, phz, fp, ftr, gbin, tab, etab, ne, wA, wC, hA, hC, dsf,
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
            for r in range(NREC):
                cj = aD
                if r == 1:
                    cj = aT
                elif r == 2:
                    cj = ae
                elif r == 3:
                    cj = aw
                elif r == 4:
                    cj = ah
                elif r == 5:
                    cj = asf
                hj = hk*wp.float64(2.0*cj[0]*u2-cj[1]-2.0*cj[2])
                gsum = gsum+hj
                for j in range(ns):
                    sj = sw[j, i]
                    heat[(r*NZONE+zone)*ns+j, i] = heat[(r*NZONE+zone)*ns+j, i]+sj*hj
                    if ov >= 0:
                        heat[(r*NZONE+ov)*ns+j, i] = heat[(r*NZONE+ov)*ns+j, i]+sj*hj
            hp = -wp.float64(30.0)*wp.float64(dy)
            for j in range(ns):
                hsum[j, i] = hsum[j, i]+sw[j, i]*hp
                hsum[ns+j, i] = hsum[ns+j, i]+sw[j, i]*gsum
            hsum[2*ns, i] = hsum[2*ns, i]-sw[0, i]*wp.float64(30.0*h*h*tot[0]*tot[0]*u2)
        t = t+dt
        st = st+1
        epn = 30.0*(y-6.0-0.83*k)
        if banded[i] == 0:
            if epn < 13.0 or epn > 25.0:
                diag[D_BAND1, i] = t
                banded[i] = 1
        # ---------------- instantaneous boundary after the kick
        U0 = gr[0]*k+gp[0]
        js = KK.saddle(gr, gp, nf, pface, k)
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
        for j in range(ns):
            fate[(fcode*ns+j)*2, i] = fate[(fcode*ns+j)*2, i]+sw[j, i]
            fate[(fcode*ns+j)*2+1, i] = fate[(fcode*ns+j)*2+1, i]+sw[j, i]*W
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
