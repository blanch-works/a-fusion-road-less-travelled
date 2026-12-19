"""T-302 device code: the sealed T-298 walker (scripts/t298_kernel.py) copied with one addition, an optional
sloshing-ion bath (notes/t289 section 3, rank 2): sloshing D at face density ds (units n0) with an isotropic-proxy
temperature given per test species as q = sqrt((m_D/m_test)(T/T_s)) on the faces (qs), interpolated linearly in the
cell like the passing density, added to the D and T coefficients at every kick (modes 1 and 2). With nsl = 0 the
walker is the T-298 one; the known-answer test (t302_levers.py kat) reproduces a cached T-298 unit bit for bit.

T-298 docstring follows.
history). Specification notes/t289_end_cell_profile.md section 4.1-4.2; chair's rulings in the T-298 lab row.

State per history: invariants y = W/T and k = mu B0/T (FP32, Kahan-compensated increments), cell index and
position inside the cell, |parallel speed| wpar = sqrt(F_par) and direction, survival S (FP64), closed flag.
Time unit inside the kernel: t_hat = v* t (metres); a tick is 2 dth. Streaming is exact for U linear in z inside a
cell (constant acceleration): face crossings, turns and partial flights are resolved; the parallel speed at a face
is re-synchronised from the invariants, F = y - U_face, so streaming never changes y or k.
Collisions: one kick at the midpoint of each tick (Ito, old velocity). Modes: 0 cold pitch (B_c = f/u),
1 warm pitch (table B_c), 2 full warm (drag, speed and angular diffusion), 3 no kicks.
Pump: hazard 1/tau on accumulated closed time, closed = y < U_T and y < U_saddle and on the b side of the saddle.
"""
import warp as wp

from t271_paths import philox, uniform

RES = 1024                  # table points per unit speed
NTAB = 20*RES+1             # u = 0..20
NTAL = 17
# tally columns (FP64 per history)
T_RET, T_ESC, T_PUMP, T_RES, E_RET, E_ESC, E_PUMP, E_KIN, WORK, E_RES, OPEN, PUMP5, T_FATE, T_CLOSED, W_IN, ETA, \
    T_REM = range(NTAL)
# integer counters per history
C_TURN, C_CLOS, C_KICK, C_HOLD, C_EVER, C_FATAL, C_EV = range(7)
NCNT = 7


@wp.func
def expm1_neg(x: wp.float64):
    """1 - exp(-x) for x >= 0, accurate for small x."""
    if x < wp.float64(1.0e-3):
        return x*(wp.float64(1.0)-x*(wp.float64(0.5)-x*(wp.float64(1.0)/wp.float64(6.0)-x/wp.float64(24.0))))
    return wp.float64(1.0)-wp.exp(-x)


@wp.func
def kahan_add(hi: float, lo: float, inc: float):
    t = inc-lo
    s = hi+t
    lo2 = (s-hi)-t
    return s, lo2


@wp.func
def lookup(tab: wp.array2d(dtype=wp.vec3), row: int, u: float):
    pos = u*float(RES)
    i = int(pos)
    if i > NTAB-2:
        i = NTAB-2
    f = pos-float(i)
    return tab[row, i]*(1.0-f)+tab[row, i+1]*f


@wp.func
def coef(tab: wp.array2d(dtype=wp.vec3), sp: int, u: float, dD: float, dT: float):
    """Aggregate (A, C_v, B_c) for test species sp at speed u in baths of density dD, dT (units n0)."""
    a = lookup(tab, 2*sp, u)
    b = lookup(tab, 2*sp+1, u)
    return a*dD+b*dT


@wp.func
def slosh_coef(tab: wp.array2d(dtype=wp.vec3), ds: wp.array(dtype=float), qs: wp.array2d(dtype=float),
               msr: wp.array(dtype=float), sp: int, c: int, fr: float, u: float):
    """Sloshing D bath at local density dsz and q = v*/v_th,s: C = d q G1(qu), B = d q G2(qu), A = (1 + m/m_D) q^2 C,
    with (2 G1, G1, G2) the unit D-on-D row 0 of the table (q = 1 there)."""
    dsz = ds[c]+(ds[c+1]-ds[c])*fr
    qz = qs[sp, c]+(qs[sp, c+1]-qs[sp, c])*fr
    gq = lookup(tab, 0, qz*u)
    cs = dsz*qz*gq[1]
    bs = dsz*qz*gq[2]
    return wp.vec3(msr[sp]*qz*qz*cs, cs, bs)


@wp.func
def gauss3(parent: int, fine0: int, m: int, stream: int, fid: int, rnorm: float):
    """Sum of m fine standard normal vectors over sqrt(m) (dyadic pairing across time steps)."""
    g = wp.vec3(0.0, 0.0, 0.0)
    for q in range(m):
        u0, u1, u2, u3 = philox(parent, fine0+q, stream, fid)
        rad = wp.sqrt(-2.0*wp.log(uniform(u0)))
        ph = 6.283185307179586*uniform(u1)
        gz = wp.sqrt(-2.0*wp.log(uniform(u2)))*wp.cos(6.283185307179586*uniform(u3))
        g = g+wp.vec3(rad*wp.cos(ph), rad*wp.sin(ph), gz)
    return g*rnorm


@wp.func
def full_dv(v: wp.vec3, u: float, A: float, C: float, B: float, h: float, g: wp.vec3):
    """Ito increment with all coefficients at the old velocity (section 4.1)."""
    sb = wp.sqrt(h*B)
    if u > 1.0e-12:
        n = v/u
        return -A*h*v+sb*g+(wp.sqrt(h*C)-sb)*wp.dot(g, n)*n
    return sb*g


@wp.func
def pitch_rot(vperp: float, vpar: float, u: float, sig: float, g: wp.vec3):
    """Rotate the direction by the tangent vector sig (g0, g1) along its great circle; speed unchanged.
    Returns (perp^2 component of the new direction, new parallel direction cosine)."""
    a1 = sig*g[0]
    a2 = sig*g[1]
    al = wp.sqrt(a1*a1+a2*a2)
    sinc = float(1.0)
    if al > 1.0e-4:
        sinc = wp.sin(al)/al
    else:
        sinc = 1.0-al*al/6.0
    ca = wp.cos(al)
    st = vperp/u
    ct = vpar/u
    nx = st*ca+a1*ct*sinc
    ny = a2*sinc
    nz = ct*ca-a1*st*sinc
    return nx*nx+ny*ny, nz


@wp.func
def u_at(gz: wp.array(dtype=float), gr: wp.array(dtype=float), gp: wp.array(dtype=float), j: int, k: float):
    return gr[j]*k+gp[j]


@wp.func
def classify(gz: wp.array(dtype=float), gr: wp.array(dtype=float), gp: wp.array(dtype=float), nf: int,
             rx: float, phx: float, full: int, pface: int, y: float, k: float, c: int):
    if not (y < gr[0]*k+gp[0]):
        return 0
    j = nf-1
    uo = rx*k+phx
    if full != 0:
        lo = pface
        hi = nf-1
        while lo < hi:
            mid = (lo+hi) >> 1
            if gr[mid+1]*k+gp[mid+1] > gr[mid]*k+gp[mid]:
                lo = mid+1
            else:
                hi = mid
        j = lo
        if j < nf-1:
            uo = gr[j]*k+gp[j]
    if not (y < uo):
        return 0
    if c >= j:
        return 0
    return 1


@wp.kernel
def init_source(pstream: wp.array(dtype=int), plocal: wp.array(dtype=int), elo: wp.array(dtype=float),
                ew: wp.array(dtype=float), ehi: wp.array(dtype=float), rt: float,
                yh: wp.array(dtype=float), yl: wp.array(dtype=float), kh: wp.array(dtype=float),
                kl: wp.array(dtype=float), cell: wp.array(dtype=int), pos: wp.array(dtype=float),
                wpar: wp.array(dtype=float), dirn: wp.array(dtype=int), surv: wp.array(dtype=wp.float64),
                closed: wp.array(dtype=int), tick: wp.array(dtype=int), alive: wp.array(dtype=int),
                tal: wp.array2d(dtype=wp.float64), cnt: wp.array2d(dtype=int)):
    i = wp.tid()
    li = plocal[i]
    u0, u1, u2, u3 = philox(li, 0, pstream[i], 0)
    w = -wp.log(uniform(u0)*uniform(u1))
    om = (1.0-ehi[li])+ew[li]*(1.0-uniform(u2))        # 1 - eta, kept away from zero
    eta = 1.0-om
    yh[i] = w
    yl[i] = 0.0
    kk = w*eta/rt
    for it in range(8):
        # keep the throat test y - R_T k strictly positive in FP32 (eta within an ulp of 1)
        if w-rt*kk <= 0.0:
            kk = kk*(1.0-2.4e-7)
    kh[i] = kk
    kl[i] = 0.0
    cell[i] = 0
    pos[i] = 0.0
    wpar[i] = wp.sqrt(w*om)
    dirn[i] = 1
    surv[i] = wp.float64(1.0)
    closed[i] = 0
    tick[i] = 0
    alive[i] = 1
    tal[i, W_IN] = wp.float64(w)
    tal[i, ETA] = wp.float64(eta)


@wp.kernel
def walk(active: wp.array(dtype=int), nt: int,
         # geometry
         gz: wp.array(dtype=float), gr: wp.array(dtype=float), gp: wp.array(dtype=float),
         gkick: wp.array(dtype=int), gbin: wp.array(dtype=int), nf: int, rx: float, phx: float, full: int,
         pface: int, inner_reflect: int, nb: int,
         # bath
         fp: wp.array(dtype=float), ftr: wp.array2d(dtype=float), tab: wp.array2d(dtype=wp.vec3), mode: int,
         ds: wp.array(dtype=float), qs: wp.array2d(dtype=float), msr: wp.array(dtype=float), nsl: int,
         # per species parameters
         dth_s: wp.array(dtype=float), h_s: wp.array(dtype=float), vs_s: wp.array(dtype=float),
         invvt_s: wp.array(dtype=wp.float64), tau: wp.float64, nh_s: wp.array(dtype=int),
         n5_s: wp.array(dtype=int), m: int, fid: int, rnorm: float,
         # per history identity
         pspec: wp.array(dtype=int), pstream: wp.array(dtype=int), plocal: wp.array(dtype=int),
         # state
         yh: wp.array(dtype=float), yl: wp.array(dtype=float), kh: wp.array(dtype=float),
         kl: wp.array(dtype=float), cell: wp.array(dtype=int), pos: wp.array(dtype=float),
         wpar: wp.array(dtype=float), dirn: wp.array(dtype=int), surv: wp.array(dtype=wp.float64),
         closed: wp.array(dtype=int), tick: wp.array(dtype=int), alive: wp.array(dtype=int),
         tal: wp.array2d(dtype=wp.float64), cnt: wp.array2d(dtype=int), res: wp.array2d(dtype=wp.float64)):
    tid = wp.tid()
    i = active[tid]
    if alive[i] == 0:
        return
    sp = pspec[i]
    dth = dth_s[sp]
    hh = h_s[sp]
    vs = vs_s[sp]
    invvt = invvt_s[sp]
    nh = nh_s[sp]
    n5 = n5_s[sp]
    stream = pstream[i]
    li = plocal[i]
    y = yh[i]
    ylo = yl[i]
    k = kh[i]
    klo = kl[i]
    c = cell[i]
    x = pos[i]
    wv = wpar[i]
    dr = dirn[i]
    S = surv[i]
    cl = closed[i]
    tk = tick[i]
    al = int(1)
    curb = gbin[c]
    acc_op = wp.float64(0.0)
    acc_cl = wp.float64(0.0)
    p_pump = tal[i, T_PUMP]
    e_pump = tal[i, E_PUMP]
    e_kin = tal[i, E_KIN]
    work = tal[i, WORK]
    t_closed = tal[i, T_CLOSED]
    t_rem = tal[i, T_REM]
    n_turn = cnt[i, C_TURN]
    n_clos = cnt[i, C_CLOS]
    n_kick = cnt[i, C_KICK]
    n_hold = cnt[i, C_HOLD]
    ever = cnt[i, C_EVER]
    fatal = cnt[i, C_FATAL]
    n_ev = cnt[i, C_EV]
    fate = int(0)                 # 1 returned, 2 escaped, 3 horizon
    t_fate = wp.float64(0.0)
    for jt in range(nt):
        if tk >= nh:
            fate = 3
            t_fate = wp.float64(tk)*wp.float64(2.0*dth)*invvt*tau
            break
        for half in range(2):
            rem = dth
            stall = int(0)
            while rem > 0.0:
                n_ev = n_ev+1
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
                    tf = 2.0*d/(wv+sf)
                    if tf <= rem:
                        seg = tf
                        ev = 1
                    else:
                        seg = rem
                else:
                    if gd > 0.0:
                        dturn = wp.min(F/gd, d)
                    fe = wp.max(F-gd*dturn, 0.0)
                    den = wv+wp.sqrt(fe)
                    tt = float(0.0)
                    if den > 0.0:
                        tt = 2.0*dturn/den
                    if tt <= rem:
                        seg = tt
                        ev = 2
                    else:
                        seg = rem
                # end position of this segment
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
                # record the segment
                b = gbin[c]
                if b != curb:
                    res[i, curb] = res[i, curb]+acc_op/wp.float64(vs)
                    res[i, nb+curb] = res[i, nb+curb]+acc_cl
                    acc_op = wp.float64(0.0)
                    acc_cl = wp.float64(0.0)
                    curb = b
                sd = wp.float64(seg)
                if cl != 0:
                    dP = S*expm1_neg(sd*invvt)
                    S = S-dP
                    p_pump = p_pump+dP
                    e_pump = e_pump+dP*wp.float64(y)
                    xm = 0.5*(x+xe)/dz
                    phm = gp[c]+(gp[c+1]-gp[c])*xm
                    e_kin = e_kin+dP*wp.float64(y-phm)
                    acc_cl = acc_cl+tau*dP
                    tnow = (wp.float64(2*tk+half)*wp.float64(dth)+wp.float64(dth-rem)+wp.float64(0.5)*sd)*invvt*tau
                    t_rem = t_rem+dP*tnow
                    t_closed = t_closed+sd*invvt*tau
                else:
                    acc_op = acc_op+S*sd
                x = xe
                wv = wn
                if ev == 0:
                    rem = 0.0
                else:
                    rem = rem-seg
                if ev == 2:
                    dr = -dr
                    if dr > 0:
                        n_turn = n_turn+1
                    if seg == 0.0:
                        stall = stall+1
                        if stall > 8:
                            # stationary point with zero parallel speed: hold until a collision
                            n_hold = n_hold+1
                            if cl == 0:
                                acc_op = acc_op+S*wp.float64(rem)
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
                            if inner_reflect != 0:
                                dr = 1
                            else:
                                fate = 1
                        else:
                            c = c-1
                            x = gz[c+1]-gz[c]
                    if fate != 0:
                        t_fate = (wp.float64(2*tk+half)*wp.float64(dth)+wp.float64(dth-rem))*invvt*tau
                        break
            if fate != 0 or fatal != 0:
                break
            if half == 0 and mode != 3 and gkick[c] != 0:
                # midpoint kick
                dz = gz[c+1]-gz[c]
                fr = x/dz
                rr = gr[c]+(gr[c+1]-gr[c])*fr
                fpz = fp[c]+(fp[c+1]-fp[c])*fr
                bb = gbin[c]
                dD = 0.5*(fpz+ftr[0, bb])
                dT = 0.5*(fpz+ftr[1, bb])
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
                gv = gauss3(li, tk*m, m, stream, fid, rnorm)
                vparn = vpar
                if mode == 2:
                    acb = coef(tab, sp, u, dD, dT)
                    if nsl != 0:
                        acb = acb+slosh_coef(tab, ds, qs, msr, sp, c, fr, u)
                    vv = wp.vec3(vperp, 0.0, vpar)
                    dv = full_dv(vv, u, acb[0], acb[1], acb[2], hh, gv)
                    dy = 2.0*wp.dot(vv, dv)+wp.dot(dv, dv)
                    dk = (2.0*vperp*dv[0]+dv[0]*dv[0]+dv[1]*dv[1])/rr
                    y, ylo = kahan_add(y, ylo, dy)
                    k, klo = kahan_add(k, klo, dk)
                    if k < 0.0:
                        k = 0.0
                        klo = 0.0
                    vparn = vpar+dv[2]
                    work = work-S*wp.float64(dy)
                else:
                    if u > 1.0e-12:
                        bc = float(0.0)
                        if mode == 0:
                            bc = (dD+dT)/u
                        else:
                            acb = coef(tab, sp, u, dD, dT)
                            if nsl != 0:
                                acb = acb+slosh_coef(tab, ds, qs, msr, sp, c, fr, u)
                            bc = acb[2]
                        sig = wp.sqrt(hh*bc)/u
                        s2, nz = pitch_rot(vperp, vpar, u, sig, gv)
                        k = u2*s2/rr
                        klo = 0.0
                        vparn = u*nz
                if vparn > 0.0:
                    dr = 1
                elif vparn < 0.0:
                    dr = -1
                wv = wp.abs(vparn)
                n_kick = n_kick+1
                nc = classify(gz, gr, gp, nf, rx, phx, full, pface, y, k, c)
                if nc != 0 and cl == 0:
                    n_clos = n_clos+1
                    ever = 1
                cl = nc
        if fate != 0 or fatal != 0:
            break
        tk = tk+1
        if tk == n5:
            tal[i, PUMP5] = p_pump
    # flush residence
    res[i, curb] = res[i, curb]+acc_op/wp.float64(vs)
    res[i, nb+curb] = res[i, nb+curb]+acc_cl
    if fatal != 0:
        al = 0
    if fate == 1:
        tal[i, T_RET] = S
        tal[i, E_RET] = S*wp.float64(y)
        al = 0
    elif fate == 2:
        tal[i, T_ESC] = S
        tal[i, E_ESC] = S*wp.float64(y)
        al = 0
    elif fate == 3:
        tal[i, T_RES] = S
        tal[i, E_RES] = S*wp.float64(y)
        al = 0
    if fate != 0:
        tal[i, T_FATE] = t_fate
        if tk < n5:
            tal[i, PUMP5] = p_pump
    tal[i, T_PUMP] = p_pump
    tal[i, E_PUMP] = e_pump
    tal[i, E_KIN] = e_kin
    tal[i, WORK] = work
    tal[i, T_CLOSED] = t_closed
    tal[i, T_REM] = t_rem
    cnt[i, C_TURN] = n_turn
    cnt[i, C_CLOS] = n_clos
    cnt[i, C_KICK] = n_kick
    cnt[i, C_HOLD] = n_hold
    cnt[i, C_EVER] = ever
    cnt[i, C_FATAL] = fatal
    cnt[i, C_EV] = n_ev
    yh[i] = y
    yl[i] = ylo
    kh[i] = k
    kl[i] = klo
    cell[i] = c
    pos[i] = x
    wpar[i] = wv
    dirn[i] = dr
    surv[i] = S
    closed[i] = cl
    tick[i] = tk
    alive[i] = al


# ---------------------------------------------------------------- gate kernels (same device functions)

@wp.kernel
def kick_only(v: wp.array(dtype=wp.vec3), tab: wp.array2d(dtype=wp.vec3), sp: int, mode: int, h: float,
              dD: float, dT: float, nsteps: int, start: int, stream: int, fid: int):
    """Velocity-space test at fixed position: mode 2 full warm on the 3-vector; mode 1 warm pitch on (|V_perp|,
    0, V_par) with the gyrophase reset, as in the walker."""
    i = wp.tid()
    vv = v[i]
    for j in range(nsteps):
        g = gauss3(i, start+j, 1, stream, fid, 1.0)
        u = wp.length(vv)
        acb = coef(tab, sp, u, dD, dT)
        if mode == 2:
            vv = vv+full_dv(vv, u, acb[0], acb[1], acb[2], h, g)
        else:
            if u > 1.0e-12:
                vperp = wp.sqrt(vv[0]*vv[0]+vv[1]*vv[1])
                sig = wp.sqrt(h*acb[2])/u
                s2, nz = pitch_rot(vperp, vv[2], u, sig, g)
                vv = wp.vec3(u*wp.sqrt(s2), 0.0, u*nz)
    v[i] = vv


@wp.kernel
def one_step(v0: wp.vec3, tab: wp.array2d(dtype=wp.vec3), sp: int, h: float, dD: float, dT: float, stream: int,
             fid: int, out: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    g = gauss3(i, 0, 1, stream, fid, 1.0)
    u = wp.length(v0)
    acb = coef(tab, sp, u, dD, dT)
    out[i] = full_dv(v0, u, acb[0], acb[1], acb[2], h, g)


@wp.kernel
def lookup_k(us: wp.array(dtype=float), tab: wp.array2d(dtype=wp.vec3), row: int, out: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    out[i] = lookup(tab, row, us[i])
