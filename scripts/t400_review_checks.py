"""T-400 checks 1–3. Invoke through the Rule W launcher in frozen order."""
import argparse
import math
import os
from pathlib import Path
import sys

import numpy as np
import warp as wp

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
import t399_capped_trace as t  # noqa: E402
from opentrap.launch import JOB_ENV, read_jobs_map  # noqa: E402
from opentrap.runctl import PauseRequest, lower_priority  # noqa: E402

d, m, require = t.d, t.m, t.require
PLAN = "db4fc8f534697990ce4f092251fa1d0d6bca3fc9"
BRIEF = "9bf32cbffdff1e7af1a96e6f8c2b7ec1ac6c654a"
SHA = "9be238a59a9cfe17e1dcdb487e7ea60a89340103c79717011511582f2f8045fe"
TEST = ROOT/"tests/test_t400_review_checks.py"
OUT = ROOT/"findings/t400_review_checks.json"
CACHE, MIRROR = ROOT/"logs/t400", d.MIRROR/"t400"
N = t.N
STEPS = ("barrier", "centre", "moments")
wp.set_module_options({"enable_backward": False})


def write(name, data):
    for root in (MIRROR, CACHE):
        d.replace_checked(root/name, data)


def verified():
    require(d.digest(t.OUT.read_bytes()) == SHA, "T-399 result changed")
    old = d.read(t.OUT)
    base = d.read(d.OUT)
    require(base["passed"], "T-395 controls")
    actual = d.inputs()
    for name, sha in base["sources"].items():
        if not name.startswith("notes/"):
            require(actual[name] == sha, "input changed "+name)
    manifest = t.CACHE/"manifests"/(old["identity"]+".json")
    require(d.digest(manifest.read_bytes()) == old["identity"], "T-399 manifest")
    for name, sha in d.read(manifest)["sources"].items():
        require(d.digest((ROOT/name).read_bytes()) == sha, "T-399 source changed "+name)
    return old


def pin(after, paths):
    m.git("merge-base", "--is-ancestor", PLAN, after)
    m.git("merge-base", "--is-ancestor", after, "origin/main")
    for path in paths:
        require(path.read_bytes() == m.git("show", after+":"+path.relative_to(ROOT).as_posix()),
                "push source first "+str(path))
    spec = "notes/t390_t392_reopening_tests.md"
    original = m.git("show", BRIEF+":"+spec).split(b"## T-400 ")[1].strip()
    require((ROOT/spec).read_bytes().split(b"## T-400 ")[1].startswith(original), "check T-400 text")


def state(old, tag):
    label = "production" if tag == t.C else "confirmation"
    data = (t.CACHE/(tag+".npz")).read_bytes()
    require(d.digest(data) == old[label]["state_sha256"], "wrong contact states")
    arr, _, depth, records = t.load(tag, old["identity"])
    ref = old[label]["looks"][-1] if tag == t.C else old[label]["row"]
    require(depth == ref["depth"] and records[-1] == ref and len(arr["st"]) == N, "horizon")
    return arr, ref


def geometric(p, s, lam):
    return (d.th.place(p, s) >= 2) & (lam > 1/p["b_pk"])


def repair(p, s, beta, h):
    # T-347 birth_access_p, lines 377–395. Only the empty outer half-panel
    # lacks a midpoint. Its known boundary is b_leg on either side.
    repaired = h.copy()
    outer = np.zeros(len(s), bool)
    for gr in d.th.grids_p(p, .02):
        left = (s >= gr["s0"]) & (s <= gr["s"][0])
        right = (s < gr["s1"]) & (s > gr["s"][-1])
        outer |= left | right
    repaired[outer] = np.maximum(p["b_leg"], beta[outer])
    return repaired, outer


def probes(p):
    sides = []
    for a, *_, b in d.th.layout(p).values():
        sides.extend([(a, 1), (b, -1)])
    s = np.repeat([edge+sign*delta for edge, sign in sides
                   for delta in (0., .0001, .005, .0099, .010)], 2)
    x = np.full_like(s, .20)
    z = np.full_like(s, .09)
    beta = d.th.g2.metric(s, x, z, ax=d.th.make_axis(p)(s))["beta"]
    lam = (1-np.tile([-.54, .54], len(s)//2)**2)/beta
    old = d.th.birth_access_p(p, s, x, z, beta)
    fixed, _ = repair(p, s, beta, old)
    return dict(cases=len(s), old=int((lam > 1/old).sum()), new=int((lam > 1/fixed).sum()),
                geometric=int(geometric(p, s, lam).sum()))


def barrier(old):
    p = d.th.profile(15.)
    with np.load(d.BIRTHS) as z:
        s, x, y, beta, lam, h = [z[k] for k in ("s", "X1", "X2", "beta", "lam", "H")]
    require(len(s) == 65536, "birth archive")
    fixed, outer = repair(p, s, beta, h)
    np.testing.assert_array_equal(h[outer], d.th.birth_access_p(p, s[outer], x[outer], y[outer], beta[outer]))
    before, after, well = lam > 1/h, lam > 1/fixed, geometric(p, s, lam)
    archive, cut = t.selected(before, t.C), t.selected(well, t.C)
    row = 23638
    changed = np.flatnonzero(archive != cut)+t.rows(t.C).start
    synthetic = probes(p)
    result = dict(archive_n=len(s), old=int(before.sum()), fixed=int(after.sum()), geometric=int(well.sum()),
                  outer_rows=np.flatnonzero(outer).tolist(), corrected_rows=np.flatnonzero(before != after).tolist(),
                  discrepancies=np.flatnonzero(before != well).tolist(), production_changed=changed.tolist(),
                  original_well=int(archive.sum()), trapped=int(cut.sum()), probes=synthetic,
                  row23638=dict(s=float(s[row]), old_H=float(h[row]), new_H=float(fixed[row]),
                                beta=float(beta[row]), lam=float(lam[row])))
    passed = (changed.tolist() == [row] and before[row] and not after[row] and not well[row]
              and cut.sum() == 697 and synthetic["new"] == synthetic["geometric"] == 0)
    for tag in (t.C, t.F):
        arr, ref = state(old, tag)
        hit = arr["status"] == 1
        # Independently recover every terminal flag from the stored envelope.
        contact = arr["st"][:, d.ENV] >= 1.
        observed = m.score(arr, np.zeros(N, bool), cut)
        errors = {k+"_"+q: float(observed[k][q]-ref[k][q]) for k in ("well", "other") for q in ("W", "W_hot")}
        result[tag] = dict(well=observed["well"], other=observed["other"], differences=errors,
                           changed_flags=int((hit != contact).sum()),
                           well_by_ms={str(ms): int((cut & hit & (arr["st"][:, d.T] <= ms*.001)).sum())
                                       for ms in (.2, 1, 38)})
        passed = passed and np.array_equal(hit, contact) and max(map(abs, errors.values())) <= 1.e-10
    result["passed"] = bool(passed)
    return result

@wp.kernel
def continue_centre(st: wp.array2d(dtype=wp.float64), flags: wp.array(dtype=int),
                    tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64),
                    n: int, ds: wp.float64, total: wp.float64, bl: wp.float64, qm: wp.float64,
                    a: wp.float64, dt: wp.float64, h: wp.float64, vstar2: wp.float64):
    # st = s, X1, X2, vp, M, elapsed from envelope, deadline from envelope,
    #      physical centre radius, minimum flux radius, energy at contact, peak relative drift
    i = wp.tid()
    if flags[i] != 0:
        return
    y = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    vp = st[i, 3]
    mu = st[i, 4]
    elapsed = st[i, 5]
    radius = st[i, 7]
    least = st[i, 8]
    peak = st[i, 10]
    one = wp.float64(1.0)
    zero = wp.float64(0.0)
    for j in range(512):
        duration = wp.min(dt, st[i, 6]-elapsed)
        if duration <= zero:
            flags[i] = 2
            break
        yn, vn, f = d.march(y, vp, mu, duration, tv, td, n, ds, total, bl, qm, a, h)
        y = yn
        vp = vn
        v2 = vp*vp+wp.float64(2.0)*mu*bl*f[1]
        energy = wp.float64(30.0)*(v2/vstar2)
        flux = wp.sqrt(y[1]*y[1]+y[2]*y[2])
        if not (f[0] > zero and f[1] > zero and f[5] >= zero and flux >= zero
                and energy > zero and energy < wp.float64(12000.0)):
            flags[i] = 3
            break
        least = wp.min(least, flux)
        peak = wp.max(peak, wp.abs(energy/st[i, 9]-one))
        if flux <= a:
            flags[i] = 4
            break
        if f[5] >= one:
            elapsed = elapsed+duration*(one-radius)/(f[5]-radius)
            flags[i] = 1
            break
        elapsed = elapsed+duration
        radius = f[5]
    st[i, 0] = y[0]
    st[i, 1] = y[1]
    st[i, 2] = y[2]
    st[i, 3] = vp
    st[i, 5] = elapsed
    st[i, 7] = radius
    st[i, 8] = least
    st[i, 10] = peak


def lower_contribution(energies, ids, confirmed):
    h = np.zeros(N)
    keep = confirmed & (energies >= m.HOT)
    h[ids[keep]] = 100*energies[keep]/d.BIRTH
    mean, se = m.mean_se(h)
    return dict(W_hot=mean, se=se, lower=mean-m.Z*se)


def centre_arm(deck, old, tag, check):
    arr, _ = state(old, tag)
    ids = np.flatnonzero(arr["status"] == 1)
    z = arr["st"][ids]
    require(len(z) == (973 if tag == t.C else 968), "unexpected hit count")
    dt = t.DX[tag]/deck.sp["v"]
    init = np.zeros((len(ids), 11))
    init[:, :5] = z[:, :5]
    init[:, 5] = arr["step"][ids]*dt-z[:, d.T]
    init[:, 6] = np.minimum(50.e-6, .038-z[:, d.T])
    init[:, 7] = d.orb.field_host(deck.table, *z[:, :3].T)[:, 5]
    init[:, 8] = np.hypot(z[:, 1], z[:, 2])
    init[:, 9] = z[:, d.E]
    require(np.all((init[:, 5] >= -1.e-10) & (init[:, 5] <= dt+1.e-10)) and
            np.all(init[:, 7] < 1.) and np.all(init[:, 8] > d.th.A), "contact geometry or time")
    st = d.dev(init)
    flags = wp.zeros(len(ids), dtype=int, device=d.DEV)
    tab = deck.table
    args = [st, flags, *deck.grid, tab["n"],
            *map(wp.float64, (tab["ds"], tab["total"], d.th.g2.BL, deck.sp["qm"], d.th.A,
                              dt, 2.e-5, deck.vstar2))]
    for _ in range(math.ceil(50.e-6/dt/512)+1):
        check()
        wp.launch(continue_centre, dim=len(ids), inputs=args, device=d.DEV)
        out = flags.numpy().copy()
        if np.all(out != 0):
            break
    data = st.numpy().copy()
    ok = out == 1
    invalid = int(np.count_nonzero(~np.isin(out, [1, 2, 4]) | ~np.isfinite(data).all(axis=1)))
    require(np.all(data[ok, 5] <= init[ok, 6]+1.e-14), "confirmation after deadline")
    delay = 1.e6*data[ok, 5]
    buf = d.BytesIO()
    np.savez(buf, row=ids+t.rows(tag).start, status=out, elapsed_s=data[:, 5], min_flux_m=data[:, 8],
             peak_relative_drift=data[:, 10], contact_energy_keV=z[:, d.E])
    write("centre_"+tag+".npz", buf.getvalue())
    score = lower_contribution(z[:, d.E], ids, ok)
    return dict(**score, passed=bool(score["lower"] > 10 and not invalid), invalid=invalid,
                contacts=len(ids), confirmed=int(ok.sum()), unconfirmed=int((~ok).sum()),
                reentry=int((out == 4).sum()), timeouts=int((out == 2).sum()),
                min_flux_m=float(data[:, 8].min()), plasma_a_m=d.th.A,
                peak_relative_drift=float(data[:, 10].max()),
                delay_us={str(q): float(np.percentile(delay, q)) for q in (0, 5, 25, 50, 75, 95, 99, 100)}
                if len(delay) else {})


def centre(deck, old, check):
    found = {tag: centre_arm(deck, old, tag, check) for tag in (t.C, t.F)}
    return dict(**found, passed=all(r["passed"] for r in found.values()))


@wp.kernel
def one_kick(out: wp.array2d(dtype=wp.float64), y: wp.float64, xi: wp.float64, delta: wp.float64,
             fac: int, stream: int, agg: wp.array(dtype=wp.vec3), el: wp.array(dtype=wp.vec3),
             de: wp.array(dtype=wp.vec3), tr: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    g = d.normals(i, 0, fac, stream, 1024)
    yn, ct, dq, db = d.collide(y, xi, delta, g, 0, agg, el, de, tr)
    out[i, 0] = ct
    out[i, 1] = yn


def coefficients(y):
    # Code review 7 §5. Direct Maxwellian expressions independent of the tables.
    c, b = 0., 0.
    for _, mass, weight in d.th.ta.BATHS:
        ratio = mass/d.th.ta.M_ALPHA
        z = y*ratio
        p = math.erf(math.sqrt(z))-2*math.sqrt(z/math.pi)*math.exp(-z)
        cj = weight*p/(ratio*y**1.5)
        c += cj
        b += weight*math.erf(math.sqrt(z))/math.sqrt(y)-.5*cj
    return c, b


def moment(x, target, variance):
    n = len(x)
    if variance:
        squares = (x-x.mean())**2
        estimate = float(squares.sum()/(n-1))
        se = math.sqrt(max(0., (np.mean(squares*squares)-(n-3)/(n-1)*estimate**2)/n))
    else:
        estimate, se = m.mean_se(x)
    limit = max(.01*target, 4*se)
    return dict(estimate=estimate, target=target, se=se, limit=limit,
                relative_error=estimate/target-1, fraction=abs(estimate-target)/limit,
                passed=bool(abs(estimate-target) <= limit))


def moments(deck, check):
    n = 2**20
    cases = []
    device = wp.empty((n, 2), dtype=wp.float64, device=d.DEV)
    for energy in (3520., 1000.):
        y = energy/d.TEMP
        c, b = coefficients(y)
        for dx in (.10, .05):
            h = dx/deck.sp["v"]/d.TAU
            for xi in (0., .8, -.8, 1., -1.):
                check()
                stream = 4000100+len(cases)
                args = [device, *map(wp.float64, (y, xi, h)), round(dx/.05), stream, *deck.coeff]
                wp.launch(one_kick, dim=n, inputs=args, device=d.DEV)
                ct, yn = device.numpy().T
                invalid = int((~np.isfinite(ct+yn) | (abs(ct) > 1) | (yn <= 0) | (yn >= 400)).sum())
                case = dict(energy_keV=energy, dx=dx, pitch=xi, stream=stream, invalid=invalid)
                if not invalid:
                    angle = (moment(ct-xi, b*h/y*(1-xi*xi), True) if abs(xi) < 1
                             else moment(-xi*(ct-xi), b*h/y, False))
                    speed = moment(np.sqrt(yn)-math.sqrt(y), c*h, True)
                    case.update(angle=angle, speed=speed, passed=angle["passed"] and speed["passed"])
                else:
                    case.update(passed=False)
                cases.append(case)
    return dict(passed=all(r["passed"] for r in cases), draws=n, cases=cases,
                invalid=sum(r["invalid"] for r in cases))


def main():
    lower_priority()
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=STEPS)
    ap.add_argument("--after", required=True)
    args = ap.parse_args()
    pause = PauseRequest()

    def check():
        if pause.requested():
            raise InterruptedError

    check()
    job = read_jobs_map()[os.environ[JOB_ENV]]
    require(job["slot"] == ("cpu" if args.mode == "barrier" else "gpu"), "wrong launcher slot")
    pin(args.after, (HERE, TEST, OUT))
    old = verified()
    doc = d.read(OUT)
    require(set(doc["checks"]) == set(STEPS[:STEPS.index(args.mode)]), "check order")
    if args.mode == "barrier":
        score = barrier(old)
    else:
        wp.init()
        deck = d.Deck()
        score = centre(deck, old, check) if args.mode == "centre" else moments(deck, check)
    check()
    score["commit"] = args.after
    doc["checks"][args.mode] = score
    doc.update(plan=PLAN, t399_sha256=SHA)
    raw = d.encode(doc)
    write(args.mode+".json", raw)
    d.replace_checked(OUT, raw)
    print(args.mode, "passed", score["passed"], flush=True)


if __name__ == "__main__":
    try:
        main()
    except InterruptedError:
        raise SystemExit(3)
