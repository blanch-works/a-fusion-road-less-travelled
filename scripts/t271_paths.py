"""T-271 GPU. Killed test-particle paths in a fixed Maxwellian D/T background."""
import argparse
import json
from pathlib import Path
import numpy as np
import warp as wp

from c17_batches import ROOT, MIRROR, campaign, checked
from t271_mirror import HERE, MASS, CASES, TIMES, BATCH, COUNT, RATES, PRIOR, require_prior

BLOCK = 128
RES = 1024


def coefficients(species):
    """Columns are friction/velocity and parallel and one transverse variance rates."""
    from scipy.special import erf
    u = np.arange(12*RES+1, dtype=float)/RES
    result = np.zeros((u.size, 3))
    for mass in MASS.values():
        q = np.sqrt(mass/MASS[species])
        s = q*u
        v = np.maximum(u, 1.e-20)
        c = (erf(s)-2*s*np.exp(-s*s)/np.sqrt(np.pi))/(q*q*v**3)
        b = erf(s)/v-.5*c
        c[0] = b[0] = 4*q/(3*np.sqrt(np.pi))
        result += .5*np.column_stack([(1+q*q)*c,c,b])
    if not np.all(result > 0):
        raise ValueError("invalid collision tensor")
    return result.astype(np.float32)


@wp.func
def philox(i: int, step: int, stream: int, rate: int):
    """Philox4x32-10, fixed zero key. Counter uniquely names each draw."""
    a = wp.uint32(i)
    b = wp.uint32(step)
    c = wp.uint32(stream)
    d = wp.uint32(rate)
    k0 = wp.uint32(0)
    k1 = wp.uint32(0)
    for iteration in range(10):
        p0 = wp.uint64(a)*wp.uint64(0xD2511F53)
        p1 = wp.uint64(c)*wp.uint64(0xCD9E8D57)
        a = wp.uint32(p1 >> wp.uint64(32)) ^ b ^ k0
        c = wp.uint32(p0 >> wp.uint64(32)) ^ d ^ k1
        b = wp.uint32(p1)
        d = wp.uint32(p0)
        k0 = k0 + wp.uint32(0x9E3779B9)
        k1 = k1 + wp.uint32(0xBB67AE85)
    return a, b, c, d


@wp.func
def uniform(u: wp.uint32):
    # Midpoints of 2**23 intervals are exactly representable in float32.
    return (float(u >> wp.uint32(9))+0.5)/8388608.0


@wp.kernel
def known_answer(out: wp.array(dtype=wp.uint32)):
    a, b, c, d = philox(0, 0, 0, 0)
    out[0] = a
    out[1] = b
    out[2] = c
    out[3] = d


def verify_rng(device):
    # DEShawResearch/random123 tests/kat_vectors, philox4x32 10, zero counter and key.
    out = wp.empty(4, dtype=wp.uint32, device=device)
    wp.launch(known_answer, dim=1, inputs=[out], device=device)
    np.testing.assert_array_equal(out.numpy(), [0x6627E8D5,0xE169C58D,0xBC57AC4C,0x9B00DBD8])


@wp.kernel
def advance(vs: wp.array(dtype=wp.vec3), lost: wp.array(dtype=int),
            table: wp.array(dtype=wp.vec3), stream: int, rate: int, start: int, n: int,
            dt: float, r: float, x: float):
    i = wp.tid()
    if lost[i] >= 0:
        return
    v = vs[i]
    for j in range(n):
        a = wp.dot(v,v)
        pos = wp.sqrt(a)*float(wp.static(RES))
        if pos >= float(wp.static(12*RES)):
            lost[i] = -2
            break
        k = int(pos)
        f = pos-float(k)
        z = table[k]*(1.0-f)+table[k+1]*f
        p = wp.sqrt(z[1]*dt)
        t = wp.sqrt(z[2]*dt)
        u0, u1, u2, u3 = philox(i, start+j, stream, rate)
        radius = wp.sqrt(-2.0*wp.log(uniform(u0)))
        phase = 6.283185307179586*uniform(u1)
        gx = radius*wp.cos(phase)
        gy = radius*wp.sin(phase)
        gz = wp.sqrt(-2.0*wp.log(uniform(u2)))*wp.cos(6.283185307179586*uniform(u3))
        g = wp.vec3(gx, gy, gz)
        v = v*(1.0-z[0]*dt+(p-t)*wp.dot(g,v)/wp.max(a,1.e-20))+g*t
        if v[2]*v[2]-(r-1.0)*(v[0]*v[0]+v[1]*v[1]) >= x:
            lost[i] = start+j+1
            break
    vs[i] = v


def sample(species, r, x, rate, batch, check, device="cuda:0", size=BATCH, duration=32):
    # Shared Maxwellian start for both step sizes. Counter coordinates survive re-chunking.
    index = 2*batch+list(MASS).index(species)
    rng = np.random.default_rng(271000+index)
    v = rng.standard_normal((size,3))/np.sqrt(2.)
    loss = np.where(v[:,2]**2-(r-1)*(v[:,0]**2+v[:,1]**2) >= x,0,-1).astype(np.int32)
    vs = wp.array(v.astype(np.float32), dtype=wp.vec3, device=device)
    lost = wp.array(loss, dtype=int, device=device)
    table = wp.array(coefficients(species), dtype=wp.vec3, device=device)
    for start in range(0, duration*rate, BLOCK):
        if start % (8*BLOCK) == 0:
            wp.synchronize_device(device)
            check()
        wp.launch(advance, dim=size, inputs=[vs,lost,table,index,rate,start,min(BLOCK,duration*rate-start),
                                            1./rate,r,x], device=device)
    hit, final = lost.numpy(), vs.numpy().astype(float)
    if hit.min() < -1 or not np.isfinite(final).all() or np.max(np.linalg.norm(final,axis=1)) >= 12.:
        raise ValueError("velocity range")
    return hit, final


def solve(key, check):
    label, rate, batch = key.rsplit("_", 2)
    rate, batch = int(rate), int(batch)
    case = CASES[label]
    control = None
    if batch == 0:
        verify_rng("cuda:0")
        hit, v = sample(case[0], case[1], 200., rate, 2*COUNT+batch, check, duration=4)
        m2 = np.sum(v*v, axis=1)
        control = dict(second=float(m2.mean()), fourth=float((m2*m2).mean()))
        if np.any(hit >= 0) or abs(m2.mean()-1.5) > .03 or abs((m2*m2).mean()-3.75) > .17:
            raise ValueError("closed Maxwellian drift")
    hit, _ = sample(*case, rate, batch, check)
    counts = [int(((hit < 0) | (hit > t*rate)).sum()) for t in (0,*TIMES)]
    return dict(counts=counts, closed=control, exits=[int((hit==0).sum())]+
                [int(((hit>a*rate)&(hit<=b*rate)).sum()) for a,b in zip((0,*TIMES),TIMES)],
                updates=int(np.where(hit<0,TIMES[-1]*rate,hit).sum()))


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--pilot", action="store_true")
    mode.add_argument("--continue-reviewed", action="store_true")
    args = parser.parse_args()
    require_prior()
    keys = [f"{a}_{rate}_{batch}" for batch in range(COUNT) for a in CASES for rate in RATES]
    first = len(CASES)*len(RATES)
    if args.continue_reviewed:
        cache = ROOT/"logs/t271_gpu"
        backup = MIRROR/"t271_gpu"
        raw = (ROOT/"findings/t271_gpu_pilot.json").read_bytes()
        pilot = checked(json.loads(raw))
        if raw != (backup/"t271_gpu_pilot.json").read_bytes() or pilot["keys"] != keys[:first]:
            raise ValueError("unverified timing pilot")
        for key in keys[:first]:
            data = (cache/(key+".json")).read_bytes()
            if data != (backup/(key+".json")).read_bytes() or json.loads(data)["values"] != pilot["rows"][key]:
                raise ValueError("changed pilot batch")
    return campaign("t271_gpu", keys, [HERE, Path(__file__).resolve(), PRIOR], solve,
                    lambda rows: dict(device=wp.get_device("cuda:0").name,
                                      warp=wp.__version__, paths=len(rows)*BATCH),
                    gpu=True, pilot_units=first if args.pilot else None)


if __name__ == "__main__":
    raise SystemExit(main())
