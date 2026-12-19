# Requires Qiu2026 source archive, Fig. 9 (not distributed).
"""T-340. Qiu et al. 2026 Fig. 9 read against D49's 0.10 a centring requirement (spec notes/t339_t340_validation_specs.md section 2.3). Viability reading only: no field, no replication. CPU, seconds.

Run: .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-340" --expect-seconds 120 --log logs/t340/run.log
  -- -X utf8 scripts/t340_qiu_centring.py > logs/t340/run.out 2>&1
"""
import hashlib, io, json, math, tarfile
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
TAR, MEMBER = ROOT/"logs/t259_qiu_source.tar", "png/dx_beta.png"
TAR_SHA = "67d5b6d53fb705d98493ec71cfd08e44ea61e40b59538be355c5f0ec328864be"
OUT = ROOT/"findings/t340_qiu_centring.json"
from scipy.constants import mu_0 as MU0, e as E  # as scripts/t254_linked_pressure.py
CUT, B_MID, V0 = 0.10, 6.25, 159.2468463997253
XT, YT = (0, .04, .08, .12, .16), (0, .1, .2, .3, .4, .5, .6)     # labelled ticks (frame, gridlines, frame)
LEGEND = ((0.125, 0.18), (0.17, 0.37))                              # masked (beta, shift) box


def figure():
    raw = TAR.read_bytes()
    if hashlib.sha256(raw).hexdigest() != TAR_SHA:
        raise ValueError("source tar hash")
    with tarfile.open(fileobj=io.BytesIO(raw)) as t:
        png = t.extractfile(MEMBER).read()
    return np.asarray(Image.open(io.BytesIO(png)).convert("RGB")).astype(int), hashlib.sha256(png).hexdigest()


def centres(mask_1d, min_count):
    idx = np.flatnonzero(mask_1d >= min_count)
    groups = np.split(idx, np.flatnonzero(np.diff(idx) > 1)+1)
    return [float(g.mean()) for g in groups if len(g)]


def calibrate(img):
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    dark = (r < 90) & (g < 90) & (b < 90) & (abs(r-b) < 20)
    H, W = dark.shape
    cols, rows = centres(dark.sum(0), 0.5*H), centres(dark.sum(1), 0.5*W)
    x0, x1, y1, y0 = cols[0], cols[-1], rows[0], rows[-1]          # frame: left, right, top, bottom
    gray = (r > 190) & (r < 240) & (abs(r-g) < 8) & (abs(r-b) < 8)
    inner = gray[int(y1)+3:int(y0)-2, int(x0)+3:int(x1)-2]
    gx = [c+int(x0)+3 for c in centres(inner.sum(0), 0.3*inner.shape[0])]
    gy = [c+int(y1)+3 for c in centres(inner.sum(1), 0.3*inner.shape[1])]
    gx = [c for c in gx if min(abs(c-x0), abs(c-x1)) > 8]     # drop antialiased frame edges
    gy = [c for c in gy if min(abs(c-y0), abs(c-y1)) > 8]
    if len(gx) != 4 or len(gy) != 5:
        raise ArithmeticError(f"gridlines {gx} x {gy}, frame {x0, x1, y1, y0}")
    px, py = np.array([x0]+gx), np.array([y0]+sorted(gy, reverse=True)+[y1])
    fx, fy = np.polyfit(px, XT, 1), np.polyfit(py, YT, 1)
    res_x, res_y = np.polyval(fx, px)-XT, np.polyval(fy, py)-YT
    logfit = np.polyfit(py[1:], np.log(YT[1:]), 1)                  # linear vs log test on the ordinate
    log_res = float(np.max(abs(np.exp(np.polyval(logfit, py[1:]))-YT[1:])))
    return dict(fx=fx.tolist(), fy=fy.tolist(), px=px.tolist(), py=py.tolist(), res_beta=float(abs(res_x).max()),
                res_shift=float(abs(res_y).max()), log_res=log_res, frame=[x0, x1, y1, y0])


def markers(img, cal, colour):
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    m = (b > 150) & (r < 90) & (g < 140) if colour == "blue" else (r > 190) & (g < 110) & (b < 110)
    core = ndimage.binary_erosion(m, np.ones((9, 9)))                # strips the ~4 px polyline, keeps triangles
    lab, _ = ndimage.label(core)
    raw = []
    for sl in ndimage.find_objects(lab):
        ys, xs = slice(sl[0].start-6, sl[0].stop+6), slice(sl[1].start-6, sl[1].stop+6)
        yy, xx = np.nonzero(m[ys, xs])
        yy, xx = yy+ys.start, xx+xs.start
        raw.append(dict(cx=xx.mean(), cy=yy.mean(), xmid=(xx.min()+xx.max())/2, top=yy.min(), base=yy.max()))
    h = np.array([q["base"]-q["top"]+1 for q in raw])
    h_typ = float(np.median(h[h >= np.median(h)]))
    clean = [q for q, hh in zip(raw, h) if hh >= .85*h_typ]
    off_A = float(np.median([q["base"]-q["cy"] for q in clean]))      # base-to-centroid offset of an unhidden marker
    conv = lambda x, y: (float(np.polyval(cal["fx"], x)), float(np.polyval(cal["fy"], y)))
    out = []
    for q, hh in zip(raw, h):
        hidden = hh < .85*h_typ                                        # top covered by the other curve's marker
        A = conv(q["xmid"] if hidden else q["cx"], q["base"]-off_A if hidden else q["cy"])   # read A: area centroid
        B = conv(q["xmid"], q["base"]-(h_typ-1)/2)                                          # read B: glyph-box centre
        if LEGEND[0][0] <= B[0] <= LEGEND[0][1] and LEGEND[1][0] <= B[1] <= LEGEND[1][1]:
            continue
        out.append(dict(beta_A=A[0], shift_A=A[1], beta_B=B[0], shift_B=B[1], height_px=int(hh), occluded=bool(hidden)))
    out.sort(key=lambda d: d["beta_B"])
    return out


def curve(pts, cal, half_line):
    """Markers -> arrays with an uncertainty per point (read difference + line half-width + tick residual)."""
    if pts[0]["beta_B"] > 0.005:                                       # origin marker occluded by the other curve
        pts = [dict(beta_A=0., shift_A=0., beta_B=0., shift_B=0., height_px=0, occluded=True)]+pts
    b = np.array([p["beta_B"] for p in pts]); s = np.array([p["shift_B"] for p in pts])
    us = np.array([abs(p["shift_A"]-p["shift_B"]) for p in pts])+half_line+cal["res_shift"]
    ub = np.array([abs(p["beta_A"]-p["beta_B"]) for p in pts])+cal["res_beta"]
    return b, s, us, ub


def at(beta, b, s, us, ub):
    """Conservative monotone bracket, linear central read and PCHIP sensitivity of shift/a at beta."""
    if beta > b[-1]+ub[-1]:
        return dict(lower=float(s[-1]-us[-1]), upper=None, central=None, pchip=None, out_of_range=True)
    lo = s[b+ub < beta]; hi = s[b-ub > beta]
    lower = float((lo-us[b+ub < beta]).max()) if lo.size else 0.
    upper = float((hi+us[b-ub > beta]).min()) if hi.size else None
    return dict(lower=max(lower, 0.), upper=upper, central=float(np.interp(beta, b, s)),
                pchip=float(PchipInterpolator(b, s)(beta)), out_of_range=False)


def invert(b, s, us, ub):
    above = np.flatnonzero(s-us > CUT); below = np.flatnonzero(s+us < CUT)
    return dict(lo=float(max((b[below]-ub[below]).max(), 0.)), hi=float(b[above[0]]+ub[above[0]]),
                central=float(np.interp(CUT, s, b)), pchip=float(PchipInterpolator(s, b)(CUT)))


def verdict(iv):
    if iv["upper"] is not None and iv["upper"] <= CUT:
        return "CLEARS"
    return "PARK" if iv["lower"] > CUT else "OPEN"


def pressure_rows():
    t254 = json.loads((ROOT/"findings/t254_linked_pressure.json").read_text())
    rows = {}
    for m, key in ((1, "broad"), (3, "steep")):
        I = math.prod(2*j/(2*j+1) for j in range(1, 2*m+1))
        p0 = 2e20*(60e3*E)/math.sqrt(I)
        ref = [r for r in t254["rows"] if r["m"] == m][0]["peak_Pa"]
        if abs(p0/ref-1) > 1e-3:
            raise ValueError("T-254 pressure")
        rows[key] = 2*MU0*p0/B_MID**2
    lit = 2*MU0*5e19*60e3*E/B_MID**2
    out = []
    for name, scale, V, fac in (("compact", 1., V0, 1.), ("low density", .25, 16*V0, 1.),
                                ("low density, 24 keV electrons", .25, 16*V0, .9), ("literal peak 5e19", None, None, 1.)):
        for ff in (0., .29):
            for prof in ("broad", "steep"):
                beta = (lit if scale is None else rows[prof]*scale)*fac*(1+ff)
                vol = V if V else 16*V0/(8/15 if prof == "broad" else 1024/3003)
                out.append(dict(row=name, f_fast=ff, profile=prof, beta=beta, volume_m3=vol))
    return out, rows


def main():
    img, png_sha = figure()
    cal = calibrate(img)
    half_line = 2.0*abs(cal["fy"][0])                                   # ~4 px polyline half-width in shift units
    curves = {}
    for colour, label in (("blue", "phi_B=0"), ("red", "phi_B=pi/2")):
        pts = markers(img, cal, colour)
        b, s, us, ub = curve(pts, cal, half_line)
        inv = invert(b, s, us, ub)
        half = float(np.interp(0.5, s, b))
        curves[label] = dict(points=pts, beta=b.tolist(), shift=s.tolist(), u_shift=us.tolist(), u_beta=ub.tolist(),
                             monotone=bool(np.all(np.diff(s) > 0)), beta_at_half=half, half_anchor_ok=abs(half-.15) <= .02,
                             read_diff_near_cut=float(max(abs(p["shift_A"]-p["shift_B"]) for p in pts if p["beta_B"] < .07)),
                             beta10=inv)
    rows, base = pressure_rows()
    for r in rows:
        r["reads"] = {}
        for label, c in curves.items():
            if r["profile"] == "broad":
                r["reads"][label] = dict(verdict="OPEN", reason="Fig. 9 plots only the steep profile (1-s^2)^3")
                continue
            iv = at(r["beta"], *(np.array(c[k]) for k in ("beta", "shift", "u_shift", "u_beta")))
            gates_ok = c["monotone"] and c["half_anchor_ok"] and c["read_diff_near_cut"] <= .01
            iv["verdict"] = verdict(iv) if gates_ok else "OPEN"
            lo, hi = c["beta10"]["lo"], c["beta10"]["hi"]
            iv["Bpeak_req_T"] = [25*math.sqrt(r["beta"]/hi), 25*math.sqrt(r["beta"]/lo) if lo > 0 else None]
            iv["V_req_m3"] = [r["volume_m3"]*(r["beta"]/hi)**2, r["volume_m3"]*(r["beta"]/lo)**2 if lo > 0 else None]
            r["reads"][label] = iv
    gates = dict(tick_beta=cal["res_beta"] <= .002, tick_shift=cal["res_shift"] <= .005, linear_not_log=cal["log_res"] > 10*cal["res_shift"],
                 anchors={k: c["half_anchor_ok"] for k, c in curves.items()},
                 reads_near_cut={k: c["read_diff_near_cut"] <= .01 for k, c in curves.items()},
                 t254_pressure_within_0p1pct=True, broad_curve_present=False)
    doc = dict(test="T-340", source=dict(tar=str(TAR.relative_to(ROOT)), tar_sha256=TAR_SHA, member=MEMBER, png_sha256=png_sha,
               image_px=list(img.shape[:2])), calibration=cal, curves=curves, beta_base=base, rows=rows, gates=gates,
               scope="Plotted steep-profile centring check only; no field, stability or engineering inference.")
    OUT.write_text(json.dumps(doc, indent=1)+"\n", encoding="utf8")
    for r in rows:
        print(r["row"], r["f_fast"], r["profile"], round(r["beta"], 5),
              {k: (v["verdict"], v.get("lower"), v.get("upper")) for k, v in r["reads"].items()})
    print("beta10", {k: c["beta10"] for k, c in curves.items()}, "gates", gates)


if __name__ == "__main__":
    main()
