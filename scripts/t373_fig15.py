"""T-373 stage 0 (T-372 note section 1.5): read Qiu et al. 2026 Fig. 15 (particle confinement ratio against time,
Bmax/Bmin = 4 red and 8 blue) from the hashed source tar, in memory. The raster is copyrighted and is never written
to disk. Adapted from scripts/t340_qiu_centring.py. CPU, seconds.

Run: .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name t373_fig15 --expect-seconds 60 --log logs/t373/fig15.txt
  -- scripts/t373_fig15.py > /dev/null 2>&1
"""
import hashlib, io, json, tarfile
from pathlib import Path
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
TAR, MEMBER = ROOT/"logs/t259_qiu_source.tar", "coil_particle_v1.png"
TAR_SHA = "67d5b6d53fb705d98493ec71cfd08e44ea61e40b59538be355c5f0ec328864be"
OUT = ROOT/"findings/t373_linked_mirror_search.json"
XT, YT = (0, .02, .04, .06, .08, .10), (.5, .6, .7, .8, .9, 1.)    # frame, four gridlines, frame
S_FLOOR = 0.65                     # curves never fall below 0.85; everything under 0.65 (legend box) is excluded
TABLE_MS = (10, 20, 40, 60, 80)
DRAG = dict(compact=dict(t_s=3.99e-3, n=2e20), dilute=dict(t_s=10.0e-3, n=5e19))   # note section 1.1 table


def figure():
    raw = TAR.read_bytes()
    if hashlib.sha256(raw).hexdigest() != TAR_SHA:
        raise ValueError("source tar hash")
    with tarfile.open(fileobj=io.BytesIO(raw)) as t:
        png = t.extractfile(MEMBER).read()
    return np.asarray(Image.open(io.BytesIO(png)).convert("RGB")).astype(int), hashlib.sha256(png).hexdigest()


def centres(v, min_count):
    idx = np.flatnonzero(v >= min_count)
    return [float(g.mean()) for g in np.split(idx, np.flatnonzero(np.diff(idx) > 1)+1) if len(g)]


def calibrate(img):
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    dark = (r < 90) & (g < 90) & (b < 90) & (abs(r-b) < 20)
    H, W = dark.shape
    cols, rows = centres(dark.sum(0), 0.5*H), centres(dark.sum(1), 0.5*W)
    x0, x1, y1, y0 = cols[0], cols[-1], rows[0], rows[-1]            # frame: left, right, top, bottom
    gray = (r > 180) & (r < 240) & (abs(r-g) < 8) & (abs(r-b) < 8)
    inner = gray[int(y1)+3:int(y0)-2, int(x0)+3:int(x1)-2]
    gx = [c+int(x0)+3 for c in centres(inner.sum(0), 0.3*inner.shape[0])]
    gy = [c+int(y1)+3 for c in centres(inner.sum(1), 0.3*inner.shape[1])]
    gx = [c for c in gx if min(abs(c-x0), abs(c-x1)) > 8]
    gy = [c for c in gy if min(abs(c-y0), abs(c-y1)) > 8]
    if len(gx) != 4 or len(gy) != 4:
        raise ArithmeticError(f"gridlines {gx} x {gy}, frame {x0, x1, y1, y0}")
    px, py = np.array([x0]+gx+[x1]), np.array([y0]+sorted(gy, reverse=True)+[y1])
    fx, fy = np.polyfit(px, XT, 1), np.polyfit(py, YT, 1)
    res_px = max(float(abs((np.polyval(fx, px)-XT)/fx[0]).max()), float(abs((np.polyval(fy, py)-YT)/fy[0]).max()))
    return dict(fx=fx.tolist(), fy=fy.tolist(), px=px.tolist(), py=py.tolist(), res_px=res_px, frame=[x0, x1, y1, y0])


def runs(col):
    idx = np.flatnonzero(col)
    return [(int(g[0]), int(g[-1])) for g in np.split(idx, np.flatnonzero(np.diff(idx) > 1)+1) if len(g)]


def trace(img, cal, colour):
    """Per column: midpoint of the >90 excess run (read A), excess-weighted centre of the >40 run (read B), run edges.
    Connected tracking from the 50 ms column outwards; runs touching the top frame are censored; hidden = missing."""
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    ex = r-np.maximum(g, b) if colour == "red" else b-np.maximum(r, g)
    x0, x1, y1, y0 = cal["frame"]
    ylo = int(y1)+1
    yhi = int(np.ceil(np.polyval(np.polyfit(YT, cal["py"], 1), S_FLOOR)))
    xs = np.arange(int(x0)+2, int(x1)-1)
    out = {int(x): None for x in xs}
    start = int(np.polyval(np.polyfit(XT, cal["px"], 1), .05))
    for direction in (range(start, int(x1)-1), range(start-1, int(x0)+1, -1)):
        prev = None
        for x in direction:
            col = ex[ylo:yhi, x]
            cand = [(a+ylo, c+ylo) for a, c in runs(col > 40)]
            if prev is not None:
                cand = [q for q in cand if abs((q[0]+q[1])/2-prev) < 8]
            elif x == start and len(cand) != 1:
                raise ArithmeticError(f"{colour}: {len(cand)} runs at the start column")
            if not cand:
                continue
            a, c = min(cand, key=lambda q: abs((q[0]+q[1])/2-(prev if prev is not None else 0)))
            prev = (a+c)/2
            if a <= int(y1)+3:                                         # on the frame: censored at S = 1
                out[x] = "censored"
                continue
            strong = [q for q in runs(ex[a:c+1, x] > 90)]
            mid = (a+strong[0][0]+a+strong[-1][1])/2 if strong else None
            w = ex[a:c+1, x].astype(float)
            out[x] = dict(A=mid, B=float((np.arange(a, c+1)*w).sum()/w.sum()), top=a, bottom=c)
    return out


def series(tr, cal):
    S = lambda y: float(np.polyval(cal["fy"], y))
    rows = []
    for x, v in sorted(tr.items()):
        t = float(np.polyval(cal["fx"], x))
        if isinstance(v, dict):
            rows.append(dict(t=t, A=S(v["A"]) if v["A"] is not None else np.nan, B=S(v["B"]), hi=S(v["top"]), lo=S(v["bottom"])))
        else:
            rows.append(dict(t=t, A=1. if v == "censored" else np.nan, B=1. if v == "censored" else np.nan,
                             hi=np.nan, lo=np.nan, censored=v == "censored"))
    return {k: np.array([q[k] for q in rows]) for k in ("t", "A", "B", "hi", "lo")}, rows


def at(s, t_ms, key="B", half=0.25):
    m = (abs(s["t"]*1e3-t_ms) <= half) & np.isfinite(s[key])
    return float(s[key][m].mean()) if m.any() else None


def analyse(s):
    ok = np.isfinite(s["B"]) & np.isfinite(s["hi"])
    tm = s["t"]*1e3
    win = (tm >= 4) & (tm <= 99)
    both = ok & np.isfinite(s["A"])
    last = float(tm[ok].max())
    S_end = at(s, last, half=0.15)
    tab = {str(k): at(s, k) for k in TABLE_MS}
    tab["0"] = 1.0
    tab["100 (last clear column)"] = S_end
    # observed-loss median and integral: censored columns count as S = 1
    Sfull = np.where(np.isfinite(s["B"]), s["B"], np.nan)
    good = np.isfinite(Sfull)
    tt, SS = np.concatenate([[0.], s["t"][good]]), np.concatenate([[1.], Sfull[good]])
    L = 1-S_end
    t50 = float(np.interp(L/2, 1-np.minimum.accumulate(SS), tt))
    integ = float(np.sum((tt[1:]-tt[:-1])*((1-SS[1:])+(1-SS[:-1]))/2))
    Bm = s["B"][ok]
    rise = float(np.max(Bm-np.minimum.accumulate(Bm)))
    i60 = ok & (abs(tm-60) <= .25)
    i995 = ok & (abs(tm-99.5) <= .25)
    drop = (at(s, 60)-at(s, 99.5))*100
    drop_hi = (np.nanmax(s["hi"][i60])-np.nanmin(s["lo"][i995]))*100
    drop_lo = (np.nanmin(s["lo"][i60])-np.nanmax(s["hi"][i995]))*100
    edges = dict(hi=float(np.nanmax(s["hi"][ok & (abs(tm-last) <= .15)])), lo=float(np.nanmin(s["lo"][ok & (abs(tm-last) <= .15)])))
    drag = {}
    for k, v in DRAG.items():
        d = 2*v["t_s"]*(1+(0.986/3.5)**1.5)/(3.26*(5e19/v["n"]))
        drag[k] = dict(d=d, ceiling=S_end+d*(1-S_end), ceiling_upper_edge=edges["hi"]+d*(1-edges["hi"]))
    return dict(table=tab, last_clear_ms=last, S_end=S_end, line_edges_at_end=edges, t50_observed_losses_ms=t50*1e3,
                integral_1_minus_S_ms=integ*1e3, mean_loss_time_ms=(tt[-1]-integ/L)*1e3,
                tail_drop_60_to_99p5_points=dict(central=drop, pixel_lower=drop_lo, pixel_upper=drop_hi,
                                                 flat_to_plotting_accuracy=drop_hi <= 0.3),
                ceilings=dict(raw=S_end, raw_upper_edge=edges["hi"], drag=drag),
                gates=dict(coverage_4_99ms=float(ok[win].mean()), reads_max_diff_points=float(np.nanmax(abs(s["A"]-s["B"])[both & win])*100),
                           max_rise_points=rise*100, last_clear_within_0p5ms=bool(last >= 99.5)))


def main():
    img, png_sha = figure()
    cal = calibrate(img)
    res = {}
    for colour, R in (("red", 4), ("blue", 8)):
        s, _ = series(trace(img, cal, colour), cal)
        res[f"R{R}"] = analyse(s)
        g = res[f"R{R}"]["gates"]
        g["passed"] = bool(cal["res_px"] <= 1 and g["coverage_4_99ms"] >= .95 and g["reads_max_diff_points"] <= .20
                           and g["max_rise_points"] <= .2 and g["last_clear_within_0p5ms"])
    fc = dict(R4=(.870, .875), R8=(.925, .931))
    forecast = {k: dict(range=v, S_end=res[k]["S_end"], inside=bool(v[0] <= res[k]["S_end"] <= v[1])) for k, v in fc.items()}
    doc = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else {}
    doc["stage0"] = dict(source=dict(tar=str(TAR.relative_to(ROOT)), tar_sha256=TAR_SHA, member=MEMBER, png_sha256=png_sha,
                                     image_px=list(img.shape[:2]), raster_written=False),
                         calibration=cal, curves=res, forecast_check=forecast,
                         extraction_passed=bool(cal["res_px"] <= 1 and all(r["gates"]["passed"] for r in res.values())),
                         scope="Plotted curves only; no extrapolation, no Fig. 16 pixel counting.")
    OUT.write_text(json.dumps(doc, indent=1, default=lambda o: o.item())+"\n", encoding="utf8")
    print(json.dumps(doc["stage0"], indent=1, default=lambda o: o.item()))


if __name__ == "__main__":
    main()
