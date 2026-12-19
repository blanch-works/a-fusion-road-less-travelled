"""T-241. Equal-peak-pressure Hill proxy at equal thermal fusion output. SI."""
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
C = 299792458.
QE = 1.602176634e-19
MD = 3.3435838e-27
ELONG = 1.1


def energy(rigidity):
    """Deuteron kinetic MeV for momentum / charge in T m."""
    if not math.isfinite(rigidity) or rigidity <= 0:
        raise ValueError("rigidity")
    pc = rigidity*C/1e6
    rest = MD*C*C/(QE*1e6)
    return pc*pc/(math.hypot(rest,pc)+rest)


def screen():
    source = (ROOT/"findings/t237_hill.json").read_bytes()
    record = json.loads(source)
    row, = [r for r in record["rows"] if r["B_T"]==3.5]
    a, c = record["a_m"], record["half_length_m"]
    radius = (a*a*c/ELONG)**(1/3)
    field = row["B_T"]*math.sqrt((4+(a/c)**2)/(4+ELONG**-2))
    size = radius/a*row["Sstar_mix"]
    # Singly charged same-species reference: m v_A / eB = d_i.
    # Preserve p/(eBa), not speed, for a deuteron injected at the new scale.
    rows = []
    for mult in (4.,6.):
        ratio = mult/18
        brho = ratio*field*radius
        mev = energy(brho)
        rows.append(dict(source_speed_over_vA=mult, rho_over_a=ratio,
                         rigidity_Tm=brho, MeV=mev, kinetic_J=mev*QE*1e6,
                         max_device_radius_at_1MeV_same_B_m=radius*math.sqrt(1+2*MD*C*C/(QE*1e6))/(brho*C/1e6)))
    return dict(test="T-241", source_sha256=hashlib.sha256(source).hexdigest(),
                a_m=radius, c_m=ELONG*radius, B_T=field, Sstar_mix=size,
                Paux_W=row["Q10_aux_W"], rows=rows, ITER_design_MeV=1.,
                minimum_above_ten_times_ITER=rows[0]["MeV"]>10,
                scope="Assumes one thermal/beam species in mapping Belova 2006 to target rigidity, "
                      "then deuteron injection. Peak thermal pressure, volume and shape in normalised "
                      "coordinates held. No proof that mode control requires orbit similarity.")


if __name__ == "__main__":
    result = screen()
    dst = ROOT/"findings/t241_beam.json"
    tmp = dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(dst)
    print(result)
