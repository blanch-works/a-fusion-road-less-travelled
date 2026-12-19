"""T-395. GPU controls run inside the stage-0 identity launcher."""
import os
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t395_direct_slowing as d  # noqa: E402


@pytest.fixture(autouse=True)
def isolated_home(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))


@pytest.fixture(scope="module")
def deck():
    if os.environ.get("T395_GPU_TESTS") != "1":
        pytest.skip("GPU slot only, use the stage-0 identity launcher")
    return d.Deck()


def test_first_contact_includes_hot_equality_and_only_wall():
    a = dict(st=np.zeros((4, 14)), status=np.array([0, 1, 1, 2]))
    a["st"][:, d.E] = [3000, 1000, 999, 30]
    expected = [[0, 0, 0], [1, 1000/d.BIRTH, 1000/d.BIRTH], [1, 999/d.BIRTH, 0], [0, 0, 0]]
    np.testing.assert_array_equal(d.mesh_observables(a), expected)
    assert all(v["upper_points"] == 0 for v in d.paired_shifts(a, a).values())


def test_resume_checks_identity_and_bytes():
    a = dict(st=np.arange(28.).reshape(2, 14), status=np.array([0, 1]), step=np.array([173, 8]))
    raw = d.snapshot(a, "audit", 173, .2)
    b, steps, sec = d.restore(raw, "audit")
    assert d.same(a, b) and steps == 173 and sec == .2
    with pytest.raises(ValueError):
        d.restore(raw, "stale")


def test_ledger_includes_unspent_and_bias():
    heat = np.array([[1000., 20., 4.], [1200., 1., 2.]])
    bias = np.array([.125, .25])
    assert d.ledger(d.BIRTH-heat.sum(1)+bias, heat, bias)["mean_keV"] == 0


def test_gates_cannot_be_skipped():
    with pytest.raises(ValueError):
        d.previous("timing", None, {})


def test_rk_and_frozen_kick_against_sealed_push(deck):
    sp = d.cal.species_at(3500.)
    with np.load(d.audit.STARTS) as ar:
        rows = d.orb.paired_states(deck.table, sp, ar["S"][:64])
    old = d.orb.Tracer(deck.table, sp, rows, a=d.th.A, dt_m=.1, nu_pk=sp["nu_pk"], stream=3470020)
    old.advance(16)
    batch = d.Batch(deck, deck.initial(rows, 3500.), d.FROZEN, 3470020, energy=3500.)
    batch.advance(16)
    new = batch.arrays()["st"]
    np.testing.assert_allclose(new[:, :5], old.read()["state"], rtol=2e-11, atol=1e-12)
    np.testing.assert_array_equal(new[:, d.T], old.read()["t"])


def test_velocity_frame_and_heats_against_sealed_operator(deck):
    # v along local z, B along local x, so xi_new is v'_x/|v'|.
    n = 512
    u = np.zeros((n, 3), np.float32)
    u[:, 2] = np.linspace(1.25, 11, n)
    old = d.bath.run_paths(u, np.zeros((n, 1), np.int32), d.STREAM+9, 1024, 1, lambda: None,
                           d.TEMP, masks=d.bath.ONE, escape=False, handoff=False, steps=1)
    data = np.zeros((n, 6))
    data[:, 0] = u[:, 2].astype(float)**2
    st = d.dev(data)
    step = d.wp.zeros(n, dtype=int, device=d.DEV)
    d.wp.launch(d.uniform_bath, dim=n, inputs=[st, step, d.STREAM+9, 1, *deck.coeff], device=d.DEV)
    v = old["v"]
    y = np.sum(v*v, axis=1)
    got = st.numpy()
    np.testing.assert_allclose(got[:, 0], y, rtol=1.e-6)
    np.testing.assert_allclose(got[:, 1], v[:, 0]/np.sqrt(y), rtol=1.e-6, atol=1.e-9)
    np.testing.assert_allclose(got[:, 2:], d.TEMP*old["base64"][:, 1:], rtol=3.e-5, atol=1.e-7)


def test_exact_first_scatter(deck):
    record = d.read(d.OUT)
    diag = record.get("first_attempt", record)["diagnosis"]
    ids = np.array(diag["ids"])
    with np.load(d.audit.TRACES[3500]) as z:
        rows = z["start"]
    batch = d.Batch(deck, deck.initial(rows, 3500.), d.FROZEN, 3470020, energy=3500.)
    batch.advance(1)
    old = d.orb.Tracer(deck.table, d.cal.species_at(3500), rows, a=d.th.A,
                       dt_m=.1, nu_pk=d.cal.nu_pk(3500), stream=3470020)
    old.advance(1)
    a = old.read()["state"][ids]
    b = batch.arrays()["st"][ids, :5]
    np.testing.assert_array_equal(a[0], diag["first"]["original"])
    np.testing.assert_array_equal(b, a)


def test_exact_acceleration_and_longer_block(deck):
    record = d.read(d.OUT)
    diag = record.get("second_attempt", record)["diagnosis"]
    first = diag["first"]
    rows = np.array([first["input"]])
    sp = d.cal.species_at(3500)
    old = d.orb.Tracer(deck.table, sp, rows, a=d.th.A, dt_m=.1, nu_on=False)
    batch = d.Batch(deck, deck.initial(rows, 3500.), d.FREE, energy=3500.)
    old.advance(1)
    batch.advance(1)
    np.testing.assert_array_equal(old.st.numpy()[0], first["old_no_kick"])
    np.testing.assert_array_equal(batch.st.numpy()[0, :5], first["old_no_kick"])
    with np.load(d.audit.TRACES[3500]) as z:
        rows = z["start"]
    old = d.orb.Tracer(deck.table, sp, rows, a=d.th.A, dt_m=.1, nu_pk=sp["nu_pk"], stream=3470020)
    batch = d.Batch(deck, deck.initial(rows, 3500.), d.FROZEN, 3470020, energy=3500.)
    for size in (1, 289, 734, 1024, 1024, 1024):
        old.advance(size)
        batch.advance(size)
        live = old.ev.numpy()[:, 1] < 0
        a = old.st.numpy()[live]
        b = batch.st.numpy()[live, :5]
        if not np.array_equal(a, b):
            ids = np.flatnonzero(live)[np.any(a != b, axis=1)][:16]
            directory = Path("diagnose")/d.digest(d.HERE.read_bytes())
            trace = divergence(deck, lambda: None, directory, ids)
            print("First split", trace["first"], flush=True)
        np.testing.assert_array_equal(b, a, err_msg=f"after {old.steps} steps")


def test_compaction_keeps_original_particle_ids(deck):
    z = deck.physical(64)
    ref = d.Batch(deck, z)
    ref.advance(32)
    z[::3, d.ENV] = 1.
    alt = d.Batch(deck, z)
    alt.advance(1)
    alt.advance(31)
    a, b = ref.arrays(), alt.arrays()
    silent = np.arange(len(z)) % 3 == 0
    assert alt.live == (~silent).sum()
    assert (b["status"][silent] == 1).all() and (b["step"][silent] == 0).all()
    np.testing.assert_array_equal(b["st"][~silent], a["st"][~silent])

# The diagnostic runs as a separate GPU job. Keep the instrumentation out of
# the two original kernels so it cannot change their register allocation.
import time
import warp as wp
from t271_paths import philox, uniform


@wp.kernel
def draw_trace(ids: wp.array(dtype=int), j: int, fac: int, stream: int, out: wp.array2d(dtype=wp.float64)):
    k = wp.tid()
    i = ids[k]
    x = float(0.0)
    y = float(0.0)
    for q in range(fac):
        a, b, c, e = philox(i, j*fac+q, stream, 0)
        out[k, q*4] = wp.float64(a)
        out[k, q*4+1] = wp.float64(b)
        out[k, q*4+2] = wp.float64(c)
        out[k, q*4+3] = wp.float64(e)
        rad = wp.sqrt(-2.0*wp.log(uniform(a)))
        ph = 6.283185307179586*uniform(b)
        x = x+rad*wp.cos(ph)
        y = y+rad*wp.sin(ph)
    sc = wp.float64(1.0)/wp.sqrt(wp.float64(fac))
    g = d.normals(i, j, fac, stream, 0)
    out[k, 8] = wp.float64(x)*sc
    out[k, 9] = wp.float64(y)*sc
    out[k, 10] = g[0]
    out[k, 11] = g[1]


def divergence(deck, check, directory, probe_ids=None):
    energy = 3500
    stream = 3470020
    prior = d.read(d.OUT)
    failed = d.CACHE/"frozen"/prior["units"]["f3500"]["identity"]/"f3500.npz"
    with np.load(failed) as z, np.load(d.audit.TRACES[energy]) as original, np.load(d.audit.STARTS) as ar:
        old_wall = original["ev"][:, 1]
        hit = (old_wall >= 0) & (old_wall <= .001)
        replay = (z["status"] == 1) & (z["st"][:, d.T] <= .001)
        _, groups = d.split_pairs(ar["labels"])
        rows = original["start"]
    ids = []
    discrepancies = {}
    for name in d.NEAR:
        selected = (groups[name][:, None]*2+np.arange(2)).ravel()
        changed = selected[hit[selected] != replay[selected]]
        discrepancies[name] = dict(only_old=int(hit[changed].sum()), only_new=int(replay[changed].sum()))
        ids.extend(changed[:8].tolist())
    ids = np.array(ids if probe_ids is None else probe_ids, np.int32)
    assert len(ids) and len(set(ids.tolist())) == len(ids)
    n = len(rows)
    z = deck.initial(rows, energy)
    mask = np.ones(n, np.int32)
    mask[ids] = 0
    sp = d.cal.species_at(energy)

    def old_push(state, j, kick):
        old = d.orb.Tracer(deck.table, sp, state, a=d.th.A, dt_m=.1, nu_on=kick, nu_pk=sp["nu_pk"], stream=stream)
        old.status = d.dev(mask, int)
        old.steps = j
        return old

    def new_push(state, j, kick):
        saved = dict(st=state, status=mask, step=np.full(n, j, np.int32))
        return d.Batch(deck, state, d.FROZEN if kick else d.FREE, stream, energy=energy, saved=saved)

    old, new = old_push(rows, 0, True), new_push(z, 0, True)
    assert old.dt == new.dt and old.fac == 2
    words = wp.zeros((len(ids), 12), dtype=wp.float64, device=d.DEV)
    device_ids = d.dev(ids, int)
    traces = []
    previous = rows[ids].copy()
    first = None
    for j in range(4096):
        if j % 16 == 0:
            check()
        wp.launch(draw_trace, dim=len(ids), inputs=[device_ids, j, 2, stream, words], device=d.DEV)
        old.advance(1)
        new.advance(1)
        a, b = old.st.numpy()[ids], new.st.numpy()[ids, :5]
        draw = words.numpy().copy()
        traces.append(np.column_stack([a, b, draw]))
        neq = np.argwhere(a.view(np.uint64) != b.view(np.uint64))
        if len(neq):
            k, col = neq[0]
            shared = z.copy()
            shared[ids, :5] = previous
            # A field-only replay from the last shared state. Refresh the
            # starting envelope using the same state as the reference.
            initial = deck.initial(shared[:, :5], energy)
            left = old_push(initial[:, :5], j, False)
            right = new_push(initial, j, False)
            left.advance(1)
            right.advance(1)
            l, r = left.st.numpy()[ids], right.st.numpy()[ids, :5]
            first = dict(step=j+1, particle_id=int(ids[k]), component=["s","X1","X2","vp","mu"][col],
                         input=previous[k].tolist(), original=a[k].tolist(), direct=b[k].tolist(),
                         old_no_kick=l[k].tolist(), direct_no_kick=r[k].tolist(),
                         all_no_kick_equal=l.tobytes() == r.tobytes(), mismatch_components=int(len(neq)),
                         fine_counters=[2*j,2*j+1], words=draw[k, :8].astype(int).tolist(),
                         scalar_g=draw[k, 8:10].tolist(), vector_g=draw[k, 10:].tolist(),
                         ulps=int(a[k, col].view(np.uint64))-int(b[k, col].view(np.uint64)),
                         wall_hits=[int((old.ev.numpy()[ids, 1] >= 0).sum()), int((new.status.numpy()[ids] == 1).sum())])
            break
        previous = a.copy()
    history = np.asarray(traces)
    buf = d.BytesIO()
    np.savez_compressed(buf, trace=history, ids=ids)
    for root in (d.CACHE, d.BACKUP):
        d.replace_checked(root/directory/"first.npz", buf.getvalue())
    return dict(passed=first is not None, first=first, stream=stream, ids=ids.tolist(), steps=len(traces),
                disagree=discrepancies, equal_g=bool(np.array_equal(history[:, :, 18:20], history[:, :, 20:])),
                history_sha256=d.digest(buf.getvalue()), trace_columns="old[5], direct[5], Philox[8], scalar[2], vector[2]")


def run_diagnostic():
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    start = time.monotonic()
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    prior = d.read(d.OUT)
    assert prior["last_stage"] == "frozen" and not prior["passed"]
    assert d.digest(d.OUT.read_bytes()) == "814b48ee50b78b9e22ded4f07eeee3852c7afd774d220ff0c95819eb3539ec72"
    source = d.inputs()
    for path, value in prior["sources"].items():
        if path != d.TESTS.relative_to(d.ROOT).as_posix() and not path.startswith("notes/"):
            assert source[path] == value
    ident = d.digest(d.encode(source))
    folder = Path("diagnose")/ident
    rep = RunReporter(title="T-395 first divergence", uses_gpu=True, workers=1, workers_max=1,
                      run_key="t395-diagnose-"+ident[:12], resume_argv=[sys.executable, str(d.TESTS)])
    rep.plan([Phase("trace", keys=["states"], weights_quality="prior")])

    def check():
        if time.monotonic()-start > 350:
            raise TimeoutError("diagnostic budget")
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    try:
        check()
        rep.unit_started("trace", "states")
        wp.init()
        result = divergence(d.Deck(), check, folder)
        result.update(seconds=time.monotonic()-start, sources=source, identity=ident)
        for root in (d.CACHE, d.BACKUP):
            d.commit(root/folder/"result.json", d.encode(result))
        print(result["first"], "equal draws", result["equal_g"], "steps", result["steps"], flush=True)
        rep.unit_done("trace", "states")
    except InterruptedError:
        rep.close("paused", "Repeat the short paired diagnostic")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", "First-divergence trace saved")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_diagnostic())
