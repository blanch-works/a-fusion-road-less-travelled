"""Measure the default reporter footprint outside the lab."""
import sys
from pathlib import Path


def test_bare_home(tmp_path, monkeypatch):
    home, repo = tmp_path / "home", tmp_path / "repo"
    home.mkdir()
    repo.mkdir()
    for key in ("USERPROFILE", "HOME"):
        monkeypatch.setenv(key, str(home))
    monkeypatch.delenv("OPENTRAP_HOME", raising=False)
    with monkeypatch.context() as m:
        m.setitem(sys.modules, "psutil", None)
        for module in list(sys.modules):
            if module.split(".")[0] == "opentrap":
                m.delitem(sys.modules, module)
        from importlib import import_module
        rc = import_module("opentrap.runctl")
        # Do not disturb the real repository PAUSE or the launcher.
        m.setattr(rc, "REPO_ROOT", repo)
        assert rc.opentrap_home() == home / ".opentrap"
        guard = rc.PauseRequest()
        assert not guard.requested() and not rc.user_defaults()
        assert not list(home.iterdir())
        reporter = rc.RunReporter("portable", run_key="test")
        try:
            reporter.plan([rc.Phase("work", keys=["one"])])
            reporter.unit_started("work", "one")
            reporter.unit_done("work", "one")
            reporter.flush()
            assert reporter.control() == rc.ControlState()
            print("status", reporter.status_path.stat().st_size)
            assert reporter.publish_view("trace", {"kind": "line"})
            (repo / "PAUSE").touch()
            assert guard.requested() and guard.which() == repo / "PAUSE"
        finally:
            reporter.close()
        assert "opentrap.govpool" not in sys.modules
        files = {p.relative_to(home): p.stat().st_size for p in home.rglob("*") if p.is_file()}
        print("closed", files)
        base = Path(".opentrap") / "runs" / reporter.run_id
        assert files.keys() == {base / "status.json", base / "views" / "trace.json"}
        assert rc.read_json_atomic(reporter.status_path)["state"] == "finished"
