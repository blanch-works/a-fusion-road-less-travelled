"""The CPU import path must work even on a host with no Warp installation."""
import sys
from pathlib import Path

import pytest


def test_without_warp(monkeypatch):
    # Collection may have already imported the package with Warp installed.
    # Restore the original modules afterwards, including any cached PIC names.
    with monkeypatch.context() as m:
        m.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
        for name in list(sys.modules):
            if name.split(".")[0] in {"opentrap", "warp", "run_boron_capture_map"}:
                m.delitem(sys.modules, name)
        m.setitem(sys.modules, "warp", None)
        import opentrap
        import opentrap.runctl
        import run_boron_capture_map

        assert "opentrap.pic1d3v" not in sys.modules
        assert run_boron_capture_map.ElectrostaticDispersion is opentrap.ElectrostaticDispersion
        with pytest.raises(ModuleNotFoundError, match="warp"):
            opentrap.run_pic1d3v


def test_pic_exports():
    pytest.importorskip("warp")
    import opentrap
    from opentrap import pic1d3v

    for name in ("PICConfig", "PICResult", "PICSpeciesSpec", "default_device", "run_pic1d3v"):
        assert name in opentrap.__all__
        assert getattr(opentrap, name) is getattr(pic1d3v, name)
