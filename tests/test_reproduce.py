"""CLI and input integrity checks. The numerical replay runs separately."""
import json
from pathlib import Path

import pytest


@pytest.fixture
def recipe(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import reproduce
    return reproduce


@pytest.mark.parametrize("missing", ["ledger", "reference"])
def test_missing_input(recipe, missing, monkeypatch, tmp_path):
    if missing == "reference":
        (tmp_path / recipe.LEDGER).write_bytes((recipe.FINDINGS / recipe.LEDGER).read_bytes())
    monkeypatch.setattr(recipe, "FINDINGS", tmp_path)
    out = tmp_path / "out"
    assert recipe.main(["T-362", "--from", "archived", "--out", str(out)]) == 1
    assert not out.exists()


def test_corrupt_ledger(recipe, tmp_path):
    (tmp_path / recipe.LEDGER).write_bytes(b"{}")
    with pytest.raises(ValueError, match="SHA-256"):
        recipe.reproduce(tmp_path, None, None, None)


def test_comparison_and_overwrite_guard(recipe, monkeypatch, tmp_path):
    import t362_helium_debt as h

    before = {name: (recipe.FINDINGS / name).read_bytes() for name in (recipe.LEDGER, recipe.REFERENCE)}
    ref = json.loads(before[recipe.REFERENCE])["rows"]
    values = {v["x"]: v["mean_exit_s"] for v in ref.values()}

    def solve(host, x, check):
        check()
        factor = 1 + (2 if x == ref["S"]["x"] else .5) * recipe.RTOL
        return {"mean_exit_s": values[x] * factor}

    monkeypatch.setattr(h, "he_point", solve)
    args = ["T-362", "--from", "archived", "--out", str(tmp_path)]
    assert recipe.main(args) == 1
    output = tmp_path / "T-362.json"
    rows = json.loads(output.read_bytes())["rows"]
    assert {k for k, row in rows.items() if row["passed"]} == {"P", "F"}
    output.write_bytes(b"keep")
    assert recipe.main(args) == 1 and output.read_bytes() == b"keep"
    assert all((recipe.FINDINGS / name).read_bytes() == data for name, data in before.items())
