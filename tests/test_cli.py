import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from rd_overpartitions import reproduce
from rd_overpartitions.cli import main


def run_json(capsys, *argv):
    assert main([*argv, "--json"]) == 0
    return json.loads(capsys.readouterr().out)


def test_count(capsys):
    assert main(["count", "3", "--s", "3", "--t", "3"]) == 0
    assert capsys.readouterr().out == "5\n"
    data = run_json(capsys, "count", "0", "--s", "2", "--t", "2")
    assert data == {"n": 0, "s": 2, "t": 2, "count": 1}


def test_list(capsys):
    assert main(["list", "3", "--s", "3", "--t", "3"]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert sorted(lines) == sorted(["2+1", "2*+1", "2+1*", "2*+1*", "1*+1+1"])
    data = run_json(capsys, "list", "3", "--s", "3", "--t", "3")
    assert data["count"] == 5
    assert {"text": "1*+1+1", "overlined": [1], "nonoverlined": [1, 1]} in data["overpartitions"]


def test_table(capsys):
    args = ["table", "--max-n", "3", "--s-max", "3", "--t-max", "3"]
    assert main(args) == 0
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 5
    assert lines[-1].split() == ["3", "3", "1", "2", "4", "5"]
    assert run_json(capsys, *args)["rows"][-1] == {"s": 3, "t": 3, "values": [1, 2, 4, 5]}


def test_series(capsys):
    args = ["series", "--s", "3", "--t", "3", "--max-n", "3"]
    assert main(args) == 0
    assert capsys.readouterr().out == "0 1\n1 2\n2 4\n3 5\n"
    assert run_json(capsys, *args)["coefficients"] == [1, 2, 4, 5]


def test_bijection(capsys):
    args = ["bijection", "4", "--s", "3", "--t", "2"]
    assert main(args) == 0
    out = capsys.readouterr().out
    assert "1+1+1+1 -> 2+1+1 -> 2+2 -> 4" in out
    assert "5 pairs" in out
    data = run_json(capsys, *args)
    assert data["count"] == len(data["rows"]) == 5
    assert data["rows"][0]["steps"] == ["1+1+1+1", "2+1+1", "2+2", "4"]


@pytest.mark.parametrize(
    ("argv", "message"),
    [
        (["count", "-1", "--s", "3", "--t", "3"], "non-negative"),
        (["count", "x", "--s", "3", "--t", "3"], "expected an integer"),
        (["count", "3", "--s", "1", "--t", "3"], ">= 2"),
        (["list", "3", "--s", "3", "--t", "1"], ">= 2"),
        (["series", "--s", "3", "--t", "3", "--max-n", "-2"], "non-negative"),
        (["table", "--max-n", "3", "--s-max", "1", "--t-max", "3"], ">= 2"),
        (["table", "--max-n", "3", "--s", "3", "--t", "3"], "required"),
        (["bijection", "4", "--s", "2", "--t", "4"], "gcd"),
        (["count", "3"], "required"),
        ([], "required"),
    ],
)
def test_bad_input_exits_with_code_2(capsys, argv, message):
    with pytest.raises(SystemExit) as info:
        main(argv)
    assert info.value.code == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert message in captured.err


@pytest.mark.parametrize("flags", [[], ["--json"]])
def test_reproduce_exit_codes(capsys, monkeypatch, flags):
    good = ("g", "good check", lambda tally: str(tally.equal(1, 1, "one")))
    bad = ("b", "bad check", lambda tally: str(tally.equal(1, 2, "one is two")))
    monkeypatch.setattr(reproduce, "CHECKS", (good,))
    assert main(["reproduce", *flags]) == 0
    monkeypatch.setattr(reproduce, "CHECKS", (good, bad))
    capsys.readouterr()
    assert main(["reproduce", *flags]) == 1
    out = capsys.readouterr().out
    if flags:
        data = json.loads(out)
        assert data["passed"] is False
        assert [check["passed"] for check in data["checks"]] == [True, False]
    else:
        assert "PASS  [g] good check" in out
        assert "FAIL  [b] bad check" in out
        assert "one is two: got 1, expected 2" in out
        assert "1/2 checks passed" in out


def test_module_entry_point():
    src = str(Path(__file__).resolve().parents[1] / "src")
    done = subprocess.run(
        [sys.executable, "-m", "rd_overpartitions", "count", "3", "--s", "3", "--t", "3"],
        capture_output=True,
        text=True,
        check=True,
        env={**os.environ, "PYTHONPATH": src},
    )
    assert done.stdout == "5\n"
