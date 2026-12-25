import pytest

from rd_overpartitions import bijections, core, reproduce
from rd_overpartitions.reproduce import CHECKS, Tally, run_check


@pytest.mark.parametrize("index", range(len(CHECKS)), ids=[key for key, _, _ in CHECKS])
def test_check_passes(reproduction, index):
    result = reproduction[index]
    assert result.key == CHECKS[index][0]
    assert result.failures == ()
    assert result.passed
    assert result.comparisons > 0


def check_named(key):
    return run_check(*next(entry for entry in CHECKS if entry[0] == key))


def test_wrong_coefficient_is_detected(monkeypatch):
    original = core.series_rd

    def corrupted(s, t, max_n):
        coeffs = original(s, t, max_n)
        coeffs[-1] += 1
        return coeffs

    monkeypatch.setattr(core, "series_rd", corrupted)
    for key in ("2", "3", "6", "8", "13i"):
        result = check_named(key)
        assert not result.passed, key
        assert result.failures


def test_wrong_bijection_is_detected(monkeypatch):
    monkeypatch.setattr(bijections, "omega", lambda pi, t: pi)
    monkeypatch.setattr(bijections, "merge", lambda pi, s, t: pi)
    assert not check_named("9b").passed
    assert not check_named("5a").passed


def test_exception_and_empty_check_count_as_failures():
    def broken(tally):
        raise RuntimeError("boom")

    result = run_check("x", "broken", broken)
    assert not result.passed
    assert result.failures == ("RuntimeError: boom",)
    assert not run_check("y", "vacuous", lambda tally: "nothing compared").passed


@pytest.mark.parametrize(
    ("target", "forward", "backward"),
    [
        ([0, 1, 2], lambda x: x, lambda y: y),  # not surjective
        ([0, 1], lambda x: 0, lambda y: y),  # not injective
        ([0, 2], lambda x: x, lambda y: y),  # leaves the target
        ([0, 1], lambda x: x, lambda y: 1 - y),  # wrong inverse
    ],
)
def test_bijection_helper_rejects_non_bijections(target, forward, backward):
    tally = Tally()
    tally.bijection([0, 1], target, forward, backward, "demo")
    assert tally.failures


def test_nonsquare_residues():
    # Squares modulo 5 are 0, 1, 4 and 24r + 1 = 1 - r, so r = 3, 4 are the admissible ones.
    assert reproduce.nonsquare_residues(5) == [3, 4]
