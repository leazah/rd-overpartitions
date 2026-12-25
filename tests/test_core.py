from itertools import combinations_with_replacement, islice
from math import gcd

import pytest

from rd_overpartitions import core
from rd_overpartitions.core import Overpartition


def naive_partitions(n):
    """Partitions of n by brute force over multisets, independent of core.partitions."""
    return {
        tuple(sorted(parts, reverse=True))
        for length in range(n + 1)
        for parts in combinations_with_replacement(range(1, n + 1), length)
        if sum(parts) == n
    }


@pytest.mark.parametrize("n", range(9))
def test_partitions_match_brute_force(n):
    listed = list(core.partitions(n))
    assert len(listed) == len(set(listed))
    assert set(listed) == naive_partitions(n)
    odd_distinct = {lam for lam in listed if len(set(lam)) == len(lam) and all(k % 2 for k in lam)}
    assert set(core.partitions(n, lambda k: k % 2 == 1, 1)) == odd_distinct


def test_known_sequences():
    assert core.series_p(10) == [1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42]
    assert core.series_overpartitions(8) == [1, 2, 4, 8, 14, 24, 40, 64, 100]
    assert core.p_count(100) == 190569292


def test_eight_overpartitions_of_three():
    assert {str(pi) for pi in core.overpartitions(3)} == {
        "3",
        "3*",
        "2+1",
        "2*+1",
        "2+1*",
        "2*+1*",
        "1+1+1",
        "1*+1+1",
    }


@pytest.mark.parametrize("s", [2, 3, 4, 5])
@pytest.mark.parametrize("t", [2, 3, 4, 6])
def test_rd_enumeration_is_the_definition(s, t):
    for n in range(11):
        expected = {
            pi
            for pi in core.overpartitions(n)
            if all(k % s for k in pi.overlined + pi.nonoverlined)
            and all(pi.nonoverlined.count(k) < t for k in pi.nonoverlined)
        }
        listed = list(core.rd_overpartitions(n, s, t))
        assert len(listed) == len(expected)
        assert set(listed) == expected
        assert all(pi.weight == n and core.is_rd_overpartition(pi, s, t) for pi in listed)


def test_all_methods_agree():
    for method in ("series", "product", "theta", "enumerate"):
        assert core.rd(17, 4, 3, method) == core.rd(17, 4, 3)
    assert core.rd(300, 3, 4) == core.rd(300, 3, 4, "product") == core.rd(300, 3, 4, "theta")
    with pytest.raises(ValueError, match="unknown method"):
        core.rd(3, 3, 3, "guess")


@pytest.mark.parametrize("m", [2, 3, 4, 6])
def test_other_counts_match_enumeration(m):
    for n in range(15):
        assert core.a_count(n, m) == core.count(core.s_regular_overpartitions(n, m))
        assert core.r_star_count(n, m) == core.count(core.r_star_overpartitions(n, m))
        assert core.b_count(n, m) == core.count(core.regular_partitions(n, m))
        assert core.b_prime_count(n, m) == core.count(core.regular_distinct_partitions(n, m))
        assert core.overpartition_count(n) == core.count(core.overpartitions(n))
        for t in (2, 3, 4):
            assert core.c_count(n, m, t) == core.count(core.c_overpartitions(n, m, t))


def test_theorem_3_2_needs_coprimality():
    for s, t in [(2, 2), (2, 4), (4, 6)]:
        assert gcd(s, t) > 1
        assert core.series_c(s, t, 20) != core.series_rd(s, t, 20)


def test_theorem_3_9_bound_is_not_the_partition_function():
    assert core.rd(1, 3, 3) == 2 > core.p_count(1)
    assert core.rd(1, 3, 3) <= core.overpartition_count(1)


def test_enumeration_is_lazy():
    first = list(islice(core.rd_overpartitions(400, 3, 3), 3))
    assert all(pi.weight == 400 for pi in first)


def test_formatting_and_construction():
    pi = core.make_overpartition([1, 2], [1, 3, 1])
    assert pi == Overpartition((2, 1), (3, 1, 1))
    assert str(pi) == "3+2*+1*+1+1"
    assert (pi.weight, pi.ov, pi.nov) == (8, 2, 3)
    assert str(Overpartition((), ())) == "(empty)"
    with pytest.raises(ValueError, match="distinct"):
        core.make_overpartition([1, 1], [])
    with pytest.raises(ValueError, match="positive"):
        core.make_overpartition([], [0])


def test_invalid_arguments_are_rejected_immediately():
    with pytest.raises(ValueError, match="n must be"):
        core.rd_overpartitions(-1, 3, 3)
    with pytest.raises(ValueError, match="s must be"):
        core.rd(3, 1, 3)
    with pytest.raises(ValueError, match="t must be"):
        core.rd(3, 3, 1)
    with pytest.raises(ValueError, match="constant term"):
        core.series_div([1, 0], [2, 0])
    with pytest.raises(ValueError, match="m >= 1"):
        core.eta_quotient({0: 1}, 3)
