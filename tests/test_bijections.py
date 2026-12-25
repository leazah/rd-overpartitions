import random
from collections import Counter

import pytest

from rd_overpartitions import bijections as bij
from rd_overpartitions import core
from rd_overpartitions.core import Overpartition


def test_paper_chain():
    chain = bij.merge_steps(Overpartition((), (5,) + (1,) * 7), 3, 2)
    assert [str(pi) for pi in chain] == [
        "5+1+1+1+1+1+1+1",
        "5+2+1+1+1+1+1",
        "5+2+2+1+1+1",
        "5+2+2+2+1",
        "5+4+2+1",
    ]
    assert bij.split_steps(chain[-1], 3, 2) == chain[::-1]


def test_merging_does_not_depend_on_the_order():
    rng = random.Random(0)
    s, t = 3, 2
    for pi in core.c_overpartitions(16, s, t):
        copies = Counter(pi.nonoverlined)
        while repeated := [k for k, c in copies.items() if c >= t]:
            size = rng.choice(repeated)
            copies[size] -= t
            copies[size * t] += 1
        assert core.descending(copies.elements()) == bij.merge(pi, s, t).nonoverlined


def test_overline_choices():
    # 2 occurs once (free), 1 occurs t = 3 times (its first copy must be overlined).
    assert list(bij.overline_choices((2, 1, 1, 1), 3)) == [
        Overpartition((1,), (2, 1, 1)),
        Overpartition((2, 1), (1, 1)),
    ]
    assert bij.d_statistic((2, 1, 1, 1), 3) == 1


def test_groups():
    pi = Overpartition((1,), (2, 2, 2, 1, 1, 1, 1, 1))
    sigma, mu = bij.extract_groups(pi, 2)
    assert (sigma, mu) == (Overpartition((1,), (2, 1)), (2, 1, 1))
    assert bij.insert_groups(sigma, mu, 2) == pi


def test_multiples():
    pi = Overpartition((6, 2), (6, 3, 1))
    pair = bij.split_multiples(pi, 3)
    assert pair == (Overpartition((2,), (2, 1)), Overpartition((2,), (1,)))
    assert bij.join_multiples(*pair, 3) == pi


def test_omega():
    # 1 occurs exactly t = 2 times, so the smallest movable size is 2.
    pi = Overpartition((1,), (2, 1))
    assert bij.omega(pi, 2) == Overpartition((2, 1), (1,))
    assert bij.omega(bij.omega(pi, 2), 2) == pi
    fixed = Overpartition((2, 1), (2, 1))
    assert bij.is_omega_fixed(fixed, 2)
    assert bij.omega(fixed, 2) == fixed
    assert bij.collapse_blocks(fixed, 2) == (2, 1)
    assert bij.expand_blocks((2, 1), 2) == fixed


def test_theorem_3_8_map():
    pi = Overpartition((2, 1), (4, 1))
    assert bij.to_partition_of_sn(pi, 3, 2) == (12, 3, 2, 2, 2, 1, 1, 1)
    assert bij.from_partition_of_sn((12, 3, 2, 2, 2, 1, 1, 1), 3, 2) == pi


@pytest.mark.parametrize(
    "call",
    [
        lambda: bij.merge(Overpartition((), (1,)), 2, 4),
        lambda: bij.merge(Overpartition((), (2,)), 3, 2),
        lambda: bij.split(Overpartition((), (1, 1)), 3, 2),
        lambda: list(bij.overline_choices((1, 1, 1), 2)),
        lambda: bij.insert_groups(Overpartition((), (1, 1)), (1,), 2),
        lambda: bij.join_multiples(Overpartition((), ()), Overpartition((3,), ()), 3),
        lambda: bij.omega(Overpartition((), (1, 1)), 2),
        lambda: bij.collapse_blocks(Overpartition((1,), ()), 2),
        lambda: bij.expand_blocks((1, 1), 2),
        lambda: bij.to_partition_of_sn(Overpartition((3,), ()), 3, 2),
        lambda: bij.from_partition_of_sn((1, 1), 3, 2),
    ],
)
def test_arguments_outside_the_domain_are_rejected(call):
    with pytest.raises(ValueError):
        call()
