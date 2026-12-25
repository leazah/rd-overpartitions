"""Explicit maps from the combinatorial proofs of arXiv:2612.39548v1, Section 3.

Every map validates its argument, so applying it outside the domain stated in the paper
raises ``ValueError`` instead of silently returning something meaningless. Keith's bijection
kappa, used as a black box in Theorem 3.4, is not described in the paper and is not
implemented here.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator
from itertools import product
from math import gcd

from .core import (
    Overpartition,
    Partition,
    descending,
    is_c_overpartition,
    is_e_partition,
    is_rd_overpartition,
    require_at_least_two,
)


def _expand(copies: Counter[int]) -> Partition:
    return descending(tuple(copies.elements()))


# --------------------------------------------------------------------------------------
# Theorem 3.1
# --------------------------------------------------------------------------------------


def d_statistic(lam: Partition, t: int) -> int:
    """d(lambda): the number of part sizes appearing fewer than ``t`` times."""
    return sum(1 for copies in Counter(lam).values() if copies < t)


def overline_choices(lam: Partition, t: int) -> Iterator[Overpartition]:
    """All 2^d(lambda) ways of overlining ``lam`` (sizes repeated at most ``t`` times).

    A size occurring exactly ``t`` times must be overlined; any other size may or may not be.
    """
    require_at_least_two("t", t)
    copies = Counter(lam)
    if any(c > t for c in copies.values()):
        raise ValueError(f"a part of {lam} appears more than t={t} times")
    sizes = sorted(copies, reverse=True)
    options = [(True,) if copies[size] == t else (False, True) for size in sizes]
    for choice in product(*options):
        overlined = tuple(size for size, chosen in zip(sizes, choice, strict=True) if chosen)
        yield Overpartition(overlined, _expand(copies - Counter(overlined)))


def strip_overlines(pi: Overpartition) -> Partition:
    """Inverse direction of Theorem 3.1: forget all the overlines."""
    return descending((*pi.overlined, *pi.nonoverlined))


# --------------------------------------------------------------------------------------
# Glaisher-type merging and splitting; Theorem 3.2
# --------------------------------------------------------------------------------------


def glaisher_merge_steps(pi: Overpartition, t: int) -> list[Overpartition]:
    """Merge ``t`` equal non-overlined parts a into ta until no size has ``t`` copies.

    One merge is made per step, always on the smallest available size; this is the order
    used in the paper's examples. The first entry is ``pi`` and the last one the result.
    """
    require_at_least_two("t", t)
    copies = Counter(pi.nonoverlined)
    steps = [pi]
    while repeated := [size for size, c in copies.items() if c >= t]:
        size = min(repeated)
        copies[size] -= t
        copies[size * t] += 1
        steps.append(Overpartition(pi.overlined, _expand(copies)))
    return steps


def glaisher_split_steps(pi: Overpartition, t: int) -> list[Overpartition]:
    """Split non-overlined parts ta into ``t`` copies of a until none is divisible by ``t``.

    One split is made per step, always on the largest available part.
    """
    require_at_least_two("t", t)
    copies = Counter(pi.nonoverlined)
    steps = [pi]
    while divisible := [size for size, c in copies.items() if c and size % t == 0]:
        size = max(divisible)
        copies[size] -= 1
        copies[size // t] += t
        steps.append(Overpartition(pi.overlined, _expand(copies)))
    return steps


def _require_coprime(s: int, t: int) -> None:
    require_at_least_two("s", s)
    require_at_least_two("t", t)
    if gcd(s, t) != 1:
        raise ValueError(f"Theorem 3.2 requires gcd(s, t) = 1, got gcd({s}, {t}) = {gcd(s, t)}")


def merge_steps(pi: Overpartition, s: int, t: int) -> list[Overpartition]:
    """Theorem 3.2, C_{s,t}(n) -> RD_{s,t}(n), as the full sequence of merges."""
    _require_coprime(s, t)
    if not is_c_overpartition(pi, s, t):
        raise ValueError(f"{pi} is not in C_{{{s},{t}}}")
    return glaisher_merge_steps(pi, t)


def split_steps(pi: Overpartition, s: int, t: int) -> list[Overpartition]:
    """Theorem 3.2, RD_{s,t}(n) -> C_{s,t}(n), as the full sequence of splits."""
    _require_coprime(s, t)
    if not is_rd_overpartition(pi, s, t):
        raise ValueError(f"{pi} is not counted by RD_{{{s},{t}}}")
    return glaisher_split_steps(pi, t)


def merge(pi: Overpartition, s: int, t: int) -> Overpartition:
    """Theorem 3.2: image in RD_{s,t}(n) of an element of C_{s,t}(n)."""
    return merge_steps(pi, s, t)[-1]


def split(pi: Overpartition, s: int, t: int) -> Overpartition:
    """Theorem 3.2: image in C_{s,t}(n) of an element of RD_{s,t}(n)."""
    return split_steps(pi, s, t)[-1]


# --------------------------------------------------------------------------------------
# Theorem 3.3
# --------------------------------------------------------------------------------------


def extract_groups(pi: Overpartition, t: int) -> tuple[Overpartition, Partition]:
    """pi -> (sigma, mu): remove groups of ``t`` non-overlined copies, one part of mu each."""
    require_at_least_two("t", t)
    kept: Counter[int] = Counter()
    groups: Counter[int] = Counter()
    for size, copies in Counter(pi.nonoverlined).items():
        groups[size], kept[size] = divmod(copies, t)
    return Overpartition(pi.overlined, _expand(kept)), _expand(groups)


def insert_groups(sigma: Overpartition, mu: Partition, t: int) -> Overpartition:
    """Inverse of :func:`extract_groups`: add ``t`` non-overlined copies per part of mu."""
    require_at_least_two("t", t)
    if any(copies >= t for copies in Counter(sigma.nonoverlined).values()):
        raise ValueError(f"{sigma} has a part with at least t={t} non-overlined copies")
    return Overpartition(sigma.overlined, descending((*sigma.nonoverlined, *(mu * t))))


# --------------------------------------------------------------------------------------
# Theorem 3.5
# --------------------------------------------------------------------------------------


def split_multiples(pi: Overpartition, s: int) -> tuple[Overpartition, Overpartition]:
    """pi -> (pi1, pi2): the multiples of ``s`` divided by ``s``, and the remaining parts."""
    require_at_least_two("s", s)
    divided = Overpartition(
        tuple(part // s for part in pi.overlined if part % s == 0),
        tuple(part // s for part in pi.nonoverlined if part % s == 0),
    )
    others = Overpartition(
        tuple(part for part in pi.overlined if part % s),
        tuple(part for part in pi.nonoverlined if part % s),
    )
    return divided, others


def join_multiples(pi1: Overpartition, pi2: Overpartition, s: int) -> Overpartition:
    """Inverse of :func:`split_multiples`."""
    require_at_least_two("s", s)
    if any(part % s == 0 for part in (*pi2.overlined, *pi2.nonoverlined)):
        raise ValueError(f"{pi2} has a part divisible by s={s}")
    return Overpartition(
        descending((*(s * part for part in pi1.overlined), *pi2.overlined)),
        descending((*(s * part for part in pi1.nonoverlined), *pi2.nonoverlined)),
    )


# --------------------------------------------------------------------------------------
# Theorem 3.6
# --------------------------------------------------------------------------------------


def _total_copies(pi: Overpartition, t: int) -> Counter[int]:
    require_at_least_two("t", t)
    if any(copies >= t for copies in Counter(pi.nonoverlined).values()):
        raise ValueError(f"{pi} has a part with at least t={t} non-overlined copies")
    return Counter(strip_overlines(pi))


def is_omega_fixed(pi: Overpartition, t: int) -> bool:
    """Whether every size of ``pi`` occurs exactly ``t`` times, so that omega has no move."""
    return all(copies == t for copies in _total_copies(pi, t).values())


def omega(pi: Overpartition, t: int) -> Overpartition:
    """The sign-reversing involution of Theorem 3.6.

    Toggles the overline on the smallest size occurring fewer than ``t`` times in total. The
    paper leaves omega undefined when there is no such size; here those are fixed points.
    """
    candidates = [size for size, copies in _total_copies(pi, t).items() if copies < t]
    if not candidates:
        return pi
    size = min(candidates)
    if size in pi.overlined:
        return Overpartition(
            tuple(part for part in pi.overlined if part != size),
            descending((*pi.nonoverlined, size)),
        )
    kept = list(pi.nonoverlined)
    kept.remove(size)
    return Overpartition(descending((*pi.overlined, size)), tuple(kept))


def collapse_blocks(pi: Overpartition, t: int) -> Partition:
    """Send a fixed point of omega to mu in B'_s(n/t): one part per block of ``t`` copies."""
    if not is_omega_fixed(pi, t):
        raise ValueError(f"some part of {pi} does not occur exactly t={t} times")
    return pi.overlined


def expand_blocks(mu: Partition, t: int) -> Overpartition:
    """Inverse of :func:`collapse_blocks`."""
    require_at_least_two("t", t)
    if len(set(mu)) != len(mu):
        raise ValueError(f"{mu} does not have distinct parts")
    return Overpartition(descending(mu), descending(mu * (t - 1)))


# --------------------------------------------------------------------------------------
# Theorem 3.8
# --------------------------------------------------------------------------------------


def to_partition_of_sn(pi: Overpartition, s: int, t: int) -> Partition:
    """Overlined j becomes ``s`` copies of j; non-overlined k becomes the single part sk."""
    require_at_least_two("s", s)
    require_at_least_two("t", t)
    if not is_rd_overpartition(pi, s, t):
        raise ValueError(f"{pi} is not counted by RD_{{{s},{t}}}")
    return descending((*(pi.overlined * s), *(s * part for part in pi.nonoverlined)))


def from_partition_of_sn(lam: Partition, s: int, t: int) -> Overpartition:
    """Inverse of :func:`to_partition_of_sn` on the set E_{s,t}(sn)."""
    require_at_least_two("s", s)
    require_at_least_two("t", t)
    if not is_e_partition(lam, s, t):
        raise ValueError(f"{lam} does not satisfy conditions (i)-(iii) of Theorem 3.8")
    return Overpartition(
        descending(tuple({part for part in lam if part % s})),
        descending(tuple(part // s for part in lam if part % s == 0)),
    )
