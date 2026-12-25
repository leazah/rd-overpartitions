"""Enumeration and exact q-series for the partition functions of arXiv:2612.39548v1.

Two independent routes are provided for every counting function:

* *enumerators* (``rd_overpartitions``, ``s_regular_overpartitions``, ...) yield the actual
  combinatorial objects lazily, straight from the definitions;
* *series* (``series_rd``, ``series_a``, ...) return the list of coefficients of
  ``q^0, ..., q^max_n`` computed from the generating functions with integer arithmetic.

An overpartition is a pair ``(overlined, nonoverlined)`` of weakly decreasing tuples; the
overlined parts are distinct because only the first occurrence of a size may be overlined.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Iterator, Mapping, Sequence
from math import isqrt, lcm
from typing import Literal, NamedTuple

Partition = tuple[int, ...]
Method = Literal["series", "product", "theta", "enumerate"]


class Overpartition(NamedTuple):
    """An overpartition as the pair (overlined parts, non-overlined parts)."""

    overlined: Partition
    nonoverlined: Partition

    @property
    def weight(self) -> int:
        """The integer being partitioned."""
        return sum(self.overlined) + sum(self.nonoverlined)

    @property
    def ov(self) -> int:
        """Number of overlined parts."""
        return len(self.overlined)

    @property
    def nov(self) -> int:
        """Number of non-overlined parts."""
        return len(self.nonoverlined)

    def __str__(self) -> str:
        return format_overpartition(self)


def descending(parts: Iterator[int] | Sequence[int]) -> Partition:
    """Return the parts as a weakly decreasing tuple."""
    return tuple(sorted(parts, reverse=True))


def make_overpartition(overlined: Sequence[int], nonoverlined: Sequence[int]) -> Overpartition:
    """Build a normalised overpartition, rejecting invalid data."""
    if any(part < 1 for part in (*overlined, *nonoverlined)):
        raise ValueError("parts must be positive integers")
    if len(set(overlined)) != len(overlined):
        raise ValueError("overlined parts must be distinct")
    return Overpartition(descending(overlined), descending(nonoverlined))


def format_overpartition(pi: Overpartition) -> str:
    """Render an overpartition; a trailing ``*`` marks an overlined part, e.g. ``2*+1``."""
    if not pi.overlined and not pi.nonoverlined:
        return "(empty)"
    # At equal size the overlined copy is the first occurrence, hence printed first.
    tagged = [(-part, 0, f"{part}*") for part in pi.overlined]
    tagged += [(-part, 1, str(part)) for part in pi.nonoverlined]
    return "+".join(text for _, _, text in sorted(tagged))


# --------------------------------------------------------------------------------------
# Validation
# --------------------------------------------------------------------------------------


def require_nonnegative(name: str, value: int) -> None:
    """Raise ``ValueError`` unless ``value >= 0``."""
    if value < 0:
        raise ValueError(f"{name} must be a non-negative integer, got {value}")


def require_at_least_two(name: str, value: int) -> None:
    """Raise ``ValueError`` unless ``value >= 2``."""
    if value < 2:
        raise ValueError(f"{name} must be an integer >= 2, got {value}")


def _require_nst(n: int, s: int, t: int) -> None:
    require_nonnegative("n", n)
    require_at_least_two("s", s)
    require_at_least_two("t", t)


# --------------------------------------------------------------------------------------
# Enumeration
# --------------------------------------------------------------------------------------


def _walk(
    remaining: int,
    sizes: Partition,
    tails: Partition,
    start: int,
    cap: int | None,
    prefix: Partition,
) -> Iterator[Partition]:
    """Yield completions of ``prefix`` using ``sizes[start:]``, each at most ``cap`` times."""
    if remaining == 0:
        yield prefix
        return
    for index in range(start, len(sizes)):
        if cap is not None and cap * tails[index] < remaining:
            return  # even all the smaller sizes together cannot fill what is left
        size = sizes[index]
        most = remaining // size
        if cap is not None and most > cap:
            most = cap
        for copies in range(most, 0, -1):
            yield from _walk(
                remaining - copies * size, sizes, tails, index + 1, cap, prefix + (size,) * copies
            )


def partitions(
    n: int,
    allowed: Callable[[int], bool] | None = None,
    max_multiplicity: int | None = None,
) -> Iterator[Partition]:
    """Lazily yield partitions of ``n`` in decreasing lexicographic order.

    ``allowed`` restricts the part sizes and ``max_multiplicity`` the number of copies of
    each size. The recursion depth is the number of distinct sizes, i.e. O(sqrt(n)).
    """
    require_nonnegative("n", n)
    sizes = tuple(k for k in range(n, 0, -1) if allowed is None or allowed(k))
    tails = tuple(sum(sizes[i:]) for i in range(len(sizes))) if max_multiplicity else ()
    return _walk(n, sizes, tails, 0, max_multiplicity, ())


def _overpartitions(
    n: int,
    overlined_ok: Callable[[int], bool] | None,
    nonoverlined_ok: Callable[[int], bool] | None,
    max_nonoverlined: int | None,
) -> Iterator[Overpartition]:
    for overlined_weight in range(n + 1):
        for overlined in partitions(overlined_weight, overlined_ok, 1):
            for rest in partitions(n - overlined_weight, nonoverlined_ok, max_nonoverlined):
                yield Overpartition(overlined, rest)


def _not_divisible_by(*moduli: int) -> Callable[[int], bool]:
    return lambda k: all(k % m for m in moduli)


def overpartitions(n: int) -> Iterator[Overpartition]:
    """All overpartitions of ``n``."""
    require_nonnegative("n", n)
    return _overpartitions(n, None, None, None)


def rd_overpartitions(n: int, s: int, t: int) -> Iterator[Overpartition]:
    """Overpartitions counted by RD_{s,t}(n).

    No part is divisible by ``s`` and each size has fewer than ``t`` non-overlined copies.
    """
    _require_nst(n, s, t)
    regular = _not_divisible_by(s)
    return _overpartitions(n, regular, regular, t - 1)


def c_overpartitions(n: int, s: int, t: int) -> Iterator[Overpartition]:
    """C_{s,t}(n): no part divisible by ``s``, no non-overlined part divisible by ``t``."""
    _require_nst(n, s, t)
    return _overpartitions(n, _not_divisible_by(s), _not_divisible_by(s, t), None)


def swapped_overpartitions(n: int, s: int, t: int) -> Iterator[Overpartition]:
    """Target set of Theorem 3.4.

    Overlined parts are not divisible by ``s``; the non-overlined parts form a t-regular,
    s-distinct partition.
    """
    _require_nst(n, s, t)
    return _overpartitions(n, _not_divisible_by(s), _not_divisible_by(t), s - 1)


def s_regular_overpartitions(n: int, s: int) -> Iterator[Overpartition]:
    """Overpartitions counted by A_s(n): no part divisible by ``s``."""
    require_nonnegative("n", n)
    require_at_least_two("s", s)
    regular = _not_divisible_by(s)
    return _overpartitions(n, regular, regular, None)


def r_star_overpartitions(n: int, ell: int) -> Iterator[Overpartition]:
    """Overpartitions counted by R*_l(n): non-overlined parts are l-regular."""
    require_nonnegative("n", n)
    require_at_least_two("ell", ell)
    return _overpartitions(n, None, _not_divisible_by(ell), None)


def d_overpartitions(n: int, t: int) -> Iterator[Overpartition]:
    """The set D_t(n) of Theorem 3.5: fewer than ``t`` non-overlined copies of each size."""
    require_nonnegative("n", n)
    require_at_least_two("t", t)
    return _overpartitions(n, None, None, t - 1)


def regular_partitions(n: int, s: int) -> Iterator[Partition]:
    """Partitions counted by b_s(n): no part divisible by ``s``."""
    require_at_least_two("s", s)
    return partitions(n, _not_divisible_by(s))


def regular_distinct_partitions(n: int, s: int) -> Iterator[Partition]:
    """Partitions counted by b'_s(n): distinct parts, none divisible by ``s``."""
    require_at_least_two("s", s)
    return partitions(n, _not_divisible_by(s), 1)


def ordinary_rd_partitions(n: int, s: int, t: int) -> Iterator[Partition]:
    """Keith's ordinary partitions: s-regular with each part appearing fewer than t times."""
    _require_nst(n, s, t)
    return partitions(n, _not_divisible_by(s), t - 1)


def is_e_partition(lam: Partition, s: int, t: int) -> bool:
    """Conditions (i)-(iii) of Theorem 3.8 on a partition of a multiple of ``s``."""
    return all(
        (copies == s) if size % s else (size % (s * s) != 0 and copies <= t - 1)
        for size, copies in Counter(lam).items()
    )


def e_partitions(n: int, s: int, t: int) -> Iterator[Partition]:
    """The set E_{s,t}(sn) of Theorem 3.8, by filtering *all* partitions of ``s*n``."""
    _require_nst(n, s, t)
    return (lam for lam in partitions(s * n) if is_e_partition(lam, s, t))


def is_rd_overpartition(pi: Overpartition, s: int, t: int) -> bool:
    """Whether ``pi`` is counted by RD_{s,t}(|pi|)."""
    return all(part % s for part in (*pi.overlined, *pi.nonoverlined)) and all(
        copies < t for copies in Counter(pi.nonoverlined).values()
    )


def is_c_overpartition(pi: Overpartition, s: int, t: int) -> bool:
    """Whether ``pi`` belongs to C_{s,t}(|pi|)."""
    return all(part % s for part in pi.overlined) and all(
        part % s and part % t for part in pi.nonoverlined
    )


def count(objects: Iterator[object]) -> int:
    """Number of objects produced by an enumerator, without storing them."""
    return sum(1 for _ in objects)


# --------------------------------------------------------------------------------------
# Exact truncated power series
# --------------------------------------------------------------------------------------


def series_mul(a: Sequence[int], b: Sequence[int]) -> list[int]:
    """Product of two series known to the same order."""
    size = min(len(a), len(b))
    result = [0] * size
    for i, x in enumerate(a[:size]):
        if x:
            for j in range(size - i):
                result[i + j] += x * b[j]
    return result


def series_div(a: Sequence[int], b: Sequence[int]) -> list[int]:
    """Quotient ``a / b`` of two series, where ``b`` has constant term 1."""
    size = min(len(a), len(b))
    if size and b[0] != 1:
        raise ValueError("the divisor must have constant term 1")
    support = [(k, b[k]) for k in range(1, size) if b[k]]
    result: list[int] = []
    for n in range(size):
        result.append(a[n] - sum(c * result[n - k] for k, c in support if k <= n))
    return result


def eta_quotient(exponents: Mapping[int, int], max_n: int) -> list[int]:
    """Coefficients up to ``q^max_n`` of prod f_m^e, where f_m = (q^m; q^m)_infinity."""
    require_nonnegative("max_n", max_n)
    net: Counter[int] = Counter()
    for m, exponent in exponents.items():
        if m < 1:
            raise ValueError(f"f_m needs m >= 1, got {m}")
        for k in range(m, max_n + 1, m):
            net[k] += exponent
    coeffs = [1] + [0] * max_n
    for k, exponent in net.items():
        for _ in range(exponent):  # multiply by (1 - q^k)
            for i in range(max_n, k - 1, -1):
                coeffs[i] -= coeffs[i - k]
        for _ in range(-exponent):  # divide by (1 - q^k)
            for i in range(k, max_n + 1):
                coeffs[i] += coeffs[i - k]
    return coeffs


def _exponents(*factors: tuple[int, int]) -> dict[int, int]:
    """Collect (m, e) pairs, adding exponents when the same f_m occurs twice."""
    total: Counter[int] = Counter()
    for m, exponent in factors:
        total[m] += exponent
    return dict(total)


def phi_minus(max_n: int, m: int = 1) -> list[int]:
    """phi(-q^m) = 1 + 2 sum_{k>=1} (-1)^k q^(m k^2), directly from the theta series."""
    require_nonnegative("max_n", max_n)
    if m < 1:
        raise ValueError(f"m must be >= 1, got {m}")
    coeffs = [1] + [0] * max_n
    for k in range(1, isqrt(max_n // m) + 1):
        coeffs[m * k * k] = -2 if k % 2 else 2
    return coeffs


def series_rd(s: int, t: int, max_n: int) -> list[int]:
    """RD_{s,t} from equation (1.2): f2 f_s^2 f_t / (f1^2 f_{2s} f_{st})."""
    _require_nst(max_n, s, t)
    return eta_quotient(
        _exponents((2, 1), (s, 2), (t, 1), (1, -2), (2 * s, -1), (s * t, -1)), max_n
    )


def series_rd_theta(s: int, t: int, max_n: int) -> list[int]:
    """RD_{s,t} from equation (2.1): (f_t / f_{st}) * phi(-q^s) / phi(-q)."""
    _require_nst(max_n, s, t)
    numerator = series_mul(eta_quotient({t: 1, s * t: -1}, max_n), phi_minus(max_n, s))
    return series_div(numerator, phi_minus(max_n))


def series_rd_weighted(s: int, t: int, max_n: int, x: int = 1, y: int = 1) -> list[int]:
    """Sum of x^ov(pi) y^nov(pi) q^|pi| over all pi counted by RD_{s,t} (Remark 3.1).

    Multiplies out prod_{s does not divide k} (1 + x q^k)(1 + y q^k + ... + (y q^k)^(t-1))
    literally, without using any quotient. With ``x = y = 1`` this is the product form of
    the generating function of RD_{s,t}.
    """
    _require_nst(max_n, s, t)
    coeffs = [1] + [0] * max_n
    for k in range(1, max_n + 1):
        if k % s == 0:
            continue
        for i in range(max_n, k - 1, -1):
            coeffs[i] += x * coeffs[i - k]
        powers = [y**j for j in range(min(t - 1, max_n // k) + 1)]
        for i in range(max_n, k - 1, -1):
            coeffs[i] = sum(w * coeffs[i - j * k] for j, w in enumerate(powers) if j * k <= i)
    return coeffs


def series_a(s: int, max_n: int) -> list[int]:
    """A_s: s-regular overpartitions, f2 f_s^2 / (f1^2 f_{2s})."""
    require_at_least_two("s", s)
    return eta_quotient(_exponents((2, 1), (s, 2), (1, -2), (2 * s, -1)), max_n)


def series_r_star(ell: int, max_n: int) -> list[int]:
    """R*_l: overpartitions with l-regular non-overlined parts, f2 f_l / f1^2."""
    require_at_least_two("ell", ell)
    return eta_quotient(_exponents((2, 1), (ell, 1), (1, -2)), max_n)


def series_b(s: int, max_n: int) -> list[int]:
    """b_s: s-regular partitions, f_s / f1."""
    require_at_least_two("s", s)
    return eta_quotient({s: 1, 1: -1}, max_n)


def series_b_prime(s: int, max_n: int) -> list[int]:
    """b'_s: s-regular partitions into distinct parts, f2 f_s / (f1 f_{2s})."""
    require_at_least_two("s", s)
    return eta_quotient(_exponents((2, 1), (s, 1), (1, -1), (2 * s, -1)), max_n)


def series_p(max_n: int) -> list[int]:
    """p: ordinary partitions, 1 / f1."""
    return eta_quotient({1: -1}, max_n)


def series_overpartitions(max_n: int) -> list[int]:
    """The overpartition function, f2 / f1^2."""
    return eta_quotient({2: 1, 1: -2}, max_n)


def series_c(s: int, t: int, max_n: int) -> list[int]:
    """C_{s,t}: the b'_s series times f_s f_t / (f1 f_lcm(s,t))."""
    _require_nst(max_n, s, t)
    return eta_quotient(
        _exponents((2, 1), (s, 2), (t, 1), (1, -2), (2 * s, -1), (lcm(s, t), -1)), max_n
    )


# --------------------------------------------------------------------------------------
# Single values
# --------------------------------------------------------------------------------------


def rd(n: int, s: int, t: int, method: Method = "series") -> int:
    """RD_{s,t}(n).

    ``method`` selects equation (1.2) (``"series"``), the product form (``"product"``),
    equation (2.1) (``"theta"``) or explicit listing (``"enumerate"``, small ``n`` only).
    """
    if method == "series":
        return series_rd(s, t, n)[n]
    if method == "product":
        return series_rd_weighted(s, t, n)[n]
    if method == "theta":
        return series_rd_theta(s, t, n)[n]
    if method == "enumerate":
        return count(rd_overpartitions(n, s, t))
    raise ValueError(f"unknown method {method!r}")


def a_count(n: int, s: int) -> int:
    """A_s(n)."""
    return series_a(s, n)[n]


def r_star_count(n: int, ell: int) -> int:
    """R*_l(n)."""
    return series_r_star(ell, n)[n]


def b_count(n: int, s: int) -> int:
    """b_s(n)."""
    return series_b(s, n)[n]


def b_prime_count(n: int, s: int) -> int:
    """b'_s(n)."""
    return series_b_prime(s, n)[n]


def p_count(n: int) -> int:
    """p(n)."""
    return series_p(n)[n]


def overpartition_count(n: int) -> int:
    """Number of overpartitions of ``n``."""
    return series_overpartitions(n)[n]


def c_count(n: int, s: int, t: int) -> int:
    """Size of C_{s,t}(n)."""
    return series_c(s, t, n)[n]


def signed_sum_ov(n: int, s: int, t: int) -> int:
    """Sum of (-1)^ov(pi) over the overpartitions counted by RD_{s,t}(n), by enumeration."""
    return sum(-1 if pi.ov % 2 else 1 for pi in rd_overpartitions(n, s, t))


def signed_sum_nov(n: int, s: int, t: int) -> int:
    """Sum of (-1)^nov(pi) over the overpartitions counted by RD_{s,t}(n), by enumeration."""
    return sum(-1 if pi.nov % 2 else 1 for pi in rd_overpartitions(n, s, t))
