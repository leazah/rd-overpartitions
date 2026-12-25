"""Exact verification of the results of arXiv:2612.39548v1 on finite ranges.

Each check compares independently computed integers or sets of overpartitions. A check
passes only if every comparison it makes is an exact equality (or, for Theorem 3.9, the
stated inequality).
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from functools import partial
from math import gcd
from typing import TypeVar

from . import bijections as bij
from . import core
from .core import Overpartition, Partition

A = TypeVar("A")
B = TypeVar("B")

#: Parameter pairs, including non-coprime ones and both s < t and s > t.
PAIRS = ((2, 2), (2, 3), (3, 2), (3, 3), (2, 4), (4, 2), (3, 4), (4, 3), (4, 6), (5, 2), (6, 4))
COPRIME_PAIRS = (*(pair for pair in PAIRS if gcd(*pair) == 1), (2, 5), (7, 3))

ENUM_MAX_N = 40  # listing every overpartition counted by RD_{s,t}(n)
SMALL_ENUM_MAX_N = 24  # listing larger families, or several families at once
BIJECTION_MAX_N = 14  # materialising both sides of a bijection
SERIES_MAX_N = 200  # comparisons between generating functions
CONGRUENCE_MAX_N = 600  # arguments of RD_{s,t} in Section 4
MAX_REPORTED_FAILURES = 5


@dataclass(frozen=True)
class CheckResult:
    """Outcome of one named check."""

    key: str
    name: str
    passed: bool
    comparisons: int
    detail: str
    failures: tuple[str, ...] = ()


@dataclass
class Tally:
    """Collects exact comparisons and describes the ones that fail."""

    comparisons: int = 0
    failures: list[str] = field(default_factory=list)

    def true(self, condition: bool, label: str) -> bool:
        """Record one comparison."""
        self.comparisons += 1
        if not condition:
            self.failures.append(label)
        return condition

    def equal(self, got: object, expected: object, label: str) -> bool:
        """Record an equality test."""
        ok = got == expected
        return self.true(ok, label if ok else f"{label}: got {got}, expected {expected}")

    def bijection(
        self,
        source: Iterable[A],
        target: Iterable[B],
        forward: Callable[[A], B],
        backward: Callable[[B], A],
        label: str,
    ) -> None:
        """Check that forward/backward are mutually inverse maps between two finite sets."""
        domain, codomain = list(source), list(target)
        images = [forward(x) for x in domain]
        self.true(len(set(domain)) == len(domain), f"{label}: source listed with repeats")
        self.true(len(set(codomain)) == len(codomain), f"{label}: target listed with repeats")
        self.true(len(set(images)) == len(images), f"{label}: not injective")
        if not self.true(set(images) <= set(codomain), f"{label}: image leaves the target"):
            return
        self.true(set(images) == set(codomain), f"{label}: not surjective")
        self.true(
            all(backward(y) == x for x, y in zip(domain, images, strict=True)),
            f"{label}: backward after forward is not the identity",
        )
        self.true(
            all(forward(backward(y)) == y for y in codomain),
            f"{label}: forward after backward is not the identity",
        )


def _sign(k: int) -> int:
    return -1 if k % 2 else 1


def _pairs_text(pairs: Iterable[tuple[int, int]] = PAIRS) -> str:
    return "(s,t) in " + " ".join(f"({s},{t})" for s, t in pairs)


# --------------------------------------------------------------------------------------
# Introduction and Section 2
# --------------------------------------------------------------------------------------


def check_example(tally: Tally) -> str:
    expected = {
        Overpartition((), (2, 1)),
        Overpartition((2,), (1,)),
        Overpartition((1,), (2,)),
        Overpartition((2, 1), ()),
        Overpartition((1,), (1, 1)),
    }
    listed = list(core.rd_overpartitions(3, 3, 3))
    tally.equal(len(listed), 5, "number listed")
    tally.equal(set(listed), expected, "listed overpartitions")
    tally.equal(core.rd(3, 3, 3), 5, "coefficient of (1.2)")
    return "RD_{3,3}(3) = 5: " + ", ".join(str(pi) for pi in listed)


def check_generating_function(tally: Tally) -> str:
    for s, t in PAIRS:
        coeffs = core.series_rd(s, t, SERIES_MAX_N)
        product_form = core.series_rd_weighted(s, t, SERIES_MAX_N)
        for n in range(SERIES_MAX_N + 1):
            tally.equal(coeffs[n], product_form[n], f"product form s={s} t={t} n={n}")
        for n in range(ENUM_MAX_N + 1):
            listed = core.count(core.rd_overpartitions(n, s, t))
            tally.equal(coeffs[n], listed, f"enumeration s={s} t={t} n={n}")
    return f"enumeration n <= {ENUM_MAX_N}, product form n <= {SERIES_MAX_N}; {_pairs_text()}"


def check_theta_form(tally: Tally) -> str:
    phi = core.phi_minus(SERIES_MAX_N)
    quotient = core.eta_quotient({1: 2, 2: -1}, SERIES_MAX_N)
    tally.equal(quotient, phi, "Lemma 2.1")
    for s, t in PAIRS:
        coeffs = core.series_rd(s, t, SERIES_MAX_N)
        theta = core.series_rd_theta(s, t, SERIES_MAX_N)
        for n in range(SERIES_MAX_N + 1):
            tally.equal(theta[n], coeffs[n], f"(2.1) s={s} t={t} n={n}")
    return f"Lemma 2.1 and (2.1) for n <= {SERIES_MAX_N}; {_pairs_text()}"


# --------------------------------------------------------------------------------------
# Section 3
# --------------------------------------------------------------------------------------


def check_theorem_3_1(tally: Tally) -> str:
    for s, t in PAIRS:
        coeffs = core.series_rd(s, t, ENUM_MAX_N)
        for n in range(ENUM_MAX_N + 1):
            weighted = sum(
                2 ** bij.d_statistic(lam, t) for lam in core.ordinary_rd_partitions(n, s, t + 1)
            )
            tally.equal(weighted, coeffs[n], f"weighted sum s={s} t={t} n={n}")
        for n in range(BIJECTION_MAX_N + 1):
            where = f"s={s} t={t} n={n}"
            produced: list[Overpartition] = []
            for lam in core.ordinary_rd_partitions(n, s, t + 1):
                fibre = list(bij.overline_choices(lam, t))
                tally.equal(len(fibre), 2 ** bij.d_statistic(lam, t), f"fibre of {lam} {where}")
                tally.true(
                    all(bij.strip_overlines(pi) == lam for pi in fibre),
                    f"stripping overlines does not return {lam} {where}",
                )
                produced.extend(fibre)
            tally.true(len(set(produced)) == len(produced), f"fibres overlap {where}")
            tally.equal(set(produced), set(core.rd_overpartitions(n, s, t)), f"union {where}")
    return f"identity n <= {ENUM_MAX_N}, explicit map n <= {BIJECTION_MAX_N}; {_pairs_text()}"


def check_theorem_3_2(tally: Tally) -> str:
    for s, t in COPRIME_PAIRS:
        coeffs = core.series_rd(s, t, SERIES_MAX_N)
        tally.equal(core.series_c(s, t, SERIES_MAX_N), coeffs, f"series s={s} t={t}")
        for n in range(SMALL_ENUM_MAX_N + 1):
            listed = core.count(core.c_overpartitions(n, s, t))
            tally.equal(listed, coeffs[n], f"|C| s={s} t={t} n={n}")

        for n in range(BIJECTION_MAX_N + 1):
            tally.bijection(
                core.c_overpartitions(n, s, t),
                core.rd_overpartitions(n, s, t),
                partial(bij.merge, s=s, t=t),
                partial(bij.split, s=s, t=t),
                f"s={s} t={t} n={n}",
            )
    return (
        f"counts by listing n <= {SMALL_ENUM_MAX_N}, series n <= {SERIES_MAX_N}, "
        f"bijection n <= {BIJECTION_MAX_N}; {_pairs_text(COPRIME_PAIRS)}"
    )


def check_theorem_3_2_examples(tally: Tally) -> str:
    chain = [
        Overpartition((), parts)
        for parts in (
            (5, 1, 1, 1, 1, 1, 1, 1),
            (5, 2, 1, 1, 1, 1, 1),
            (5, 2, 2, 1, 1, 1),
            (5, 2, 2, 2, 1),
            (5, 4, 2, 1),
        )
    ]
    tally.equal(bij.merge_steps(chain[0], 3, 2), chain, "merging chain")
    tally.equal(bij.split_steps(chain[-1], 3, 2), chain[::-1], "splitting chain")

    # The table for C_{3,2}(4) <-> RD_{3,2}(4); intermediate steps included.
    rows: tuple[tuple[Partition, tuple[Partition, ...]], ...] = (
        # (overlined parts, successive non-overlined parts)
        ((), ((1, 1, 1, 1), (2, 1, 1), (2, 2), (4,))),
        ((1,), ((1, 1, 1), (2, 1))),
        ((2,), ((1, 1), (2,))),
        ((2, 1), ((1,),)),
        ((4,), ((),)),
    )
    table = [[Overpartition(overlined, rest) for rest in steps] for overlined, steps in rows]
    sources = list(core.c_overpartitions(4, 3, 2))
    targets = list(core.rd_overpartitions(4, 3, 2))
    tally.equal(len(sources), 5, "|C_{3,2}(4)|")
    tally.equal(len(targets), 5, "|RD_{3,2}(4)|")
    tally.equal({row[0] for row in table}, set(sources), "left column")
    tally.equal({row[-1] for row in table}, set(targets), "right column")
    for row in table:
        tally.equal(bij.merge_steps(row[0], 3, 2), row, f"row starting at {row[0]}")
    return "chain " + " -> ".join(str(pi) for pi in chain) + "; 5-row table for n = 4"


def _insert_groups(pair: tuple[Overpartition, Partition], t: int) -> Overpartition:
    return bij.insert_groups(*pair, t)


def check_theorem_3_3(tally: Tally) -> str:
    for s, t in PAIRS:
        rd_series = core.series_rd(s, t, SERIES_MAX_N)
        a_series = core.series_a(s, SERIES_MAX_N)
        b_series = core.series_b(s, SERIES_MAX_N)
        for n in range(SERIES_MAX_N + 1):
            total = sum(b_series[m] * rd_series[n - t * m] for m in range(n // t + 1))
            tally.equal(total, a_series[n], f"convolution s={s} t={t} n={n}")
        for n in range(BIJECTION_MAX_N + 1):
            tally.bijection(
                core.s_regular_overpartitions(n, s),
                (
                    (sigma, mu)
                    for m in range(n // t + 1)
                    for sigma in core.rd_overpartitions(n - t * m, s, t)
                    for mu in core.regular_partitions(m, s)
                ),
                partial(bij.extract_groups, t=t),
                partial(_insert_groups, t=t),
                f"s={s} t={t} n={n}",
            )
    return f"identity n <= {SERIES_MAX_N}, bijection n <= {BIJECTION_MAX_N}; {_pairs_text()}"


def check_theorem_3_4(tally: Tally) -> str:
    for s, t in PAIRS:
        for n in range(SMALL_ENUM_MAX_N + 1):
            tally.equal(
                core.count(core.swapped_overpartitions(n, s, t)),
                core.count(core.rd_overpartitions(n, s, t)),
                f"s={s} t={t} n={n}",
            )
    return (
        f"both sides listed for n <= {SMALL_ENUM_MAX_N} (count only, kappa not implemented); "
        f"{_pairs_text()}"
    )


def _glaisher_merge(pi: Overpartition, t: int) -> Overpartition:
    return bij.glaisher_merge_steps(pi, t)[-1]


def _glaisher_split(pi: Overpartition, t: int) -> Overpartition:
    return bij.glaisher_split_steps(pi, t)[-1]


def _join_multiples(pair: tuple[Overpartition, Overpartition], s: int) -> Overpartition:
    return bij.join_multiples(*pair, s)


def check_theorem_3_5(tally: Tally) -> str:
    for t in sorted({t for _, t in PAIRS}):
        for n in range(BIJECTION_MAX_N + 1):
            tally.bijection(
                core.r_star_overpartitions(n, t),
                core.d_overpartitions(n, t),
                partial(_glaisher_merge, t=t),
                partial(_glaisher_split, t=t),
                f"R*_t(n) = |D_t(n)| t={t} n={n}",
            )
    for s, t in PAIRS:
        rd_series = core.series_rd(s, t, SERIES_MAX_N)
        r_star = core.series_r_star(t, SERIES_MAX_N)
        for n in range(SERIES_MAX_N + 1):
            total = sum(r_star[k] * rd_series[n - s * k] for k in range(n // s + 1))
            tally.equal(total, r_star[n], f"convolution s={s} t={t} n={n}")
        for n in range(BIJECTION_MAX_N + 1):
            tally.bijection(
                core.d_overpartitions(n, t),
                (
                    (pi1, pi2)
                    for k in range(n // s + 1)
                    for pi1 in core.d_overpartitions(k, t)
                    for pi2 in core.rd_overpartitions(n - s * k, s, t)
                ),
                partial(bij.split_multiples, s=s),
                partial(_join_multiples, s=s),
                f"s={s} t={t} n={n}",
            )
    return f"identity n <= {SERIES_MAX_N}, bijections n <= {BIJECTION_MAX_N}; {_pairs_text()}"


#: Lists the distinct s-regular partitions of n/t, so n/t is at most 60.
THEOREM_3_6_MAX_N = 120


def check_theorem_3_6_identities(tally: Tally) -> str:
    for s, t in PAIRS:
        ov_series = core.series_rd_weighted(s, t, THEOREM_3_6_MAX_N, x=-1)
        nov_series = core.series_rd_weighted(s, t, THEOREM_3_6_MAX_N, y=-1)
        for n in range(THEOREM_3_6_MAX_N + 1):
            ov_sum = nov_sum = 0
            if n % t == 0:
                for mu in core.regular_distinct_partitions(n // t, s):
                    ov_sum += _sign(len(mu))
                    nov_sum += _sign((t - 1) * len(mu))
            tally.equal(ov_series[n], ov_sum, f"ov s={s} t={t} n={n}")
            tally.equal(nov_series[n], nov_sum, f"nov s={s} t={t} n={n}")
            if n <= SMALL_ENUM_MAX_N:
                tally.equal(core.signed_sum_ov(n, s, t), ov_sum, f"listed ov s={s} t={t} n={n}")
                tally.equal(core.signed_sum_nov(n, s, t), nov_sum, f"listed nov s={s} t={t} n={n}")
    return (
        f"left side listed n <= {SMALL_ENUM_MAX_N}, via Remark 3.1 n <= {THEOREM_3_6_MAX_N}; "
        f"{_pairs_text()}"
    )


def check_theorem_3_6_involution(tally: Tally) -> str:
    for s, t in PAIRS:
        for n in range(SMALL_ENUM_MAX_N + 1):
            where = f"s={s} t={t} n={n}"
            fixed: list[Overpartition] = []
            for pi in core.rd_overpartitions(n, s, t):
                image = bij.omega(pi, t)
                if bij.is_omega_fixed(pi, t):
                    fixed.append(pi)
                    tally.equal(image, pi, f"fixed point {where}")
                    continue
                tally.true(
                    core.is_rd_overpartition(image, s, t)
                    and image.weight == n
                    and bij.omega(image, t) == pi
                    and abs(image.ov - pi.ov) == 1
                    and abs(image.nov - pi.nov) == 1,
                    f"omega fails at {pi} {where}",
                )
            mus = core.regular_distinct_partitions(n // t, s) if n % t == 0 else iter(())
            tally.bijection(
                fixed,
                mus,
                partial(bij.collapse_blocks, t=t),
                partial(bij.expand_blocks, t=t),
                f"fixed points {where}",
            )
            tally.true(
                all(
                    pi.ov == len(bij.collapse_blocks(pi, t)) and pi.nov == (t - 1) * pi.ov
                    for pi in fixed
                ),
                f"ov, nov of fixed points {where}",
            )
    return f"omega and its fixed points for n <= {SMALL_ENUM_MAX_N}; {_pairs_text()}"


def check_corollary_3_7_i(tally: Tally) -> str:
    for s, t in PAIRS:
        for n in range(SMALL_ENUM_MAX_N + 1):
            if n % t:
                parities = [pi.ov % 2 for pi in core.rd_overpartitions(n, s, t)]
                tally.equal(2 * parities.count(0), len(parities), f"s={s} t={t} n={n}")
    return f"all n <= {SMALL_ENUM_MAX_N} with t not dividing n; {_pairs_text()}"


def check_corollary_3_7_ii(tally: Tally) -> str:
    pairs = tuple((s, t) for s in range(2, 7) for t in (3, 5, 7))
    for s, t in pairs:
        b_prime = core.series_b_prime(s, SERIES_MAX_N)
        nov_series = core.series_rd_weighted(s, t, SERIES_MAX_N, y=-1)
        for n in range(SERIES_MAX_N + 1):
            expected = 0 if n % t else b_prime[n // t]
            tally.equal(nov_series[n], expected, f"s={s} t={t} n={n}")
            if n <= SMALL_ENUM_MAX_N:
                tally.equal(core.signed_sum_nov(n, s, t), expected, f"listed s={s} t={t} n={n}")
    return (
        f"s = 2..6, t = 3, 5, 7; listed n <= {SMALL_ENUM_MAX_N}, via Remark 3.1 n <= {SERIES_MAX_N}"
    )


def check_corollary_3_7_iii(tally: Tally) -> str:
    for s in range(2, 17):
        for t in range(2, 7):
            limit = s * t - 1
            expected = [0] * (limit + 1)
            for k in range(s + 1):
                for m in {k * (3 * k - 1) // 2, k * (3 * k + 1) // 2}:
                    if t * m <= limit:
                        expected[t * m] = _sign(k)
            series = core.series_rd_weighted(s, t, limit, x=-1)
            for n in range(limit + 1):
                tally.equal(series[n], expected[n], f"s={s} t={t} n={n}")
                if n <= BIJECTION_MAX_N:
                    listed = core.signed_sum_ov(n, s, t)
                    tally.equal(listed, expected[n], f"listed s={s} t={t} n={n}")
    return f"all n < st for s = 2..16, t = 2..6; listed for n <= {BIJECTION_MAX_N}"


#: Theorem 3.8 filters all partitions of s*n, so s*n is what has to stay small.
THEOREM_3_8_MAX_SN = 36


def check_theorem_3_8(tally: Tally) -> str:
    for s, t in PAIRS:
        for n in range(THEOREM_3_8_MAX_SN // s + 1):
            targets = list(core.e_partitions(n, s, t))
            tally.equal(len(targets), core.rd(n, s, t), f"count s={s} t={t} n={n}")
            tally.bijection(
                core.rd_overpartitions(n, s, t),
                targets,
                partial(bij.to_partition_of_sn, s=s, t=t),
                partial(bij.from_partition_of_sn, s=s, t=t),
                f"s={s} t={t} n={n}",
            )
    return f"count and bijection for sn <= {THEOREM_3_8_MAX_SN}; {_pairs_text()}"


def check_theorem_3_9(tally: Tally) -> str:
    upper = core.series_overpartitions(SERIES_MAX_N)
    for n in range(BIJECTION_MAX_N + 1):
        tally.equal(core.count(core.overpartitions(n)), upper[n], f"overpartitions of {n}")
    for s in range(2, 9):
        lower = core.series_b_prime(s, SERIES_MAX_N)
        for t in range(2, 9):
            values = core.series_rd(s, t, SERIES_MAX_N)
            for n in range(1, SERIES_MAX_N + 1):
                tally.true(
                    2 * lower[n] <= values[n] <= upper[n],
                    f"s={s} t={t} n={n}: {2 * lower[n]} <= {values[n]} <= {upper[n]}",
                )
    return f"1 <= n <= {SERIES_MAX_N}, s, t = 2..8, upper bound = number of overpartitions"


# --------------------------------------------------------------------------------------
# Section 4
# --------------------------------------------------------------------------------------


def check_theorem_4_1_i(tally: Tally) -> str:
    for s in range(2, 9):
        for t in range(2, 9):
            values = core.series_rd(s, t, CONGRUENCE_MAX_N)
            for n in range(CONGRUENCE_MAX_N + 1):
                if n % t:
                    tally.equal(values[n] % 2, 0, f"parity of RD_{{{s},{t}}}({n})")
    return f"s, t = 2..8, arguments tn + r <= {CONGRUENCE_MAX_N}"


def check_theorem_4_1_ii(tally: Tally) -> str:
    for s in range(2, 9):
        b_prime = core.series_b_prime(s, CONGRUENCE_MAX_N)
        for t in range(2, 9):
            values = core.series_rd(s, t, CONGRUENCE_MAX_N)
            for n in range(CONGRUENCE_MAX_N // t + 1):
                tally.equal(values[t * n] % 2, b_prime[n] % 2, f"s={s} t={t} n={n}")
    return f"s, t = 2..8, arguments tn <= {CONGRUENCE_MAX_N}"


#: (s, p^a) with p >= 5 prime and p^a dividing s.
PRIME_POWER_CASES = ((5, 5), (10, 5), (25, 25), (50, 25), (7, 7), (14, 7), (49, 49), (11, 11))


def nonsquare_residues(modulus: int) -> list[int]:
    """Residues r modulo ``modulus`` for which 24r + 1 is not congruent to a square."""
    squares = {x * x % modulus for x in range(modulus)}
    return [r for r in range(modulus) if (24 * r + 1) % modulus not in squares]


def check_theorem_4_1_iii(tally: Tally) -> str:
    for s, modulus in PRIME_POWER_CASES:
        residues = nonsquare_residues(modulus)
        tally.true(bool(residues), f"no admissible residue modulo {modulus}")
        for t in range(2, 6):
            values = core.series_rd(s, t, CONGRUENCE_MAX_N)
            for r in residues:
                for argument in range(t * r, CONGRUENCE_MAX_N + 1, t * modulus):
                    label = f"RD_{{{s},{t}}}({argument}), r={r} mod {modulus}"
                    tally.equal(values[argument] % 2, 0, label)
    cases = " ".join(f"({s},{modulus})" for s, modulus in PRIME_POWER_CASES)
    return f"(s,p^a) in {cases}, t = 2..5, every admissible r, arguments <= {CONGRUENCE_MAX_N}"


def check_corollary_4_2_i(tally: Tally) -> str:
    p = core.series_p(CONGRUENCE_MAX_N)
    for t in range(2, 9):
        values = core.series_rd(2, t, CONGRUENCE_MAX_N)
        for n in range(1, CONGRUENCE_MAX_N // t + 1):
            tally.equal(values[t * n] % 2, p[n] % 2, f"t={t} n={n}")
    return f"t = 2..8, 1 <= n, tn <= {CONGRUENCE_MAX_N}"


def check_corollary_4_2_ii(tally: Tally) -> str:
    # Partitions into parts congruent to +-1 modulo 6, multiplying out 1/(1 - q^k).
    counts = [1] + [0] * CONGRUENCE_MAX_N
    for k in range(1, CONGRUENCE_MAX_N + 1):
        if k % 6 in (1, 5):
            for i in range(k, CONGRUENCE_MAX_N + 1):
                counts[i] += counts[i - k]
    for n in range(SMALL_ENUM_MAX_N + 1):
        listed = core.count(core.partitions(n, lambda k: k % 6 in (1, 5)))
        tally.equal(counts[n], listed, f"partitions of {n} into parts +-1 mod 6")
    for t in range(2, 9):
        values = core.series_rd(3, t, CONGRUENCE_MAX_N)
        for n in range(1, CONGRUENCE_MAX_N // t + 1):
            tally.equal(values[t * n] % 2, counts[n] % 2, f"t={t} n={n}")
    return f"t = 2..8, 1 <= n, tn <= {CONGRUENCE_MAX_N}"


# --------------------------------------------------------------------------------------
# Runner
# --------------------------------------------------------------------------------------

Check = Callable[[Tally], str]

CHECKS: tuple[tuple[str, str, Check], ...] = (
    ("1", "RD_{3,3}(3) = 5 and its five overpartitions", check_example),
    ("2", "Generating function (1.2), product form, enumeration", check_generating_function),
    ("3", "Lemma 2.1 and alternative form (2.1)", check_theta_form),
    ("4", "Theorem 3.1: weighted identity and explicit map", check_theorem_3_1),
    ("5a", "Theorem 3.2: C_{s,t}(n) = RD_{s,t}(n), bijection", check_theorem_3_2),
    ("5b", "Theorem 3.2: example chain and C_{3,2}(4) table", check_theorem_3_2_examples),
    ("6", "Theorem 3.3: convolution identity and bijection", check_theorem_3_3),
    ("7", "Theorem 3.4: counting statement", check_theorem_3_4),
    ("8", "Theorem 3.5: convolution identity and bijection", check_theorem_3_5),
    ("9a", "Theorem 3.6: both signed identities", check_theorem_3_6_identities),
    ("9b", "Theorem 3.6: involution omega", check_theorem_3_6_involution),
    ("10i", "Corollary 3.7 (i)", check_corollary_3_7_i),
    ("10ii", "Corollary 3.7 (ii)", check_corollary_3_7_ii),
    ("10iii", "Corollary 3.7 (iii)", check_corollary_3_7_iii),
    ("11", "Theorem 3.8: counting statement and explicit map", check_theorem_3_8),
    ("12", "Theorem 3.9: 2 b'_s(n) <= RD_{s,t}(n) <= overpartitions(n)", check_theorem_3_9),
    ("13i", "Theorem 4.1 (i)", check_theorem_4_1_i),
    ("13ii", "Theorem 4.1 (ii)", check_theorem_4_1_ii),
    ("13iii", "Theorem 4.1 (iii)", check_theorem_4_1_iii),
    ("13iv", "Corollary 4.2 (i)", check_corollary_4_2_i),
    ("13v", "Corollary 4.2 (ii)", check_corollary_4_2_ii),
)


def run_check(key: str, name: str, check: Check) -> CheckResult:
    """Run one check; an unexpected exception counts as a failure of that check."""
    tally = Tally()
    try:
        detail = check(tally)
    except Exception as error:  # keep going so that the other checks are still reported
        detail = "aborted"
        tally.failures.append(f"{type(error).__name__}: {error}")
    return CheckResult(
        key=key,
        name=name,
        passed=not tally.failures and tally.comparisons > 0,
        comparisons=tally.comparisons,
        detail=detail,
        failures=tuple(tally.failures[:MAX_REPORTED_FAILURES]),
    )


def run_all() -> list[CheckResult]:
    """Run every check in order."""
    return [run_check(key, name, check) for key, name, check in CHECKS]
