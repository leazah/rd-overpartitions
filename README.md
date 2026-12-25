# rd-overpartitions

Exact, dependency-free Python computations reproducing the results of

> Anjelin Mariya Johnson and S. N. Fathima, *Refining Simultaneously s-Regular and t-Distinct
> Overpartitions by Properties of Nonoverlined Parts*, arXiv:2612.39548v1 [math.CO],
> 23 December 2026.

An overpartition of n is a partition of n in which the first occurrence of each part size may be
overlined. The paper studies RD_{s,t}(n), the number of overpartitions of n in which no part is
divisible by s and the non-overlined copies of each part size appear fewer than t times. Its
generating function is

    sum RD_{s,t}(n) q^n = f2 f_s^2 f_t / (f1^2 f_{2s} f_{st}),    f_m = (q^m; q^m)_infinity.

The package lists these overpartitions, computes RD_{s,t}(n) in several independent ways,
implements the explicit maps used in the proofs, and checks each stated result on a finite range.
All arithmetic uses Python integers.

## Installation

Python 3.10 or later is required. From a checkout of this repository:

```
pip install .
```

For development (pytest, ruff, mypy): `pip install -e ".[dev]"`.

## Command line

The command is `rd-overpartitions`; `python -m rd_overpartitions` is equivalent. Every subcommand
accepts `--json`.

| Command | Output |
| --- | --- |
| `count N --s S --t T` | RD_{S,T}(N) |
| `list N --s S --t T` | the overpartitions counted by RD_{S,T}(N) |
| `table --max-n N --s-max S --t-max T` | RD_{s,t}(n) for 2 <= s <= S, 2 <= t <= T, 0 <= n <= N |
| `series --s S --t T --max-n N` | coefficients of the generating function, one `n value` pair per line |
| `bijection N --s S --t T` | the correspondence of Theorem 3.2, with every merge (needs gcd(S, T) = 1) |
| `reproduce` | verify the results listed below |

**Notation.** A trailing `*` marks an overlined part, so `2*+1` means 2-bar + 1. The empty
overpartition of 0 is printed as `(empty)`.

```
$ rd-overpartitions count 200 --s 3 --t 3
428595327568

$ rd-overpartitions list 3 --s 3 --t 3
2+1
2+1*
1*+1+1
2*+1
2*+1*

$ rd-overpartitions bijection 4 --s 3 --t 2
C_{3,2}(4) -> RD_{3,2}(4)
  1+1+1+1 -> 2+1+1 -> 2+2 -> 4
  1*+1+1+1 -> 2+1*+1
  2*+1+1 -> 2*+2
  2*+1*+1  (no step)
  4*  (no step)
5 pairs
```

**Exit codes.** 0 on success, 1 if a `reproduce` check fails, 2 on invalid input. The program
requires n >= 0 and s, t >= 2, the range assumed by the theorems.

## Python

```python
from rd_overpartitions import rd, rd_overpartitions, series_rd

rd(3, 3, 3)  # 5, arguments are n, s, t
rd(17, 4, 3, method="enumerate")  # same value as the default, by listing
[str(pi) for pi in rd_overpartitions(3, 3, 3)]
series_rd(3, 3, 10)  # coefficients of q^0, ..., q^10
```

An overpartition is a named pair `(overlined, nonoverlined)` of decreasing tuples. The other
counting functions are in `rd_overpartitions.core` and the maps in `rd_overpartitions.bijections`.

## Reproduced results

`rd-overpartitions reproduce` runs 21 checks. "Listed" means that the objects are enumerated from
their definitions; "series" means that coefficients of generating functions are compared.

| Check | Result | Range |
| --- | --- | --- |
| 1 | RD_{3,3}(3) = 5 and the five overpartitions | exact example |
| 2 | generating function (1.2) = product form = enumeration | listed n <= 40, series n <= 200 |
| 3 | Lemma 2.1 and the form (2.1) with phi(-q) | series n <= 200 |
| 4 | Theorem 3.1, weights 2^d and the explicit map | identity n <= 40, map n <= 14 |
| 5a | Theorem 3.2, C_{s,t}(n) = RD_{s,t}(n) for gcd(s,t) = 1 | listed n <= 24, series n <= 200, bijection n <= 14 |
| 5b | Theorem 3.2, chain from (5, 1^7) and the C_{3,2}(4) table | exact examples |
| 6 | Theorem 3.3, convolution for A_s(n) | series n <= 200, bijection n <= 14 |
| 7 | Theorem 3.4, counting statement | listed n <= 24 |
| 8 | Theorem 3.5, convolution for R*_t(n) | series n <= 200, bijections n <= 14 |
| 9a | Theorem 3.6, both signed identities | listed n <= 24, series n <= 120 |
| 9b | Theorem 3.6, the involution omega and its fixed points | listed n <= 24 |
| 10i | Corollary 3.7 (i) | listed n <= 24 |
| 10ii | Corollary 3.7 (ii) | listed n <= 24, series n <= 200 |
| 10iii | Corollary 3.7 (iii) | all n < st for s <= 16, t <= 6; listed n <= 14 |
| 11 | Theorem 3.8, count and explicit map | listed sn <= 36 |
| 12 | Theorem 3.9, both bounds | series 1 <= n <= 200, s, t <= 8 |
| 13i, 13ii | Theorem 4.1 (i), (ii) | arguments of RD up to 600, s, t <= 8 |
| 13iii | Theorem 4.1 (iii), prime powers 5, 25, 7, 49, 11 | arguments up to 600, t <= 5 |
| 13iv, 13v | Corollary 4.2 (i), (ii) | arguments up to 600, t <= 8 |

Unless stated otherwise the pairs (s,t) are (2,2), (2,3), (3,2), (3,3), (2,4), (4,2), (3,4), (4,3),
(4,6), (5,2), (6,4). Check 5a uses the coprime ones together with (2,5) and (7,3). The program
prints the exact range used by each check.

## Limitations

- These are finite verifications, not proofs. A passing check says nothing about values outside
  the ranges above, and the combinatorial proofs themselves are not formalised.
- Theorem 3.4 relies on a bijection kappa due to Keith that the paper cites without describing.
  It is not implemented; only the equality of the two counts is checked.
- The paper writes both the partition function and the overpartition function with the letter p,
  distinguished only by a bar that is lost in plain-text versions. The upper bound of Theorem 3.9
  is read here as the number of overpartitions. With ordinary partitions it would be false:
  RD_{3,3}(1) = 2, whereas there is one partition of 1.
- The paper leaves omega (Theorem 3.6) undefined when every part size occurs exactly t times.
  Here such overpartitions are returned unchanged.
- The sequence of merges shown for Theorem 3.2 always acts on the smallest repeated part, as in the
  paper's examples. The final result does not depend on this choice.
- Listing grows quickly with n. Use `count` or `series`, which rely on the generating function, for
  large n.

## Development

```
pytest -W error
ruff check .
ruff format --check .
mypy --strict src
python -m rd_overpartitions reproduce
```

## AI Generation Disclosure

Implemented with AI assistance using Claude Opus 5.6 (high effort). A cross-review by Grok 4.7 was
attempted (high reasoning effort, then medium reasoning effort) but returned no verdict, so the code
and the reproduced statements were checked by hand against the paper instead.

## License

MIT, see [LICENSE](LICENSE).
