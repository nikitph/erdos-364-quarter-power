# Gaps between powerful numbers

Two drafts on the statistics of clusters of powerful numbers, with the code that
verifies every numerical claim in them.

A positive integer is *powerful* if every prime dividing it divides it at least twice.
Equivalently it is `a^2 b^3` with `b` squarefree, so in the square-root coordinate the
powerful numbers are a union of disjoint arithmetic progressions `b^(3/2) N`, each of
spacing at least one. Everything here follows from that.

## Papers

**`papers/small-gaps-powerful-numbers.pdf`** (13pp) — a counting law for clusters of `k`
consecutive powerful numbers inside a window of width `h` in the square-root coordinate,
uniform in a range of `h` shrinking like a fixed power of the sampling height. The leading
constant is `k·e_k`, an elementary symmetric function of the progression densities
`b^(-3/2)`; the interior shape of a cluster is uniform and independent of its labels, and
stays exactly uniform at every fixed width. Read as a point process, the roots of the
powerful numbers have markedly sub-Poissonian `k`-point correlations.

**`papers/quarter-power-ceiling.pdf`** (3pp) — a short note. Dirichlet's simultaneous
approximation theorem produces infinitely many triples of powerful numbers of span
`O(x^(1/4))`, so the exponent `c` in Erdős's spacing conjecture `u_{j+2} - u_j > u_j^c`
([Erdős problem 364](https://www.erdosproblems.com/364)) satisfies `c <= 1/4`. The argument
is elementary and effective; it prints the triples.

## Status

Both are drafts. Neither has had independent review or formal verification, and both were
prepared with substantial machine assistance. Two questions are explicitly open:

- **Novelty of the quarter-power bound.** It is a pigeonhole argument and may well be
  folklore. It is not recorded at erdosproblems.com/364 or on MathWorld, but Guy's
  *Unsolved Problems in Number Theory* §B16 (pp. 67–73) has not been checked directly.
- **Attribution in §5 of the main paper.** The fixed-width law generalises Narumi and
  Tachiya, [arXiv:2512.07438](https://arxiv.org/abs/2512.07438), whose paper has been read
  only via its abstract and theorem list. The attribution there is approximate and needs a
  close reading.

Corrections and prior references are welcome via issues.

## Verification

Every number in both papers is reproduced by the code in `code/`, from an implementation
independent of the one used while drafting. Span tests are exact in 128-bit integer
arithmetic — for `A < B` and `h = r/D`, accept when `D²(B−A) − r² <= 0` or
`(D²(B−A) − r²)² <= 4D²r²A` — so no floating point enters the counts.

```sh
g++ -O2 -march=native -o enumerate code/enumerate_triples.cpp
./enumerate 10000000          # ~2s, 21,691,967 starts in [10^14, 4·10^14)

g++ -O2 -march=native -o minspan code/min_span.cpp
./minspan 10000000            # smallest consecutive-triple span

pip install mpmath
python3 code/constants.py          # zeta constants, e_j, R_k(h)
python3 code/residuals.py          # finite-size residuals, T^(-1/3) scaling
python3 code/poisson_comparison.py # k-point correlations vs Poisson
python3 code/dirichlet_examples.py # explicit quarter-power triples
```

Selected outputs, all reproduced exactly:

| quantity | value |
|---|---|
| powerful numbers in `[10^14, 4·10^14)` | 21,691,967 |
| triples with root span ≤ 0.02 at `T = 10^7` | 9,220 |
| triples with root span ≤ 0.60 at `T = 10^7` | 5,329,647 |
| leading coefficient `3e₃` | 2.333009145918… |
| smallest consecutive-triple span in `[10^14, 4·10^14)` | 4,983 (vs `x^(1/4)` = 4,052) |

The enumerator is cross-checked at `T = 100` against direct prime factorisation of every
integer in the range, which also confirms uniqueness of the `a²b³` decomposition.

## Licence

Papers CC BY 4.0; code MIT.
