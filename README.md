# Crack 128 Big Numbers — Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/iosai2035/crack-128-factorer-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/iosai2035/crack-128-factorer-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A deterministic, standard-library-only Python program that factorises up
to 128 integers (each `2 ≤ X < 2^62`) into their prime factors, tuned for
least CPU time under a 0.75 s per-test cap including interpreter startup.

## Interface

Run as:

```
python3 -P -s main.py
```

The program reads the single file in `/input/` (`<id>.in`: first line `N`,
then `N` integers) and writes `/output/<id>.out` with one line per input —
its prime factors in non-decreasing order, space-separated, with
multiplicity. Output is byte-for-byte deterministic across runs: there is
no randomness anywhere in the pipeline.

## Approach

Each number passes through four stages, cheapest first:

1. **Powers of two** are stripped in a single step using the low bit
   (`n & -n`), so smooth inputs like `2^61` cost O(1) divisions.
2. **Grouped trial division** by every odd prime below 1000, gated by a
   single gcd against their full product (a 1379-bit primorial): if
   that gcd is 1, no small prime divides `n` and the stage costs one
   C-level call (measured ~1.2 µs, versus ~8.2 µs to scan all groups
   and ~8.6 µs for a plain Python trial-division loop over the 167
   primes). Only on a hit are the 24 prime groups — each stored with
   its product (< 2^62) — scanned by gcd, and only hitting groups
   prime by prime. This matters because most inputs are prime or have
   a large prime cofactor, where trial division is otherwise pure
   waste.
3. **Primality and squares.** After stage 2 the cofactor has no prime
   factor below 1000, so below `1000^2` it is necessarily prime. Larger
   cofactors get a perfect-square check via `isqrt` (prime squares
   `p^2` with `p > 2^28` would otherwise be the slowest Pollard case)
   and a deterministic Miller–Rabin test: Sinclair's seven bases
   `(2, 325, 9375, 28178, 450775, 9780504, 1795265022)`, exact for all
   `n < 2^64`, with the proven `{2, 7, 61}` set used below
   4,759,123,141. Strong pseudoprimes to small base sets and Carmichael
   numbers are therefore classified correctly.
4. **Pollard's rho, Brent's variant**, splits genuine composites: one
   polynomial evaluation `y ← y² + c (mod n)` per step, differences
   accumulated into a single running product, one gcd per batch of 128
   steps, and a step-by-step replay of the batch if the batch gcd
   collapses to `n`. The constant follows the fixed sequence
   `c = 1, 2, 3, …` (retrying only on the rare total collapse), which
   keeps the program deterministic. Expected work is `O(√p)` modular
   multiplications for smallest prime factor `p`. The two hot loops
   are unrolled by four, and the batch product is reduced mod `n`
   only once per group of four steps (it stays below ~2^310), which
   measured ~10% faster than the plain loop; batch sizes 64/256/512
   and unroll factors 2/3/6/8 were all within noise of, or slower
   than, the chosen 128/4 combination. Extending trial division past
   1000 via a larger primorial gate was rejected: the gate gcd grows
   linearly with the primorial size (~4.6 µs at bound 5000, ~8.7 µs
   at 10000) while Pollard already finds factors in that range in a
   few dozen steps.

Repeated inputs are served from a cache. Imports are minimal
(`math`, `os`), input is parsed from raw bytes in one split, and the
output is written as a single joined string.

## Complexity

For an input whose smallest prime factor is `p` (after removing factors
below 1000), factoring costs `O(√p)` modular multiplications plus a
constant number of gcd and modular-exponentiation calls. Primes cost
seven C-level modular exponentiations; the hardest admitted inputs —
semiprimes with both factors near `2^31` — need on the order of
`2^15.5` rho steps each.

## Verification

- All four kit examples (`ex1-brief`, `ex2-edges`, `p1-practice`,
  `p2-full`) reproduced byte-exactly.
- Randomised cross-checks against a slow trial-division oracle over
  random composites, primes, prime powers, smooth numbers and known
  pseudoprimes (2047, 3215031751, 561, …), including `2^61 − 1`,
  `2^62 − 57` and `2^62 − 1 = 3 × 715827883 × 2147483647`.
- Timings measured locally on a slow, shared 1.5-CPU VM (null Python
  startup alone measured ~34 ms best-case there, so absolute numbers
  are pessimistic versus a grader); every example runs far inside
  the 0.75 s cap including Python startup:

  | Case | N | Factor CPU (in-process, best) | Subprocess wall (best of 9) |
  | --- | ---: | ---: | ---: |
  | `ex1-brief` | 3 | 17 ms | 91 ms |
  | `ex2-edges` | 15 | 59 ms | 126 ms |
  | `p1-practice` | 89 | 62 ms | 150 ms |
  | `p2-full` | 128 | 53 ms | 154 ms |
  | Synthetic hard: 5 semiprimes (both factors ~2^31) + 123 primes ~2^62 | 128 | 167 ms | ~328 ms |

  Repeated runs of every example produced identical output bytes.

## Licence

MIT — see `LICENSE`.
