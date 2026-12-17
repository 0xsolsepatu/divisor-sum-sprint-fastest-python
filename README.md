# Divisor Sum Sprint: Fastest Python

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/0xsolsepatu/divisor-sum-sprint-fastest-python/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/0xsolsepatu/divisor-sum-sprint-fastest-python/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun competition
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` (Python 3.13, standard library only) reads the single input file
in `MAKEFUN_INPUT_DIR` (default `/input`): a first line `N` (1 to 128), then
`N` lines each holding one integer `X` with `2 <= X <= 2^62 - 1`. It writes
one line per `X` to the matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(default `/output`): the exact sum of all positive divisors of `X`.

## Algorithm

- Small prime factors (primes up to 1000) are found with one C-implemented
  `gcd` against the primorial instead of 168 trial divisions; the squarefree
  gcd names exactly the distinct small primes dividing `X`.
- Leftover perfect squares are split with `math.isqrt`, so squares of large
  primes never reach Pollard's rho.
- Primality is deterministic Miller-Rabin: first prime bases with their
  proven size thresholds for smaller leftovers, and the seven bases known to
  decide every integer below 2^64 for large ones. Strong pseudoprimes and
  Carmichael numbers are therefore judged correctly.
- Remaining composites are split with Pollard's rho in Brent's form,
  batching 256 steps per gcd, reducing the accumulated product every 8
  steps, with unrolled inner loops. If `x^2 + c` closes its cycle without a
  factor, the next constant is tried.
- The divisor sum is the exact integer product over prime powers
  `p^e` of `(p^(e+1) - 1) / (p - 1)` (answers can exceed 2^64), cached per
  run for repeated inputs. No randomness: two runs write identical bytes.

## Verification (local)

- All 4 public examples (`ex1-example`, `ex2-edges`, `p1-practice`,
  `p2-full`) reproduced byte-for-byte, twice each, run as
  `python3 -P -s main.py` with the input/output directory environment
  variables set.
- `sigma(n)` checked against brute force for every `n` in 2..2999, against
  divisor-pair summation on random small values, and against known
  factorisations for constructed large values (prime powers, squares of
  large primes, hard semiprimes, smooth numbers, pseudoprime edges).
- In-process timing on this machine: all 207 public-example numbers in
  about 215 ms (best of 7), versus about 298 ms for a reference-style
  implementation (trial division to 1000, seven-base Miller-Rabin, plain
  Pollard-Brent with a gcd every 128 steps).
