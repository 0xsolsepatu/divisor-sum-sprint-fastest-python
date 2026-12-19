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

Small prime factors up to 1000 are found with one `gcd` against their
primorial. Perfect squares are split with `math.isqrt`. Primality is
deterministic Miller-Rabin for integers below 2^64, and remaining composites
are split with Pollard's rho in Brent's form. The divisor sum is then the
product over distinct prime powers of `1 + p + ... + p^e`.

## License

MIT, see `LICENSE`.
