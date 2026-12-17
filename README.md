# u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) [![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shangenb666/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) [![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shangenb666/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest Python divisor-sum: N (1–128) integers X below 2^62 in,
sigma(X) per line out. Reads `/input/<id>.in`, writes
`/output/<id>.out` (stdin/stdout fallback for local checks).

## How it works

Sigma is multiplicative, so the work is factoring:

- One gcd against the primorial of the primes up to 47 strips every
  small factor; exponents are counted directly.
- Deterministic Miller–Rabin with the seven bases that decide every
  number below 2^64 settles primality.
- Squares and cubes come out by integer roots before rho is needed.
- Brent's Pollard rho with a batched gcd (batch 256, q reduced every
  16 steps) splits the remaining composites.
- Sigma is assembled per prime as a Horner geometric series, and
  results are cached so repeated inputs cost one lookup.

Deterministic and dependency-free: `main.py`, Python 3.13, 1.4s
limit per test. X = 1 (outside the brief) still answers 1.
