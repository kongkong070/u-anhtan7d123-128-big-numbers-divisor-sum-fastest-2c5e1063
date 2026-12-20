# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/kongkong070/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/kongkong070/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

`main.py` computes the sum of all positive divisors for up to 128
integers below 2^62, reading `/input/<id>.in` and writing
`/output/<id>.out` (stdin/stdout when run locally).

Approach: trial division by the primes below 1000, a deterministic
Miller-Rabin test with the seven bases proven for all n < 2^64, exact
perfect-square recovery via `isqrt`, and Pollard's rho with Brent's
cycle search and batched gcds (with deterministic restarts) for hard
composites. Sigma is built from prime exponents in exact integer
arithmetic, so sums above 2^64 stay exact. Duplicate inputs are cached.

All four public examples pass byte-for-byte in about 0.05s each.
