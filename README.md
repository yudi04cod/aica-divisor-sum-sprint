# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/yudi04cod/aica-divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/yudi04cod/aica-divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sigma(X) (sum of all positive divisors) for up to 128 values of
X below 2^62, read from `/input/<id>.in` and written to
`/output/<id>.out`, one answer per line. Python 3 standard library
only, deterministic.

How it stays fast:

- One `gcd` against the primorial of the primes below 1000 strips all
  small factors at once, instead of trial-dividing by 168 primes.
- A perfect-square check settles prime squares immediately.
- Deterministic Miller-Rabin with the 7-base set exact below 2^64
  (bases 2, 7, 61 below 2^32) settles primes and is not fooled by
  strong pseudoprimes or Carmichael numbers.
- Remaining hard composites are factored together: Pollard-Brent run
  modulo the product of a group of four advances every member in a
  single big-int iteration (CRT projection), with members dropping
  out as their factors appear. Anything the batch run cannot split
  falls back to individual Pollard-Brent retrying fresh polynomial
  constants and starts.
- Duplicate inputs are factored once; sigma is assembled from the
  prime factorization as the product of (p^(e+1) - 1) / (p - 1).

Revision: small-factor scans resume past the previous factor (the
gcd remainder is squarefree), Miller-Rabin drops a provably redundant
base reduction, and sigma assembly special-cases exponent 1.

Referral: https://make.fun/?ref=38m33ybw
