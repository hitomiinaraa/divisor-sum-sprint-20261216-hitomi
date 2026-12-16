# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/hitomiinaraa/divisor-sum-sprint-20261216-hitomi/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/hitomiinaraa/divisor-sum-sprint-20261216-hitomi/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sums of divisors, sigma(X), for up to 128 integers X with
2 <= X <= 2^62 - 1, computed as fast as plain Python allows.

## Approach

Each X is factored exactly, then sigma is assembled multiplicatively from
the prime exponents, so answers stay exact even past 2^64:

- Small prime factors (primes up to 1000) are stripped with batched gcds
  against primorial chunks, so one C-speed gcd screens a whole group of
  primes at once and only hitting groups pay for per-prime extraction.
- Perfect squares and cubes are peeled with exact integer roots, which
  turns prime squares and other prime powers into factoring their root
  once with a multiplied exponent.
- Primality uses a deterministic Miller-Rabin base set that is valid for
  every n below 2^64, so strong pseudoprimes to small bases and Carmichael
  numbers are still classified correctly.
- Remaining composites are split with Brent's variant of Pollard's rho,
  gcds batched over blocks of steps, over a fixed deterministic sequence
  of polynomials x^2 + c with retries whenever a cycle closes without
  exposing a factor.
- Repeated X values in one run are answered from a cache, and the whole
  program is deterministic: two runs write identical bytes.

## Run

The program is `main.py` at the repository root, standard library only:

    python3 -P -s main.py

It reads the single file `/input/<id>.in` (first line N, then N lines each
holding one X) and writes `/output/<id>.out` with one sigma(X) per line,
in input order.

Bounty: https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3
