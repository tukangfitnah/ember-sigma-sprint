# Ember Sigma Sprint — Fastest Python Divisor Sums

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tukangfitnah/ember-sigma-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tukangfitnah/ember-sigma-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor sums sigma(X) for up to 128 integers X with
2 <= X < 2**62, in pure Python 3.13 (standard library only), for the
[make.fun bounty](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
"Divisor Sum Sprint: Fastest Python".

## Contract

The harness mounts one case at `/input/<id>.in` (first line N, then N
lines each holding one X) and expects `/output/<id>.out` with one line
per X: the sum of all positive divisors of X, exact, in plain decimal.
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override those directories
for local grading. Answers may exceed 2**64 and are written in full.

## Algorithm

Correctness first, then speed, in three layers:

1. Prime factors up to 1000 are stripped with chunked primorial gcds —
   a handful of C-level `gcd` calls per number instead of 168 Python
   trial divisions; only chunks that actually share a factor are opened.
2. Primality below 2**64 is proven with the deterministic seven-base
   Miller-Rabin set (2, 325, 9375, 28178, 450775, 9780504,
   1795265022), using C-level modular exponentiation.
3. Remaining composites are split with Brent's variant of Pollard rho:
   batched gcd accumulation (one gcd per 128 steps), a fixed polynomial
   sequence (c = 1, 3, 5, ...), and a perfect-square shortcut, so the
   program is fully deterministic — two runs are byte-identical.

Sigma is accumulated multiplicatively from the prime factorisation,
`(1 + p + ... + p**e)` per prime power, in exact Python integers.
Duplicate inputs are answered from a cache. No network, no randomness.

## Local timing

All four public kit cases match their reference outputs exactly; the
128-number full case runs in about 0.10 s wall time including Python
startup on the build machine (case cap: 1.4 s). One product of two
primes near 2**31 factors in about 33 ms.

## Files

- `main.py` — the solver (the entrypoint).
- `LICENSE` — 0BSD.
