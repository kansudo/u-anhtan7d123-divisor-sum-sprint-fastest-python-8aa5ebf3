# Divisor Sum Sprint — packed Pollard-Brent sigma for 128 integers below 2^62

![bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/kansudo/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/kansudo/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)

Entry for the [Divisor Sum Sprint: Fastest Python](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
bounty on make.fun: print the exact sum of divisors of up to 128 integers
below 2^62, least CPU time wins. Packed Pollard-Brent rho over a
512-bit product modulus, primorial-gcd small-factor strip, deterministic
Miller-Rabin: about 1.7x the kit reference shape on the public examples
(128-number full example about 84 ms locally vs about 116 ms).

## Method

- **Primorial-gcd strip**: one gcd against the product of the 168 primes
  up to 1000 finds every small factor at once, replacing a Python
  trial-division loop.
- **Square/cube roots** before rho, so prime powers are free.
- **Deterministic Miller-Rabin**, base set sized to the residual
  ({2, 7, 61} / first five primes / Sinclair's seven bases), exact for
  all 64-bit integers — strong pseudoprimes and Carmichael numbers are
  judged composite.
- **Packed Pollard-Brent rho**: several composite residuals share one
  Brent walk on their product modulus (512-bit product budget,
  similar-size grouping), so C big-integer arithmetic advances all of
  them per step. The gcd batch product accumulates unreduced in groups
  of six steps; survivors of a finished component continue from the
  transferred Brent state instead of restarting; a cycle closing
  without a factor restarts that residual with the next constant.
- Duplicate inputs are factored once. Python standard library only.

## Verification

All 4 public examples match byte for byte. Locally (CPython 3.12) the
128-number full example solves in about 85 ms and the 49-number practice
example in about 50 ms, against roughly 115 ms / 120 ms for a
reference-shaped implementation (trial division below 1000, Sinclair
Miller-Rabin, plain Pollard-Brent with a gcd every 128 steps) on the
same machine. Synthetic hidden-shaped mixes (mostly primes, smooth
numbers and prime powers, squares, small/mid sizes, full range with
seven 31-bit semiprimes) were checked against an independent
implementation.
