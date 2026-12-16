# Divisor Sum Sprint — Fastest Python

[![competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/fynix39/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/fynix39/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
given up to 128 integers `X` with `2 <= X < 2^62`, print `sigma(X)`, the
sum of all positive divisors of each `X`, one per line. Ranking is CPU
time among entries that pass every hidden test.

## Approach

`main.py` (Python 3.13, standard library only) factors each `X` with the
cheapest test first:

1. **Primorial-GCD strip** — one `gcd(X, P)` against the product of all
   primes up to 1000 removes every small prime factor in a single C call,
   instead of 168 trial divisions. Only when the gcd hits does the code
   walk the small-prime table to read off exponents.
2. **Perfect-square shortcut** — `isqrt` catches squares of large primes
   (and, recursively, fourth powers) so they never reach Pollard rho.
3. **Deterministic Miller-Rabin** — Sinclair's seven bases decide
   primality for every `n < 2^64`, using the built-in three-argument
   `pow`; strong pseudoprimes to small prime bases are still caught.
4. **Pollard-Brent rho** — batch gcd every 128 steps, an unrolled inner
   loop, no `abs()` in the product accumulation, and a deterministic
   restart sequence (`c = 1, 2, 3, ...`) for inputs on which one
   polynomial cycles without splitting.

Duplicate inputs are answered from a cache, and sigma is assembled
multiplicatively from the prime factorization in exact integer arithmetic
(sums can pass 2^64). The program reads the single file in
`MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching file in
`MAKEFUN_OUTPUT_DIR` (default `/output`), falling back to stdin/stdout
when no input directory exists. Output is deterministic: no randomness,
no clocks.

## Verification

- All four public examples from the bounty kit reproduce byte-for-byte.
- Exhaustive check of `sigma` for every `X` in 2..5000 against a brute
  divisor sum: 0 mismatches.
- 213 constructed and random cases (primes near 2^62, semiprimes of two
  ~2^31 primes, prime powers, primorial and smooth numbers, perfect
  squares, published strong pseudoprimes, Carmichael numbers, duplicates)
  against an independently written reference factorizer: 0 mismatches.
- Two runs on the same input produce byte-identical output.
