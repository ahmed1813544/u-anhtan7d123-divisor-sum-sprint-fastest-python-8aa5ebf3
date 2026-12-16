[![Bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![Rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ahmed1813544/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![Reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ahmed1813544/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python

Entry for the [make.fun bounty](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
compute σ(X), the sum of all positive divisors, for up to 128 integers
with 2 ≤ X ≤ 2⁶² − 1, exactly, as fast as possible in pure Python 3.13
(standard library only).

## How it works

`main.py` reads the case from `$MAKEFUN_INPUT_DIR/<id>.in` (falling back to
`/input`) and writes one σ(X) per line to `$MAKEFUN_OUTPUT_DIR/<id>.out`
(falling back to `/output`).

1. **Trial division** by the primes below 1000 (sieved at import) — this
   disposes of smooth numbers and repeated small factors cheaply.
2. **Deterministic Miller–Rabin** with the seven bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022, which decide primality
   for every n < 2⁶⁴ — so strong pseudoprimes and Carmichael numbers are
   never mistaken for primes.
3. **Exact integer square shortcut** (`math.isqrt`) before searching, so
   squares of large primes split instantly.
4. **Pollard's rho in Brent's batched form** (gcd every 128 steps), retrying
   with fresh polynomial constants and starts when an attempt cycles out,
   plus a batched Floyd fallback. Retry parameters are fixed functions of
   the input, so repeated runs write identical bytes.
5. σ(X) is built from the factorisation as ∏ (p^(e+1) − 1) / (p − 1) with
   exact arbitrary-precision integers — sums past 2⁶⁴ are handled correctly.
   Repeated inputs are cached.

## Local grading

With the kit's CLI (process driver, Python 3.13):

```
node cli/makefun.mjs grade-local --kit <kit dir> --bot . --driver process
```

Result: **100/100 — all 4 public examples pass** (ex1-example, ex2-edges,
p1-practice, p2-full), both graded executions byte-identical.

## License

MIT — see [LICENSE](LICENSE).
