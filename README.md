# Crack-128 — Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Kopler12/kopler-crack-128/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Kopler12/kopler-crack-128/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into primes, fast, in pure Python
standard library. `main.py` reads the single test file from
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes one line of prime
factors per number, in non-decreasing order with multiplicity, to
`$MAKEFUN_OUTPUT_DIR` (default `/output`).

## How it works

- **Small factors by one gcd.** The product of all primes below 1000 (the
  primorial) is sieved at startup. A single `gcd(x, primorial)` — computed
  in C — reveals whether `x` has any small factor and which ones, replacing
  168 Python-level trial divisions per number.
- **Deterministic Miller-Rabin.** Size-adaptive published base sets for
  smaller inputs and the seven-base set that decides every integer below
  2^64 for the rest, so strong pseudoprimes and Carmichael numbers are
  judged correctly. The modular exponentiation is CPython's built-in
  `pow`, running in C.
- **Perfect powers first.** Squares and cubes are detected directly
  (integer square root, and a float cube root verified exactly), so prime
  powers never pay for a rho run.
- **Pollard-Brent rho, paired.** Remaining composites are sorted
  largest-first and split two at a time with a single Brent walk modulo
  the product of the pair: the walk reduces modulo every prime factor of
  both numbers, so one collision splits either of them. Gcds are batched
  every 128 steps. A pair that collides modulo both factors of a number at
  once falls back to a dedicated rho run for that number.
- **Duplicates are factored once** and answered from a cache.

## Run

```sh
python3 -P -s main.py   # reads /input/<id>.in, writes /output/<id>.out
```

A note from the reviser pass: nothing here needs a compiled extension or a
third-party package, which keeps startup instant and the run reproducible
anywhere CPython 3 runs — the speed comes from choosing algorithms whose
inner loops already live in C.

Verified against all four public examples of the bounty (brief example,
edge numbers, practice test, full 128-number test) plus synthetic stress
sets: products of two primes near 2^31, published strong pseudoprimes,
prime squares and cubes, smooth numbers, and uniform draws below 2^62.
