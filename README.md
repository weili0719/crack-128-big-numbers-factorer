# crack-128-big-numbers-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/weili0719/crack-128-big-numbers-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/weili0719/crack-128-big-numbers-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest Python factorer for up to 128 integers below 2^62: reads the
one file in `/input` (first line N, then N integers), writes each
number's prime factors in non-decreasing order, space-separated, one
line per number, to the matching file in `/output`.

How it is fast:

- Factors of two come off with bit tricks, then a single gcd against
  the primorial of the odd primes up to 997 reveals every small prime
  factor at once; only primes that actually divide are divided out.
- Perfect squares split via the C-implemented `isqrt`, and prime cubes
  via a float cube root with exact neighbour checks, instead of
  costing Pollard rho a square-root search.
- Deterministic Miller-Rabin for below 2^64 (Sinclair's seven bases,
  `{2, 7, 61}` below 2^32, a five-base set in between) decides
  primality; composites almost always fall to the first base, so the
  full set is paid only for genuine primes.
- What remains is split by Pollard's rho with Brent's cycle search:
  batched gcd every 64 steps, the batch product reduced modulo n each
  step (measured faster than letting it grow), inner loops unrolled
  eightfold, and a slow replay only when a batch collides modulo both
  factors at once.
- Duplicate inputs are answered from a cache, imports are minimal, and
  the whole program is one standard-library-only `main.py`.

## Run it

```sh
python3 main.py < sample.txt
```

With no `/input` file it reads stdin and writes stdout, which is how
the public sample checker drives it:

```text
3
360
999999937
1000000016000000063
```

produces

```text
2 2 2 3 3 5
999999937
1000000007 1000000009
```

Python 3.13, standard library only, no network. Verified against all
four kit examples (brief, edges, practice, full) with byte-identical
output across repeated runs, a fuzz sweep against naive trial
division, and synthetic mixes with hard semiprimes near 2^31, prime
powers, Carmichael numbers and strong pseudoprimes. The batch size
(64), the per-step modulus on the batch product, and the primorial
bound (997) were each chosen by timing the alternatives on those
mixes; a batch-CRT variant that iterates rho for many numbers at once
was measured and rejected, because Python's big-integer multiply is
quadratic at those sizes and cancels the sharing win.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
