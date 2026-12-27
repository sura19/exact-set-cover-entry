# Exact Set Cover Benchmark (Python)

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/sura19/exact-set-cover-entry/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/sura19/exact-set-cover-entry/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover for batches of instances (U up to 40, M up to
64 subsets), one integer per instance, `-1` when some element is in no
subset. Python 3.13, standard library only.

## How it works

- Subsets are integer bitmasks; empty and duplicate subsets are dropped
  while parsing, and an element covered by nothing short-circuits to
  `-1`.
- Root lower bounds: an element packing (elements pairwise sharing no
  subset), fractional weights `1/(largest subset containing e)`, and
  the largest subset sizes. Upper bounds come from three greedy
  variants (plain gain, rarity tie-break, `1/sqrt(degree)` weighted
  gain) with redundant subsets dropped from each cover.
- The exact search is branch-and-bound in the DLX style: branch on one
  of the rarest uncovered elements, try its covering subsets in
  decreasing gain order, drop candidates whose covered part is
  contained in another candidate's, and branch include-i /
  exclude-the-earlier-ones so no cover is visited twice.
- Node pruning combines the static top-k subset sizes, a packing
  bound, and a dynamic gain bound — the sum of the `budget` largest
  current gains must reach the uncovered count. Gains are packed one
  byte per subset into a single big integer (SWAR), so a child node
  updates all gains by subtracting precomputed per-element unit
  vectors, and the bound is evaluated with a few big-int operations.
- Input is the single file in `/input`, output is `/output/<id>.out`
  (stdin/stdout fallback when `/input` is empty, for local checks).

## Run

```
python3 -P -s main.py
```

with the test file in `/input`.

## Verification (local, Python 3.13.12)

All four public examples match the reference outputs exactly
(brief ~28 ms, edges ~120 ms, practice ~288 ms, large ~309 ms wall,
minimum of repeated cold runs on a throttled VM, Python startup
included). 407 small random instances (including empty, duplicate and
impossible ones) match a brute-force DP, and generated batches
imitating the described instance makers stay far under the 1.7 s cap.
Two runs write identical bytes.
