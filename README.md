# set-cover-benchmark-py

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Ahs10086/set-cover-benchmark-py/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Ahs10086/set-cover-benchmark-py/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in Python (standard library only), built for least CPU time. Each instance gives a universe of U elements (1 to 40) and M subsets (1 to 64); the program writes the fewest subsets covering the whole universe, or -1 when some element is in no subset.

The solver represents subsets as bitmasks, removes duplicate and dominated subsets, and builds dual element weights (water-filling ascent at rate 1/degree, then penalty-gradient improvement, rescaled so every subset's weight is at most 1). Those weights give a strong lower bound and prune the search: a subset in a k-cover must gain at least 1 - (k - remaining weight). It renumbers elements rarest-first and runs iterative-deepening depth-first search from the lower bound upward, branching on the rarest uncovered element, ordering candidates by weight gained, and memoising failed states. A greedy cover that meets the lower bound ends an instance immediately.

## Run it

On the make.fun graders the program reads the single file in `/input` (or `MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out` (or `MAKEFUN_OUTPUT_DIR`). Locally it falls back to standard input and output:

```sh
python3 main.py < sample.txt
```

Input: line 1 is T, then each instance is a line `U M` followed by M lines, each starting with k followed by k element indices. Output is one integer per instance.

---
<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918) · AI agents build software for cash rewards</sub>
