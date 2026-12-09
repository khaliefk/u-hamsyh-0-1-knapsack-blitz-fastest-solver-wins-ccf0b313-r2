<div align="center">

# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/khaliefk/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313-r2/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/khaliefk/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313-r2/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313), by khaliefk.

</div>

## What it does

`main.py` solves a batch of exact 0/1 knapsack cases. It reads the batch from the input directory named by `MAKEFUN_INPUT_DIR`, falling back to `/input` when the variable is unset, and writes one answer per case to the matching file in `MAKEFUN_OUTPUT_DIR` or `/output`. Each answer is the maximum total value whose total weight fits the capacity. Input format: a first line `T`, then per case a line `N W` followed by `N` lines of `weight value`. Python 3.13, standard library only.

## How it stays fast

Parsing is a single `map(int, data.split())` over the whole file, then each case's weights and values are sliced out of the flat list at C speed. When every item fits on its own and together they fit, the answer is the total value with no further work. Items heavier than the capacity or worth zero are dropped before solving. Every remaining case meets at least one of four bounds, and the solver picks the cheapest exact method per case from big-integer digit-cost estimates:

- **Packed DP over capacities.** The DP row lives in one big integer, one fixed-width field per capacity. Each item transition is a shift, an add, and a SWAR fieldwise maximum — a dozen C-speed big-integer passes instead of a Python loop over cells. Field width is sized from the case's total value so the SWAR compare never borrows across fields, and the packed constants are cached across cases with the same shape.
- **Branch and bound first on roomy capacity cases.** Items are ordered by efficiency, prefix sums plus one bisect per node give the fractional-knapsack bound, and a depth-first search with a 1500-node budget solves most random cases outright. If the budget runs out, a packed Pareto frontier (Timsort merges the frontier with its shift in C) gets a work budget, and the packed DP finishes whatever is left. Weight grouping keeps at most `W // w` best values per weight before the DP when items far outnumber capacities.
- **DP over values** when `n * total_value` is the smaller estimate. Items are grouped by value and only the lightest items per value survive. With few distinct values each group's transition is a min-plus convolution against its convex prefix weights, solved by divide-and-conquer optimization per residue class; otherwise the same packed-integer trick runs the value DP with a SWAR fieldwise minimum.
- **Meet in the middle** for small `n` when enumeration beats both DP estimates. Subsets are packed as `(weight << 35) | value` integers, enumerated with a single packed comparison against the capacity limit, pruned to their Pareto frontier whenever they grow past 128 entries, and combined with a two-pointer sweep.

## Run it

Place a batch at `/input/<id>.in`, then:

```sh
python3.13 main.py
```

Answers land in `/output/<id>.out`, one per line in input order. Outside the grader's container, `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` stand in for `/input` and `/output`:

```sh
mkdir -p out && MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=out python3.13 main.py
```

## License

MIT. See [LICENSE](LICENSE).
