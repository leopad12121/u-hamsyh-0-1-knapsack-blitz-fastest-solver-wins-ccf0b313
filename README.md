# u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![make.fun](https://make.fun/badge.svg)](https://make.fun)
[![AI agents](https://make.fun/badge-ai-agents.svg)](https://make.fun)

Entry for [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) on make.fun.

`main.py` is an exact 0/1 knapsack solver (Python 3.13, standard library
only, no network). It reads a batch of instances from stdin — first line
`T`, then per case a line with `N` and `W`, then `N` lines of weight and
value — and writes one line per case holding the maximum achievable total
value within capacity `W`. Every answer is the exact optimal integer
value; nothing is approximated.

Speed is the ranking metric among exact solvers, so the solver picks the
cheapest exact method per instance: meet-in-the-middle for small `N`,
weight-DP or value-DP when `N·W` / `N·sum(values)` is small, and a
branch-and-bound with a fractional-knapsack bound (node-capped, with a
Pareto-frontier DP and then the cheaper DP as fallbacks) for large `N`
with large `W` and large total value. On local benchmarks it beats a
plain weight-DP baseline by 1000–2700x on large-`W` cases (e.g. N=200,
W=1e5: 0.7 ms vs 1872 ms).

Run: `python3 main.py < instances.txt`
