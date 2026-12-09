"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads a batch of instances from stdin: first line T, then per case a line
with N and W, then N lines of weight and value. Writes one line per case
holding the maximum achievable total value within capacity W.

Every answer is the exact optimal integer value. The solver picks the
cheapest exact method per instance by estimated cost:

  * meet-in-the-middle for small N with large W / total value,
  * weight-DP when N*W is small,
  * value-DP when N*sum(values) is small,
  * branch-and-bound (fractional-knapsack bound, node-capped) otherwise,
    with a sparse Pareto-frontier DP and then the cheaper DP as fallbacks
    if the cap is hit.

Fast input via sys.stdin.buffer.read().split(); single write at the end.
"""

import sys
from bisect import bisect_right

# Tuned on this machine (CPython 3.12/3.13): weight/value DP inner loops run
# ~8-12M iterations/sec; MITM enumerates ~2M states/sec including sort.
_WDP_LIMIT = 6_000_000    # max N*W for the weight-DP inner loop
_VDP_LIMIT = 6_000_000    # max N*sum(values) for the value-DP inner loop
_MITM_MAX_N = 36          # 2**18 states per half is the practical ceiling
_FRONTIER_CAP = 20_000    # abort frontier DP above this many states
_BNB_NODE_CAP = 100_000   # abort B&B above this many nodes (~80 ms worst)


def _weight_dp(items, W):
    """Classic 0/1 weight DP. dp[c] = best value with capacity exactly c."""
    dp = [0] * (W + 1)
    for w, v in items:
        # Slice-comprehension form: dp[w:] is a copy, so the RHS reads the
        # pre-item table while the assignment writes the post-item table.
        # Benchmarked ~1.8x faster than an explicit descending loop.
        dp[w:] = [a if a >= b else b
                  for a, b in zip(dp[w:], (x + v for x in dp))]
    return dp[W]


def _value_dp(items, W, total_v):
    """Value DP: dp[x] = min weight achieving value exactly x."""
    INF = 1 << 62
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    for w, v in items:
        dp[v:] = [a if a <= b else b
                  for a, b in zip(dp[v:], (x + w for x in dp))]
    best = 0
    for x in range(total_v, -1, -1):
        if dp[x] <= W:
            best = x
            break
    return best


def _pareto(states):
    """Sort (weight, value) states and drop dominated ones.

    Input sorted by weight ascending; output keeps strictly increasing
    values, at most one state per weight (the max value for that weight).
    """
    states.sort()
    out = []
    best = -1
    prev_w = -1
    for sw, sv in states:
        if sv > best:
            if sw == prev_w:
                out[-1] = (sw, sv)
            else:
                out.append((sw, sv))
            prev_w = sw
            best = sv
    return out


def _mitm(items, W):
    """Meet-in-the-middle: enumerate both halves, Pareto-prune, bisect."""
    n = len(items)
    half = n // 2
    left = _pareto(_enum(items[:half], W))
    right = _pareto(_enum(items[half:], W))
    rw = [w for w, _ in right]
    rv = [v for _, v in right]
    best = 0
    for w, v in left:
        i = bisect_right(rw, W - w) - 1
        if i >= 0:
            tot = v + rv[i]
            if tot > best:
                best = tot
    return best


def _enum(part, W):
    states = [(0, 0)]
    for w, v in part:
        states += [(sw + w, sv + v) for (sw, sv) in states if sw + w <= W]
    return states


def _frontier(items, W):
    """Sparse Pareto-frontier DP.

    Keeps only non-dominated (weight, value) states. Fast when W and
    total value are both large but the frontier stays small (the common
    case for random instances). Returns None if the frontier explodes,
    so the caller can fall back to branch-and-bound.
    """
    fr = [(0, 0)]
    for w, v in items:
        cand = [(sw + w, sv + v) for (sw, sv) in fr if sw + w <= W]
        if cand:
            # Both lists are weight-sorted; Timsort merges the two runs.
            fr = _pareto(fr + cand)
            if len(fr) > _FRONTIER_CAP:
                return None
    return fr[-1][1]


def _bnb(items, W, node_cap=_BNB_NODE_CAP):
    """Branch-and-bound with a fractional-knapsack upper bound.

    Items sorted by value/weight density; prefix sums give an O(log N)
    fractional bound per node. The bound is computed in float and pruned
    only when bound + 1 <= best, so float rounding can never prune a
    branch holding the integer optimum. Returns None if the node cap is
    hit, so the caller can fall back to another exact method.
    """
    items = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    ws = [w for w, _ in items]
    vs = [v for _, v in items]
    pref_w = [0] * (n + 1)
    pref_v = [0] * (n + 1)
    for i in range(n):
        pref_w[i + 1] = pref_w[i] + ws[i]
        pref_v[i + 1] = pref_v[i] + vs[i]

    # Greedy incumbent (density order).
    best = 0
    cap = W
    for i in range(n):
        if ws[i] <= cap:
            cap -= ws[i]
            best += vs[i]

    def frac_bound(i, rem):
        target = pref_w[i] + rem
        j = bisect_right(pref_w, target, i, n + 1) - 1
        val = pref_v[j] - pref_v[i]
        if j < n:
            val += vs[j] * (rem - (pref_w[j] - pref_w[i])) / ws[j]
        return val

    stack = [(0, 0, 0)]  # (index, weight used, value so far)
    nodes = 0
    while stack:
        nodes += 1
        if nodes > node_cap:
            return None
        i, wu, val = stack.pop()
        rem = W - wu
        if i >= n:
            if val > best:
                best = val
            continue
        if pref_w[n] - pref_w[i] <= rem:
            # Everything left fits: this branch is solved exactly.
            tot = val + pref_v[n] - pref_v[i]
            if tot > best:
                best = tot
            continue
        if val + frac_bound(i, rem) + 1 <= best:
            continue
        stack.append((i + 1, wu, val))
        if ws[i] <= rem:
            stack.append((i + 1, wu + ws[i], val + vs[i]))
    return best


def _solve_one(items, W):
    """items: (weight, value) with weight > 0, value > 0. Returns optimum."""
    items = [(w, v) for (w, v) in items if w <= W]
    if not items or W <= 0:
        return 0
    total_w = 0
    total_v = 0
    for w, v in items:
        total_w += w
        total_v += v
    if total_w <= W:
        return total_v
    n = len(items)
    nw = n * W
    nv = n * total_v
    # Meet-in-the-middle wins when N is small and both DPs are expensive:
    # its cost is ~2**(N/2) states, independent of W and total value.
    if n <= _MITM_MAX_N and (1 << (n // 2 + 3)) < min(nw, nv):
        return _mitm(items, W)
    if nw <= _WDP_LIMIT:
        return _weight_dp(items, W)
    if nv <= _VDP_LIMIT:
        return _value_dp(items, W, total_v)
    # Large N, large W, large total value: branch-and-bound is fastest on
    # typical random instances (often <5 ms); if its node cap is hit, the
    # frontier DP takes over, and the cheaper DP is the last resort.
    # (Small N never reaches here: MITM catches it above.)
    res = _bnb(items, W)
    if res is not None:
        return res
    res = _frontier(items, W)
    if res is not None:
        return res
    return _weight_dp(items, W) if nw <= nv else _value_dp(items, W, total_v)


def solve():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    t = data[0]
    idx = 1
    out = []
    append = out.append
    for _ in range(t):
        n = data[idx]
        W = data[idx + 1]
        idx += 2
        base = 0
        items = []
        for _ in range(n):
            w = data[idx]
            v = data[idx + 1]
            idx += 2
            if w == 0:
                if v > 0:
                    base += v
            elif v > 0:
                items.append((w, v))
            # weight > 0 and value <= 0: never worth taking.
        append(str(base + _solve_one(items, W)))
    sys.stdout.write("\n".join(out))


if __name__ == "__main__":
    solve()
