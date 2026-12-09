"""Exact 0/1 knapsack solver.

Reads the batch from the single .in file in MAKEFUN_INPUT_DIR (fallback
/input), writes answers to MAKEFUN_OUTPUT_DIR (fallback /output).

Every case meets at least one of four bounds (capacity DP, value DP,
meet in the middle for n <= 30, or every usable item fits).  DP rows
are packed into one big integer, one fixed-width field per cell, so an
item transition is a handful of C-speed big-integer operations (shift,
add, SWAR fieldwise max/min).  A packed Pareto frontier runs first
when it is projected to beat the packed DP, with a work budget that
falls back to the DP.  Value groups with few distinct values use
divide-and-conquer optimization over the convex prefix weights.
"""

from bisect import bisect_right
from itertools import accumulate
from os import chmod, environ, listdir

_cap_consts = {}


def cap_consts(W, F):
    key = (W, F)
    c = _cap_consts.get(key)
    if c is None:
        total_bits = F * (W + 1)
        ONE = ((1 << total_bits) - 1) // ((1 << F) - 1)
        c = (ONE, ONE << (F - 1), (1 << total_bits) - 1)
        if len(_cap_consts) < 64:
            _cap_consts[key] = c
    return c


def dp_capacity(ws, vs, W, total_v):
    # Every field stays <= total_v < 2**(F-1), so the SWAR compare
    # (a | H) - b never borrows across fields.
    F = total_v.bit_length() + 1
    if F < 8:
        F = 8
    ONE, H, full = cap_consts(W, F)
    s = F - 1
    dp = 0
    if F <= 30:
        MFULL = (1 << F) - 1
        for w, v in zip(ws, vs):
            cand = ((dp + v * ONE) << (w * F)) & full
            t = ((dp | H) - cand) & H
            m = (t >> s) * MFULL
            dp = cand ^ ((dp ^ cand) & m)
    else:
        for w, v in zip(ws, vs):
            cand = ((dp + v * ONE) << (w * F)) & full
            t = ((dp | H) - cand) & H
            m = t | (t - (t >> s))
            dp = cand ^ ((dp ^ cand) & m)
    return (dp >> (W * F)) & ((1 << F) - 1)


def dp_value_packed(ws, vs, W, total_v):
    INF = W + 1
    F = (INF + max(ws)).bit_length() + 1
    F = ((F + 7) // 8) * 8
    if F < 8:
        F = 8
    fields = total_v + 1
    total_bits = F * fields
    ONE = ((1 << total_bits) - 1) // ((1 << F) - 1)
    H = ONE << (F - 1)
    full = (1 << total_bits) - 1
    s = F - 1
    ge = {}
    dp = INF * ONE ^ INF
    for w, v in zip(ws, vs):
        g = ge.get(v)
        if g is None:
            low = (1 << (v * F)) - 1
            g = (full ^ low, INF * (ONE & low))
            ge[v] = g
        cand = (((dp << (v * F)) + w * ONE) & g[0]) | g[1]
        t = ((dp | H) - cand) & H
        m = t | (t - (t >> s))
        dp = dp ^ ((dp ^ cand) & m)
    fb = F // 8
    data = dp.to_bytes(fb * fields, "little")
    from_bytes = int.from_bytes
    ans = 0
    for v in range(fields):
        if from_bytes(data[v * fb:(v + 1) * fb], "little") <= W:
            ans = v
    return ans


def dp_value_dc(groups, W, total_v):
    # Per value group the transition is a min-plus convolution of the
    # DP row with the group's prefix weights.  Prefix weights are
    # convex (lightest items first), so the argmin is monotone and
    # divide-and-conquer optimization applies per residue class.
    INF = W + 1
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    cur = 0
    for v, prefix in groups:
        m = len(prefix) - 1
        new_cur = cur + v * m
        ndp = dp[:cur + 1] + [INF] * (new_cur - cur)
        for r in range(v if v <= new_cur else new_cur + 1):
            dpr = dp[r:cur + 1:v]
            if not dpr:
                continue
            jmax = len(dpr) - 1
            qmax = (new_cur - r) // v
            ndpr = [INF] * (qmax + 1)
            stack = [(0, qmax, 0, jmax)]
            push = stack.append
            pop = stack.pop
            big = INF + prefix[m]
            while stack:
                qlo, qhi, jlo, jhi = pop()
                qmid = (qlo + qhi) // 2
                lo = qmid - m
                if lo < jlo:
                    lo = jlo
                hi = qmid
                if hi > jhi:
                    hi = jhi
                best = big
                bj = lo
                for j in range(lo, hi + 1):
                    c = dpr[j] + prefix[qmid - j]
                    if c < best:
                        best = c
                        bj = j
                ndpr[qmid] = best
                if qlo < qmid:
                    push((qlo, qmid - 1, jlo, bj))
                if qmid < qhi:
                    push((qmid + 1, qhi, bj, jhi))
            ndp[r:new_cur + 1:v] = ndpr
        dp = ndp + [INF] * (total_v - new_cur)
        cur = new_cur
    ans = total_v
    while dp[ans] > W:
        ans -= 1
    return ans


def group_by_value(ws, vs, W):
    # For one value only the lightest items whose combined weight
    # still fits can matter.  Returns (groups, flat_ws, flat_vs,
    # total_v) with groups a list of (value, prefix_weights).
    raw = {}
    for w, v in zip(ws, vs):
        g = raw.get(v)
        if g is None:
            raw[v] = [w]
        else:
            g.append(w)
    groups = []
    fws = []
    fvs = []
    total_v = 0
    for v in sorted(raw):
        g = raw[v]
        g.sort()
        prefix = [0]
        acc = 0
        for w in g:
            acc += w
            if acc > W:
                break
            prefix.append(acc)
            fws.append(w)
            fvs.append(v)
        if len(prefix) > 1:
            groups.append((v, prefix))
            total_v += v * (len(prefix) - 1)
    return groups, fws, fvs, total_v


def solve_value(ws, vs, W):
    groups, fws, fvs, total_v = group_by_value(ws, vs, W)
    if len(groups) * 8 <= len(fws):
        return dp_value_dc(groups, W, total_v)
    return dp_value_packed(fws, fvs, W, total_v)


def pareto(ws, vs, W, budget):
    # Nondominated frontier of packed (weight << 45) | value pairs.
    # The frontier and its shift are both sorted, so Timsort merges
    # them in C; one filter pass keeps the nondominated pairs.
    # Returns None when the projected work passes the budget.
    VMASK = (1 << 45) - 1
    frontier = [0]
    work = 0
    items = sorted(zip(ws, vs), reverse=True)
    total = len(items)
    for idx in range(total):
        w, v = items[idx]
        add = (w << 45) + v
        shifted = [s + add for s in frontier if (s >> 45) + w <= W]
        if not shifted:
            continue
        work += len(frontier) + len(shifted)
        if budget is not None:
            remaining = total - idx - 1
            if remaining and work + (len(frontier) + len(shifted)) * remaining > budget:
                return None
        merged = frontier + shifted
        merged.sort()
        out = []
        ap = out.append
        best = -1
        for s in merged:
            v = s & VMASK
            if v > best:
                ap(s)
                best = v
        frontier = out
    return frontier[-1] & VMASK



def branch_and_bound(ws, vs, W, budget):
    # Depth-first search in efficiency order with the fractional
    # knapsack bound (prefix sums + one bisect per node).  The float
    # efficiency order can differ from the exact order only between
    # items whose efficiencies agree to ~1e-12, which moves the bound
    # by far less than the 1e-6 safety margin in the prune test.
    # Returns None when the node budget runs out.
    effs = [v / w for w, v in zip(ws, vs)]
    order = sorted(range(len(ws)), key=effs.__getitem__, reverse=True)
    n = len(order)
    sw = [ws[i] for i in order]
    sv = [vs[i] for i in order]
    pw = list(accumulate(sw, initial=0))
    pv = list(accumulate(sv, initial=0))
    best = 0
    cw = 0
    for i in range(n):
        if cw + sw[i] <= W:
            cw += sw[i]
            best += sv[i]
    top = max(sv)
    if top > best:
        best = top
    br = bisect_right
    stack = [(0, 0, 0)]
    push = stack.append
    pop = stack.pop
    nodes = 0
    while stack:
        idx, cw, cv = pop()
        nodes += 1
        if nodes > budget:
            return None
        if cv > best:
            best = cv
        if idx >= n:
            continue
        rem = W - cw
        base = pw[idx]
        k = br(pw, base + rem, idx, n + 1) - 1
        bound = cv + (pv[k] - pv[idx])
        if k < n:
            bound += (rem - (pw[k] - base)) * sv[k] / sw[k]
        if bound < best + 1 - 1e-6:
            continue
        push((idx + 1, cw, cv))
        if cw + sw[idx] <= W:
            push((idx + 1, cw + sw[idx], cv + sv[idx]))
    return best


def group_by_weight(ws, vs, W):
    # For one weight only the best values that could ever fit together
    # (at most W // w of them) can matter.
    nws = []
    nvs = []
    if W <= 4096:
        groups = [[] for _ in range(W + 1)]
        [groups[w].append(v) for w, v in zip(ws, vs)]
        pairs = enumerate(groups)
    else:
        raw = {}
        for w, v in zip(ws, vs):
            g = raw.get(w)
            if g is None:
                raw[w] = [v]
            else:
                g.append(v)
        pairs = raw.items()
    for w, g in pairs:
        if not g:
            continue
        k = W // w
        if len(g) > k:
            g.sort(reverse=True)
            del g[k:]
        nws += [w] * len(g)
        nvs += g
    return nws, nvs


def subsets(hws, hvs, W):
    # Packed (weight << 35) | value; a half holds at most 18 items of
    # value <= 1e9, so the value sum stays below 2**35.  A packed
    # subset sum stays <= LIM exactly when its weight fits.
    LIM = ((W + 1) << 35) - 1
    subs = [0]
    for w, v in zip(hws, hvs):
        a = (w << 35) + v
        subs += [t for s in subs if (t := s + a) <= LIM]
        if len(subs) > 128:
            subs = prune_list(subs)
    return subs


def prune_list(subs):
    subs.sort()
    out = []
    ap = out.append
    best = -1
    for s in subs:
        v = s & 0x7FFFFFFFF
        if v > best:
            ap(s)
            best = v
    return out


def solve_mitm(ws, vs, W):
    # Deal the heaviest items alternately to the two halves so both
    # halves filter against W about equally.
    items = sorted(zip(ws, vs), reverse=True)
    lws = [w for w, v in items[0::2]]
    lvs = [v for w, v in items[0::2]]
    rws0 = [w for w, v in items[1::2]]
    rvs0 = [v for w, v in items[1::2]]
    left = prune_list(subsets(lws, lvs, W))
    right = prune_list(subsets(rws0, rvs0, W))
    rws = [s >> 35 for s in right]
    rvs = [s & 0x7FFFFFFFF for s in right]
    # Sweep the left frontier from heaviest down; the right pointer
    # only moves forward.
    ans = 0
    p = 0
    nr = len(rws)
    for s in reversed(left):
        rem = W - (s >> 35)
        while p + 1 < nr and rws[p + 1] <= rem:
            p += 1
        cand = (s & 0x7FFFFFFFF) + rvs[p]
        if cand > ans:
            ans = cand
    return ans


def solve_case(ws, vs, W):
    # ws/vs: usable items only (weight <= W, value > 0), not all fitting.
    n = len(ws)
    total_v = sum(vs)
    if W <= 160:
        if n > 20 * (W + 1):
            ws, vs = group_by_weight(ws, vs, W)
        return dp_capacity(ws, vs, W, total_v)
    cap_cost = None
    if W <= 3000000:
        fc = (total_v + max(vs)).bit_length() + 1
        cap_cost = n * ((W + 1) * max(fc, 8) // 30 + 1)
    val_cost = None
    if total_v <= 3000000:
        fv = (W + 1 + max(ws)).bit_length() + 1
        val_cost = n * ((total_v + 1) * max(fv, 8) // 30 + 1)
    mitm_cost = (1 << ((n + 1) // 2)) * 2 if n <= 36 else None
    best = None
    method = None
    for cost, name in ((cap_cost, "c"), (val_cost, "v"), (mitm_cost, "m")):
        if cost is not None and (best is None or cost < best):
            best = cost
            method = name
    if method is None:
        return pareto(ws, vs, W, None)
    if method == "m":
        return solve_mitm(ws, vs, W)
    if method == "v":
        return solve_value(ws, vs, W)
    if n > 20 * (W + 1):
        ws, vs = group_by_weight(ws, vs, W)
        n = len(ws)
    if cap_cost > 40000 and n <= 600:
        ans = branch_and_bound(ws, vs, W, 1500)
        if ans is not None:
            return ans
        # Pareto element work is roughly 30x a big-integer digit op;
        # try the frontier with that budget, fall back to the DP.
        ans = pareto(ws, vs, W, cap_cost // 30)
        if ans is not None:
            return ans
    return dp_capacity(ws, vs, W, total_v)


def main():
    input_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = listdir(input_dir)
    name = names[0]
    for x in names:
        if x.endswith(".in"):
            name = x
            break
    with open(input_dir + "/" + name, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    out = []
    idx = 1
    for _ in range(nums[0]):
        n_items = nums[idx]
        W = nums[idx + 1]
        idx += 2
        end = idx + 2 * n_items
        ws = nums[idx:end:2]
        vs = nums[idx + 1:end:2]
        idx = end
        if sum(ws) <= W:
            out.append(str(sum(vs)))
            continue
        if ws and max(ws) <= W and min(vs) > 0:
            uws, uvs = ws, vs
        else:
            uws = [w for w, v in zip(ws, vs) if w <= W and v > 0]
            uvs = [v for w, v in zip(ws, vs) if w <= W and v > 0]
        if not uws or sum(uws) <= W:
            out.append(str(sum(uvs)))
        else:
            out.append(str(solve_case(uws, uvs, W)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    out_path = output_dir + "/" + out_name
    with open(out_path, "wb") as f:
        f.write(("\n".join(out) + "\n").encode())
    # A restrictive umask would leave the answer owner-only; the grader
    # reads it as another user, so make it world-readable explicitly.
    chmod(out_path, 0o644)


main()
