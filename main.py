import os
from math import ceil


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    out = []
    p = 1
    for _ in range(nums[0]):
        U = nums[p]
        M = nums[p + 1]
        p += 2
        masks = []
        union = 0
        for _ in range(M):
            k = nums[p]
            p += 1
            mask = 0
            for e in nums[p:p + k]:
                mask |= 1 << e
            p += k
            masks.append(mask)
            union |= mask
        full = (1 << U) - 1
        if union != full:
            out.append("-1")
            continue
        # Keep only maximal subsets: a subset of another subset is never
        # needed in a minimum cover.
        masks = sorted(set(masks), key=int.bit_count, reverse=True)
        kept = []
        for m in masks:
            if not m:
                continue
            for big in kept:
                if m | big == big:
                    break
            else:
                kept.append(m)
        if kept[0] == full:
            out.append("1")
            continue
        deg = [0] * U
        elems = []
        coverers = [[] for _ in range(U)]
        for j, m in enumerate(kept):
            es = []
            x = m
            while x:
                b = x & -x
                e = b.bit_length() - 1
                es.append(e)
                deg[e] += 1
                coverers[e].append(j)
                x ^= b
            elems.append(es)
        # Dual weights w (sum over any subset <= 1, so sum(w) bounds the
        # cover size from below, and sum of w over uncovered elements
        # bounds the sets still needed). Start with water-filling:
        # raise w_e at rate 1/deg(e), freezing elements of tight subsets.
        rate = [1.0 / d for d in deg]
        counts = [sum(map(rate.__getitem__, es)) for es in elems]
        slack = [1.0] * len(kept)
        w = [0.0] * U
        active = full
        while active:
            delta = min(s / c for s, c in zip(slack, counts) if c > 1e-15)
            x = active
            while x:
                b = x & -x
                e = b.bit_length() - 1
                w[e] += delta * rate[e]
                x ^= b
            slack = [s - delta * c for s, c in zip(slack, counts)]
            frozen = 0
            for m, s, c in zip(kept, slack, counts):
                if c > 1e-15 and s < 1e-12:
                    frozen |= m & active
            x = frozen
            while x:
                b = x & -x
                e = b.bit_length() - 1
                r = rate[e]
                for j in coverers[e]:
                    counts[j] -= r
                x ^= b
            active &= ~frozen
        # Greedy upper bound; if it already meets the water-filling lower
        # bound, no search (or gradient improvement) is needed.
        u = full
        g = 0
        while u:
            gains = [(m & u).bit_count() for m in kept]
            best = max(gains)
            u &= ~kept[gains.index(best)]
            g += 1
        smax0 = kept[0].bit_count()
        if g == max(ceil(sum(w) - 1e-7), (U + smax0 - 1) // smax0):
            out.append(str(g))
            continue
        # Improve w by penalty-gradient ascent on
        # sum(w) - 25 * sum(max(0, load - 1)^2), then rescale to feasible.
        # Small instances search fast enough without it.
        for _ in range(10 if U >= 28 else 0):
            loads = [sum(map(w.__getitem__, es)) for es in elems]
            viol = [l - 1.0 if l > 1.0 else 0.0 for l in loads]
            grad = [1.0 - 50.0 * sum(map(viol.__getitem__, coverers[e]))
                    for e in range(U)]
            w = [x + 0.005 * g if x + 0.005 * g > 0 else 0.0
                 for x, g in zip(w, grad)]
        loads = [sum(map(w.__getitem__, es)) for es in elems]
        ml = max(loads)
        if ml > 1.0:
            w = [x / ml for x in w]
            loads = [l / ml for l in loads]
        # Renumber elements rarest-first, so the lowest set bit of the
        # uncovered mask is a least-covered uncovered element.
        order = sorted(range(U), key=deg.__getitem__)
        newbit = [0] * U
        w2 = [0.0] * U
        for i, e in enumerate(order):
            newbit[e] = 1 << i
            w2[i] = w[e]
        pairs = []
        for m, ld in zip(kept, loads):
            nm = 0
            x = m
            while x:
                b = x & -x
                nm |= newbit[b.bit_length() - 1]
                x ^= b
            pairs.append((ld, nm))
        pairs.sort(reverse=True)
        sets = [nm for ld, nm in pairs]
        elem_sets = [[] for _ in range(U)]
        conflict = [0] * U
        for ld, m in pairs:
            x = m
            while x:
                b = x & -x
                e = b.bit_length() - 1
                elem_sets[e].append((m, ld))
                conflict[e] |= m
                x ^= b
        smax = max(m.bit_count() for m in sets)
        wsum = sum(w2)
        # Packing lower bound: elements no two of which share a subset.
        u = full
        pk = 0
        while u:
            e = (u & -u).bit_length() - 1
            pk += 1
            u &= ~conflict[e]
        lb = max(ceil(wsum - 1e-7), (U + smax - 1) // smax, pk)
        if g == lb:
            out.append(str(g))
            continue
        # Chunk tables for fast weight-of-mask lookups.
        tables = []
        for c in range(5):
            t = [0.0]
            for i in range(c * 8, min(c * 8 + 8, U)):
                wi = w2[i]
                t = t + [x + wi for x in t]
            while len(t) < 256:
                t.append(t[-1])
            tables.append(t)
        t0, t1, t2, t3, t4 = tables
        failed = {}

        def dfs(u, k, ws, elem_sets=elem_sets, failed=failed, smax=smax):
            if not u:
                return True
            if ws > k + 1e-7 or u.bit_count() > k * smax:
                return False
            e = (u & -u).bit_length() - 1
            if k == 1:
                for s, ld in elem_sets[e]:
                    if not u & ~s:
                        return True
                return False
            if failed.get(u, -1) >= k:
                return False
            # A set in a k-cover of u must gain at least this much weight:
            # the chosen sets' gains sum to at least ws, each at most 1,
            # so each gain is at least 1 - (k - ws).
            need = 1.0 - (k - ws)
            cands = []
            for s, ld in elem_sets[e]:
                if ld < need - 1e-7:
                    break
                gg = s & u
                gw = (t0[gg & 255] + t1[gg >> 8 & 255] + t2[gg >> 16 & 255]
                      + t3[gg >> 24 & 255] + t4[gg >> 32])
                if gw >= need - 1e-7:
                    cands.append((gw, gg))
            cands.sort(reverse=True)
            for gw, gg in cands:
                if dfs(u ^ gg, k - 1, ws - gw):
                    return True
            failed[u] = k
            return False

        k = lb
        while not dfs(full, k, wsum):
            k += 1
        out.append(str(k))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
            f.write(solve(data))
    else:
        os.write(1, solve(os.read(0, 1 << 26)))


if __name__ == "__main__":
    main()
