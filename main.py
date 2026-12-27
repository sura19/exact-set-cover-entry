import os
import sys
from bisect import bisect_left
from functools import reduce
from math import ceil, sqrt
from operator import or_

BIT = [1 << i for i in range(40)]


def solve_one(U, masks, cand_idx, cand_mask, conflict, V):
    full = (1 << U) - 1
    M = len(masks)
    deg = [len(c) for c in cand_idx]
    order = sorted(range(U), key=deg.__getitem__)
    opairs = [(BIT[e], e) for e in order]
    sizes = [s.bit_count() for s in masks]
    for e in range(U):
        cand_idx[e].sort(key=lambda j: -sizes[j])
    topk = [0]
    for s in sorted(sizes, reverse=True):
        topk.append(topk[-1] + s)
    maxsize = topk[1] if M else 0

    # root lower bounds: element packing (degree order), fractional
    # weights 1/(largest subset containing e), and subset sizes
    allowed = full
    lb = 0
    for bit, e in opairs:
        if allowed & bit:
            lb += 1
            allowed &= ~conflict[e]
            if not allowed:
                break
    wsum = 0.0
    for e in range(U):
        wsum += 1.0 / max(sizes[j] for j in cand_idx[e])
    lb = max(lb, ceil(wsum - 1e-9), bisect_left(topk, U))

    # greedy upper bounds: plain gain, gain with rarity tie-break,
    # and weighted gain (weights 1/sqrt(degree)); redundant subsets
    # are dropped from each cover
    rarity = [0.0] * M
    for j, s in enumerate(masks):
        tot = 0.0
        m = s
        while m:
            b = m & -m
            tot += 1.0 / deg[b.bit_length() - 1]
            m ^= b
        rarity[j] = tot
    ew = [1.0 / sqrt(d) for d in deg]
    best = M + 1
    for mode in range(3):
        rem = full
        chosen = []
        while rem:
            bj = -1
            bs = None
            for j, s in enumerate(masks):
                part = s & rem
                g = part.bit_count()
                if not g:
                    continue
                if mode == 0:
                    sc = g
                elif mode == 1:
                    sc = (g, rarity[j])
                else:
                    tot = 0.0
                    m = part
                    while m:
                        b = m & -m
                        tot += ew[b.bit_length() - 1]
                        m ^= b
                    sc = tot
                if bs is None or sc > bs:
                    bs = sc
                    bj = j
            chosen.append(masks[bj])
            rem &= ~masks[bj]
        cnt_e = [0] * U
        for s in chosen:
            m = s
            while m:
                b = m & -m
                cnt_e[b.bit_length() - 1] += 1
                m ^= b
        bb = len(chosen)
        for s in chosen:
            m = s
            ok = True
            while m:
                b = m & -m
                if cnt_e[b.bit_length() - 1] < 2:
                    ok = False
                    break
                m ^= b
            if ok:
                bb -= 1
                m = s
                while m:
                    b = m & -m
                    cnt_e[b.bit_length() - 1] -= 1
                    m ^= b
        if bb < best:
            best = bb
    if lb >= best:
        return best

    # packed subset gains: one byte per subset in a big int, updated
    # by subtracting the unit vectors of newly covered elements
    ONES = sum(1 << (8 * j) for j in range(M))
    HIGHS = 0x80 * ONES
    pairs = (M + 1) // 2
    EVEN = sum(0xFF << (16 * j) for j in range(pairs))
    O32 = sum(1 << (16 * j) for j in range(pairs))
    SHIFT = 16 * (pairs - 1)
    packed0 = sum(sizes[j] << (8 * j) for j in range(M))
    best_box = [best]

    def dfs(rem, d, excluded, packed,
            masks=masks, cand_idx=cand_idx, cand_mask=cand_mask,
            conflict=conflict, opairs=opairs, topk=topk, ONES=ONES,
            HIGHS=HIGHS, EVEN=EVEN, O32=O32, SHIFT=SHIFT, V=V,
            best_box=best_box, lb=lb, maxsize=maxsize):
        if not rem:
            if d < best_box[0]:
                best_box[0] = d
            return
        budget = best_box[0] - d - 1
        if budget < 0:
            return
        if budget == 0:
            for bit, e in opairs:
                if rem & bit:
                    for j in cand_idx[e]:
                        if not (excluded >> j) & 1 and masks[j] & rem == rem:
                            best_box[0] = d + 1
                            return
                    return
            return
        pop = rem.bit_count()
        if topk[budget] < pop:
            return
        # packing bound: elements pairwise sharing no subset
        allowed = rem
        cnt = 0
        while allowed:
            b = allowed & -allowed
            cnt += 1
            if cnt > budget:
                return
            allowed &= ~conflict[b.bit_length() - 1]
        # dynamic size bound: sum of the budget largest gains (SWAR
        # over the packed gain bytes) must reach the uncovered count
        lo = 0
        hi = maxsize + 1
        ph = packed | HIGHS
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if ((ph - mid * ONES) & HIGHS).bit_count() >= budget:
                lo = mid
            else:
                hi = mid
        t = lo
        bits = (ph - (t + 1) * ONES) & HIGHS
        cnt_gt = bits.bit_count()
        x = packed & ((bits >> 7) * 0xFF)
        x = (x & EVEN) + ((x >> 8) & EVEN)
        tot = ((x * O32) >> SHIFT) & 0xFFFF
        if tot + t * (budget - cnt_gt) < pop:
            return
        # branch on one of the rarest uncovered elements: the one
        # with fewest still-available covering subsets
        e = -1
        best_cnt = 99
        seen = 0
        for bit, ee in opairs:
            if rem & bit:
                c = (cand_mask[ee] & ~excluded).bit_count()
                if c == 0:
                    return
                if c < best_cnt:
                    best_cnt = c
                    e = ee
                    if c <= 2:
                        break
                seen += 1
                if seen >= 5:
                    break
        cand_list = [j for j in cand_idx[e] if not (excluded >> j) & 1]
        cand_list = [j for _, j in sorted(
            [((((packed >> (8 * j)) & 0xFF) << 6) + (63 - r), j)
             for r, j in enumerate(cand_list)], reverse=True)]
        # drop candidates whose covered part is contained in another's;
        # branch include candidate i and exclude the earlier ones
        kept = []
        kept_parts = []
        for j in cand_list:
            part = masks[j] & rem
            for tp in kept_parts:
                if part | tp == tp:
                    break
            else:
                kept.append(j)
                kept_parts.append(part)
        excl = excluded
        for j in kept:
            part = masks[j] & rem
            delta = 0
            m = part
            while m:
                b = m & -m
                delta += V[b.bit_length() - 1]
                m ^= b
            dfs(rem & ~part, d + 1, excl, packed - delta)
            excl |= 1 << j
            if best_box[0] == lb:
                return

    dfs(full, 0, 0, packed0)
    return best_box[0]


def main():
    try:
        names = os.listdir('/input')
    except OSError:
        names = []
    if names:
        name = names[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
        name = None
    ints = list(map(int, data.split()))
    if not ints:
        return
    pos = 1
    answers = []
    for _ in range(ints[0]):
        U = ints[pos]
        M = ints[pos + 1]
        pos += 2
        cand_idx = [[] for _ in range(U)]
        cand_mask = [0] * U
        conflict = [0] * U
        V = [0] * U
        masks = []
        seen = set()
        union = 0
        for _ in range(M):
            k = ints[pos]
            pos += 1
            elems = ints[pos:pos + k]
            pos += k
            mask = sum(map(BIT.__getitem__, elems))
            if mask.bit_count() != k:
                # duplicate elements in the line: the sum carried
                elems = list(set(elems))
                mask = sum(map(BIT.__getitem__, elems))
            if mask and mask not in seen:
                seen.add(mask)
                j = len(masks)
                masks.append(mask)
                union |= mask
                unit = 1 << (8 * j)
                bitj = 1 << j
                for e in elems:
                    cand_idx[e].append(j)
                    cand_mask[e] |= bitj
                    conflict[e] |= mask
                    V[e] |= unit
        if union != (1 << U) - 1:
            answers.append(-1)
        else:
            answers.append(solve_one(U, masks, cand_idx, cand_mask,
                                     conflict, V))
    out = '\n'.join(map(str, answers)) + '\n'
    if name is not None:
        out_name = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
        with open('/output/' + out_name, 'w') as f:
            f.write(out)
    else:
        sys.stdout.write(out)


if __name__ == '__main__':
    main()
