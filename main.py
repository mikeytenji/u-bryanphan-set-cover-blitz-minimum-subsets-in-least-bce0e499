"""Set Cover Blitz: exact minimum set cover, solved as fast as possible.

Method, per instance:
  * elements are renumbered so the ones held by small, few subsets come
    first; subsets become 40-bit masks, empty and duplicate subsets are
    dropped, and an element in no subset answers -1 at once;
  * a lower bound is the better of a largest-subsets size bound and a
    greedy packing bound (elements no two of which share a subset);
  * a greedy cover (most new elements first, ties towards subsets
    holding rare elements) gives an upper bound;
  * an exact decision search (can k subsets cover?) then runs for
    k = upper bound - 1, upper bound - 2, ... down to the lower bound.
    It branches on the first uncovered element -- by the renumbering,
    a hard one to cover -- trying its subsets by decreasing gain, and
    prunes with the packing bound on the uncovered elements and with
    the largest subset size. The first k that fails proves k + 1 is
    the minimum; if every k down to the lower bound works, that bound
    is the minimum.
"""
import os
import sys


def solve(U, lists):
    """lists: the subsets as lists of elements. Returns the minimum
    number of subsets covering 0..U-1, or -1 if impossible."""
    deg = [0] * U
    szsum = [0] * U
    for lst in lists:
        z = len(lst)
        if z == U:
            return 1
        for e in lst:
            deg[e] += 1
            szsum[e] += z
    if 0 in deg:
        return -1

    # Renumber: element 0 is the hardest to cover (held by few, small
    # subsets), so the lowest set bit of any uncovered mask is a good
    # branching element and packing scans go in a good order.
    order = sorted(range(U), key=lambda e: (szsum[e], deg[e]))
    newbit = [0] * U
    inv_deg = [0.0] * U
    for new, old in enumerate(order):
        newbit[old] = 1 << new
        inv_deg[new] = 1.0 / deg[old]

    full = (1 << U) - 1
    seen = set()
    subs = []
    sizes = []
    for lst in lists:
        mask = 0
        for e in lst:
            mask |= newbit[e]
        if mask and mask not in seen:
            seen.add(mask)
            subs.append(mask)
            sizes.append(len(lst))

    elem_subs = [[] for _ in range(U)]
    neigh = [0] * U
    for s in subs:
        x = s
        while x:
            b = x & -x
            e = b.bit_length() - 1
            elem_subs[e].append(s)
            neigh[e] |= s
            x ^= b
    maxsz = max(sizes)

    # Lower bound: largest subsets must add up to U; packed elements
    # (pairwise sharing no subset) each need a subset of their own.
    sizes.sort(reverse=True)
    acc = 0
    lb = 0
    for z in sizes:
        acc += z
        lb += 1
        if acc >= U:
            break
    rem = full
    c = 0
    while rem:
        e = (rem & -rem).bit_length() - 1
        c += 1
        rem &= ~neigh[e]
    if c > lb:
        lb = c

    # Upper bound: greedy cover, ties towards rare elements.
    rarity = []
    for s in subs:
        t = 0.0
        x = s
        while x:
            b = x & -x
            t += inv_deg[b.bit_length() - 1]
            x ^= b
        rarity.append(t)
    unc = full
    ub = 0
    while unc:
        best = 0
        best_gain = -1
        best_rarity = -1.0
        for i, s in enumerate(subs):
            g = (s & unc).bit_count()
            if g > best_gain or (g == best_gain and rarity[i] > best_rarity):
                best_gain = g
                best_rarity = rarity[i]
                best = s
        ub += 1
        unc &= ~best
    if lb >= ub:
        return ub

    def dfs(unc, k, neigh=neigh, elem_subs=elem_subs, maxsz=maxsz):
        if not unc:
            return True
        if k == 0:
            return False
        if unc.bit_count() > k * maxsz:
            return False
        e = (unc & -unc).bit_length() - 1
        if k == 1:
            for s in elem_subs[e]:
                if s & unc == unc:
                    return True
            return False
        # Packing bound on the uncovered elements.
        rem = unc
        c = 0
        while rem:
            ee = (rem & -rem).bit_length() - 1
            c += 1
            if c > k:
                return False
            rem &= ~neigh[ee]
        cands = [s & unc for s in elem_subs[e]]
        cands.sort(key=int.bit_count, reverse=True)
        tried = []
        for g in cands:
            for h in tried:
                if not g & ~h:
                    break
            else:
                tried.append(g)
                if dfs(unc ^ g, k - 1):
                    return True
        return False

    k = ub - 1
    while k >= lb:
        if dfs(full, k):
            k -= 1
        else:
            return k + 1
    return lb


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    out = []
    i = 1
    for _ in range(nums[0]):
        U = nums[i]
        M = nums[i + 1]
        i += 2
        lists = []
        for _ in range(M):
            k = nums[i]
            i += 1
            lists.append(nums[i:i + k])
            i += k
        out.append(str(solve(U, lists)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = run(data)
        os.makedirs("/output", exist_ok=True)
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
