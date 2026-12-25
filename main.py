"""Set Cover Blitz entry: fewest subsets that cover everything, fast.

Approach for one instance (universe size U, up to 64 subsets):
  * Count how many subsets hold each element and how big those subsets
    are. An element held by nobody makes the answer -1; a subset that
    already holds everything makes it 1.
  * Renumber the elements hardest-first (held by few, small subsets),
    then turn every subset into a bit mask over the new numbering.
    Duplicate and empty masks are dropped. For every element we keep
    the masks holding it (widest first), their complements, and the
    union of those masks (its neighbourhood).
  * Three cheap lower bounds: the largest subsets must together reach
    U elements; a packing of elements that pairwise share no subset
    needs one distinct subset per packed element; and a weighted
    (invmax) bound giving each element weight 1/(largest subset
    holding it), so every subset's weights sum to at most 1 and the
    total weight bounds the number of picks. The invmax weights are
    kept in exact integer arithmetic, scaled by lcm(1..40) (the
    kit caps U at 40, with at most 64 subsets), so no float
    rounding can ever push the bound above the true optimum.
  * A beam search gives the incumbent upper bound: branch on the
    hardest uncovered element's holders, keep the 48 states with
    the smallest popcount (fewest elements left), breaking ties at
    the cut in favour of states that still hold the fewest of the
    16 rarest, lowest-numbered bits, and count the levels until
    some state is fully covered. Unlike a plain greedy cover this
    almost always lands on the optimum, so the exact search below
    rarely has to find a cover, only to prove that one fewer
    subset cannot work.
  * Between the bounds, an exact decision DFS asks whether k
    subsets can cover, starting at upper bound minus one and
    stepping down. It branches on the lowest uncovered bit -- a
    hard element, thanks to the renumbering -- tries that
    element's subsets by decreasing fresh gain, skips candidates
    dominated by one already tried, prunes with the packing bound
    and with the total width of the k largest subsets, and
    memoises uncovered masks that already failed with at least as
    many picks left. The first k that fails proves k + 1 minimal;
    if every k down to the lower bound succeeds, the bound itself
    is the answer.
  * File IO: the first file under /input is solved and the answers
    are written to the matching name under /output; with no input
    file present the same parser runs stdin to stdout instead.
"""
import os
import sys
from math import lcm

# Exact integer weights for the weighted bound: _INV[d] / _LCM = 1/d.
_LCM = lcm(*range(1, 41))
_INV = [0] + [_LCM // d for d in range(1, 41)]


def minimum_cover(universe, groups):
    """groups: subsets as element lists. Returns the size of the
    smallest subfamily covering 0..universe-1, or -1 if none does."""
    holders = [0] * universe
    holder_sizes = [0] * universe
    for group in groups:
        width = len(group)
        if width == universe:
            return 1
        for element in group:
            holders[element] += 1
            holder_sizes[element] += width
    if 0 in holders:
        return -1

    # Hardest element gets bit 0, so the lowest set bit of any
    # uncovered mask is always a good branching choice.
    ranking = [element for _, _, element in sorted(
        zip(holder_sizes, holders, range(universe)))]
    bit_of = [0] * universe
    for position, element in enumerate(ranking):
        bit_of[element] = 1 << position

    everything = (1 << universe) - 1
    masks = []
    widths = []
    seen_masks = set()
    bit_get = bit_of.__getitem__
    for group in groups:
        mask = sum(map(bit_get, group))
        if mask and mask not in seen_masks:
            seen_masks.add(mask)
            masks.append(mask)
            widths.append(len(group))

    # For every element: which masks hold it, their complements (for
    # removing a chosen subset from a state), and the union of those
    # masks (its neighbourhood, used by the packing bound).
    holding = [[] for _ in range(universe)]
    holding_rest = [[] for _ in range(universe)]
    neighbourhood = [0] * universe
    for mask in masks:
        rest = mask
        complement = everything ^ mask
        while rest:
            low = rest & -rest
            element = low.bit_length() - 1
            holding[element].append(mask)
            holding_rest[element].append(complement)
            neighbourhood[element] |= mask
            rest ^= low
    neighbourhood_rest = [everything ^ hood for hood in neighbourhood]
    # Widest holders first: the decision search then meets its most
    # promising candidates early, before the gain sort even runs.
    for element in range(universe):
        pairs = sorted(zip(holding[element], holding_rest[element]),
                       key=lambda pair: pair[0].bit_count(), reverse=True)
        holding[element] = [pair[0] for pair in pairs]
        holding_rest[element] = [pair[1] for pair in pairs]

    # Lower bound, part one: biggest subsets first until their widths
    # add up to the universe.
    widths.sort(reverse=True)
    covered = 0
    lower = 0
    for width in widths:
        covered += width
        lower += 1
        if covered >= universe:
            break
    # Lower bound, part two: greedily pack elements that share no
    # subset; each packed element forces a separate pick.
    leftover = everything
    packed = 0
    while leftover:
        element = (leftover & -leftover).bit_length() - 1
        packed += 1
        leftover &= neighbourhood_rest[element]
    if packed > lower:
        lower = packed
    # Lower bound, part three: the weighted bound described above,
    # in exact integer arithmetic.
    weight_total = 0
    for element in range(universe):
        weight_total += _INV[holding[element][0].bit_count()]
    weighted = -(-weight_total // _LCM)
    if weighted > lower:
        lower = weighted

    # Beam upper bound. The low 16 bits are the hardest elements
    # (renumbering put them first), so at the 48-state cut a state
    # that has already cleared more of those rare bits is preferred
    # over an equal-popcount state still holding them: rare elements
    # have the fewest holders, hence the least freedom later.
    rare = (1 << 16) - 1
    states = {everything}
    upper = 0
    while True:
        nxt = set()
        for state in states:
            element = (state & -state).bit_length() - 1
            for complement in holding_rest[element]:
                nxt.add(state & complement)
        upper += 1
        if 0 in nxt:
            break
        if len(nxt) > 48:
            buckets = [[] for _ in range(universe + 1)]
            for state in nxt:
                buckets[state.bit_count()].append(state)
            kept = []
            for bucket in buckets:
                if len(kept) + len(bucket) <= 48:
                    kept.extend(bucket)
                else:
                    bucket.sort(
                        key=lambda state: (state & rare).bit_count())
                    kept.extend(bucket[:48 - len(kept)])
                    break
            nxt = set(kept)
        states = nxt
    if lower >= upper:
        return upper

    # Total width of the k largest subsets, for pruning: k picks can
    # cover at most that many elements.
    width_prefix = [0]
    for width in widths:
        width_prefix.append(width_prefix[-1] + width)
    failed_with = {}

    def can_cover(uncovered, picks):
        if not uncovered:
            return True
        if picks == 0:
            return False
        if uncovered.bit_count() > width_prefix[picks]:
            return False
        known = failed_with.get(uncovered)
        if known is not None and known >= picks:
            return False
        element = (uncovered & -uncovered).bit_length() - 1
        if picks == 1:
            for mask in holding[element]:
                if mask & uncovered == uncovered:
                    return True
            failed_with[uncovered] = 1
            return False
        # Packing bound on what is still uncovered.
        leftover = uncovered
        packed = 0
        while leftover:
            other = (leftover & -leftover).bit_length() - 1
            packed += 1
            if packed > picks:
                failed_with[uncovered] = picks
                return False
            leftover &= neighbourhood_rest[other]
        # Distinct fresh gains only: two holders covering the same
        # uncovered elements are the same move, tried once.
        gains = list({mask & uncovered for mask in holding[element]})
        gains.sort(key=int.bit_count, reverse=True)
        tried = []
        for gain in gains:
            dominated = False
            for earlier in tried:
                if not gain & ~earlier:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(gain)
            if can_cover(uncovered ^ gain, picks - 1):
                return True
        failed_with[uncovered] = picks
        return False

    picks = upper - 1
    while picks >= lower:
        if can_cover(everything, picks):
            picks -= 1
        else:
            return picks + 1
    return lower


def parse_and_solve(payload):
    numbers = list(map(int, payload.split()))
    if not numbers:
        return b""
    answers = []
    cursor = 1
    for _ in range(numbers[0]):
        universe = numbers[cursor]
        count = numbers[cursor + 1]
        cursor += 2
        groups = []
        for _ in range(count):
            width = numbers[cursor]
            cursor += 1
            groups.append(numbers[cursor:cursor + width])
            cursor += width
        answers.append(str(minimum_cover(universe, groups)))
    return (chr(10).join(answers) + chr(10)).encode()


def entrypoint():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as handle:
            payload = handle.read()
        result = parse_and_solve(payload)
        os.makedirs("/output", exist_ok=True)
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "wb") as handle:
            handle.write(result)
    else:
        sys.stdout.buffer.write(parse_and_solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    entrypoint()
