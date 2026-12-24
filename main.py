"""Set Cover Blitz entry: fewest subsets that cover everything, fast.

Approach for one instance (universe size U, up to 64 subsets):
  * Count how many subsets hold each element and how big those subsets
    are. An element held by nobody makes the answer -1; a subset that
    already holds everything makes it 1.
  * Renumber the elements hardest-first (held by few, small subsets),
    then turn every subset into a bit mask over the new numbering.
    Duplicate and empty masks are dropped.
  * Two cheap lower bounds: the largest subsets must together reach U
    elements, and a packing of elements that pairwise share no subset
    needs one distinct subset per packed element.
  * A greedy pass (biggest fresh gain first, rarity of the elements it
    covers breaking ties) gives an upper bound.
  * Between the bounds, an exact decision search asks whether k
    subsets can cover, starting just under the greedy count and
    stepping down. It branches on the lowest uncovered bit -- a hard
    element, thanks to the renumbering -- tries that element's subsets
    by decreasing fresh gain, skips candidates dominated by one
    already tried, prunes with the packing bound and the largest
    subset size, and memoises uncovered masks that already failed
    with at least as many picks left. The first k that fails proves
    k + 1 minimal; if every k down to the lower bound succeeds, the
    bound itself is the answer.
"""
import os
import sys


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
    ranking = sorted(range(universe),
                     key=lambda e: (holder_sizes[e], holders[e]))
    bit_of = [0] * universe
    rarity = [0.0] * universe
    for position, element in enumerate(ranking):
        bit_of[element] = 1 << position
        rarity[position] = 1.0 / holders[element]

    everything = (1 << universe) - 1
    masks = []
    widths = []
    seen_masks = set()
    for group in groups:
        mask = 0
        for element in group:
            mask |= bit_of[element]
        if mask and mask not in seen_masks:
            seen_masks.add(mask)
            masks.append(mask)
            widths.append(len(group))

    # For every element: which masks hold it, and the union of those
    # masks (its neighbourhood, used by the packing bound).
    holding = [[] for _ in range(universe)]
    neighbourhood = [0] * universe
    for mask in masks:
        rest = mask
        while rest:
            low = rest & -rest
            element = low.bit_length() - 1
            holding[element].append(mask)
            neighbourhood[element] |= mask
            rest ^= low
    widest = max(widths)
    # Widest holders first: the decision search then meets its most
    # promising candidates early, before the gain sort even runs.
    for element in range(universe):
        holding[element].sort(key=int.bit_count, reverse=True)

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
        leftover &= ~neighbourhood[element]
    if packed > lower:
        lower = packed

    # Greedy upper bound. Score a mask by fresh gain, then by how
    # rare the elements it holds are.
    mask_rarity = []
    for mask in masks:
        score = 0.0
        rest = mask
        while rest:
            low = rest & -rest
            score += rarity[low.bit_length() - 1]
            rest ^= low
        mask_rarity.append(score)
    uncovered = everything
    upper = 0
    while uncovered:
        chosen = 0
        chosen_gain = -1
        chosen_score = -1.0
        for index, mask in enumerate(masks):
            gain = (mask & uncovered).bit_count()
            if gain > chosen_gain or (
                    gain == chosen_gain
                    and mask_rarity[index] > chosen_score):
                chosen_gain = gain
                chosen_score = mask_rarity[index]
                chosen = mask
        upper += 1
        uncovered &= ~chosen
    if lower >= upper:
        return upper

    failed_with = {}

    def can_cover(uncovered, picks):
        if not uncovered:
            return True
        if picks == 0:
            return False
        if uncovered.bit_count() > picks * widest:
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
            leftover &= ~neighbourhood[other]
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
