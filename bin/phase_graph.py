"""Build two-haplotype components from reliable pairs of marker states."""

from collections import defaultdict


def components(links):
    """Return coherent blocks and the number of rejected contradictory cycles.

    links[(site1,site2)] maps (state1,state2) to fragment multiplicity.
    A vertex carries two ordered states. An edge specifies whether the orders
    are aligned or swapped. Missing sequence never supplies a negative vote.
    """
    graph = defaultdict(list)
    for (left, right), counts in links.items():
        top = sorted(counts.items(), key=lambda t: -t[1])
        if len(top) < 2 or left == right:
            continue
        ((a, b), x), ((c, d), y) = top[:2]
        if a == c or b == d or y < max(5, .08 * (x+y)):
            continue
        if sum(counts.values()) - x - y > .03 * (x+y):
            continue
        graph[left].append((right, (a, c), (b, d)))
        graph[right].append((left, (b, d), (a, c)))
    seen, blocks, conflicts = set(), [], 0
    for root in sorted(graph):
        if root in seen:
            continue
        block = {root: graph[root][0][1]}
        stack = [root]
        consistent = True
        while stack:
            u = stack.pop()
            seen.add(u)
            for v, src, dst in graph[u]:
                if block[u] == src[::-1]:
                    dst = dst[::-1]
                elif block[u] != src:
                    consistent = False
                if v not in block:
                    block[v] = dst
                    stack.append(v)
                elif block[v] != dst:
                    consistent = False
        if consistent:
            blocks.append(block)
        else:
            conflicts += 1
    return blocks, conflicts


def phase_cost(row, blocks):
    """Count marker mismatches to the closer haplotype in each block."""
    cost = 0
    for block in blocks:
        x = y = 0
        for site, (a, b) in block.items():
            if row[site] == a:
                x += 1
            elif row[site] == b:
                y += 1
        cost += min(x, y)
    return cost


def genomic_exclusions(blocks, size):
    """Exclude pairs contradicting a block even at non-adjacent typed sites."""
    excluded = [0] * size
    for block in blocks:
        left = right = 0
        for a, b in block.values():
            left |= a
            right |= b
        switched = left & right
        for i in range(size):
            bit = 1 << i
            if bit & switched:
                excluded[i] = (1 << size) - 1
            elif bit & left:
                excluded[i] |= left
            elif bit & right:
                excluded[i] |= right
            # A recombinant reference is inconsistent with any partner.
            excluded[i] |= switched
    return excluded
