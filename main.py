"""Minimum vertex cover, exact and fast, for batches of graphs up to 40 vertices.

The answer for a graph is (vertices that touch an edge) minus the size of a
maximum independent set (MIS) of those vertices, so the work is computing the
MIS size alpha exactly.  The solver layers cheap exact reductions in front of
a bitmask branch-and-bound:

* kernelisation: a vertex of degree at most one can always be taken into
  some maximum independent set, so it and its closed neighbourhood leave
  the graph and the count grows by one;
* decomposition: alpha adds over connected components and is the maximum
  over complement components (a join of graphs);
* bipartite components are settled by Koenig's theorem through a maximum
  matching instead of search;
* everything else goes to a maximum-clique branch-and-bound on the
  complement graph (bitset greedy colouring bound, in the style of BBMC),
  seeded with a dynamic minimum-degree greedy independent set.  When the
  degrees vary enough, colouring picks low-degree vertices first through
  four degree buckets, which tightens the colour bound.

All graph state is Python integers used as bitmasks over at most 40
vertices.  Input is read from the single file in /input and answers are
written to the matching file in /output, one integer per line; standard
input and output are not used.
"""

import os

BIT = [1 << i for i in range(40)]


def mis_size(adj, active):
    """Size of a maximum independent set among the `active` vertices.

    adj[v] is the neighbour bitmask of v.  Vertices outside `active`
    (isolated vertices) are never counted here.
    """
    closed = [a | BIT[i] for i, a in enumerate(adj)]
    hadj = None  # complement adjacency inside `active`, built on first use

    def greedy_independent(mask):
        # Repeatedly take a minimum-degree vertex; a strong incumbent for
        # the branch-and-bound, and exact on many structured graphs.
        count = 0
        while mask:
            rest = mask
            pick = -1
            pick_deg = 99
            while rest:
                bit = rest & -rest
                v = bit.bit_length() - 1
                rest ^= bit
                deg = (adj[v] & mask).bit_count()
                if deg < pick_deg:
                    pick_deg = deg
                    pick = v
                if pick_deg <= 1:
                    break
            count += 1
            mask &= ~closed[pick]
        return count

    def expand(candidates, need, buckets):
        # Maximum clique of the complement graph restricted to
        # `candidates`, capped: returns the exact size when it exceeds
        # `need`, otherwise some value <= need.  Greedy colouring of the
        # complement (each colour class is a clique of the original
        # graph) bounds how large a clique below this node can grow.
        if candidates.bit_count() <= need:
            return need
        order = []
        colours = []
        colour = 0
        pending = candidates
        if buckets:
            b0, b1, b2, _b3 = buckets
            while pending:
                colour += 1
                room = pending
                while room:
                    low = (room & b0) or (room & b1) or (room & b2) or room
                    bit = low & -low
                    v = bit.bit_length() - 1
                    order.append(v)
                    colours.append(colour)
                    pending ^= bit
                    room ^= bit
                    room &= ~hadj[v]
        else:
            while pending:
                colour += 1
                room = pending
                while room:
                    bit = room & -room
                    v = bit.bit_length() - 1
                    order.append(v)
                    colours.append(colour)
                    pending ^= bit
                    room ^= bit
                    room &= ~hadj[v]
        if colour <= need:
            return need
        best = need
        rest = candidates
        for i in range(len(order) - 1, -1, -1):
            if colours[i] <= best:
                break
            v = order[i]
            sub = rest & hadj[v]
            if sub:
                got = expand(sub, best - 1, buckets)
                if got >= best:
                    best = got + 1
            elif best < 1:
                best = 1
            rest ^= BIT[v]
        return best

    def component_of(mask):
        seed = mask & -mask
        comp = seed
        frontier = seed
        while frontier:
            neighbours = 0
            fr = frontier
            while fr:
                bit = fr & -fr
                fr ^= bit
                neighbours |= adj[bit.bit_length() - 1]
            frontier = neighbours & mask & ~comp
            comp |= frontier
        return comp

    def complement_component_of(mask):
        seed = mask & -mask
        comp = seed
        rest = mask ^ seed
        queue = [seed.bit_length() - 1]
        while queue:
            v = queue.pop()
            fresh = rest & ~closed[v]
            while fresh:
                bit = fresh & -fresh
                fresh ^= bit
                comp |= bit
                rest ^= bit
                queue.append(bit.bit_length() - 1)
        return comp

    def bipartite_sides(mask):
        # Two-colouring by frontier expansion; None when an odd cycle
        # shows up as an edge inside one frontier colour.
        left = 0
        right = 0
        rest = mask
        while rest:
            seed = rest & -rest
            left |= seed
            rest ^= seed
            frontier = seed
            side = 0
            while frontier:
                neighbours = 0
                fr = frontier
                while fr:
                    bit = fr & -fr
                    fr ^= bit
                    neighbours |= adj[bit.bit_length() - 1]
                neighbours &= mask
                if neighbours & (left if side == 0 else right):
                    return None
                fresh = neighbours & rest
                if side == 0:
                    right |= fresh
                else:
                    left |= fresh
                rest &= ~fresh
                frontier = fresh
                side ^= 1
        return left, right

    def maximum_matching(left, right):
        # Greedy pass in ascending degree order first (it is already
        # perfect on dense bipartite graphs such as crowns), then Kuhn
        # augmenting paths for whatever is left unmatched.
        if left.bit_count() > right.bit_count():
            left, right = right, left
        match_right = [-1] * len(adj)
        match_left = [-1] * len(adj)
        order = []
        rest = left
        while rest:
            bit = rest & -rest
            v = bit.bit_length() - 1
            rest ^= bit
            order.append(((adj[v] & right).bit_count(), v))
        order.sort()
        size = 0
        for _deg, v in order:
            neighbours = adj[v] & right
            while neighbours:
                bit = neighbours & -neighbours
                neighbours ^= bit
                u = bit.bit_length() - 1
                if match_right[u] < 0:
                    match_right[u] = v
                    match_left[v] = u
                    size += 1
                    break
        if size == len(order):
            return size
        seen = [0] * len(adj)
        stamp = [0]

        def augment(v):
            neighbours = adj[v] & right
            while neighbours:
                bit = neighbours & -neighbours
                neighbours ^= bit
                u = bit.bit_length() - 1
                if seen[u] == stamp[0]:
                    continue
                seen[u] = stamp[0]
                if match_right[u] < 0 or augment(match_right[u]):
                    match_right[u] = v
                    match_left[v] = u
                    return True
            return False

        for _deg, v in order:
            if match_left[v] < 0:
                stamp[0] += 1
                if augment(v):
                    size += 1
        return size

    def alpha(mask, known_connected=False, known_coconnected=False):
        # Kernel: take every vertex of degree at most one.
        taken = 0
        while mask:
            rest = mask
            leaf = -1
            while rest:
                bit = rest & -rest
                v = bit.bit_length() - 1
                rest ^= bit
                if (adj[v] & mask).bit_count() <= 1:
                    leaf = v
                    break
            if leaf < 0:
                break
            taken += 1
            mask &= ~closed[leaf]
        if not mask:
            return taken
        # Alpha adds over connected components.
        if not (known_connected and taken == 0):
            comp = component_of(mask)
            if comp != mask:
                return taken + alpha(comp, True) + alpha(mask ^ comp)
        # Alpha is the maximum over complement components (a join).
        if not (known_coconnected and taken == 0):
            comp = complement_component_of(mask)
            if comp != mask:
                first = alpha(comp, False, True)
                rest_alpha = alpha(mask ^ comp)
                return taken + (first if first > rest_alpha else rest_alpha)
        # Bipartite: alpha = vertices - maximum matching (Koenig).
        sides = bipartite_sides(mask)
        if sides is not None:
            return taken + mask.bit_count() - maximum_matching(sides[0], sides[1])
        # Degree buckets for the colouring order, only when the degree
        # spread is wide enough for the ordering to matter.
        buckets = None
        degrees = []
        rest = mask
        low_deg = 99
        high_deg = -1
        while rest:
            bit = rest & -rest
            v = bit.bit_length() - 1
            rest ^= bit
            deg = (adj[v] & mask).bit_count()
            degrees.append((deg, v))
            if deg < low_deg:
                low_deg = deg
            if deg > high_deg:
                high_deg = deg
        if high_deg - low_deg >= 4 and len(degrees) >= 16:
            degrees.sort()
            buckets = [0, 0, 0, 0]
            total = len(degrees)
            for i, (_deg, v) in enumerate(degrees):
                buckets[min(3, i * 4 // total)] |= BIT[v]
        build_complement()
        incumbent = greedy_independent(mask)
        got = expand(mask, incumbent, buckets)
        return taken + (got if got > incumbent else incumbent)

    def build_complement():
        nonlocal hadj
        if hadj is None:
            hadj = [0] * len(adj)
            rest = active
            while rest:
                bit = rest & -rest
                v = bit.bit_length() - 1
                rest ^= bit
                hadj[v] = active & ~adj[v] & ~bit

    return alpha(active)


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    answers = []
    pos = 1
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        while pos < end:
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        active = 0
        for i, neighbours in enumerate(adj):
            if neighbours:
                active |= BIT[i]
        cover = active.bit_count() - mis_size(adj, active)
        answers.append(str(cover))
    with open("/output/" + name[:-2] + "out", "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
