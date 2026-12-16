"""Exact minimum vertex cover sizes for batches of graphs with N <= 40.

For every connected component the cover size is derived from the size of
a maximum independent set (cover = vertices - alpha), except bipartite
components where Koenig's theorem equates the cover with a maximum
matching.  Non-bipartite components run a bitmask branch-and-bound in
the Tomita/BBMC family: candidates live in one Python int, a greedy
clique cover colours them (each colour class is a clique, hence holds
at most one independent vertex, so the class index bounds the branch),
and branching starts at the highest colour class.  A greedy independent
set seeds the incumbent.  Sparse graphs are relabelled by ascending
degree first, which tightens the clique cover considerably.
"""
from os import listdir


def max_matching(adj, side):
    """Maximum matching cardinality; ``side`` masks one bipartite part."""
    partner = {}
    taken = 0
    greedy_done = set()
    rest = side
    while rest:
        bit = rest & -rest
        v = bit.bit_length() - 1
        rest ^= bit
        free = adj[v] & ~taken
        if free:
            pick = free & -free
            partner[pick.bit_length() - 1] = v
            greedy_done.add(v)
            taken |= pick

    def augment(v, seen):
        nbrs = adj[v]
        while nbrs:
            bit = nbrs & -nbrs
            u = bit.bit_length() - 1
            nbrs ^= bit
            if seen >> u & 1:
                continue
            seen |= bit
            if u not in partner or augment(partner[u], seen):
                partner[u] = v
                return True
        return False

    size = len(greedy_done)
    rest = side
    while rest:
        bit = rest & -rest
        v = bit.bit_length() - 1
        rest ^= bit
        if v not in greedy_done and augment(v, 0):
            size += 1
    return size


def cover_size(adj, n):
    """Exact minimum vertex cover size of one graph given adjacency masks."""
    incumbent = 0

    def search(candidates, chosen):
        nonlocal incumbent
        if chosen + candidates.bit_count() <= incumbent:
            return
        if not candidates:
            incumbent = chosen
            return
        # Greedy clique cover: repeatedly grow a clique from the pool.
        classes = []
        pool = candidates
        while pool:
            reach = pool
            clique = 0
            while reach:
                bit = reach & -reach
                clique |= bit
                pool ^= bit
                reach &= adj[bit.bit_length() - 1]
            classes.append(clique)
        remaining = candidates
        for idx in range(len(classes) - 1, -1, -1):
            if chosen + idx + 1 <= incumbent:
                return
            members = classes[idx]
            while members:
                bit = members & -members
                v = bit.bit_length() - 1
                search(remaining & ~(adj[v] | bit), chosen + 1)
                remaining ^= bit
                members ^= bit

    unseen = (1 << n) - 1
    total = 0
    while unseen:
        seed = unseen & -unseen
        component = seed
        part_a = seed
        part_b = 0
        frontier = seed
        bipartite = True
        depth_parity = 0
        while frontier:
            neighbours = 0
            walk = frontier
            while walk:
                bit = walk & -walk
                neighbours |= adj[bit.bit_length() - 1]
                walk ^= bit
            if bipartite and neighbours & (part_a if depth_parity == 0 else part_b):
                bipartite = False
            fresh = neighbours & ~component
            if depth_parity == 0:
                part_b |= fresh
            else:
                part_a |= fresh
            component |= fresh
            frontier = fresh
            depth_parity ^= 1
        unseen &= ~component
        order = component.bit_count()
        if order <= 1:
            continue
        if bipartite:
            smaller = part_a if part_a.bit_count() <= part_b.bit_count() else part_b
            total += max_matching(adj, smaller)
        else:
            # Greedy independent set as the starting incumbent.
            blocked = 0
            greedy = 0
            walk = component
            while walk:
                bit = walk & -walk
                v = bit.bit_length() - 1
                walk ^= bit
                if not blocked & bit:
                    greedy += 1
                    blocked |= adj[v] | bit
            incumbent = greedy
            search(component, 0)
            total += order - incumbent
    return total


def degree_positions(degrees, n):
    """Position of each vertex when sorted by ascending degree."""
    ranking = sorted(range(n), key=degrees.__getitem__)
    position = [0] * n
    for rank, vertex in enumerate(ranking):
        position[vertex] = rank
    return position


def build_adjacency(pairs, n, relabel):
    # The brief guarantees u != v; dropping a stray self-loop pair at
    # least keeps the masks loop-free instead of hanging the search.
    pairs = [(u, v) for u, v in pairs if u != v]
    adj = [0] * n
    if relabel:
        degrees = [0] * n
        for u, v in pairs:
            degrees[u] += 1
            degrees[v] += 1
        pos = degree_positions(degrees, n)
        for u, v in pairs:
            pu, pv = pos[u], pos[v]
            adj[pu] |= 1 << pv
            adj[pv] |= 1 << pu
    else:
        for u, v in pairs:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def main(in_dir="/input", out_dir="/output"):
    filename = listdir(in_dir)[0]
    with open(in_dir + "/" + filename, "rb") as handle:
        payload = handle.read()
    answers = []
    if len(payload) > 20000:
        # Big batch: resolve each "u v" line through a precomputed table
        # instead of converting every vertex number with int().
        labels = [str(i).encode() for i in range(40)]
        edge_table = {labels[u] + b" " + labels[v]: (u, v)
                      for u in range(40) for v in range(40) if u != v}
        rows = payload.split(b"\n")
        cursor = 1
        for _ in range(int(rows[0])):
            n, m = map(int, rows[cursor].split())
            cursor += 1
            pairs = [edge_table[row] for row in rows[cursor:cursor + m]]
            cursor += m
            answers.append(str(cover_size(build_adjacency(pairs, n, m <= 360), n)))
    else:
        numbers = list(map(int, payload.split()))
        cursor = 1
        for _ in range(numbers[0]):
            n, m = numbers[cursor], numbers[cursor + 1]
            cursor += 2
            flat = numbers[cursor:cursor + 2 * m]
            cursor += 2 * m
            pairs = list(zip(flat[0::2], flat[1::2]))
            answers.append(str(cover_size(build_adjacency(pairs, n, m <= 360), n)))
    stem = filename.rsplit(".", 1)[0]
    with open(out_dir + "/" + stem + ".out", "wb") as handle:
        handle.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
