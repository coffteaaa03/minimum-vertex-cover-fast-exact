"""Minimum vertex cover size, exact and fast for N <= 40.

Method: answer = N - alpha (maximum independent set size), per connected
component. Bipartite components are solved by Koenig's theorem (maximum
matching: greedy + Kuhn augmentations). Other components use a bitmask
branch-and-bound for alpha in the BBMC/Tomita style: candidate set as a
Python int, greedy clique-cover colouring of the candidates (each colour
class is a clique, so the class index bounds how many more independent
vertices a branch can add), branching on the highest colour class first,
with a greedy independent set as the initial incumbent. Vertices are
relabelled by ascending degree when the edge list is short enough for the
relabel to pay for itself; that ordering makes the clique cover much
tighter on graphs whose degrees vary.
"""
from os import listdir


def matching(adj, left):
    """Maximum matching size; left is a mask of one bipartite side."""
    match_r = {}
    matched = set()
    used = 0
    m = left
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        avail = adj[v] & ~used
        if avail:
            b = avail & -avail
            match_r[b.bit_length() - 1] = v
            matched.add(v)
            used |= b

    def kuhn(v, vis):
        mm = adj[v]
        while mm:
            b = mm & -mm
            u = b.bit_length() - 1
            mm ^= b
            if vis >> u & 1:
                continue
            vis |= b
            if u not in match_r or kuhn(match_r[u], vis):
                match_r[u] = v
                return True
        return False

    cnt = len(matched)
    m = left
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        if v not in matched and kuhn(v, 0):
            cnt += 1
    return cnt


def solve(adj, n):
    """Exact minimum vertex cover size of one graph (adjacency masks)."""
    best = 0

    def expand(mask, cur):
        nonlocal best
        if cur + mask.bit_count() <= best:
            return
        if not mask:
            best = cur
            return
        classes = []
        append = classes.append
        rest = mask
        while rest:
            cand = rest
            cm = 0
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cm |= lsb
                rest ^= lsb
                cand &= adj[v]
            append(cm)
        cand = mask
        for g in range(len(classes) - 1, -1, -1):
            if cur + g + 1 <= best:
                return
            m = classes[g]
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                expand(cand & ~(adj[v] | lsb), cur + 1)
                cand ^= lsb
                m ^= lsb

    full = (1 << n) - 1
    seen = 0
    vc = 0
    while seen != full:
        start = (full & ~seen)
        start &= -start
        comp = start
        side0 = start
        side1 = 0
        frontier = start
        bip = True
        side = 0
        while frontier:
            nb = 0
            m = frontier
            while m:
                b = m & -m
                nb |= adj[b.bit_length() - 1]
                m ^= b
            if bip and nb & (side0 if side == 0 else side1):
                bip = False
            nxt = nb & ~comp
            if side == 0:
                side1 |= nxt
            else:
                side0 |= nxt
            comp |= nxt
            frontier = nxt
            side ^= 1
        seen |= comp
        k = comp.bit_count()
        if k <= 1:
            continue
        if bip:
            left = side0 if side0.bit_count() <= side1.bit_count() else side1
            vc += matching(adj, left)
        else:
            closed = 0
            cnt = 0
            m = comp
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if not closed & lsb:
                    cnt += 1
                    closed |= adj[v] | lsb
            best = cnt
            expand(comp, 0)
            vc += k - best
    return vc


def relabel_pos(deg, n):
    order = sorted(range(n), key=deg.__getitem__)
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    return pos


def main(in_dir="/input", out_dir="/output"):
    name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as f:
        raw = f.read()
    ans = []
    if len(raw) > 20000:
        # Large batch: map each edge line "u v" straight to its endpoints
        # and bit masks; avoids converting every vertex number to int.
        vs = [str(i).encode() for i in range(40)]
        edge = {vs[u] + b" " + vs[v]: (u, 1 << v, v, 1 << u)
                for u in range(40) for v in range(40) if u != v}
        lines = raw.split(b"\n")
        idx = 1
        for _ in range(int(lines[0])):
            n, m = map(int, lines[idx].split())
            idx += 1
            adj = [0] * n
            if m <= 360:
                deg = [0] * n
                pairs = []
                for line in lines[idx:idx + m]:
                    u, bv, v, bu = edge[line]
                    deg[u] += 1
                    deg[v] += 1
                    pairs.append((u, v))
                pos = relabel_pos(deg, n)
                for u, v in pairs:
                    pu = pos[u]
                    pv = pos[v]
                    adj[pu] |= 1 << pv
                    adj[pv] |= 1 << pu
            else:
                for line in lines[idx:idx + m]:
                    u, bv, v, bu = edge[line]
                    adj[u] |= bv
                    adj[v] |= bu
            idx += m
            ans.append(str(solve(adj, n)))
    else:
        data = list(map(int, raw.split()))
        idx = 1
        for _ in range(data[0]):
            n = data[idx]
            m = data[idx + 1]
            idx += 2
            adj = [0] * n
            if m <= 360:
                deg = [0] * n
                for j in range(idx, idx + 2 * m, 2):
                    deg[data[j]] += 1
                    deg[data[j + 1]] += 1
                pos = relabel_pos(deg, n)
                for j in range(idx, idx + 2 * m, 2):
                    u = pos[data[j]]
                    v = pos[data[j + 1]]
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
            else:
                it = iter(data[idx:idx + 2 * m])
                for u, v in zip(it, it):
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
            idx += 2 * m
            ans.append(str(solve(adj, n)))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(out_dir + "/" + out_name, "wb") as f:
        f.write(("\n".join(ans) + "\n").encode())


if __name__ == "__main__":
    main()
