import os
import sys

sys.setrecursionlimit(10000)


def bipartite_cover(comp, adj):
    """Minimum vertex cover size if comp is bipartite, else None.

    Two-colouring by bitmask BFS levels; Koenig's theorem then gives the
    cover size as a maximum matching (greedy seed + Kuhn augmentation).
    """
    seed = comp & -comp
    colour = [seed, 0]
    frontier = seed
    side = 0
    coloured = seed
    while frontier:
        nb = 0
        f = frontier
        while f:
            b = f & -f
            nb |= adj[b.bit_length() - 1]
            f ^= b
        nb &= comp
        if nb & colour[side]:
            return None
        frontier = nb & ~coloured
        side ^= 1
        colour[side] |= frontier
        coloured |= frontier
    # Maximum matching from the smaller colour class.
    left_mask = colour[0] if colour[0].bit_count() <= colour[1].bit_count() else colour[1]
    match_r = [-1] * 40
    unmatched = []
    m = left_mask
    while m:
        b = m & -m
        u = b.bit_length() - 1
        m ^= b
        nb = adj[u] & comp
        placed = False
        while nb:
            bb = nb & -nb
            v = bb.bit_length() - 1
            nb ^= bb
            if match_r[v] < 0:
                match_r[v] = u
                placed = True
                break
        if not placed:
            unmatched.append(u)
    matching = left_mask.bit_count() - len(unmatched)

    def augment(u, seen):
        nb = adj[u] & comp
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen >> v & 1:
                continue
            seen |= 1 << v
            w = match_r[v]
            if w < 0 or augment(w, seen):
                match_r[v] = u
                return True
        return False

    for u in unmatched:
        if augment(u, 0):
            matching += 1
    return matching


def complement_clique(comp, adj, verts):
    """Size of a maximum clique in the complement of comp (= max
    independent set of comp), Tomita MCQ with bitmask colour-sort."""
    # Order by complement degree, descending, then relabel 0..sz-1.
    verts = sorted(verts, key=lambda v: (adj[v] & comp).bit_count())
    sz = len(verts)
    pos = [-1] * 40
    for i, v in enumerate(verts):
        pos[v] = i
    cadj = [0] * sz
    for i, v in enumerate(verts):
        cmask = comp & ~adj[v] & ~(1 << v)
        local = 0
        while cmask:
            b = cmask & -cmask
            local |= 1 << pos[b.bit_length() - 1]
            cmask ^= b
        cadj[i] = local
    # Greedy clique lower bound (max-degree first).
    cand = (1 << sz) - 1
    best = 0
    while cand:
        bv = -1
        bd = -1
        mm = cand
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (cadj[v] & cand).bit_count()
            if d > bd:
                bd = d
                bv = v
        best += 1
        cand &= cadj[bv]

    def expand(depth, p):
        nonlocal best
        # Greedy colouring of p in the complement graph.
        order = []
        bounds = []
        rest = p
        colour = 0
        while rest:
            colour += 1
            avail = rest
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(colour)
                rest ^= b
                avail ^= b
                avail &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = order[i]
            new_p = p & cadj[v]
            if new_p:
                expand(depth + 1, new_p)
            elif depth + 1 > best:
                best = depth + 1
            p ^= 1 << v

    expand(0, (1 << sz) - 1)
    return best


def sparse_mis(comp, adj):
    """Maximum independent set size by branch-and-reduce: leaf/isolated
    vertices are taken outright, branch on a maximum-degree vertex,
    prune with a greedy-matching upper bound."""
    # Greedy lower bound: repeatedly take a minimum-degree vertex.
    rest = comp
    best = 0
    while rest:
        bv = -1
        bd = 99
        mm = rest
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (adj[v] & rest).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        rest &= ~((1 << bv) | adj[bv])

    def search(c, taken):
        nonlocal best
        while True:
            if not c:
                if taken > best:
                    best = taken
                return
            leaf = -1
            bv = -1
            bd = -1
            mm = c
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                d = (adj[v] & c).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > bd:
                    bd = d
                    bv = v
            if leaf >= 0:
                taken += 1
                c &= ~((1 << leaf) | adj[leaf])
                continue
            break
        # Upper bound: |c| - (greedy matching size), each matched edge
        # excludes at least one endpoint from any independent set.
        pool = c
        matching = 0
        while pool:
            b = pool & -pool
            v = b.bit_length() - 1
            pool ^= b
            nb = adj[v] & pool
            if nb:
                matching += 1
                pool ^= nb & -nb
        if taken + c.bit_count() - matching <= best:
            return
        v = bv
        search(c & ~((1 << v) | adj[v]), taken + 1)
        search(c & ~(1 << v), taken)

    search(comp, 0)
    return best


def solve_graph(n, adj):
    full = (1 << n) - 1
    seen = 0
    total = 0
    while seen != full:
        rest = full & ~seen
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nb & ~comp
            comp |= frontier
        seen |= comp
        sz = comp.bit_count()
        if sz < 2:
            continue
        cover = bipartite_cover(comp, adj)
        if cover is not None:
            total += cover
            continue
        verts = []
        deg_sum = 0
        min_deg = sz
        mm = comp
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            verts.append(v)
            d = (adj[v] & comp).bit_count()
            deg_sum += d
            if d < min_deg:
                min_deg = d
        if deg_sum == sz * (sz - 1):
            total += sz - 1
        elif deg_sum * 2 >= 11 * sz or (deg_sum * 5 >= 19 * sz and min_deg >= 3):
            # Dense, or regular-like with no low-degree vertex to peel:
            # complement-clique colouring bound wins.  Sparse graphs with
            # leaves go to branch-and-reduce, which peels them for free.
            total += sz - complement_clique(comp, adj, verts)
        else:
            total += sz - sparse_mis(comp, adj)
    return total


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    it = iter(map(int, data.split()))
    t = next(it, 0)
    out = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
