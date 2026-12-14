import os
import sys

# Minimum vertex cover = N - alpha (maximum independent set size), summed
# over connected components.  Bipartite components are solved exactly by
# maximum matching (Koenig's theorem).  Other components use a bitset
# maximum-clique branch-and-bound on the complement graph with a greedy
# colouring bound (a colour class of the complement is a clique of the
# original graph, so the colouring bounds alpha).  The colouring picks
# the highest-indexed available vertex (bit_length plus a table lookup
# beats isolating the lowest set bit); sparse components with a wide
# degree spread are first relabelled by decreasing degree, so their
# low-degree vertices sit at high indices and are picked first, which
# sharpens the colouring bound;
# leaves and simplicial degree-2 vertices are taken into the independent
# set outright (some maximum independent set contains them).  In the
# clique search, vertices coloured at or below the incumbent bound are
# never branched on (the bound only grows), so they are not stored;
# the rest are packed as (vertex << 6 | colour) in one fresh list.
# No separate clique-cover bound is computed: the root colouring
# already bounds alpha, and measuring showed the extra cover cost
# more than it saved.

POW = [1 << i for i in range(40)]


def alpha_clique(adj, cand, best):
    """Exact alpha(cand) = max clique of the complement graph."""
    cadj = [0] * len(adj)
    m = cand
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        cadj[v] = cand ^ adj[v] ^ lsb

    def expand(depth, p, POW=POW, adj=adj, cadj=cadj):
        nonlocal best
        # greedy colouring of the complement graph; packed entries end
        # up with nondecreasing colours.  Colour classes at or below
        # the incumbent bound cannot lead to a better clique, so
        # their vertices are coloured but not stored for branching
        # (they stay in p, exactly as if the loop had returned
        # before reaching them).
        order = []
        oappend = order.append
        uncolored = p
        color = 0
        keep = best - depth
        while uncolored:
            color += 1
            avail = uncolored
            if color > keep:
                while avail:
                    v = avail.bit_length() - 1
                    lsb = POW[v]
                    oappend(v << 6 | color)
                    uncolored ^= lsb
                    avail &= adj[v]  # same colour: adjacent in original
            else:
                while avail:
                    v = avail.bit_length() - 1
                    uncolored ^= POW[v]
                    avail &= adj[v]
        for i in range(len(order) - 1, -1, -1):
            packed = order[i]
            if depth + (packed & 63) <= best:
                return
            v = packed >> 6
            newp = p & cadj[v]
            if newp:
                if depth + 1 + newp.bit_count() > best:
                    expand(depth + 1, newp)
            elif depth + 1 > best:
                best = depth + 1
            p ^= POW[v]

    expand(0, cand)
    return best


def alpha_component(adj, comp, verts, degs, best):
    """Exact alpha(comp); best is a lower bound from a greedy set."""
    # reductions: leaves and simplicial degree-2 vertices
    taken = 0
    if min(degs) <= 2:
        c = comp
        while True:
            found = -1
            m = c
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & c
                d = nb.bit_count()
                if d <= 1:
                    found = v
                    break
                if d == 2:
                    a = (nb & -nb).bit_length() - 1
                    b = (nb ^ POW[a]).bit_length() - 1
                    if adj[a] >> b & 1:
                        found = v
                        break
            if found < 0:
                break
            taken += 1
            c &= ~(adj[found] | POW[found])
            if not c:
                return taken
        if taken:
            comp = c
            verts = [v for v in verts if c >> v & 1]
            degs = [(adj[v] & c).bit_count() for v in verts]
            best -= taken
    # relabel sparse, degree-spread components by decreasing degree,
    # so low-degree vertices get the high indices picked first above
    k = len(verts)
    if sum(degs) <= 8 * k and max(degs) - min(degs) >= 4:
        order = [v for _, v in sorted(zip(degs, verts), reverse=True)]
        pos = [0] * len(adj)
        for i, v in enumerate(order):
            pos[v] = i
        nadj = [0] * k
        for v in order:
            mask = adj[v] & comp
            nm = 0
            while mask:
                lsb = mask & -mask
                nm |= POW[pos[lsb.bit_length() - 1]]
                mask ^= lsb
            nadj[pos[v]] = nm
        return taken + alpha_clique(nadj, (1 << k) - 1, best)
    return taken + alpha_clique(adj, comp, best)


def matching_size(adj, side_a, side_b):
    """Maximum bipartite matching: greedy first, then augmentations."""
    match_b = {}  # b vertex -> a vertex
    matched_a = [False] * 40
    adj_b = {}
    m = side_a
    verts_a = []
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        verts_a.append(v)
        mask = adj[v] & side_b
        adj_b[v] = mask
        avail = mask
        while avail:
            lsb = avail & -avail
            b = lsb.bit_length() - 1
            if b not in match_b:
                match_b[b] = v
                matched_a[v] = True
                break
            avail ^= lsb
    def augment(v, seen_b):
        mask = adj_b[v]
        while mask:
            lsb = mask & -mask
            mask ^= lsb
            b = lsb.bit_length() - 1
            if b in seen_b:
                continue
            seen_b.add(b)
            if b not in match_b or augment(match_b[b], seen_b):
                match_b[b] = v
                return True
        return False

    size = len(match_b)
    for v in verts_a:
        if not matched_a[v] and augment(v, set()):
            size += 1
    return size


def solve_graph(n, adj):
    cand = 0
    for v in range(n):
        if adj[v]:
            cand |= POW[v]
    if not cand:
        return 0
    total = 0
    rem = cand
    while rem:
        # extract one connected component, 2-colouring it on the way
        seed = rem & -rem
        comp = seed
        side_a = seed
        side_b = 0
        frontier = seed
        in_a = True
        bip = True
        verts = []
        degs = []
        while frontier:
            nb = 0
            m = frontier
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                verts.append(v)
                degs.append(adj[v].bit_count())
                nb |= adj[v]
            nb &= rem
            if in_a:
                if nb & side_a:
                    bip = False
                new = nb & ~comp
                side_b |= new
            else:
                if nb & side_b:
                    bip = False
                new = nb & ~comp
                side_a |= new
            comp |= new
            frontier = new
            in_a = not in_a
        rem &= ~comp
        k = len(verts)
        if k == 2:
            total += 1
            continue
        if sum(degs) == k * (k - 1):  # clique component
            total += k - 1
            continue
        if bip:
            total += matching_size(adj, side_a, side_b)
            continue
        # greedy independent set (increasing degree) as a lower bound
        order = [v for _, v in sorted(zip(degs, verts))]
        c = comp
        best = 0
        for v in order:
            if c >> v & 1:
                best += 1
                c &= ~(adj[v] | POW[v])
                if not c:
                    break
        total += k - alpha_component(adj, comp, verts, degs, best)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    idx = 1
    out = []
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        end = idx + 2 * m
        seg = nums[idx:end]
        idx = end
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= POW[v]
            adj[v] |= POW[u]
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = solve(data)
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "wb") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(solve(data))


if __name__ == "__main__":
    main()
