"""Minimum vertex cover, exact, for batches of graphs with at most 40 vertices.

Answer = N - alpha(G), where alpha is the size of a maximum independent set,
equivalently a maximum clique in the complement graph.  The core search is a
bitmask branch-and-bound maximum-clique search on the complement with a
greedy-colouring bound (Tomita-style): candidate sets are Python ints, and a
colour class of the complement is a clique of the original graph, so greedy
colouring is computed by intersecting adjacency masks of the original graph.

Sparse graphs get exact preprocessing first, which is where the search would
otherwise waste time: degree-0/1 reduction (a leaf belongs to some maximum
independent set), connected-component decomposition, Koenig's theorem for
bipartite components (alpha = |V| - maximum matching), a cycle shortcut, and
a degeneracy ordering of the complement (repeatedly remove a maximum-degree
vertex of the original graph; colour in reverse removal order) before the
search.  Denser graphs go straight to the search, where the colouring bound
is already tight and preprocessing would only add overhead.

Input: the only file in /input, named <id>.in.  Output: /output/<id>.out,
one integer per graph.  Standard input/output are not used.
"""

from os import listdir

BIT = [1 << i for i in range(64)]


def mc_alpha(n, adj):
    """Size of a maximum independent set of the graph given by adjacency masks."""
    full = (1 << n) - 1
    cadj = [full ^ adj[v] ^ BIT[v] for v in range(n)]
    # Greedy independent set: a lower bound for the search.
    m = full
    best = 0
    while m:
        b = m & -m
        best += 1
        m &= cadj[b.bit_length() - 1]

    def expand(depth, cand):
        nonlocal best
        # Greedy colouring of the complement restricted to cand.  Each entry
        # packs (colour << 6) | vertex; colours are non-decreasing, so the
        # search branches from the end and stops when the bound cannot win.
        order = []
        append = order.append
        rem = cand
        colour = 0
        while rem:
            colour += 64
            avail = rem
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                append(colour | v)
                rem ^= b
                avail &= adj[v]  # same colour class: adjacent in the original
        for i in range(len(order) - 1, -1, -1):
            code = order[i]
            if depth + (code >> 6) <= best:
                return
            v = code & 63
            new_cand = cand & cadj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= BIT[v]

    expand(0, full)
    return best


def mc_alpha_mask(adj, cadj, comp):
    """Maximum independent set size inside one component mask (small graphs)."""
    m = comp
    best = 0
    while m:
        b = m & -m
        best += 1
        m &= cadj[b.bit_length() - 1]

    def expand(depth, cand):
        nonlocal best
        order = []
        append = order.append
        rem = cand
        colour = 0
        while rem:
            colour += 64
            avail = rem
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                append(colour | v)
                rem ^= b
                avail &= adj[v]
        for i in range(len(order) - 1, -1, -1):
            code = order[i]
            if depth + (code >> 6) <= best:
                return
            v = code & 63
            new_cand = cand & cadj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= BIT[v]

    expand(0, comp)
    return best


def degeneracy_order(adj, comp, degs, max_deg):
    """Order component vertices for colouring the complement.

    Repeatedly remove a vertex of maximum degree in the original graph
    (minimum degree in the complement); the colouring order is the reverse
    of the removal order (smallest-last ordering of the complement).
    `degs` holds exact degrees within the alive graph.
    """
    # Degrees inside the component never exceed max_deg, so size the
    # bucket array to that instead of the 40-vertex worst case.
    buckets = [0] * (max_deg + 1)
    x = comp
    while x:
        b = x & -x
        buckets[degs[b.bit_length() - 1]] |= b
        x ^= b
    d = list(degs)
    alive = comp
    removal = []
    cur = max_deg
    while alive:
        while not buckets[cur]:
            cur -= 1
        bk = buckets[cur]
        b = bk & -bk
        v = b.bit_length() - 1
        buckets[cur] ^= b
        alive ^= b
        removal.append(v)
        m = adj[v] & alive
        while m:
            bb = m & -m
            u = bb.bit_length() - 1
            m ^= bb
            du = d[u]
            buckets[du] ^= bb
            buckets[du - 1] |= bb
            d[u] = du - 1
    removal.reverse()
    return removal


def extract_permuted(adj, order, comp, n):
    """Adjacency masks of the component, relabelled by `order`."""
    pos = [-1] * n
    for i, v in enumerate(order):
        pos[v] = i
    out = [0] * len(order)
    for i, v in enumerate(order):
        m = adj[v] & comp
        nm = 0
        while m:
            b = m & -m
            nm |= BIT[pos[b.bit_length() - 1]]
            m ^= b
        out[i] = nm
    return out


def bipartite_alpha(adj, comp, left, n):
    """alpha = |V| - size of a maximum matching (Koenig), Kuhn's algorithm."""
    nbrs = {}
    x = left
    while x:
        b = x & -x
        u = b.bit_length() - 1
        x ^= b
        lst = []
        m = adj[u] & comp
        while m:
            bb = m & -m
            lst.append(bb.bit_length() - 1)
            m ^= bb
        nbrs[u] = lst
    match_r = [-1] * n
    seen = [0] * n
    stamp = 0

    def dfs(u):
        for v in nbrs[u]:
            if seen[v] == stamp:
                continue
            seen[v] = stamp
            mu = match_r[v]
            if mu < 0 or dfs(mu):
                match_r[v] = u
                return True
        return False

    matching = 0
    for u in nbrs:
        stamp += 1
        if dfs(u):
            matching += 1
    return comp.bit_count() - matching


def solve_graph(n, adj):
    """Size of a minimum vertex cover of one graph."""
    degs = [a.bit_count() for a in adj]
    if sum(degs) > 8 * n:
        # Dense enough that the colouring bound is tight; search directly.
        return n - mc_alpha(n, adj)

    # Exact reductions: isolated vertices and leaves (with their neighbour)
    # can be settled immediately.  `d` stays exact for alive vertices.
    alive = (1 << n) - 1
    alpha = 0
    d = list(degs)
    queue = [v for v in range(n) if d[v] <= 1]
    qi = 0
    while qi < len(queue):
        v = queue[qi]
        qi += 1
        b = BIT[v]
        if not alive & b:
            continue
        nb = adj[v] & alive
        if not nb:
            alpha += 1
            alive ^= b
        elif not nb & (nb - 1):
            alpha += 1
            u = nb.bit_length() - 1
            alive &= ~(b | nb)  # settle the leaf and its sole neighbour
            m = adj[u] & alive
            while m:
                bb = m & -m
                w = bb.bit_length() - 1
                m ^= bb
                d[w] -= 1
                if d[w] <= 1:
                    queue.append(w)
    if not alive:
        return n - alpha

    cadj = None
    rest = alive
    while rest:
        # One connected component, by bitmask BFS; also 2-colour it.
        comp = 0
        left = 0
        frontier = rest & -rest
        bipartite = True
        level_left = True
        max_deg = 0
        while frontier:
            comp |= frontier
            if level_left:
                left |= frontier
            nb = 0
            f = frontier
            while f:
                bb = f & -f
                v = bb.bit_length() - 1
                f ^= bb
                if d[v] > max_deg:
                    max_deg = d[v]
                av = adj[v]
                if av & frontier:
                    bipartite = False
                nb |= av
            frontier = nb & rest & ~comp
            level_left = not level_left
        rest &= ~comp
        size = comp.bit_count()
        if size == 1:
            alpha += 1
        elif max_deg <= 2:
            alpha += size // 2  # a cycle (minimum degree is at least 2 here)
        elif bipartite:
            alpha += bipartite_alpha(adj, comp, left, n)
        elif size <= 12:
            if cadj is None:
                full = (1 << n) - 1
                cadj = [full ^ adj[v] ^ BIT[v] for v in range(n)]
            alpha += mc_alpha_mask(adj, cadj, comp)
        else:
            order = degeneracy_order(adj, comp, d, max_deg)
            sub = extract_permuted(adj, order, comp, n)
            alpha += mc_alpha(size, sub)
    return n - alpha


def main():
    name = None
    for entry in listdir("/input"):
        if entry.endswith(".in"):
            name = entry
            break
    with open("/input/" + name, "rb") as fh:
        ints = list(map(int, fh.read().split()))
    answers = []
    idx = 1
    for _ in range(ints[0]):
        n = ints[idx]
        m = ints[idx + 1]
        idx += 2
        adj = [0] * n
        seg = ints[idx:idx + 2 * m]
        idx += 2 * m
        it = iter(seg)
        for u, v in zip(it, it):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve_graph(n, adj)))
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
