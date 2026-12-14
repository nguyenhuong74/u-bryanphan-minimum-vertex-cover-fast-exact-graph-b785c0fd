"""Exact minimum vertex cover for batches of small graphs (N <= 40).

The answer for a graph is N minus the size of a maximum independent set.
That size is found exactly by, in order:

* reductions that are always safe for a maximum independent set -- a
  vertex with at most one neighbour left can be taken (with its neighbour
  discarded), and a degree-2 vertex whose neighbours are adjacent can be
  taken while discarding the whole triangle;
* splitting the remaining graph into connected components, which are
  independent subproblems;
* for a sparse component, a branch-and-reduce search that keeps applying
  the reductions above plus degree-2 folding (a degree-2 vertex whose
  neighbours are not adjacent folds with them into one vertex, raising
  the answer by one) and otherwise branches on a vertex of most
  neighbours, taken or left out;
* for a denser component, a bitmask branch-and-bound maximum-clique
  search (Tomita style, with greedy colouring bounds) on the complement
  of the component, since an independent set of a graph is a clique of
  its complement.

Vertices are relabelled by ascending degree while parsing (when the
graph is not too dense for that to pay), which makes the lowest set bit
of a mask a good first choice everywhere below.  Everything is integer
bitmasks, so duplicate edge lines are harmless and isolated vertices
simply fall out in the first reduction.
"""

import os

BITS = [1 << i for i in range(40)]


def _mis_dense(adj, cand):
    """Maximum independent set size inside the vertex mask `cand`.

    Equivalently a maximum clique of the complement graph, searched
    Tomita-style with a greedy colouring bound.  Vertices keep their
    original labels (ascending degree), so no relabelling is needed.
    """
    # Complement adjacency within `cand` (no self loops).
    hadj = [0] * len(adj)
    m = cand
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        hadj[v] = cand & ~adj[v] & ~lsb

    # Lower bound: greedy independent set in ascending-degree order,
    # which is simply lowest set bit first.
    best = 0
    c = cand
    while c:
        lsb = c & -c
        best += 1
        c &= ~(lsb | adj[lsb.bit_length() - 1])

    def color_sort(p):
        """Greedy colouring of the complement graph on vertex set `p`.

        Returns the colour classes as bitmasks; class i has colour i+1,
        so a clique inside the union of the first i+1 classes has at
        most i+1 vertices.
        """
        classes = []
        uncolored = p
        while uncolored:
            cls = 0
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                cls |= lsb
                uncolored &= ~lsb
                avail &= ~lsb
                avail &= ~hadj[v]
            classes.append(cls)
        return classes

    def expand(classes, depth):
        nonlocal best
        p = 0
        for c in classes:
            p |= c
        for i in range(len(classes) - 1, -1, -1):
            if depth + i + 1 <= best:
                return
            cls = classes[i]
            while cls:
                lsb = cls & -cls
                v = lsb.bit_length() - 1
                cls ^= lsb
                new_p = p & hadj[v]
                if new_p:
                    expand(color_sort(new_p), depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                p &= ~lsb
                if depth + i + 1 <= best:
                    return

    classes = color_sort(cand)
    if len(classes) > best:
        expand(classes, 0)
    return best


def _mis_sparse(adj, cand):
    """Maximum independent set size inside the vertex mask `cand`.

    Branch and reduce: take any vertex of degree at most one, take a
    degree-2 vertex whose neighbours are adjacent (discarding the
    triangle), fold a degree-2 vertex whose neighbours are not adjacent
    into a single vertex joined to all their other neighbours (the
    answer grows by one), and otherwise branch on a vertex of most
    neighbours -- it is either in the set, or it is not.  Folding
    rewrites adjacency in a private copy and is undone on the way out,
    so sibling branches see the original graph.
    """
    adj = list(adj)
    bits = BITS
    best = 0
    c = cand
    while c:
        lsb = c & -c
        best += 1
        c &= ~(lsb | adj[lsb.bit_length() - 1])

    def rec(cand, cur):
        nonlocal best
        undos = []
        while True:
            if not cand:
                if cur > best:
                    best = cur
                break
            if cur + cand.bit_count() <= best:
                break
            # One scan: first low-degree vertex, else the busiest one.
            m = cand
            maxv = -1
            maxd = -1
            red = -1
            red_nb = 0
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & cand
                d = nb.bit_count()
                if d <= 2:
                    red = v
                    red_nb = nb
                    break
                if d > maxd:
                    maxd = d
                    maxv = v
            if red >= 0:
                v = red
                nb = red_nb
                if nb.bit_count() <= 1:
                    cur += 1
                    cand &= ~(bits[v] | nb)
                    continue
                a = (nb & -nb).bit_length() - 1
                b = (nb ^ bits[a]).bit_length() - 1
                if (adj[a] >> b) & 1:
                    cur += 1
                    cand &= ~(bits[v] | nb)
                    continue
                # Fold v, a, b into v itself.
                new_nb = ((adj[a] | adj[b]) & cand) & ~(bits[v] | bits[a] | bits[b])
                undos.append((v, adj[v], new_nb))
                adj[v] = new_nb
                m = new_nb
                while m:
                    lsb = m & -m
                    adj[lsb.bit_length() - 1] |= bits[v]
                    m ^= lsb
                cur += 1
                cand &= ~(bits[a] | bits[b])
                continue
            v = maxv
            nb = adj[v] & cand
            rec(cand & ~(bits[v] | nb), cur + 1)
            rec(cand & ~bits[v], cur)
            break
        for v, old, new_nb in reversed(undos):
            m = new_nb
            while m:
                lsb = m & -m
                adj[lsb.bit_length() - 1] &= ~bits[v]
                m ^= lsb
            adj[v] = old

    rec(cand, 0)
    return best


def _cover_size(adj, n):
    """Size of a minimum vertex cover of the graph `adj` on n vertices."""
    alive = (1 << n) - 1
    deg = [adj[v].bit_count() for v in range(n)]
    taken = 0  # vertices committed to the independent set by reductions

    # Safe reductions, driven by a stack of low-degree vertices.
    stack = [v for v in range(n) if deg[v] <= 2]
    while stack:
        v = stack.pop()
        if not (alive >> v) & 1:
            continue
        nb = adj[v] & alive
        d = nb.bit_count()
        if d <= 1:
            taken += 1
            removed = BITS[v] | nb
        elif d == 2:
            a = (nb & -nb).bit_length() - 1
            b = (nb ^ BITS[a]).bit_length() - 1
            if not (adj[a] >> b) & 1:
                continue
            # Triangle v-a-b: some optimum takes v, discarding a and b.
            taken += 1
            removed = BITS[v] | nb
        else:
            continue
        alive &= ~removed
        # Neighbours of removed vertices may have become low-degree.
        m = 0
        r = removed
        while r:
            lsb = r & -r
            m |= adj[lsb.bit_length() - 1]
            r ^= lsb
        m &= alive
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            deg[u] -= (adj[u] & removed).bit_count()
            if deg[u] <= 2:
                stack.append(u)

    if not alive:
        return n - taken

    # Solve each connected component of what is left separately.
    alpha = taken
    rest = alive
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nb & rest & ~comp
            comp |= frontier
        rest &= ~comp

        if comp & (comp - 1) == 0:
            alpha += 1
            continue
        # Average degree inside the component picks the search: folding
        # wins on sparse components, colouring bounds on denser ones.
        # `deg` still holds each vertex's degree within `alive`, which
        # for a component is its degree inside the component.
        k = comp.bit_count()
        deg_sum = 0
        m = comp
        while m:
            b = m & -m
            deg_sum += deg[b.bit_length() - 1]
            m ^= b
        if deg_sum <= 9 * k // 2:
            alpha += _mis_sparse(adj, comp)
        else:
            alpha += _mis_dense(adj, comp)

    return n - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))

    answers = []
    if nums:
        idx = 1
        bits = BITS
        for _ in range(nums[0]):
            n = nums[idx]
            m = nums[idx + 1]
            idx += 2
            adj = [0] * n
            us = nums[idx:idx + 2 * m:2]
            vs = nums[idx + 1:idx + 2 * m:2]
            idx += 2 * m
            if 0 < m <= 5 * n:
                # Relabel by ascending degree (counting edge lines, so
                # duplicates only blur the order): lowest set bit first
                # is then a good choice in every search below.  On dense
                # graphs the extra pass costs more than it saves.
                line_deg = [0] * n
                for u, v in zip(us, vs):
                    line_deg[u] += 1
                    line_deg[v] += 1
                pos = [0] * n
                for new_label, v in enumerate(sorted(range(n), key=line_deg.__getitem__)):
                    pos[v] = new_label
                for u, v in zip(us, vs):
                    u = pos[u]
                    v = pos[v]
                    adj[u] |= bits[v]
                    adj[v] |= bits[u]
            else:
                for u, v in zip(us, vs):
                    adj[u] |= bits[v]
                    adj[v] |= bits[u]
            answers.append(str(_cover_size(adj, n)))

    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
