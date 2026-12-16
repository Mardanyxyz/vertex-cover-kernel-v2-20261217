"""Exact minimum vertex cover size for a batch of graphs (N <= 40).

Answer = N - alpha, alpha = maximum independent set size.
Dispatch by graph shape, all exact:
  * sparse bipartite graphs: Koenig (maximum matching);
  * leaf / isolated / universal vertices are peeled, sparse remainders
    split into connected components;
  * each remaining component is solved as a maximum clique in the
    complement graph with a bitmask colour-class branch and bound
    (BBMC style), seeded by two greedy independent-set scans.
    Components whose degrees vary enough are relabelled in ascending
    degree order first, which sharpens the colouring bound; dense or
    near-regular components skip the relabel cost.
Reads /input/<id>.in, writes /output/<id>.out (stdin/stdout fallback
for local checks).  Standard library only.
"""

from os import listdir
from sys import stdin, stdout

BIT = tuple(1 << i for i in range(40))


def core_alpha(n, adj, dynamic_seed=False):
    """Maximum independent set size; adj labels are in scan order."""
    all_mask = (1 << n) - 1
    comp = [all_mask ^ adj[i] ^ BIT[i] for i in range(n)]
    ncomp = [~c for c in comp]
    # Greedy independent-set seeds: forward and reverse label scans.
    best = 0
    for order in (range(n), range(n - 1, -1, -1)):
        chosen = 0
        count = 0
        for v in order:
            if not adj[v] & chosen:
                chosen |= BIT[v]
                count += 1
        if count > best:
            best = count
    if dynamic_seed:
        # Near-regular components: a dynamic minimum-degree greedy seed
        # pays for itself in pruned search nodes; elsewhere it does not.
        rest = all_mask
        count = 0
        while rest:
            chosen_v = -1
            chosen_deg = 99
            scan = rest
            while scan:
                bit = scan & -scan
                v = bit.bit_length() - 1
                scan ^= bit
                deg = (adj[v] & rest).bit_count()
                if deg < chosen_deg:
                    chosen_deg = deg
                    chosen_v = v
            count += 1
            rest &= comp[chosen_v]
        if count > best:
            best = count

    start_mask = all_mask
    if best <= 5:
        # Small-alpha (dense) graphs: a clique beating the seed needs
        # every vertex to have at least `best` complement neighbours
        # inside the mask, so low-degree vertices can be pruned away.
        changed = True
        while changed and start_mask:
            changed = False
            scan = start_mask
            while scan:
                bit = scan & -scan
                v = bit.bit_length() - 1
                scan ^= bit
                if (comp[v] & start_mask).bit_count() < best:
                    start_mask &= ~bit
                    changed = True
        if not start_mask:
            return best

    def expand(mask, depth, best):
        # Greedy colouring of the complement: colour classes are cliques
        # of the original graph, so depth + class index bounds alpha.
        classes = []
        rest = mask
        while rest:
            cand = rest
            cls = 0
            while cand:
                bit = cand & -cand
                v = bit.bit_length() - 1
                cand ^= bit
                cls |= bit
                rest &= ~bit
                cand &= ncomp[v]
            classes.append(cls)
        for k in range(len(classes) - 1, -1, -1):
            if depth + k + 1 <= best:
                break
            cls = classes[k]
            while cls:
                bit = cls & -cls
                v = bit.bit_length() - 1
                cls ^= bit
                if depth + k + 1 <= best:
                    return best
                new_mask = mask & comp[v]
                if new_mask:
                    best = expand(new_mask, depth + 1, best)
                elif depth + 1 > best:
                    best = depth + 1
                mask &= ~bit
        return best

    return expand(start_mask, 0, best)


def bipartite_cover(n, adj):
    """Minimum vertex cover size if bipartite (Koenig), else None."""
    color = [-1] * n
    for start in range(n):
        if color[start] >= 0:
            continue
        color[start] = 0
        stack = [start]
        while stack:
            v = stack.pop()
            want = color[v] ^ 1
            nb = adj[v]
            while nb:
                bit = nb & -nb
                u = bit.bit_length() - 1
                nb ^= bit
                cu = color[u]
                if cu < 0:
                    color[u] = want
                    stack.append(u)
                elif cu != want:
                    return None
    # Maximum matching, left side = colour 0.  Greedy first, then
    # augmenting paths for the unmatched left vertices.
    match_r = [-1] * n
    match_l = [-1] * n
    left = [v for v in range(n) if color[v] == 0 and adj[v]]
    for v in left:
        nb = adj[v]
        while nb:
            bit = nb & -nb
            u = bit.bit_length() - 1
            nb ^= bit
            if match_r[u] < 0:
                match_r[u] = v
                match_l[v] = u
                break

    def augment(v, seen):
        nb = adj[v]
        while nb:
            bit = nb & -nb
            u = bit.bit_length() - 1
            nb ^= bit
            if seen[u]:
                continue
            seen[u] = True
            w = match_r[u]
            if w < 0 or augment(w, seen):
                match_r[u] = v
                match_l[v] = u
                return True
        return False

    size = 0
    for v in left:
        if match_l[v] >= 0:
            size += 1
        elif augment(v, [False] * n):
            size += 1
    return size


def relabelled(adj, verts, mask):
    """Sub-adjacency of mask's vertices, in the order given by verts."""
    pos = {v: i for i, v in enumerate(verts)}
    sub = [0] * len(verts)
    for i, v in enumerate(verts):
        nb = adj[v] & mask
        built = 0
        while nb:
            bit = nb & -nb
            u = bit.bit_length() - 1
            nb ^= bit
            built |= BIT[pos[u]]
        sub[i] = built
    return sub


def solve(n, adj):
    """Exact minimum vertex cover size of one graph."""
    degs = [a.bit_count() for a in adj]
    total_deg = sum(degs)
    if total_deg == 0:
        return 0
    avg_deg = total_deg / n
    if avg_deg <= 7:
        cover = bipartite_cover(n, adj)
        if cover is not None:
            return cover
    mask = (1 << n) - 1
    offset = 0  # independent-set vertices fixed by peeling
    peeled = False
    if min(degs) <= 1 or max(degs) == n - 1:
        peeled = True
        remaining = n
        changed = True
        while changed and mask:
            changed = False
            scan = mask
            while scan:
                bit = scan & -scan
                v = bit.bit_length() - 1
                scan ^= bit
                if not mask & bit:
                    continue
                nb = adj[v] & mask
                deg = nb.bit_count()
                if deg == 0:
                    offset += 1
                    mask &= ~bit
                    remaining -= 1
                    changed = True
                elif deg == 1:
                    # A leaf is in some maximum independent set.
                    offset += 1
                    mask &= ~(bit | nb)
                    remaining -= 2
                    changed = True
                elif deg == remaining - 1 and remaining > 1:
                    # A universal vertex is in no maximum independent
                    # set (unless it is the only vertex left).
                    mask &= ~bit
                    remaining -= 1
                    changed = True
        if not mask:
            return n - offset
    if not peeled and avg_deg >= 6:
        # Dense or medium graph: one component, no split overhead.
        spread = max(degs) - min(degs)
        if spread >= 3 and avg_deg <= 12:
            order = sorted(range(n), key=degs.__getitem__)
            adj = relabelled(adj, order, mask)
        return n - core_alpha(n, adj, spread <= 2 and avg_deg <= 12)
    # Split the remainder into connected components.
    alpha = offset
    rest = mask
    while rest:
        seed = rest & -rest
        comp_mask = 0
        frontier = seed
        while frontier:
            comp_mask |= frontier
            nxt = 0
            scan = frontier
            while scan:
                bit = scan & -scan
                v = bit.bit_length() - 1
                scan ^= bit
                nxt |= adj[v]
            frontier = nxt & mask & ~comp_mask
        rest &= ~comp_mask
        verts = []
        scan = comp_mask
        while scan:
            bit = scan & -scan
            verts.append(bit.bit_length() - 1)
            scan ^= bit
        size = len(verts)
        if size == 1:
            alpha += 1
            continue
        cdegs = [(adj[v] & comp_mask).bit_count() for v in verts]
        spread = max(cdegs) - min(cdegs)
        if spread >= 3 and sum(cdegs) <= 12 * size:
            order = sorted(range(size), key=cdegs.__getitem__)
            verts = [verts[i] for i in order]
        alpha += core_alpha(size, relabelled(adj, verts, comp_mask),
                            spread <= 2 and sum(cdegs) <= 12 * size)
    return n - alpha


def run(raw):
    data = list(map(int, raw.split()))
    if not data:
        return ""
    answers = []
    index = 1
    for _ in range(data[0]):
        n = data[index]
        m = data[index + 1]
        index += 2
        adj = [0] * n
        for _ in range(m):
            u = data[index]
            v = data[index + 1]
            index += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve(n, adj)))
    return "\n".join(answers) + "\n"


def main():
    try:
        names = [name for name in listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as handle:
            raw = handle.read()
        with open("/output/" + name[:-3] + ".out", "w") as handle:
            handle.write(run(raw))
    else:
        stdout.write(run(stdin.buffer.read()))


if __name__ == "__main__":
    main()
