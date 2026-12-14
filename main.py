#!/usr/bin/env python3
"""Exact minimum vertex cover sizes for a batch of graphs.

Reads a batch (``T`` graphs; each ``N M`` then ``M`` edge lines,
vertices ``0..N-1``) from the single ``.in`` file in
``$MAKEFUN_INPUT_DIR`` (fallback ``/input``) and writes one answer per
line -- the size of a minimum vertex cover of each graph -- to the
matching ``.out`` file in ``$MAKEFUN_OUTPUT_DIR`` (fallback
``/output``).  With no input directory present it reads the batch
from stdin and writes the answers to stdout, for sample checking.

Method, per graph (adjacency as Python-int bitmasks throughout):

* identical graphs in a batch are answered from a cache;
* split into connected components, solved independently;
* bipartite components by Koenig's theorem (maximum matching);
* kernel reductions first: isolated vertices, leaves (all of them at
  once), disjoint edges, and degree-2 vertices inside a triangle;
* the remaining core is a maximum independent set problem
  (``tau = N - alpha``), solved exactly as a maximum clique on the
  complement graph by a bitset branch-and-bound in the style of
  Tomita's MCQ / BBMC: greedy colouring of the complement (a clique
  cover of the original) bounds every branch, vertices are branched
  in colour order and removed after their branch, and a dynamic
  minimum-degree greedy independent set seeds the incumbent so the
  bound mostly has to prove optimality.

Standard library only; deterministic output.
"""

import os
import sys

sys.setrecursionlimit(100000)


def _vertices(mask):
    out = []
    while mask:
        lsb = mask & -mask
        out.append(lsb.bit_length() - 1)
        mask ^= lsb
    return out


def _matching_size(adj, left, right):
    """Maximum bipartite matching size (Kuhn's algorithm; N <= 40)."""
    neighbours = {v: _vertices(adj[v] & right) for v in _vertices(left)}
    matched_to = {}

    def augment(u, seen):
        for v in neighbours[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in matched_to or augment(matched_to[v], seen):
                matched_to[v] = u
                return True
        return False

    size = 0
    for u in neighbours:
        if augment(u, set()):
            size += 1
    return size


def _components(adj, mask):
    """[(piece, left, right, is_bipartite), ...] splitting ``mask``."""
    pieces = []
    rest = mask
    while rest:
        seed_bit = rest & -rest
        piece = seed_bit
        left = seed_bit
        right = 0
        is_bip = True
        stack = [seed_bit.bit_length() - 1]
        while stack:
            v = stack.pop()
            v_left = (left >> v) & 1
            if adj[v] & (left if v_left else right):
                is_bip = False
            fresh = adj[v] & rest & ~piece
            while fresh:
                lsb = fresh & -fresh
                u = lsb.bit_length() - 1
                fresh ^= lsb
                piece |= lsb
                if v_left:
                    right |= lsb
                else:
                    left |= lsb
                stack.append(u)
        pieces.append((piece, left, right, is_bip))
        rest &= ~piece
    return pieces


def _core_alpha(adj, mask):
    """Independence number of a connected non-bipartite core."""
    verts = _vertices(mask)
    # Relabel by degree, lowest first: those vertices are densest in
    # the complement graph, so colouring meets them first.
    verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    k = len(verts)
    remap = {v: i for i, v in enumerate(verts)}
    core = [0] * k
    for v in verts:
        bits = 0
        nb = adj[v] & mask
        while nb:
            lsb = nb & -nb
            bits |= 1 << remap[lsb.bit_length() - 1]
            nb ^= lsb
        core[remap[v]] = bits
    whole = (1 << k) - 1
    # Complement adjacency masks: a clique there is an independent
    # set here.
    hadj = [whole & ~core[v] & ~(1 << v) for v in range(k)]

    # Incumbent: dynamic minimum-degree greedy independent set.
    rem = whole
    best = 0
    while rem:
        pick = -1
        pick_deg = k + 1
        scan = rem
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            degree = (core[v] & rem).bit_count()
            if degree < pick_deg:
                pick_deg = degree
                pick = v
        best += 1
        rem &= ~((1 << pick) | core[pick])

    def expand(cand, depth):
        nonlocal best
        # Greedy colouring of the complement: colour classes are
        # cliques of the original graph, so depth + colour number
        # bounds any independent set extending the current one.
        classes = []
        rest = cand
        while rest:
            avail = rest
            colour_class = 0
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                colour_class |= lsb
                rest ^= lsb
                avail &= ~hadj[v]
                avail ^= lsb
            classes.append(colour_class)
        for colour in range(len(classes) - 1, -1, -1):
            if depth + colour + 1 <= best:
                return
            colour_class = classes[colour]
            while colour_class:
                lsb = colour_class & -colour_class
                v = lsb.bit_length() - 1
                colour_class ^= lsb
                if depth + colour + 1 <= best:
                    return
                nxt = cand & hadj[v]
                if nxt:
                    expand(nxt, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                cand ^= lsb

    expand(whole, 0)
    return best


def _component_tau(adj, comp, left, right, is_bipartite):
    """Minimum vertex cover size of one connected component."""
    if is_bipartite:
        return _matching_size(adj, left, right)

    # Kernel reductions, to a fixpoint.  ``taken`` counts vertices
    # forced into the independent set; the answer is then
    # |comp| - taken - alpha(remaining core).
    mask = comp
    taken = 0
    while mask:
        leaves = 0
        leaf_neighbours = 0
        isolated = 0
        scan = mask
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            nb = adj[v] & mask
            degree = nb.bit_count()
            if degree == 0:
                isolated |= lsb
            elif degree == 1:
                leaves |= lsb
                leaf_neighbours |= nb
        if isolated:
            taken += isolated.bit_count()
            mask &= ~isolated
            continue
        if leaves:
            # A leaf whose neighbour is also a leaf is a lone edge:
            # it contributes one to the independent set, not two.
            lone = leaves & leaf_neighbours
            if lone:
                taken += lone.bit_count() // 2
                mask &= ~lone
                continue
            # Every other leaf can be taken simultaneously.
            taken += leaves.bit_count()
            mask &= ~(leaves | leaf_neighbours)
            continue
        # Degree-2 vertex inside a triangle: take it, drop all three.
        acted = False
        scan = mask
        while scan:
            lsb = scan & -scan
            v = lsb.bit_length() - 1
            scan ^= lsb
            nb = adj[v] & mask
            if nb.bit_count() == 2:
                a_bit = nb & -nb
                b_bit = nb ^ a_bit
                a = a_bit.bit_length() - 1
                if adj[a] & b_bit:
                    taken += 1
                    mask &= ~(lsb | nb)
                    acted = True
                    break
        if not acted:
            break

    if not mask:
        return comp.bit_count() - taken

    alpha = taken
    for piece, left, right, is_bip in _components(adj, mask):
        if is_bip:
            alpha += piece.bit_count() - _matching_size(adj, left, right)
        else:
            alpha += _core_alpha(adj, piece)
    return comp.bit_count() - alpha


def tau_from_adj(adj, n):
    """Minimum vertex cover size of the graph with adjacency masks."""
    if n <= 0:
        return 0
    total = 0
    for comp, left, right, is_bip in _components(adj, (1 << n) - 1):
        total += _component_tau(adj, comp, left, right, is_bip)
    return total


def tau(n, edges):
    """Minimum vertex cover size of the graph (n, edges), 0-based."""
    adj = [0] * n
    forced = 0
    for u, v in edges:
        if u == v:
            if 0 <= u < n:
                forced |= 1 << u
        elif 0 <= u < n and 0 <= v < n:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    if forced:
        keep = [v for v in range(n) if not (forced >> v) & 1]
        remap = {v: i for i, v in enumerate(keep)}
        sub = [0] * len(keep)
        for v in keep:
            mask = 0
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                if u in remap:
                    mask |= 1 << remap[u]
            sub[remap[v]] = mask
        return forced.bit_count() + tau_from_adj(sub, len(keep))
    return tau_from_adj(adj, n)


minimum_vertex_cover_size = tau


def solve_batch(data):
    """Answer lines for one batch input, as bytes."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    pos = 1
    answers = []
    cache = {}
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        key = (n, tuple(adj))
        answer = cache.get(key)
        if answer is None:
            answer = tau_from_adj(adj, n)
            cache[key] = answer
        answers.append(str(answer))
    return ("\n".join(answers) + "\n").encode()


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
    if names:
        with open(os.path.join(input_dir, names[0]), "rb") as handle:
            answers = solve_batch(handle.read())
        os.makedirs(output_dir, exist_ok=True)
        out_name = names[0][:-3] + ".out"
        with open(os.path.join(output_dir, out_name), "wb") as handle:
            handle.write(answers)
    else:
        sys.stdout.buffer.write(solve_batch(sys.stdin.buffer.read()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
