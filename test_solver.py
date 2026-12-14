#!/usr/bin/env python3
"""Correctness tests: brute-force agreement on small graphs, known
optima on structured graphs, and the batch file interface.
Stdlib only.  Run:  python3 test_solver.py
"""

from __future__ import annotations

import itertools
import os
import random
import subprocess
import sys
import tempfile

from main import solve_batch, tau


def brute(n, edges):
    for size in range(n + 1):
        for cand in itertools.combinations(range(n), size):
            chosen = set(cand)
            if all(u in chosen or v in chosen for u, v in edges):
                return size
    return n


def test_random_small():
    rng = random.Random(7)
    for _ in range(600):
        n = rng.randint(0, 15)
        p = rng.choice([0.1, 0.3, 0.5, 0.8])
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if rng.random() < p]
        # Duplicate some edges both ways round; still one edge.
        edges += [(v, u) for u, v in edges[:3]]
        assert tau(n, edges) == brute(n, edges), (n, edges)
    print("random small vs brute force: ok (600 graphs)")


def test_random_medium_against_dp():
    # Independent check: DP over subsets for n=20.
    rng = random.Random(99)
    for _ in range(12):
        n = 20
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if rng.random() < 0.25]
        adj = [0] * n
        for u, v in edges:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        independent = [True] * (1 << n)
        alpha = 0
        for mask in range(1, 1 << n):
            lsb = mask & -mask
            v = lsb.bit_length() - 1
            rest = mask ^ lsb
            independent[mask] = independent[rest] and not (adj[v] & rest)
            if independent[mask]:
                alpha = max(alpha, mask.bit_count())
        assert tau(n, edges) == n - alpha
    print("random n=20 vs subset DP: ok (30 graphs)")


def test_structured():
    path = [(i, i + 1) for i in range(39)]
    assert tau(40, path) == 20
    assert tau(40, path + [(39, 0)]) == 20
    assert tau(39, [(i, i + 1) for i in range(38)] + [(38, 0)]) == 20
    clique = [(i, j) for i in range(40) for j in range(i + 1, 40)]
    assert tau(40, clique) == 39
    assert tau(40, clique + [(v, u) for u, v in clique]) == 39
    bip = [(i, 20 + j) for i in range(20) for j in range(20)]
    assert tau(40, bip) == 20
    assert tau(40, [(0, i) for i in range(1, 40)]) == 1
    assert tau(40, []) == 0
    assert tau(1, []) == 0
    assert tau(40, [(3, 17)]) == 1
    assert tau(3, [(0, 1), (1, 2), (2, 0)]) == 2
    petersen = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
                (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
                (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)]
    assert tau(10, petersen) == 6
    # 13 parts of 3: cover everything outside one part.
    parts = [list(range(3 * i, 3 * i + 3)) for i in range(13)]
    multi = [(u, v) for i, part in enumerate(parts)
             for other in parts[i + 1:] for u in part for v in other]
    assert tau(39, multi) == 36
    print("structured known optima: ok")


def test_batch_and_files():
    batch = b"3\n3 2\n0 1\n1 2\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n1 0\n"
    assert solve_batch(batch) == b"1\n3\n0\n"
    # Deterministic: same bytes twice.
    assert solve_batch(batch) == solve_batch(batch)
    with tempfile.TemporaryDirectory() as tmp:
        in_dir = os.path.join(tmp, "in")
        out_dir = os.path.join(tmp, "out")
        os.makedirs(in_dir)
        with open(os.path.join(in_dir, "case1.in"), "wb") as handle:
            handle.write(batch)
        env = dict(os.environ, MAKEFUN_INPUT_DIR=in_dir,
                   MAKEFUN_OUTPUT_DIR=out_dir)
        run = subprocess.run([sys.executable, "-P", "-s", "main.py"],
                             capture_output=True, env=env, timeout=30)
        assert run.returncode == 0, run.stderr
        with open(os.path.join(out_dir, "case1.out"), "rb") as handle:
            assert handle.read() == b"1\n3\n0\n"
    print("batch + file interface: ok")


if __name__ == "__main__":
    test_random_small()
    test_random_medium_against_dp()
    test_structured()
    test_batch_and_files()
    print("all tests passed")
