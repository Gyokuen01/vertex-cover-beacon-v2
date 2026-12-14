#!/usr/bin/env python3
"""Benchmark on the competition's own shape: batches of 64 graphs,
N <= 40, across the families the hidden tests draw from.

Two comparisons, both with fixed seeds and every answer cross-checked:

* wall time of the whole batch through the real entry point
  (``python3 -P -s main.py``, startup and parsing included);
* this solver vs a plain exact edge-branching baseline (pick an
  uncovered edge, branch on its two ends, prune by incumbent only),
  per graph, on a smaller sample the baseline can finish.

Run:  python3 benchmark.py
"""

from __future__ import annotations

import os
import random
import subprocess
import sys
import tempfile
import time

from main import tau


def baseline_size(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        if u != v:
            adj[u].add(v)
            adj[v].add(u)
    best = [n]

    def search(alive, taken):
        if taken >= best[0]:
            return
        edge = None
        for u in alive:
            for v in adj[u]:
                if v in alive:
                    edge = (u, v)
                    break
            if edge:
                break
        if edge is None:
            best[0] = taken
            return
        u, v = edge
        search(alive - {u}, taken + 1)
        search(alive - {v}, taken + 1)

    search(set(range(n)), 0)
    return best[0]


def random_graph(rng, n, p):
    return [(i, j) for i in range(n) for j in range(i + 1, n)
            if rng.random() < p]


def regular_graph(rng, n, degree):
    # Union of random perfect matchings (n even): each matching is
    # retried alone on a duplicate edge, unlike stub pairing whose
    # success probability collapses for degree >= 6.
    edges = set()
    for _ in range(degree):
        while True:
            perm = list(range(n))
            rng.shuffle(perm)
            matching = {(min(perm[i], perm[i + 1]),
                         max(perm[i], perm[i + 1]))
                        for i in range(0, n, 2)}
            if len(matching) == n // 2 and not matching & edges:
                edges |= matching
                break
    return sorted(edges)


def bipartite_graph(rng, left, right, p):
    return [(u, left + v) for u in range(left) for v in range(right)
            if rng.random() < p]


def planted_graph(rng, n, cover_size, p):
    cover = sorted(rng.sample(range(n), cover_size))
    rest = [v for v in range(n) if v not in cover]
    edges = [(u, v) for i, u in enumerate(cover) for v in cover[i + 1:]
             if rng.random() < p]
    edges += [(u, v) for u in cover for v in rest if rng.random() < p]
    return edges


def circulant(n, jumps):
    edges = set()
    for i in range(n):
        for jump in jumps:
            j = (i + jump) % n
            edges.add((min(i, j), max(i, j)))
    return sorted(edges)


def families():
    rng = random.Random(20261214)
    return [
        ("regular d3-d13", [(40, regular_graph(rng, 40, 3 + i % 11))
                            for i in range(64)]),
        ("gnp p0.08-p0.95", [(40, random_graph(rng, 40, 0.08 + 0.014 * i))
                             for i in range(64)]),
        ("medium p0.20-p0.44", [(40, random_graph(rng, 40, 0.20 + 0.004 * i))
                                for i in range(64)]),
        ("bipartite", [(40, bipartite_graph(rng, 20, 20, 0.15))
                       for _ in range(64)]),
        ("planted k18-k30", [(40, planted_graph(rng, 40, 18 + i % 13, 0.3))
                             for i in range(64)]),
        ("circulant jumps4-7", [(40, circulant(40, (4, 5, 6, 7)))
                                for _ in range(64)]),
        ("sparse p0.10", [(40, random_graph(rng, 40, 0.10))
                          for _ in range(64)]),
        ("dense p0.75", [(40, random_graph(rng, 40, 0.75))
                         for _ in range(64)]),
    ]


def batch_bytes(graphs):
    lines = [str(len(graphs))]
    for n, edges in graphs:
        lines.append(f"{n} {len(edges)}")
        lines += [f"{u} {v}" for u, v in edges]
    return ("\n".join(lines) + "\n").encode()


def time_entry(graphs, repeats=5):
    payload = batch_bytes(graphs)
    expected = [tau(n, edges) for n, edges in graphs]
    best = float("inf")
    with tempfile.TemporaryDirectory() as tmp:
        in_dir = os.path.join(tmp, "in")
        out_dir = os.path.join(tmp, "out")
        os.makedirs(in_dir)
        with open(os.path.join(in_dir, "bench.in"), "wb") as handle:
            handle.write(payload)
        env = dict(os.environ, MAKEFUN_INPUT_DIR=in_dir,
                   MAKEFUN_OUTPUT_DIR=out_dir)
        for _ in range(repeats):
            start = time.perf_counter()
            run = subprocess.run(
                [sys.executable, "-P", "-s", "main.py"],
                capture_output=True, env=env, timeout=60)
            best = min(best, time.perf_counter() - start)
            assert run.returncode == 0, run.stderr
        with open(os.path.join(out_dir, "bench.out"), "rb") as handle:
            got = [int(line) for line in handle.read().split()]
    assert got == expected, "entry answers disagree with library"
    return best


def main():
    print("batch of 64 graphs, wall incl. startup+parse (best of 5):")
    total = 0.0
    for name, graphs in families():
        elapsed = time_entry(graphs)
        total += elapsed
        print(f"  {name:<22} {elapsed * 1e3:8.1f} ms")
    print(f"  {'TOTAL 8 batches':<22} {total * 1e3:8.1f} ms")

    print("\nvs plain edge-branching baseline (sample of 8; n=30, "
          "because at n=40 the baseline does not finish):")
    rng = random.Random(4242)
    samples = [
        ("regular d5 n=30", [(30, regular_graph(rng, 30, 5))
                             for _ in range(8)]),
        ("gnp p0.30 n=30", [(30, random_graph(rng, 30, 0.30))
                            for _ in range(8)]),
        ("sparse p0.12 n=30", [(30, random_graph(rng, 30, 0.12))
                               for _ in range(8)]),
    ]
    total_base = 0.0
    total_fast = 0.0
    for name, graphs in samples:
        start = time.perf_counter()
        fast = [tau(n, edges) for n, edges in graphs]
        fast_t = time.perf_counter() - start
        start = time.perf_counter()
        base = [baseline_size(n, edges) for n, edges in graphs]
        base_t = time.perf_counter() - start
        assert fast == base, name
        total_base += base_t
        total_fast += fast_t
        print(f"  {name:<22} baseline {base_t * 1e3:9.1f} ms   "
              f"this solver {fast_t * 1e3:7.2f} ms   "
              f"{base_t / max(fast_t, 1e-9):7.0f}x")
    print(f"  {'TOTAL':<22} baseline {total_base * 1e3:9.1f} ms   "
          f"this solver {total_fast * 1e3:7.2f} ms   "
          f"{total_base / max(total_fast, 1e-9):7.0f}x")


if __name__ == "__main__":
    main()
