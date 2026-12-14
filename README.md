# Minimum Vertex Cover — Fast Exact Solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Gyokuen01/vertex-cover-beacon-v2/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Gyokuen01/vertex-cover-beacon-v2/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

![exact](https://img.shields.io/badge/exact-minimum%20vertex%20cover-blue)
![stdlib](https://img.shields.io/badge/python-stdlib%20only-green)
![optimal](https://img.shields.io/badge/optimality-proven-orange)

Exact minimum vertex cover sizes for a batch of graphs, in pure
Python (standard library only). Every answer is provably optimal —
never an approximation — and the solver is built for speed on
batches of up to 64 graphs of up to 40 vertices.

## About

Given an undirected graph, a vertex cover is a set of vertices that
touches every edge; this program reports the size of a smallest one,
for every graph in a batch. Adjacency is held as Python-int bitmasks
throughout, and each graph is dispatched by structure:

- **Batch cache** — identical graphs in a batch are answered once.
- **Component decomposition** — disconnected pieces are solved
  independently.
- **Bipartite components in polynomial time** — König's theorem via
  maximum matching, so trees, grids, crowns and every bipartite
  instance collapse immediately.
- **Kernel reductions** — isolated vertices drop out, all leaves are
  taken into the independent set at once, disjoint edges and
  degree-2 vertices inside triangles are resolved directly.
- **Bitset branch-and-bound core** — the remaining core is a maximum
  independent set problem (`tau = N - alpha`), solved exactly as a
  maximum clique on the complement graph in the style of Tomita's
  MCQ / BBMC: greedy colouring of the complement (a clique cover of
  the original) bounds every branch, vertices are branched in colour
  order and removed after their branch, and a dynamic
  minimum-degree greedy independent set seeds the incumbent so the
  bound mostly has to prove optimality. Vertices are relabelled by
  degree first, which measurably shrinks the search tree.

## Usage

The entry reads the single `.in` file in `$MAKEFUN_INPUT_DIR`
(fallback `/input`) and writes the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (fallback `/output`). Input is a batch: line 1
is `T`, then each graph is a line `N M` followed by `M` edge lines
`u v` with vertices `0..N-1` (duplicate edges are fine). Output is
one integer per line, the minimum vertex cover size of each graph.

With no input directory present it reads the batch from stdin:

```bash
printf '2\n3 2\n0 1\n1 2\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n' \
  | python3 main.py
# 1
# 3
```

As a library: `from main import tau; tau(3, [(0, 1), (1, 2)])` → `1`.

## Verify

```bash
python3 test_solver.py   # brute-force + subset-DP agreement, known optima
python3 benchmark.py     # 64-graph batches by family + baseline comparison
```

Benchmark on this machine (best of 5, wall time including Python
startup and parsing, batch of 64 graphs): regular d3–d13 ≈ 102 ms,
random p0.08–p0.95 ≈ 75 ms, medium density ≈ 69 ms, bipartite
≈ 37 ms, planted covers ≈ 60 ms, circulant ≈ 45 ms, sparse ≈ 49 ms,
dense ≈ 81 ms. Against a plain exact edge-branching baseline at
n=30 (at n=40 the baseline does not finish), the same optima are
found roughly 1,000–15,000× faster depending on family.
