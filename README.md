# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/coffteaaa03/minimum-vertex-cover-fast-exact/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/coffteaaa03/minimum-vertex-cover-fast-exact/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover size for batches of up to 64 undirected graphs
(N <= 40), in pure Python (standard library only), built for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
"Minimum Vertex Cover: Fast Exact Graph Kernel". Least CPU time wins.

## How it works

The answer is `N - alpha`, where `alpha` is the maximum independent set
size, computed per connected component:

- Bipartite components are solved by Koenig's theorem: the minimum vertex
  cover equals a maximum matching (greedy matching plus Kuhn augmentations).
- Other components use a bitmask branch-and-bound for `alpha` in the
  BBMC/Tomita style: the candidate set is a Python int, a greedy
  clique-cover colouring bounds each branch (every colour class is a
  clique, so it contributes at most one independent vertex), branching
  starts from the highest colour class, and a greedy independent set is
  the initial incumbent.
- Vertices are relabelled by ascending degree when the edge list is short
  enough for the relabel to pay for itself; that ordering makes the clique
  cover much tighter on graphs whose degrees vary (sparse, planted,
  medium-density), and is neutral on regular graphs.
- Large batches parse each edge line `u v` through a precomputed dict
  straight to endpoints and bit masks, avoiding per-number int conversion;
  duplicate edges collapse naturally in the adjacency masks.

## I/O

Reads the batch from `/input/<id>.in` (the only file in `/input`) and
writes one integer per graph, in input order, to `/output/<id>.out`.
Run as `python3 -P -s main.py`. Deterministic: repeated runs write
identical bytes.

## Verification

- All graphs on up to 6 vertices and 3,000 random small graphs (including
  duplicate and reversed edges) checked against brute force.
- Public examples (`ex1-brief`, `ex2-edges`, `p1-practice`) match the
  reference outputs byte for byte.
- Synthetic batches mirroring the hidden families (random regular,
  medium/dense random, sparse, bipartite/trees, complete multipartite,
  complements, circulant, planted covers, crowns, duplicate-heavy) each
  finish in roughly 5-100 ms locally, far under the 1.9 s per-test cap.
