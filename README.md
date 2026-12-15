# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Muspinku/makefun-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Muspinku/makefun-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices, in pure Python 3.13 (standard library only). The program
reads the single batch file in `/input` and writes one answer per line to
the matching file in `/output`.

## How it works

For each graph the answer is the number of vertices that touch an edge
minus the size of a maximum independent set (MIS) of those vertices, so
the solver computes the MIS size exactly with layered reductions in
front of a bitmask branch-and-bound:

- **Kernelisation** — a vertex of degree at most one belongs to some
  maximum independent set, so it is taken and its closed neighbourhood
  is removed, repeatedly.
- **Decomposition** — the MIS size adds over connected components and
  is the maximum over complement components (a join of graphs), which
  settles disjoint unions and complete multipartite graphs instantly.
- **Bipartite components** — settled by König's theorem through a
  maximum matching (greedy pass plus augmenting paths), no search.
- **Branch-and-bound** — everything else is a maximum-clique search on
  the complement graph with a bitset greedy-colouring bound (BBMC
  style), seeded by a dynamic minimum-degree greedy independent set.
  When degrees vary widely, colouring picks low-degree vertices first
  through four degree buckets to tighten the bound.

All graph state is held in Python integers used as bitmasks over at most
40 vertices, so neighbourhood operations are single machine-level
big-int ops. Duplicate edges and isolated vertices are handled by
construction.

## Run

The grader runs `python3 -P -s main.py` once per test with the batch in
`/input/<id>.in`; answers land in `/output/<id>.out`.
