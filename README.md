# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/nidieys9-cell/min-vertex-cover-01/rank.svg)](https://make.fun)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/nidieys9-cell/min-vertex-cover-01/reward.svg)](https://make.fun)

Exact minimum vertex cover for batches of up to 64 graphs of up to 40
vertices, written for speed in pure Python (standard library only).

The program reads the batch from the only file in `/input` (`<id>.in`) and
writes one integer per graph to `/output/<id>.out`. Standard input and
standard output are not used.

## Algorithm

The answer is `N - alpha(G)`, where `alpha` is the size of a maximum
independent set, equivalently a maximum clique in the complement graph.

- **Core search** — bitmask branch-and-bound maximum clique on the complement
  with a greedy-colouring bound (Tomita-style). Candidate sets are Python
  ints; a colour class of the complement is a clique of the original graph,
  so colouring is computed by intersecting adjacency masks of the original
  graph. A greedy independent set seeds the lower bound.
- **Sparse graphs** (average degree at most 8) get exact preprocessing first:
  degree-0/1 reduction (a leaf belongs to some maximum independent set),
  connected-component decomposition, König's theorem for bipartite
  components (`alpha = |V| - maximum matching`, Kuhn's algorithm), a cycle
  shortcut, and a degeneracy ordering of the complement (smallest-last
  colouring order) before the search.
- **Denser graphs** go straight to the search, where the colouring bound is
  already tight and preprocessing would only add overhead.

Duplicate and reversed edge lines are absorbed by the adjacency masks.
Parsing is `list(map(int, data.split()))` plus a `zip(it, it)` edge loop,
which measured fastest among the standard-library options tried.

## Verification

- All three public examples reproduce the reference output byte for byte.
- 3,000 random small graphs (N up to 16, densities 0 to 1, with duplicate
  and reversed edges) match brute-force enumeration, 0 failures.
- Structured cases (empty, complete, star, path, cycle, disjoint 5-cycles
  and triangles, complete bipartite and multipartite graphs) all pass.
- Synthetic hidden-test-like batches of 64 graphs run end to end in roughly
  32–93 ms locally (Python 3.12, interpreter startup included), far under
  the 1.9 s per-test cap. See `BUILD_LOG.md` for the iteration history and
  measurements.
