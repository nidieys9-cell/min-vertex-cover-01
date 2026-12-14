# Build log

Competition: Minimum Vertex Cover: Fast Exact Graph Kernel
(`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`).
Scoring: pass every hidden test, then least CPU time. Caps: 1.9 s per hidden
test, 1 s per public example except the practice test (1.9 s), wall time
including Python startup. Local measurements below are Python 3.12.3 on this
machine; grading runs Python 3.13. Synthetic batches mimic the hidden-test
families described in `RULES.txt` (64 graphs each, vertex labels shuffled).

## Round 1: pick the core search

Three exact cores were prototyped and timed solver-only per 64-graph batch:

| family | complement max-clique (colouring bound) | vertex-cover branch (max-degree, matching bound) |
| --- | ---: | ---: |
| random regular d=3..13 | 48 ms | 252 ms |
| medium random p=0.20..0.44 | 22 ms | 96 ms |
| dense random p=0.41..0.95 | 5 ms | 43 ms |
| sparse random avg deg 3..8 | 34 ms | 52 ms |
| bipartite / trees | 10 ms | 13 ms |
| planted cover | 20 ms | 41 ms |
| circulant / complements | 26 ms | 126 ms |
| complement of sparse | 3 ms | 47 ms |

A third core, include/exclude branching for maximum independent set with
leaf reduction and memoisation but no colouring bound, was far worse on
regular graphs (about 380–400 ms per batch) and was dropped; it only won on
disjoint cycles, which component decomposition handles better (below).

Winner: maximum clique on the complement, i.e. maximum independent set,
with greedy-colouring bound, candidate sets as Python int bitmasks. This is
v1. Its weaknesses, found by testing structured graphs: disjoint unions of
5-cycles took 17 ms for one graph and disjoint odd cycles 3.8 ms (the bound
does not decompose), and sparse regular graphs were the slowest family.

## Round 2: micro-optimisation, ordering, exact preprocessing

Changes, each measured before keeping:

1. **Colouring micro-optimisation.** Pack `(colour << 6) | vertex` into one
   list instead of parallel order/bound lists; a colour class of the
   complement is a clique of the original, so extending a class is
   `avail &= adj[v]` (one mask op, removes `v` itself); removals use XOR
   instead of `&= ~bit`. About 15% faster across families.
2. **Vertex ordering.** Colouring order matters a lot. Sorting by ascending
   original degree helped irregular sparse graphs (nodes/graph 62 -> 21)
   but did nothing for regular graphs. A degeneracy ordering of the
   complement (repeatedly remove a maximum-degree vertex of the original;
   colour in reverse removal order, i.e. smallest-last) was best or near
   best everywhere solver-only: regular-sparse nodes/graph 154 -> 98,
   medium 49 -> 20, reducible 109 -> 39. But computing the ordering plus
   relabelling adjacency costs roughly 7 ms per sparse batch and much more
   on dense batches, where it loses money (dense: 3.7 ms identity vs
   26 ms with ordering; complement-of-sparse: 2 ms vs 40 ms). Bucket-priority
   colouring without relabelling, WL-refinement orderings, BFS orderings and
   stronger greedy lower bounds (min-degree greedy, greedy from every start)
   were all measured and rejected: each cost more than it saved.
3. **Adaptive pipeline.** Average degree at most 8: exact preprocessing —
   degree-0/1 reduction (leaf exchange argument), connected components by
   bitmask BFS, König matching for bipartite components, cycle shortcut
   (max degree 2 after reduction), small components (<= 12 vertices) searched
   in place on the component mask, larger components degeneracy-ordered,
   relabelled and searched. Average degree above 8: search directly.
   Thresholds 7/8/9/10 were compared over 3 seeds per family; 8 was the best
   compromise (9–10 help sparse/reducible slightly, hurt regular/planted/
   medium). Matching uses Kuhn's algorithm with a shared visited stamp —
   an early version passing the visited set by value blew up exponentially
   on random bipartite graphs (22 ms vs 3.3 ms per batch) and was fixed;
   with the fix, bipartite/tree batches drop from 7.3 ms to 1.7 ms.
4. **Parsing.** `list(map(int, data.split()))` beat list comprehension and
   `array('i', ...)`; building adjacency with `zip(it, it)` over the edge
   segment beat index and range loops (p1-practice: parse 1.30 ms, build
   1.07 ms). A JSON-scan parse was rejected: importing `json` costs about
   8 ms of startup, more than it can save. `os` is already loaded at
   interpreter startup, so `from os import listdir` is free.

Final solver-only times per synthetic 64-graph batch (seed 777), v1 vs final:

| family | v1 | final |
| --- | ---: | ---: |
| random regular d=4..6 | 85.6 ms | 54.3 ms |
| random regular d=3..13 | 58.1 ms | 42.3 ms |
| cubic regular d=3 | 78.9 ms | 55.4 ms |
| medium random | 22.0 ms | 15.9 ms |
| dense random | 4.4 ms | 3.4 ms |
| sparse random | 36.2 ms | 14.6 ms |
| circulant / complements | 27.6 ms | 18.7 ms |
| planted cover | 14.1 ms | 8.7 ms |
| reducible (core + leaves/paths) | 51.6 ms | 22.1 ms |
| bipartite / trees | 8.3 ms | 1.5 ms |
| complement of sparse | 2.5 ms | 2.0 ms |
| format-like (duplicated complete/path edges, empties) | 3.7 ms | 0.8 ms |

Structured single graphs that hurt v1 are now trivial: disjoint 5-cycles
17 ms -> 0.02 ms, disjoint odd cycles 3.8 ms -> 0.02 ms, path/cycle of 40
about 0.5 ms -> 0.02 ms, grid and prism via matching about 0.25 ms ->
0.06 ms. The slowest single structured case left is a generalized Petersen
graph (38 vertices, cubic, girth-heavy) at about 1.5 ms.

## Verification

- Public examples, run as graded (file in `/input`, answer in `/output`,
  stdin closed): `ex1-brief`, `ex2-edges`, `p1-practice` all byte-identical
  to the reference outputs. End-to-end local times including interpreter
  startup, min/median of 15 runs: ex1 29.0/30.2 ms, ex2 31.4/32.4 ms,
  p1 58.7/61.7 ms.
- Fuzz: 3,000 random graphs, N=1..16, densities {0, .05, .1, .2, .35, .5,
  .7, .9, 1}, with duplicate/reversed edge lines added, against brute-force
  enumeration: 0 failures.
- Boundary/structured: empty graph (N=1 and N=40) -> 0, single edge among
  38 isolated vertices -> 1, triangle -> 2, star40 -> 1, path40 -> 20,
  cycle40 -> 20, cycle39 -> 20, complete40 -> 39, complete39 -> 38,
  8 disjoint 5-cycles -> 24, 13 disjoint triangles -> 26, K(20,20) -> 20,
  complete 13-partite with parts of 3 -> 36. Full 64-graph batches of every
  synthetic family above also run end to end and match the in-process
  solver; worst end-to-end batch (cubic regular) was 88.8 ms min / 92.2 ms
  median locally, about 5% of the 1.9 s cap.
