# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![entry rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/hanhk112023-jpg/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![entry reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/hanhk112023-jpg/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of graphs up to 40 vertices, tuned for least CPU. The answer is `n` minus the size of a maximum independent set, found by one of three exact bitmask searches chosen per graph by size and average degree: memoised branching with the degree-at-most-one reduction for sparse graphs, branch and bound pruned by a greedy clique cover at medium density, and a maximum-clique search with a colouring bound on the complement graph for dense ones. Adjacency is one integer bitmask per vertex, so duplicate edges are absorbed and the inner loops are mostly C-level bit operations. Verified against brute force on 400 random small graphs and against every public example in the kit (the 38-graph practice batch of random regular graphs solves in about 80 ms locally).

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` (or stdin locally) and writes one answer per graph to `/output/<id>.out`.

Written for [make.fun](https://make.fun).
