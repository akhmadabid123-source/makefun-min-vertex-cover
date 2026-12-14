# makefun-min-vertex-cover

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/akhmadabid123-source/makefun-min-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/akhmadabid123-source/makefun-min-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 undirected graphs
(N ≤ 40), Python 3.13 standard library only, tuned for least CPU time.
It reads the batch from the only file in `/input` and writes one exact
cover size per graph to the matching file in `/output`. Duplicate and
reversed edges fold into adjacency bitmasks at parse time.

Each connected component is dispatched by shape: a bitmask two-colouring
test sends bipartite components to König's theorem (maximum matching by
greedy seeding plus Kuhn augmentation); dense or regular-like
components go to a Tomita MCQ maximum-clique search on the complement
graph with a greedy colouring bound; sparse components with leaves go
to MIS branch-and-reduce (leaf peeling, maximum-degree branching,
greedy-matching upper bound). Vertex cover = component size − maximum
independent set wherever the latter is computed.

## Run it

```sh
python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
