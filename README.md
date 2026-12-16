# vertex-cover-kernel-v2-20261217

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Mardanyxyz/vertex-cover-kernel-v2-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Mardanyxyz/vertex-cover-kernel-v2-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices, in pure Python (standard library only). Least CPU wins.

The solver answers N − α, where α is the maximum independent set size,
and dispatches by graph shape: sparse bipartite graphs go through
Kőnig's theorem (maximum matching); leaf, isolated and universal
vertices are peeled and sparse remainders split into components; each
remaining component is solved as a maximum clique in the complement
graph with a bitmask colour-class branch and bound, seeded by greedy
independent-set scans. Components whose degrees vary enough are
relabelled in ascending degree order first, which sharpens the
colouring bound; dense or near-regular components skip that cost.

Entered in the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

## Run it

```sh
python3 main.py < sample.txt
```

In grading, the program reads the batch from `/input/<id>.in` and writes
one answer per line to `/output/<id>.out`.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
