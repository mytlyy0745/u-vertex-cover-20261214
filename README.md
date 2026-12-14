[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mytlyy0745/u-vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mytlyy0745/u-vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for a batch of graphs (up to 64 graphs,
up to 40 vertices each), in pure Python 3.13 standard library.

## Algorithm

Minimum vertex cover = N − α, where α is the maximum independent set
size, summed over connected components (isolated vertices never count).

- Bipartite components (detected during the component BFS) are solved
  exactly by maximum bipartite matching — Kőnig's theorem — with a
  greedy matching followed by augmenting-path search.
- Other components use a bitset maximum-clique branch-and-bound on the
  complement graph (α is the complement's clique number) with a greedy
  colouring bound: a colour class of the complement is a clique of the
  original graph, so the number of colours bounds α. Adjacency is held
  in Python integer bitmasks, so neighbourhood intersections are single
  big-int operations.
- A greedy independent set (increasing degree order) gives a lower bound
  and a greedy clique cover an upper bound; when they meet, no search is
  needed. Leaves and simplicial degree-2 vertices are taken into the
  independent set outright, and sparse components with a wide degree
  spread are relabelled by increasing degree first, which sharpens the
  colouring bound.

Duplicate edges, reversed edges, empty graphs and isolated vertices are
handled naturally by the bitmask adjacency.

## Running

In grading, the program reads the only file in `/input` (`<id>.in`) and
writes one answer per line to `/output/<id>.out`:

```
python3 -P -s main.py
```

For a local sample check, when `/input` is absent or empty it reads
stdin and prints to stdout instead:

```
$ printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' | python3 -P -s main.py
3
3
2
```

Input format: first line T, then per graph a line `N M` followed by M
edge lines `u v`. Output: one integer per graph, the size of a minimum
vertex cover.
