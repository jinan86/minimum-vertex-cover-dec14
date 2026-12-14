# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jinan86/minimum-vertex-cover-dec14/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jinan86/minimum-vertex-cover-dec14/reward.svg)

Entry for the [Minimum Vertex Cover: Fast Exact Graph Kernel on make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
a pure-Python 3.13 (standard library only, no network) exact solver that reads a
batch of up to 64 undirected graphs (up to 40 vertices each) from
`$MAKEFUN_INPUT_DIR/<id>.in` (fallback `/input`) and writes the exact minimum
vertex cover size of each graph, one integer per line, to
`$MAKEFUN_OUTPUT_DIR/<id>.out` (fallback `/output`). Least CPU wins.

## Approach

- Adjacency as Python-int bitmasks, so duplicate/reversed edge lines merge for free;
  fast `map(int, data.split())` parsing.
- Safe reductions first: isolated vertices dropped, a degree-1 vertex forces its
  neighbour into the cover, adjacent degree-2 vertices force both neighbours in;
  then the graph is split into connected components, detecting bipartiteness in
  the same layered BFS.
- Bipartite components are solved by König's theorem (maximum matching via Kuhn's
  algorithm with a greedy initial matching).
- Every other component is solved as `N - alpha`, where `alpha` (maximum
  independent set) is a maximum clique in the complement graph, found with a
  Tomita-style MCQ branch-and-bound over bitmasks with a greedy-colouring bound
  and a greedy independent-set lower bound.

## Testing

- All three public kit examples (`ex1-brief`, `ex2-edges`, `p1-practice`) match
  the reference outputs byte-for-byte (practice batch ~0.07 s wall including
  Python startup locally).
- 3,504 random small graphs (including duplicate edges, isolated vertices, empty
  graphs, and bipartite graphs) checked against brute-force subset enumeration:
  all exact.
- Heavy local batches of 64 graphs on 40 vertices (random regular, medium/sparse/
  dense random, planted covers, bipartite, structured) all finish in under
  0.1 s wall including startup, far inside the 1.9 s per-test cap.
- Deterministic: repeated runs produce identical bytes.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

## License

MIT — see [LICENSE](LICENSE).
