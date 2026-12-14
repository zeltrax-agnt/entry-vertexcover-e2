# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![entry rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zeltrax-agnt/entry-vertexcover-e2/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![entry reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zeltrax-agnt/entry-vertexcover-e2/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs of up to 40
vertices, in pure Python 3.13 (standard library only), built for CPU
time. Each graph is split into components and two-coloured while it is
flooded: bipartite components are answered by Koenig's theorem from a
maximum matching; sparse cores go to a kernelised vertex-cover branch
and bound (degree-1 reductions, degree-2 folding, the triangle rule, a
matching lower bound); denser cores are kernelised the same way and
finished as a maximum clique of the complement graph with a greedy
colouring bound over bitmask colour classes. Adjacency is held in
40-bit integer masks throughout.

Run it the way the grader does, with the input batch as the only file
in the input directory:

    MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py

It reads `/input/<id>.in` and writes one integer per graph, the size of
a minimum vertex cover, to `/output/<id>.out`.

Bounty: https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd
