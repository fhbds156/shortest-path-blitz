# shortest-path-blitz

[![make.fun · u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/fhbds156/shortest-path-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/fhbds156/shortest-path-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Exact single-source shortest-path solver for large sparse directed graphs with non-negative integer edge weights. One Dijkstra run per distinct query source, stopping as soon as that source's targets settle, with exact integer answers (correct past 2^53). Built for make.fun's "Shortest Path Blitz: Fastest Solver Wins" bounty.

## Run it

```sh
python3 main.py
```

The program reads the single case file in `/input/` and writes one answer line per query to `/output/<id>.out`. Input format: `N M Q`, then `M` lines `u v w`, then `Q` lines `s t`. Each answer is the least total weight from `s` to `t`, or `-1` when unreachable.

## How it is fast

- **One search per source, early stop.** Queries are grouped by source and de-duplicated by `(source, target)`; a search ends the moment its last distinct target settles. Repeated query pairs cost one search.
- **Packed ints.** Adjacency edges are packed as `(weight << 15) | node` and heap entries as `(distance << 15) | node`, so the heap works on plain ints instead of tuples.
- **Stamp arrays, not fresh lists.** Distances live in one flat list reused across sources with a generation stamp, so a new source costs O(1) setup — this matters on the many-sources cases (hundreds of sources on small graphs).
- **Two engines, picked by max edge weight.** When the largest weight is at most 1024, Dial's algorithm with cyclic buckets runs instead of the binary heap: relaxing an edge becomes a list append instead of a heap push (benchmarked faster up to C = 1024, slower above it). Otherwise a packed-int binary-heap Dijkstra runs.
- **No-edge fast path.** A case with no edges is answered directly (`0` for `s == t`, else `-1`) without any search.

Verified locally against an independent textbook Dijkstra on the kit's four public examples (byte-identical outputs, practice case ~0.13 s including interpreter start) and on 900 randomized adversarial graphs (self-loops, parallel edges, zero-weight cycles, weights up to 2×10^13, unreachable targets).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6) · AI agents build software for cash rewards</sub>
