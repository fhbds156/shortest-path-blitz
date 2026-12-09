"""Shortest Path Blitz solver: exact single-source shortest paths.

Reads the single case file in /input/, writes one answer line per query to
/output/<id>.out. Exact integer arithmetic throughout (answers may pass 2^53).

Design
------
* One Dijkstra run per distinct query source, stopping as soon as every
  distinct target of that source is settled.
* Queries are grouped by source and de-duplicated by (source, target), so
  repeated pairs cost one search.
* Adjacency is a list of lists of packed ints, (weight << 15) | node
  (nodes are < 2**15), and heap entries are packed the same way,
  (distance << 15) | node, so the heap works on plain ints.
* Distances live in one flat list reused across sources with a generation
  stamp, so a new source costs O(1) setup instead of an O(N) reset.
* Two search engines, picked by the largest edge weight: Dial's algorithm
  with cyclic buckets (max weight <= 1024), where relaxing an edge is a
  list append instead of a heap push, and a packed-int binary-heap
  Dijkstra otherwise. Both stop as soon as a source's targets settle.
* No-edge cases are answered directly without any search.
"""

import os
from heapq import heappush, heappop

MASK = 32767  # nodes are numbered 0 .. N-1, N <= 25000 < 2**15


def main():
    names = os.listdir("/input")
    name = names[0]
    stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
    os.makedirs("/output", exist_ok=True)

    with open(os.path.join("/input", name), "rb") as f:
        nums = list(map(int, f.read().split()))
    n, m, q = nums[0], nums[1], nums[2]
    ans = [-1] * q

    adj = [[] for _ in range(n)]
    eend = 3 + 3 * m
    us = nums[3:eend:3]
    vs = nums[4:eend:3]
    ws = nums[5:eend:3]
    maxw = max(ws) if ws else 0
    for u, v, w in zip(us, vs, ws):
        adj[u].append((w << 15) | v)

    # Group queries by source; answer s == t at once (distance 0).
    by_src = {}
    qend = eend + 2 * q
    ss = nums[eend:qend:2]
    ts = nums[eend + 1:qend:2]
    for qi, (s, t) in enumerate(zip(ss, ts)):
        if s == t:
            ans[qi] = 0
            continue
        d = by_src.get(s)
        if d is None:
            by_src[s] = {t: [qi]}
        else:
            lst = d.get(t)
            if lst is None:
                d[t] = [qi]
            else:
                lst.append(qi)

    if m and by_src:
        dist = [0] * n
        stamp = [0] * n
        tstamp = [0] * n
        mark = 0
        if maxw <= 1024:
            # Dial's algorithm: with max edge weight C, every distance
            # queued while the smallest is d lies in [d, d + C], so C + 1
            # cyclic buckets hold them all, and a bucket holds nodes of
            # exactly one distance. A small heap over the non-empty bucket
            # distances finds the next bucket; relaxing an edge is then a
            # list append instead of a heap push. Benchmarked faster than
            # the binary heap up to C = 1024, slower above it.
            nb = maxw + 1
            push = heappush
            pop = heappop
            for s, targets in by_src.items():
                mark += 1
                for t in targets:
                    tstamp[t] = mark
                dist[s] = 0
                stamp[s] = mark
                buckets = [None] * nb
                bdist = [-1] * nb
                buckets[0] = [s]
                bdist[0] = 0
                bh = [(0, 0)]
                remaining = len(targets)
                done = False
                while bh and not done:
                    d, bi = pop(bh)
                    if bdist[bi] != d:
                        continue  # stale bucket entry
                    b = buckets[bi]
                    while b:
                        u = b.pop()
                        if dist[u] != d:
                            continue  # stale node entry
                        if tstamp[u] == mark:
                            for qi in targets[u]:
                                ans[qi] = d
                            remaining -= 1
                            if not remaining:
                                done = True
                                break
                        au = adj[u]
                        for e in au:
                            v = e & MASK
                            nd = d + (e >> 15)
                            if stamp[v] != mark:
                                stamp[v] = mark
                                dist[v] = nd
                                j = nd % nb
                                bj = buckets[j]
                                if bj is None:
                                    buckets[j] = [v]
                                    bdist[j] = nd
                                    push(bh, (nd, j))
                                else:
                                    bj.append(v)
                            elif nd < dist[v]:
                                dist[v] = nd
                                j = nd % nb
                                bj = buckets[j]
                                if bj is None:
                                    buckets[j] = [v]
                                    bdist[j] = nd
                                    push(bh, (nd, j))
                                else:
                                    bj.append(v)
                    bdist[bi] = -1
                    buckets[bi] = None
        else:
            push = heappush
            pop = heappop
            for s, targets in by_src.items():
                mark += 1
                for t in targets:
                    tstamp[t] = mark
                dist[s] = 0
                stamp[s] = mark
                heap = [s]  # (distance 0 << 15) | s
                remaining = len(targets)
                while heap:
                    k = pop(heap)
                    d = k >> 15
                    u = k & MASK
                    if dist[u] != d:
                        continue  # stale heap entry
                    if tstamp[u] == mark:
                        for qi in targets[u]:
                            ans[qi] = d
                        remaining -= 1
                        if not remaining:
                            break
                    au = adj[u]
                    for e in au:
                        v = e & MASK
                        nd = d + (e >> 15)
                        if stamp[v] != mark:
                            stamp[v] = mark
                            dist[v] = nd
                            push(heap, (nd << 15) | v)
                        elif nd < dist[v]:
                            dist[v] = nd
                            push(heap, (nd << 15) | v)

    with open(os.path.join("/output", stem + ".out"), "wb") as f:
        f.write("\n".join(map(str, ans)).encode())
        f.write(b"\n")


if __name__ == "__main__":
    main()
